"""
NOTE (published version, 2026-12-26). The networks of the paper were trained with the command-line options
given in README.md. All physical inputs (domain, velocity, dispersion, waters, K, k, stoichiometry) are read
from the CORE2D deck through analysis/decks.py and checked by analysis/check_consistency.py. Parts of the
header below record the development history and earlier defaults (training phases, loss weights, Da);
where they disagree with the code or README.md, the code and README.md apply.
The --reproduce-notebook-v4 option runs a legacy configuration with hard-coded constants that differ
from the decks (initial and inflow waters, 150 d); it was not used in the paper.

PINN for 1D Mineral Dissolution with Kinetic Reaction  — CASE 1
================================================================
Case 1: Single mineral AB(s) with 1:1 dissolution stoichiometry
  Reaction:  AB(s) -> A+ + B-
  Omega = C_A * C_B / Keq

Parameters:
  Keq      = 0.1
  r_kin    = 0.1  day^-1   (Da = k*L/V = 10 — mildly stiff)
  V        = 0.1  dm/day
  D        = 0.1  dm2/day
  IC:  C_A=0.5, C_B=0.2, P_AB=1.0
  BC:  C_A=0.3, C_B=0.1

Fixes applied:
  FIX 1: Mineral ODE constrained in Phase 1 (dm/dt = 0, no reaction)
  FIX 2: Full-domain training — no temporal windowing (Da=10 is not stiff
         enough to require it; windowing introduced IC-handoff kinks)
  FIX 3: Adaptive collocation — oversample t in [0, 5*t_rxn] and x in [0,2dm]
  FIX 4: Smooth reaction mask — sigmoid replaces hard boolean threshold
  FIX 5: Loss weight normalisation — divide mineral/reaction loss by k_react^2
  FIX 6: Cosine LR schedule replaces StepLR (eliminates loss oscillations)
  FIX 7: Monotonicity penalty — penalise dm/dt > 0 to prevent drift into
         unphysical precipitation

Author: Changbing Yang
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
import numpy as np
from scipy.stats import qmc
import matplotlib.pyplot as plt
import pandas as pd
import os
import argparse
import shutil

device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print(f"Using device: {device}")
torch.manual_seed(42)
np.random.seed(42)


def mineral_to_delta(pred_series, baseline):
    return pred_series - baseline

# ─────────────────────────────────────────────────────────────────────────────
# 1. Physical Parameters
# ─────────────────────────────────────────────────────────────────────────────
# ALL PHYSICAL INPUTS ARE READ FROM THE CORE2D DECK (single source of truth):
#   analysis/decks.py parses test1.inp, caso_CHE.inp, MASTER25.DAT, kinetics.dat.
# Do not type values here -- change the deck (harmonized/build_and_run.sh) instead.
# The default deck is harmonized/K1_k1e-3: the 1-D EQUILIBRIUM Case-1 deck with
# the mineral switched to kinetic, so K1 and E1 share waters, K, mesh and time.
# --k-react selects the matching harmonized/K1_k1e-* run for the Da sweep.
#
# k_react = k_eff from kinetics.dat: 1.15741d-05 mol m-2 s-1 -> 1.0e-3 /day,
# linear (fitted from CORE2D output, dM/dt = k(Omega-1); re-verified on every
# harmonized run by harmonized/check_runs.py).
# CORE2D also carries an inert tracer 'C' (IC 0.01, BC 1.0); it takes part in
# no reaction, so the PINN omits it.
import sys
from pathlib import Path
_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'analysis'))
from decks import load_kinetic_deck, find_runs, pick_run  # noqa: E402

HARMONIZED_DIR = _HERE / 'harmonized'
DEFAULT_DECK = HARMONIZED_DIR / 'K1_k1e-3'


def mineral_reference(k):
    """Mineral offset M_ic.  CORE2D's 0.900 'INITIAL MINERAL ZONES' value is a
    VOLUME FRACTION (manual, Card_32 VOL(K)) -- the mineral is never exhausted --
    so the PINN only needs M as an offset for dM = M - M_ic (compared with
    OUTmit).  M_ic must exceed the largest dissolution, bounded by
    k*(1 - Omega_inflow)*T, so the non-negative output and the mineral mask
    (off below 1e-4) never bind.  CORE2D reaches dM = -0.21 / -1.97 / -15.3 at
    x = 0.2 dm for k = 1e-3 / 1e-2 / 1e-1."""
    omega_in = C1_bc * C2_bc / keq
    return max(2.0, 1.25 * max(0.0, 1.0 - omega_in) * k * T_total)


def load_inputs(deck_dir):
    """(Re)bind every physical parameter of this case from a CORE2D deck."""
    global DECK_DIR, x_min, x_max, T_total, V, D, keq, k_react
    global C1_ic, C2_ic, C1_bc, C2_bc, M_ic, t_rxn, Da
    deck = load_kinetic_deck(deck_dir, ['AB'])
    DECK_DIR = Path(deck_dir)
    x_min, x_max = 0.0, deck.Lx
    T_total = deck.T
    V, D = deck.V, deck.D_L
    keq = deck.minerals['AB'].K
    k_react = deck.minerals['AB'].k_eff
    C1_ic, C2_ic = deck.initial_water['A+'], deck.initial_water['B-']
    C1_bc, C2_bc = deck.boundary_waters[0]['A+'], deck.boundary_waters[0]['B-']
    M_ic = mineral_reference(k_react)
    t_rxn = 1.0 / k_react
    Da = k_react * x_max / V


load_inputs(DEFAULT_DECK)

print(f"Reaction timescale t_rxn = {t_rxn:.3f} days")
print(f"Damkohler number   Da    = {Da:.3g}  (transport-dominated when Da << 1)")
print(f"Initial Omega = C1*C2/Keq = {C1_ic*C2_ic/keq:.4f}  (1.0 = equilibrium)")

# ─────────────────────────────────────────────────────────────────────────────
# 2. Network Architecture (same as original)
# ─────────────────────────────────────────────────────────────────────────────

# Network size and Fourier features in x (2026-12-21), set by --width / --n-hidden /
# --fourier-x.  Defaults reproduce the 4x64 network without features.  With FOURIER_X = K
# the input is [x, t, sin(k pi x), cos(k pi x)], k = 1..K (x normalised to [0, 1]), which
# lets the network represent the sharp layer at the inlet (spectral bias; at Da 10 the
# reaction length is 1 dm and the 4x64 network smeared the initial condition there).
NET_WIDTH = 64
NET_HIDDEN = 4
FOURIER_X = 0


class PINNModel(nn.Module):
    """
    Residual-connected network.
    Input:  [x_norm, t_norm] in [0,1]^2 (+ Fourier features of x_norm when n_fourier > 0)
    Output: [C1, C2, M]  all non-negative via Softplus
    """
    def __init__(self, n_hidden=4, width=64, u_ic=None, hard_ic_tau_n=0.0, n_fourier=0):
        super().__init__()
        self.inp = nn.Linear(2 + 2 * int(n_fourier), width)
        self.register_buffer('fourier_k', torch.arange(1, int(n_fourier) + 1, dtype=torch.float32) * np.pi)
        # Hard initial condition (2026-12-14), off when hard_ic_tau_n = 0:
        #     u = (1 - g) * u_ic + g * softplus(N),   g = 1 - exp(-t_norm / tau_n)
        # u = u_ic exactly at t = 0 and stays positive.  tau_n = tau [d] / T_total.
        # Both are buffers, so a checkpoint records how it was trained.
        self.register_buffer('u_ic', torch.zeros(3) if u_ic is None
                             else torch.tensor([float(v) for v in u_ic], dtype=torch.float32))
        self.register_buffer('hard_ic_tau_n', torch.tensor(float(hard_ic_tau_n)))
        self.res = nn.ModuleList([
            nn.Sequential(nn.Linear(width, width), nn.Tanh())
            for _ in range(n_hidden)
        ])
        self.out = nn.Linear(width, 3)
        self.act = nn.Tanh()

    def forward(self, x, t):
        inp = torch.cat([x, t], dim=1)
        if self.fourier_k.numel():
            inp = torch.cat([inp, torch.sin(x * self.fourier_k), torch.cos(x * self.fourier_k)], dim=1)
        z = self.act(self.inp(inp))
        for layer in self.res:
            z = z + layer(z)   # residual connection
        u = F.softplus(self.out(z))
        if self.hard_ic_tau_n > 0:
            g = 1.0 - torch.exp(-t / self.hard_ic_tau_n)
            u = (1.0 - g) * self.u_ic + g * u
        return u

    def _load_from_state_dict(self, state_dict, prefix, *args, **kwargs):
        if prefix + 'fourier_k' not in state_dict:         # checkpoint without Fourier features
            state_dict[prefix + 'fourier_k'] = torch.zeros(0)
        if prefix + 'hard_ic_tau_n' not in state_dict:     # soft-IC checkpoint
            state_dict[prefix + 'hard_ic_tau_n'] = torch.tensor(0.0)
            state_dict[prefix + 'u_ic'] = self.u_ic.clone()
        super()._load_from_state_dict(state_dict, prefix, *args, **kwargs)


def model_from_ckpt(ckpt):
    """Build a PINNModel of the checkpoint's size (width, depth, Fourier features) and load it."""
    sd = torch.load(ckpt, map_location=device)
    sd = {k.replace('_orig_mod.', ''): v for k, v in sd.items()}
    width, n_in = sd['inp.weight'].shape
    n_hidden = len({k.split('.')[1] for k in sd if k.startswith('res.')})
    m = PINNModel(n_hidden=n_hidden, width=width, n_fourier=(n_in - 2) // 2).to(device)
    m.load_state_dict(sd)
    return m


def reaction_constraint_notebook(c1, c2, m, keq_val, k_react_val):
    r = k_react_val * ((c1 * c2 / keq_val) - 1.0)
    reaction_mask = (~((r < 0) & (m < 1e-4))).float()
    return r * reaction_mask


def pde_loss_notebook(
    model,
    x,
    t,
    D_val,
    u_val,
    keq_val,
    k_react_val,
    phase2=False,
    phase2_c_weight=100.0,
    phase2_m_weight=1000.0,
):
    out = model(x, t)
    c1, c2, m = out[:, 0:1], out[:, 1:2], out[:, 2:3]

    grads_c1 = torch.autograd.grad(outputs=c1.sum(), inputs=[x, t], create_graph=True)
    dc1_dx, dc1_dt = grads_c1[0], grads_c1[1]
    dc1_dxx = torch.autograd.grad(dc1_dx.sum(), x, create_graph=True)[0]

    grads_c2 = torch.autograd.grad(outputs=c2.sum(), inputs=[x, t], create_graph=True)
    dc2_dx, dc2_dt = grads_c2[0], grads_c2[1]
    dc2_dxx = torch.autograd.grad(dc2_dx.sum(), x, create_graph=True)[0]

    pde_c1 = dc1_dt + u_val * dc1_dx - D_val * dc1_dxx
    pde_c2 = dc2_dt + u_val * dc2_dx - D_val * dc2_dxx

    if not phase2:
        return (pde_c1**2).mean() + (pde_c2**2).mean()

    r = reaction_constraint_notebook(c1, c2, m, keq_val, k_react_val)
    pde_c1_r = dc1_dt + u_val * dc1_dx - D_val * dc1_dxx + r
    pde_c2_r = dc2_dt + u_val * dc2_dx - D_val * dc2_dxx + r

    dm_dt = torch.autograd.grad(outputs=m.sum(), inputs=[x, t], create_graph=True)[1]
    pde_m = dm_dt - r
    return (
        phase2_c_weight * (pde_c1_r**2).mean()
        + phase2_c_weight * (pde_c2_r**2).mean()
        + phase2_m_weight * (pde_m**2).mean()
    )


def initial_condition_loss_notebook(model, x0, t0, inic):
    out = model(x0, t0)
    c1, c2, m = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    return ((c1 - inic[0])**2 + (c2 - inic[1])**2 + (m - inic[2])**2).mean()


def boundary_condition_loss_notebook(model, xb_left, xb_right, tb, cb):
    out_l = model(xb_left, tb)
    c1_l, c2_l = out_l[:, 0:1], out_l[:, 1:2]
    loss_left = ((c1_l - cb[0])**2 + (c2_l - cb[1])**2).mean()

    out_r = model(xb_right, tb)
    c1_r, c2_r = out_r[:, 0:1], out_r[:, 1:2]
    dc1_dx = torch.autograd.grad(outputs=c1_r.sum(), inputs=xb_right, create_graph=True)[0]
    dc2_dx = torch.autograd.grad(outputs=c2_r.sum(), inputs=xb_right, create_graph=True)[0]
    loss_right = (dc1_dx**2 + dc2_dx**2).mean()
    return loss_left + loss_right


def train_notebook_repro(
    model_dir='./models_case1_repro',
    epochs=50000,
    n_train=100000,
    n_early=0,
    n_inlet=0,
    n_bc=50000,
    n_ic=50000,
    t_total=150.0,
    k_react_repro=0.001,
    early_t_max=20.0,
    inlet_x_max=2.0,
    print_every=500,
    init_ckpt=None,
    skip_phase1=False,
    phase2_loss_pde_weight=1.0,
    phase2_loss_ic_weight=1.0,
    phase2_loss_bc_weight=1.0,
    phase2_pde_c_weight=100.0,
    phase2_pde_m_weight=1000.0,
    phase2_ab_anchor_weight=0.0,
    ab_anchor_outmit_path=None,
    ab_anchor_nodes=(42, 71),
    ab_anchor_tmin=20.0,
):
    os.makedirs(model_dir, exist_ok=True)

    x_min_l, x_max_l = 0.0, 10.0
    t_min_l, t_max_l = 0.0, float(t_total)

    sampler = qmc.LatinHypercube(d=2, seed=42)
    lhs_samples = sampler.random(n_train)
    lhs_scaled = qmc.scale(lhs_samples, [x_min_l, t_min_l], [x_max_l, t_max_l])

    extra_sets = [lhs_scaled]
    if n_early > 0:
        early_t_hi = max(t_min_l, min(float(early_t_max), t_max_l))
        t_e = np.random.uniform(t_min_l, early_t_hi, size=(n_early, 1))
        x_e = np.random.uniform(x_min_l, x_max_l, size=(n_early, 1))
        extra_sets.append(np.hstack([x_e, t_e]))

    if n_inlet > 0:
        inlet_x_hi = max(x_min_l, min(float(inlet_x_max), x_max_l))
        x_i = np.random.uniform(x_min_l, inlet_x_hi, size=(n_inlet, 1))
        t_i = np.random.uniform(t_min_l, t_max_l, size=(n_inlet, 1))
        extra_sets.append(np.hstack([x_i, t_i]))

    lhs_scaled = np.vstack(extra_sets)

    x_train = torch.tensor(lhs_scaled[:, 0:1], dtype=torch.float32, requires_grad=True, device=device)
    t_train = torch.tensor(lhs_scaled[:, 1:2], dtype=torch.float32, requires_grad=True, device=device)

    t_bc = np.linspace(t_min_l, t_max_l, n_bc).reshape(-1, 1)
    xb_left = np.full((n_bc, 1), x_min_l)
    xb_right = np.full((n_bc, 1), x_max_l)

    xb_left = torch.tensor(xb_left, dtype=torch.float32, requires_grad=True, device=device)
    xb_right = torch.tensor(xb_right, dtype=torch.float32, requires_grad=True, device=device)
    tb = torch.tensor(t_bc, dtype=torch.float32, requires_grad=True, device=device)

    x_ic = np.linspace(x_min_l, x_max_l, n_ic).reshape(-1, 1)
    x0 = torch.tensor(x_ic, dtype=torch.float32, requires_grad=True, device=device)
    t0 = torch.zeros_like(x0)

    cb = [
        torch.tensor([1.0e-1], dtype=torch.float32, device=device),
        torch.tensor([1.0e-1], dtype=torch.float32, device=device),
    ]
    inic = [
        torch.tensor([1.0e-1], dtype=torch.float32, device=device),
        torch.tensor([5.0e-1], dtype=torch.float32, device=device),
        torch.tensor([1.0], dtype=torch.float32, device=device),
    ]

    keq_l = torch.tensor(0.1, dtype=torch.float32, device=device)
    k_react_l = torch.tensor(float(k_react_repro), dtype=torch.float32, device=device)
    v_l = torch.tensor(0.1, dtype=torch.float32, device=device)
    d_l = torch.tensor(0.1, dtype=torch.float32, device=device)

    model = PINNModel(n_hidden=4, width=64).to(device)
    if init_ckpt:
        model.load_state_dict(torch.load(init_ckpt, map_location=device))
        print(f"Loaded notebook-repro init checkpoint: {init_ckpt}")

    ab_anchor_data = None
    if phase2_ab_anchor_weight > 0.0 and ab_anchor_outmit_path:
        try:
            df_mit_anchor = pd.read_csv(ab_anchor_outmit_path, sep=r'\s+', header=None, skiprows=12, encoding='latin1')
            df_mit_anchor.columns = ['node', 'X', 'Y', 'Tc', 'Time', 'AB']
            df_mit_anchor = df_mit_anchor[df_mit_anchor['node'].isin(list(ab_anchor_nodes))]
            df_mit_anchor = df_mit_anchor[df_mit_anchor['Time'].astype(float) >= float(ab_anchor_tmin)]
            if not df_mit_anchor.empty:
                x_vals = torch.tensor(df_mit_anchor['X'].astype(float).to_numpy().reshape(-1, 1), dtype=torch.float32, device=device)
                t_vals = torch.tensor(df_mit_anchor['Time'].astype(float).to_numpy().reshape(-1, 1), dtype=torch.float32, device=device)
                y_vals = torch.tensor(df_mit_anchor['AB'].astype(float).to_numpy().reshape(-1, 1), dtype=torch.float32, device=device)
                ab_anchor_data = (x_vals, t_vals, y_vals)
                print(f"AB anchor enabled: {len(df_mit_anchor)} points, nodes={list(ab_anchor_nodes)}, t>= {ab_anchor_tmin}")
            else:
                print("AB anchor requested but no matching OUTmit rows found; anchor disabled.")
        except Exception as exc:
            print(f"AB anchor setup failed ({exc}); anchor disabled.")

    def run_phase(phase2, lr):
        optimizer = torch.optim.Adam(model.parameters(), lr=lr)
        losses = []
        w_pde = phase2_loss_pde_weight if phase2 else 1.0
        w_ic = phase2_loss_ic_weight if phase2 else 1.0
        w_bc = phase2_loss_bc_weight if phase2 else 1.0
        for ep in range(epochs):
            optimizer.zero_grad()
            loss_pde = pde_loss_notebook(
                model,
                x_train,
                t_train,
                d_l,
                v_l,
                keq_l,
                k_react_l,
                phase2=phase2,
                phase2_c_weight=phase2_pde_c_weight,
                phase2_m_weight=phase2_pde_m_weight,
            )
            loss_ic = initial_condition_loss_notebook(model, x0, t0, inic)
            loss_bc = boundary_condition_loss_notebook(model, xb_left, xb_right, tb, cb)
            loss = w_pde * loss_pde + w_ic * loss_ic + w_bc * loss_bc

            if phase2 and ab_anchor_data is not None and phase2_ab_anchor_weight > 0.0:
                xa, ta, ya = ab_anchor_data
                pred_anchor = mineral_to_delta(model(xa, ta)[:, 2:3], 1.0)
                loss_ab_anchor = torch.mean((pred_anchor - ya) ** 2)
                loss = loss + phase2_ab_anchor_weight * loss_ab_anchor
            losses.append([ep, loss.item(), loss_pde.item(), loss_ic.item(), loss_bc.item()])
            loss.backward()
            optimizer.step()
            if ep % print_every == 0:
                tag = 'P2' if phase2 else 'P1'
                print(f"{tag} Epoch {ep:5d}, Total Loss: {loss.item():.4e}, PDE: {loss_pde.item():.4e}, IC: {loss_ic.item():.4e}, BC: {loss_bc.item():.4e}")

        lbfgs = torch.optim.LBFGS(model.parameters(), lr=1.0, max_iter=500, history_size=50, line_search_fn='strong_wolfe')

        def closure():
            lbfgs.zero_grad()
            loss_pde = pde_loss_notebook(
                model,
                x_train,
                t_train,
                d_l,
                v_l,
                keq_l,
                k_react_l,
                phase2=phase2,
                phase2_c_weight=phase2_pde_c_weight,
                phase2_m_weight=phase2_pde_m_weight,
            )
            loss_ic = initial_condition_loss_notebook(model, x0, t0, inic)
            loss_bc = boundary_condition_loss_notebook(model, xb_left, xb_right, tb, cb)
            loss = w_pde * loss_pde + w_ic * loss_ic + w_bc * loss_bc

            if phase2 and ab_anchor_data is not None and phase2_ab_anchor_weight > 0.0:
                xa, ta, ya = ab_anchor_data
                pred_anchor = mineral_to_delta(model(xa, ta)[:, 2:3], 1.0)
                loss_ab_anchor = torch.mean((pred_anchor - ya) ** 2)
                loss = loss + phase2_ab_anchor_weight * loss_ab_anchor
            loss.backward()
            return loss

        print(f"Starting L-BFGS optimization ({'phase2' if phase2 else 'phase1'})...")
        lbfgs.step(closure)
        print("L-BFGS optimization finished.")
        return losses

    phase1_ckpt = os.path.join(model_dir, 'phase1_model_v1.pth')

    if skip_phase1:
        print("Skipping phase 1 and continuing phase 2 from initialized weights.")
        loss_phase1 = []
    else:
        loss_phase1 = run_phase(phase2=False, lr=1e-3)
        torch.save(model.state_dict(), phase1_ckpt)
        model.load_state_dict(torch.load(phase1_ckpt, map_location=device))

    loss_phase2 = run_phase(phase2=True, lr=2e-4)
    phase2_ckpt = os.path.join(model_dir, 'phase2_model_v1.pth')
    torch.save(model.state_dict(), phase2_ckpt)

    pd.DataFrame(loss_phase1, columns=['epoch', 'total_loss', 'pde_loss', 'ic_loss', 'bc_loss']).to_csv(
        os.path.join(model_dir, 'loss_phase1.csv'), index=False
    )
    pd.DataFrame(loss_phase2, columns=['epoch', 'total_loss', 'pde_loss', 'ic_loss', 'bc_loss']).to_csv(
        os.path.join(model_dir, 'loss_phase2.csv'), index=False
    )

    return model, phase2_ckpt, t_total


@torch.no_grad()
def compare_notebook_repro_vs_core2d(model, core2d_file_spt, core2d_file_mit, save_prefix, t_total=150.0):
    df_spt = pd.read_csv(core2d_file_spt, sep=r'\s+', header=None, skiprows=12, encoding='latin1')
    df_spt.columns = ['node', 'X', 'T', 'Tc', 'Time', 'A+', 'B-', 'C']
    df_mit = pd.read_csv(core2d_file_mit, sep=r'\s+', header=None, skiprows=12, encoding='latin1')
    df_mit.columns = ['node', 'X', 'Y', 'Tc', 'Time', 'AB']

    obs_nodes = [(21, 2.0), (42, 4.0), (71, 7.0)]
    t_vals = torch.linspace(0.0, float(t_total), 500, device=device).reshape(-1, 1)

    preds = {}
    for node_id, x_pos in obs_nodes:
        x_vals = torch.full((500, 1), float(x_pos), dtype=torch.float32, device=device)
        out = model(x_vals, t_vals).cpu().numpy()
        preds[node_id] = {
            't': t_vals.cpu().numpy().ravel(),
            'A+': out[:, 0],
            'B-': out[:, 1],
            'AB': mineral_to_delta(out[:, 2], 1.0),
        }

    def _plot(var, ylabel, core_df, ylim=None):
        fig, ax = plt.subplots(figsize=(10, 6))
        cols = ['blue', 'orange', 'red']
        for (node_id, x_pos), col in zip(obs_nodes, cols):
            ax.plot(preds[node_id]['t'], preds[node_id][var], label=f'PINN x={x_pos}', color=col, linestyle='none', marker='o', markersize=3)
            src = core_df[core_df['node'] == node_id]
            ax.plot(src['Time'], src[var], label=f'CORE2D x={x_pos}', color=col, linestyle='--', linewidth=2)
        ax.set_xlim(0, t_total)
        if ylim is not None:
            ax.set_ylim(*ylim)
        ax.set_ylabel(ylabel)
        ax.set_xlabel('Time (days)')
        ax.legend(loc='best')
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(f'{save_prefix}_{var.replace("+", "plus").replace("-", "minus")}.png', dpi=180, bbox_inches='tight')
        plt.close(fig)

    def _nse_kge(y_true, y_pred):
        y_true = np.asarray(y_true, dtype=float)
        y_pred = np.asarray(y_pred, dtype=float)
        err = y_pred - y_true

        denom = float(np.sum((y_true - np.mean(y_true)) ** 2))
        nse = float('nan') if denom <= 1e-12 else 1.0 - float(np.sum(err ** 2) / denom)

        std_true = float(np.std(y_true))
        std_pred = float(np.std(y_pred))
        mean_true = float(np.mean(y_true))
        mean_pred = float(np.mean(y_pred))

        if std_true <= 1e-12 or std_pred <= 1e-12:
            corr = float('nan')
        else:
            corr = float(np.corrcoef(y_pred, y_true)[0, 1])

        alpha = std_pred / std_true if std_true > 1e-12 else float('nan')
        beta = mean_pred / mean_true if abs(mean_true) > 1e-12 else float('nan')

        if np.isnan(corr) or np.isnan(alpha) or np.isnan(beta):
            kge = float('nan')
        else:
            kge = 1.0 - float(np.sqrt((corr - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2))
        return nse, kge

    _plot('A+', 'A+ (mol/L)', df_spt)
    _plot('B-', 'B- (mol/L)', df_spt)
    _plot('AB', 'Delta AB (mol/L)', df_mit, ylim=(-0.13, 0.0))

    metric_rows = []
    for node_id, x_pos in obs_nodes:
        core_a = df_spt[df_spt['node'] == node_id]['A+'].astype(float).to_numpy()
        core_b = df_spt[df_spt['node'] == node_id]['B-'].astype(float).to_numpy()
        core_m = df_mit[df_mit['node'] == node_id]['AB'].astype(float).to_numpy()

        pred_a = np.interp(df_spt[df_spt['node'] == node_id]['Time'].astype(float).to_numpy(), preds[node_id]['t'], preds[node_id]['A+'])
        pred_b = np.interp(df_spt[df_spt['node'] == node_id]['Time'].astype(float).to_numpy(), preds[node_id]['t'], preds[node_id]['B-'])
        pred_m = np.interp(df_mit[df_mit['node'] == node_id]['Time'].astype(float).to_numpy(), preds[node_id]['t'], preds[node_id]['AB'])

        nse_a, kge_a = _nse_kge(core_a, pred_a)
        nse_b, kge_b = _nse_kge(core_b, pred_b)
        nse_m, kge_m = _nse_kge(core_m, pred_m)

        metric_rows.append({
            'node': node_id,
            'x': x_pos,
            'variable': 'A+',
            'mae': float(np.mean(np.abs(pred_a - core_a))),
            'nse': nse_a,
            'kge': kge_a,
        })
        metric_rows.append({
            'node': node_id,
            'x': x_pos,
            'variable': 'B-',
            'mae': float(np.mean(np.abs(pred_b - core_b))),
            'nse': nse_b,
            'kge': kge_b,
        })
        metric_rows.append({
            'node': node_id,
            'x': x_pos,
            'variable': 'AB',
            'mae': float(np.mean(np.abs(pred_m - core_m))),
            'nse': nse_m,
            'kge': kge_m,
        })

    metrics_df = pd.DataFrame(metric_rows)
    metrics_out = f'{save_prefix}_mae.csv'
    metrics_df.to_csv(metrics_out, index=False)
    print(f'Repro comparison MAE saved: {metrics_out}')
    print(metrics_df.to_string(index=False))

# ─────────────────────────────────────────────────────────────────────────────
# 3. Smooth Reaction Mask  [FIX 4]
# ─────────────────────────────────────────────────────────────────────────────

def smooth_mineral_mask(m, eps=1e-4, sharpness=1e4):
    """
    FIX 4: Differentiable replacement for the hard boolean mask.
    Returns ~1 when m >> eps (mineral present, reactions allowed)
    Returns ~0 when m << eps (mineral exhausted, no dissolution)
    Uses sigmoid for smooth transition — gradient is well-defined everywhere.
    """
    return torch.sigmoid((m - eps) * sharpness)

# ─────────────────────────────────────────────────────────────────────────────
# 4. PDE Residuals  [FIX 1, FIX 5]
# ─────────────────────────────────────────────────────────────────────────────

def compute_pde_residuals(model, x_n, t_n, x_scale, t_scale, phase2=False, rxn_scale=1.0,
                          per_point=False):
    """
    Compute all PDE residuals.
    x_n, t_n: NORMALISED coordinates in [0,1].
    x_scale, t_scale: physical scales for chain-rule derivatives.

    FIX 1: Phase 1 now includes dm/dt = 0 loss (mineral stays at IC).
    FIX 5: Loss weights normalised by k_react^2 to balance scales.

    Returns dict of MSE residuals.
    """
    # NONDIMENSIONAL RESIDUAL (2026-12-14).  The solute residuals are in mol/L/day
    # and were ~1e-3 when the PDE was not satisfied at all (residual = 99 % of the
    # largest term in the 5k K1 check), so next to the IC/BC errors (mol/L) the
    # optimiser could ignore them.  Multiplying by the time scale T puts them in
    # mol/L, like the IC/BC errors and the mineral residual / k.
    # per_point=True returns each term per point (for causal weighting); its mean is the default.
    red = (lambda v: v) if per_point else torch.mean
    out   = model(x_n, t_n)
    c1, c2, m = out[:, 0:1], out[:, 1:2], out[:, 2:3]

    def deriv(y, var):
        return torch.autograd.grad(y.sum(), var,
                                   create_graph=True, retain_graph=True)[0]

    # Physical derivatives via chain rule (normalised coords -> physical)
    dc1_dt  = deriv(c1, t_n) / t_scale
    dc1_dx  = deriv(c1, x_n) / x_scale
    dc1_dxx = deriv(dc1_dx, x_n) / x_scale

    dc2_dt  = deriv(c2, t_n) / t_scale
    dc2_dx  = deriv(c2, x_n) / x_scale
    dc2_dxx = deriv(dc2_dx, x_n) / x_scale

    dm_dt   = deriv(m, t_n) / t_scale

    if not phase2:
        # ── Phase 1: conservative transport + mineral stays at IC ────────────
        # C1, C2: pure ADR, no reaction
        res_c1 = dc1_dt + V * dc1_dx - D * dc1_dxx
        res_c2 = dc2_dt + V * dc2_dx - D * dc2_dxx
        # FIX 1: constrain mineral to be constant (dm/dt = 0)
        # Without this, mineral is unconstrained in Phase 1
        res_m  = dm_dt   # should be zero in Phase 1

        return {
            'c1':      torch.mean((t_scale * res_c1)**2),
            'c2':      torch.mean((t_scale * res_c2)**2),
            # FIX 5: weight mineral loss equally with transport losses
            'm_phase1': torch.mean(res_m**2),
        }

    else:
        # ── Phase 2: full reactive system ────────────────────────────────────
        # Saturation ratio: Omega = c1*c2/keq
        Omega = c1 * c2 / keq

        # FIX 4: smooth mask instead of hard boolean
        mask = smooth_mineral_mask(m)

        # Reaction rate (mol/L/day), masked to prevent dissolution when M=0
        R = k_react * (Omega - 1.0) * mask

        # ADR + reaction for C1, C2
        res_c1 = dc1_dt + V * dc1_dx - D * dc1_dxx + R
        res_c2 = dc2_dt + V * dc2_dx - D * dc2_dxx + R

        # Mineral ODE: dM/dt = R (negative = dissolution)
        res_m  = dm_dt - R

        # FIX 5: normalise by k_react^2 so reaction residual ~ transport residual
        weight_rxn = rxn_scale / (k_react**2)

        # FIX E: monotonicity loss — penalise dm/dt > 0 (mineral should only dissolve
        # when Omega < 1, which is enforced by the ODE, but adding an explicit
        # penalty prevents the PINN from drifting into precipitation mode)
        mono_loss = red(F.relu(dm_dt)**2) * weight_rxn

        return {
            'c1':   red((t_scale * res_c1)**2),
            'c2':   red((t_scale * res_c2)**2),
            'm':    red(res_m**2) * weight_rxn,
            'mono': mono_loss * 0.1,
        }

# ─────────────────────────────────────────────────────────────────────────────
# 6. Collocation Sampling
# ─────────────────────────────────────────────────────────────────────────────

# ── Causal-then-plain recipe (ported from the 2-D scripts, 2026-12-19) ─────────
# All off by default, so the defaults reproduce the earlier training exactly.
#   INLET_RAMP [d]: the inlet target goes linearly from the initial water at t = 0 to
#       the inflow water at t = INLET_RAMP, removing the IC/BC jump at the corner.
#   CAUSAL_EPS: causal weighting (Wang, Sankaran & Perdikaris 2022).  The PDE residual
#       is averaged in CAUSAL_BINS time slices L_i, and slice i gets the weight
#       w_i = exp(-eps * sum_{k<i} L_k) (no gradient through w), so later times are
#       trained only once earlier ones fit.
#   BATCH_COL / BATCH_IC / BATCH_BC: if > 0, draw this many points from the static
#       pools every epoch instead of using all of them (full batch).
INLET_RAMP = 0.0
CAUSAL_EPS = 0.0
CAUSAL_BINS = 32
BATCH_COL = 0
BATCH_IC = 0
BATCH_BC = 0


def _batch(n_all, n):
    """Index for a random batch of n out of n_all points, or all of them."""
    if n <= 0 or n >= n_all:
        return slice(None)
    return torch.randint(0, n_all, (n,), device=device)


def causal_pde_loss(res, t):
    """Causally weighted mean of the per-point residuals in the dict res (t in [0, 1]).
    Returns (loss, smallest slice weight).  Same as the 2-D scripts."""
    r2 = sum(res.values()).flatten()
    edges = torch.linspace(0.0, 1.0, CAUSAL_BINS + 1, device=r2.device)
    idx = torch.clamp(torch.bucketize(t.detach().flatten(), edges[1:-1]), 0, CAUSAL_BINS - 1)
    sums = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, r2)
    cnt = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, torch.ones_like(r2))
    L = sums / cnt.clamp(min=1.0)
    prev = torch.cat([torch.zeros(1, device=r2.device), torch.cumsum(L, 0)[:-1]])
    w = torch.exp(-CAUSAL_EPS * prev).detach()
    return (w * L).mean(), float(w.min())


def make_collocation(n_uniform=100000, n_early=20000):
    """
    LHS over full (x,t) domain [0,x_max] x [0,T_total].
    Oversample early time [0, 5*t_rxn] and near-inlet x in [0, 2dm].
    """
    sampler = qmc.LatinHypercube(d=2, seed=42)
    pts = sampler.random(n_uniform)
    x_u = pts[:, 0:1] * x_max
    t_u = pts[:, 1:2] * T_total

    t_early_max = min(5.0 * t_rxn, T_total)
    x_e = np.random.uniform(0, x_max,        (n_early, 1))
    t_e = np.random.uniform(0, t_early_max,  (n_early, 1))

    x_s = np.random.uniform(0, min(2.0, x_max), (n_early // 2, 1))
    t_s = np.random.uniform(0, T_total,          (n_early // 2, 1))

    x_all = np.vstack([x_u, x_e, x_s])
    t_all = np.vstack([t_u, t_e, t_s])

    x_n = torch.tensor(x_all / x_max,   dtype=torch.float32,
                       device=device, requires_grad=True)
    t_n = torch.tensor(t_all / T_total, dtype=torch.float32,
                       device=device, requires_grad=True)
    return x_n, t_n

# ─────────────────────────────────────────────────────────────────────────────
# 7. Training — Full Domain (no temporal windowing)
# ─────────────────────────────────────────────────────────────────────────────

def train(n_epochs_p2=30000, hard_ic_tau=0.0, init_ckpt=None,
          lr_p2=1e-3,
          print_every=2000, model_dir='./models_case1',
          n_uniform=100000, n_early=20000,
          n_ic=30000, n_bc=30000,
          lbfgs_iters=300, skip_lbfgs=False,
          weighting='static', w_pde=1.0, w_ic=1.0, w_bc=1.0,
          weight_ema_beta=0.95, rxn_scale=1.0,
          weight_min=0.0, weight_max=1e9,
          c1_ic_target=C1_ic, c2_ic_target=C2_ic, m_ic_target=M_ic,
          c1_bc_target=C1_bc, c2_bc_target=C2_bc,
          ic_anchor_weight=0.0,
          select_best_by_core=False,
          core2d_spt_path=str(DEFAULT_DECK / 'OUTspt.out'),
          core_eval_every=500,
          use_best_core_as_final=False):
    """
    Two-phase training over the full [0, T_total] domain — Case 1.

    Single phase (2026-12-14): the full reactive system is trained from the start.
    Phase 2: full reactive system — network refines to satisfy mineral ODE.

    No temporal windowing: Da=10 is mildly stiff and a single network over
    [0, 100d] is sufficient. This eliminates window-interface kinks and
    IC-handoff errors seen in the windowed version.
    """
    os.makedirs(model_dir, exist_ok=True)
    model = PINNModel(n_hidden=NET_HIDDEN, width=NET_WIDTH, n_fourier=FOURIER_X,
                      u_ic=[c1_ic_target, c2_ic_target, m_ic_target],
                      hard_ic_tau_n=hard_ic_tau / T_total).to(device)
    print('IC: ' + (f'hard, tau = {hard_ic_tau} d' if hard_ic_tau > 0 else 'soft (loss term)'))
    if init_ckpt:
        sd = torch.load(init_ckpt, map_location=device)
        model.load_state_dict({k.replace('_orig_mod.', ''): v for k, v in sd.items()})
        print(f'Initialised from {init_ckpt}')
    print(f'Network: {NET_HIDDEN} x {NET_WIDTH}, Fourier features in x: {FOURIER_X}')
    print(f'Recipe: inlet ramp {INLET_RAMP} d, causal eps {CAUSAL_EPS} ({CAUSAL_BINS} bins), '
          f'batches col/ic/bc {BATCH_COL}/{BATCH_IC}/{BATCH_BC} (0 = full)')

    best_core_mae = float('inf')
    best_core_epoch = None
    best_core_ckpt = os.path.join(model_dir, 'model_best_core.pt')

    core_eval_data = None
    if select_best_by_core:
        try:
            df_spt_eval = pd.read_csv(core2d_spt_path, sep=r'\s+', header=None,
                                      skiprows=12, encoding='latin1')
            df_spt_eval.columns = ['node', 'X', 'T', 'Tc', 'Time', 'A+', 'B-', 'C']
            obs_nodes_eval = [21, 42, 71]
            x_map_eval = {21: 2.0, 42: 4.0, 71: 7.0}
            per_node = []
            for node_id in obs_nodes_eval:
                src = df_spt_eval[df_spt_eval['node'] == node_id]
                if src.empty:
                    continue
                t_arr = src['Time'].astype(float).to_numpy()
                a_arr = src['A+'].astype(float).to_numpy()
                b_arr = src['B-'].astype(float).to_numpy()
                per_node.append((node_id, x_map_eval[node_id], t_arr, a_arr, b_arr))
            if len(per_node) == 0:
                raise RuntimeError('No evaluation rows found for observation nodes')
            core_eval_data = per_node
            print(f"CORE2D validation enabled: {len(per_node)} nodes, eval every {core_eval_every} epochs")
        except Exception as exc:
            raise RuntimeError(f"Failed to initialize CORE2D validation from {core2d_spt_path}: {exc}")

    def eval_core_mae_mean_ab(model_eval):
        if core_eval_data is None:
            return float('nan')
        errs_a, errs_b = [], []
        model_eval.eval()
        with torch.no_grad():
            for _, x_phys, t_arr, a_ref, b_ref in core_eval_data:
                x_n = torch.tensor(np.full((len(t_arr), 1), x_phys / x_max), dtype=torch.float32, device=device)
                t_n = torch.tensor((t_arr / T_total).reshape(-1, 1), dtype=torch.float32, device=device)
                out = model_eval(x_n, t_n).cpu().numpy()
                errs_a.append(float(np.mean(np.abs(out[:, 0] - a_ref))))
                errs_b.append(float(np.mean(np.abs(out[:, 1] - b_ref))))
        return 0.5 * (float(np.mean(errs_a)) + float(np.mean(errs_b)))

    # ── Sampling ──────────────────────────────────────────────────────────
    x_col, t_col = make_collocation(n_uniform=n_uniform, n_early=n_early)

    x_ic_n = torch.tensor(np.random.uniform(0, 1, (n_ic, 1)).astype(np.float32),
                           device=device)
    t_ic_n = torch.zeros(n_ic, 1, device=device)

    x_bc_n = torch.zeros(n_bc, 1, device=device)
    t_bc_n = torch.tensor(np.random.uniform(0, 1, (n_bc, 1)).astype(np.float32),
                           device=device)

    def loss_ic(model):
        i = _batch(n_ic, BATCH_IC)
        out = model(x_ic_n[i], t_ic_n[i])
        return (torch.mean((out[:, 0:1] - c1_ic_target)**2) +
            torch.mean((out[:, 1:2] - c2_ic_target)**2) +
            torch.mean((out[:, 2:3] - m_ic_target )**2))

    def loss_bc(model):
        i = _batch(n_bc, BATCH_BC)
        tb = t_bc_n[i]
        out = model(x_bc_n[i], tb)
        r = torch.clamp(tb * T_total / INLET_RAMP, 0.0, 1.0) if INLET_RAMP > 0 else 1.0
        return (torch.mean((out[:, 0:1] - (c1_ic_target + r * (c1_bc_target - c1_ic_target)))**2) +
            torch.mean((out[:, 1:2] - (c2_ic_target + r * (c2_bc_target - c2_ic_target)))**2))

    causal_state = {'wmin': 1.0}

    def total_loss(phase2):
        i = _batch(x_col.shape[0], BATCH_COL)
        xc = x_col[i].detach().requires_grad_(True)
        tc = t_col[i].detach().requires_grad_(True)
        res  = compute_pde_residuals(model, xc, tc, x_max, T_total, phase2=phase2,
                                     rxn_scale=rxn_scale, per_point=CAUSAL_EPS > 0)
        if CAUSAL_EPS > 0:
            L_pde, causal_state['wmin'] = causal_pde_loss(res, tc)
        else:
            L_pde = sum(res.values())
        L_ic  = loss_ic(model)
        L_bc  = loss_bc(model)
        if ic_anchor_weight > 0.0:
            L_ic = L_ic * (1.0 + ic_anchor_weight)
        return L_pde + L_ic + L_bc, L_pde, L_ic, L_bc

    base_weights = {'pde': w_pde, 'ic': w_ic, 'bc': w_bc}
    weight_state = {'pde': None, 'ic': None, 'bc': None}
    current_weights = dict(base_weights)

    def resolve_weights(L_pde, L_ic, L_bc):
        nonlocal current_weights
        if weighting == 'static':
            current_weights = dict(base_weights)
            return current_weights

        losses = {'pde': float(L_pde.detach().item()),
                  'ic': float(L_ic.detach().item()),
                  'bc': float(L_bc.detach().item())}

        for k in losses:
            if weight_state[k] is None:
                weight_state[k] = losses[k]
            else:
                weight_state[k] = weight_ema_beta * weight_state[k] + (1.0 - weight_ema_beta) * losses[k]

        eps = 1e-12
        raw = {k: base_weights[k] / (weight_state[k] + eps) for k in ['pde', 'ic', 'bc']}
        s = sum(raw.values()) + eps
        target_sum = sum(base_weights.values())
        current_weights = {k: target_sum * raw[k] / s for k in ['pde', 'ic', 'bc']}
        current_weights = {
            k: min(max(current_weights[k], weight_min), weight_max)
            for k in ['pde', 'ic', 'bc']
        }
        return current_weights

    # Phase 1 (conservative-transport warm start, dm/dt = 0) was REMOVED on 2026-12-14:
    # the network trains on the full reactive system from the start.  With equal epochs
    # the warm start made no meaningful difference in the 2-D Case 1 ablation (28 vs 29
    # of 31 acceptance checks failed either way) and it doubled the code paths.
    # ── Training: full reactive system ────────────────────────────────────────
    print(f"\nTraining: full reactive system  ({n_epochs_p2} epochs)")
    opt2 = torch.optim.Adam(model.parameters(), lr=lr_p2)
    if init_ckpt:   # warm restart: linear warm-up, then cosine (as in the 2-D scripts)
        warm = min(2000, max(1, n_epochs_p2 // 10))
        sch2 = torch.optim.lr_scheduler.SequentialLR(opt2, [
            torch.optim.lr_scheduler.LinearLR(opt2, start_factor=0.01, total_iters=warm),
            torch.optim.lr_scheduler.CosineAnnealingLR(opt2, T_max=max(1, n_epochs_p2 - warm),
                                                       eta_min=lr_p2 * 0.01)], milestones=[warm])
    else:
        sch2 = torch.optim.lr_scheduler.CosineAnnealingLR(
               opt2, T_max=n_epochs_p2, eta_min=lr_p2 * 0.01)
    for ep in range(n_epochs_p2):
        opt2.zero_grad()
        _, lp, li, lb = total_loss(phase2=True)
        weights = resolve_weights(lp, li, lb)
        loss = weights['pde'] * lp + weights['ic'] * li + weights['bc'] * lb
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt2.step(); sch2.step()
        if (ep + 1) % print_every == 0:
            print(f"  P2 ep{ep+1:6d} | loss={loss.item():.3e} "
                  f"pde={lp.item():.3e} ic={li.item():.3e} bc={lb.item():.3e} "
                  f"wpde={weights['pde']:.2f} wic={weights['ic']:.2f} wbc={weights['bc']:.2f} wmin={causal_state['wmin']:.2f}")
        if select_best_by_core and core_eval_data is not None and core_eval_every > 0 and ((ep + 1) % core_eval_every == 0):
            core_mae = eval_core_mae_mean_ab(model)
            if core_mae < best_core_mae:
                best_core_mae = core_mae
                best_core_epoch = ep + 1
                torch.save(model.state_dict(), best_core_ckpt)
                print(f"    [CORE2D-VAL] new best @P2 ep {ep+1}: mean(A+,B-) MAE={core_mae:.6f} -> {best_core_ckpt}")

    if (not skip_lbfgs) and lbfgs_iters > 0 and max(BATCH_COL, BATCH_IC, BATCH_BC) > 0:
        print('  L-BFGS skipped: it needs a fixed batch (BATCH_* > 0).')
    elif (not skip_lbfgs) and lbfgs_iters > 0:
        lbfgs2 = torch.optim.LBFGS(model.parameters(), lr=0.1, max_iter=lbfgs_iters,
                                     history_size=50, line_search_fn='strong_wolfe')
        lbfgs_w = dict(current_weights)
        def cl2():
            lbfgs2.zero_grad(); _, lp, li, lb = total_loss(phase2=True)
            loss = lbfgs_w['pde'] * lp + lbfgs_w['ic'] * li + lbfgs_w['bc'] * lb
            loss.backward(); return loss
        lbfgs2.step(cl2)
        print(f"  L-BFGS done (max_iter={lbfgs_iters}).")
    else:
        print("  L-BFGS skipped.")

    ckpt = os.path.join(model_dir, 'model_final.pt')
    torch.save(model.state_dict(), ckpt)
    if use_best_core_as_final and select_best_by_core and os.path.exists(best_core_ckpt):
        shutil.copyfile(best_core_ckpt, ckpt)
        print(f"  Replaced model_final.pt with best CORE2D checkpoint from P2 ep {best_core_epoch} (mean MAE={best_core_mae:.6f})")
    elif select_best_by_core and os.path.exists(best_core_ckpt):
        print(f"  Best CORE2D checkpoint kept separately: {best_core_ckpt} (P2 ep {best_core_epoch}, mean MAE={best_core_mae:.6f})")
    print(f"  Saved -> {ckpt}")
    return model

# ─────────────────────────────────────────────────────────────────────────────
# 8. Prediction
# ─────────────────────────────────────────────────────────────────────────────

@torch.no_grad()
def predict_timeseries(x_phys, t_range=(0, T_total), n_t=500,
                       model_dir='./models_case1'):
    """Predict concentration time-series at a fixed x location."""
    model_tmp = model_from_ckpt(os.path.join(model_dir, 'model_final.pt'))
    model_tmp.eval()

    t_arr = np.linspace(t_range[0], t_range[1], n_t)
    x_n = torch.tensor(np.full(n_t, x_phys / x_max).reshape(-1, 1),
                        dtype=torch.float32, device=device)
    t_n = torch.tensor((t_arr / T_total).reshape(-1, 1),
                        dtype=torch.float32, device=device)
    out = model_tmp(x_n, t_n).cpu().numpy()
    return t_arr, out[:, 0], out[:, 1], out[:, 2]


def plot_vs_core2d(model, core2d_file_spt, core2d_file_mit,
                   save_prefix='fixed_pinn', model_dir='./models_case1'):
    """
    Compare PINN results against CORE2D output files.
    """
    # Load CORE2D results
    try:
        df_spt = pd.read_csv(core2d_file_spt, sep=r'\s+', header=None,
                              skiprows=12, encoding='latin1')
        df_spt.columns = ['node','X','T','Tc','Time','A+','B-','C']
        df_mit = pd.read_csv(core2d_file_mit, sep=r'\s+', header=None,
                              skiprows=12, encoding='latin1')
        df_mit.columns = ['node','X','Y','Tc','Time','AB']
        has_core2d = True
    except Exception:
        has_core2d = False
        print("  CORE2D files not found — plotting PINN only")

    obs_nodes = [(21, 2.0), (42, 4.0), (71, 7.0)]
    cols = ['blue', 'orange', 'red']
    t_pred = np.linspace(0, T_total, 500)

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    for ax_idx, (ax, var, ylabel) in enumerate(zip(
            axes,
            ['A+', 'B-', 'AB'],
            ['A+ (mol/L)', 'B- (mol/L)', 'Change in mineral (mol/L)'])):

        for (node_id, x_pos), col in zip(obs_nodes, cols):
            # PINN prediction
            t_arr, c1p, c2p, mp = predict_timeseries(x_pos, model_dir=model_dir)
            if var == 'A+':
                vals = c1p
            elif var == 'B-':
                vals = c2p
            else:
                vals = mineral_to_delta(mp, M_ic)

            ax.plot(t_arr, vals, color=col, lw=2,
                    label=f'PINN x={x_pos}', linestyle='-', marker='o',
                    markersize=2, markevery=50)

            # CORE2D
            if has_core2d:
                src = df_spt if var != 'AB' else df_mit
                col_name = var if var != 'AB' else 'AB'
                df_node = src[src['node'] == node_id][['Time', col_name]]
                ax.plot(df_node['Time'], df_node[col_name],
                        color=col, lw=2, linestyle='--',
                        label=f'CORE2D x={x_pos}')

        ax.set_xlabel('Time (days)'); ax.set_ylabel(ylabel)
        ax.set_title(ylabel.split(' (')[0])
        ax.set_xlim(0, T_total)
        ax.legend(fontsize=7); ax.grid(True, alpha=0.3)

    plt.suptitle(f'PINN vs CORE2D — Case 1: AB(s)->A++B-  k_react={k_react} day⁻¹',
                 fontweight='bold')
    plt.tight_layout()
    plt.savefig(f'{save_prefix}_comparison.png', dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_prefix}_comparison.png")


# ─────────────────────────────────────────────────────────────────────────────
# 10. Quick Diagnostic: show what goes wrong without fixes
# ─────────────────────────────────────────────────────────────────────────────

def diagnose_stiffness():
    """Print a summary of the Case 1 setup."""
    print("\n" + "="*65)
    print("DIAGNOSTIC: Case 1 — AB(s) -> A+ + B-")
    print("="*65)
    Omega_i = C1_ic * C2_ic / keq
    Omega_b = C1_bc * C2_bc / keq
    R_i = k_react * (Omega_i - 1)
    R_b = k_react * (Omega_b - 1)

    print(f"\n1. PROBLEM PARAMETERS")
    print(f"   t_rxn = 1/k_react = {t_rxn:.3f} days")
    print(f"   T_total = {T_total:.0f} days  (T/t_rxn = {T_total/t_rxn:.0f})")
    print(f"   Damkohler Da = {Da:.3g}  (full-domain training, no windowing)")

    print(f"\n2. SATURATION CHECK")
    print(f"   IC Omega = C1*C2/Keq = {Omega_i:.4f}  (1.0 = equilibrium)")
    print(f"   BC Omega = C1*C2/Keq = {Omega_b:.4f}  (<1 = dissolution)")
    print(f"   R at IC water = {R_i:.4f} mol/L/day")
    print(f"   R at BC water = {R_b:.4f} mol/L/day")

    print(f"\nFIXES APPLIED IN THIS FILE:")
    for f in [
        "Single-phase training: full reactive system from the start (phase 1 removed 2026-12-14)",
        "FIX 2: Full-domain training — no temporal windowing",
        "FIX 3: Early-time and near-inlet collocation oversampling",
        "FIX 4: Smooth sigmoid mineral mask (no hard boolean)",
        "FIX 5: Mineral/reaction loss weighted by 1/k_react^2",
        "FIX 6: Cosine LR annealing (no StepLR loss spikes)",
        "FIX 7: Monotonicity penalty on dm/dt to prevent precipitation drift",
    ]:
        print(f"   {f}")


# ─────────────────────────────────────────────────────────────────────────────
# 11. Main
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Case 1 kinetic PINN retrain/reproduce')
    parser.add_argument('--train', action='store_true', help='Retrain model before comparison')
    parser.add_argument('--epochs', type=int, default=30000, help='Training epochs (single phase: full reactive system)')
    parser.add_argument('--hard-ic-tau', type=float, default=0.0,
                        help='hard initial condition with time scale tau [d] (e.g. 0.5); default 0 = soft IC loss (hard IC scored worse, 2026-12-14)')
    parser.add_argument('--lr', type=float, default=1e-3, help='Adam learning rate (cosine-annealed to 1%%)')
    parser.add_argument('--model-dir', default='./models_case1', help='Model directory')
    parser.add_argument('--k-react', type=float, default=None,
                        help='Kinetic rate constant [1/day] for the Da sweep (default 0.001). '
                             'Selects the matching harmonized/K1_k* CORE2D run unless '
                             '--core2d-spt/--core2d-mit are given.')
    parser.add_argument('--core2d-spt', default=None, help='CORE2D outspt path (default: harmonized run matching k)')
    parser.add_argument('--core2d-mit', default=None, help='CORE2D outmit path (default: harmonized run matching k)')
    parser.add_argument('--save-prefix', default='./Case1/case1_pinn', help='Output figure prefix')
    parser.add_argument('--n-uniform', type=int, default=100000, help='Uniform collocation points')
    parser.add_argument('--n-early', type=int, default=20000, help='Early-time collocation points')
    parser.add_argument('--n-ic', type=int, default=30000, help='Initial-condition points')
    parser.add_argument('--n-bc', type=int, default=30000, help='Boundary-condition points')
    parser.add_argument('--lbfgs-iters', type=int, default=300, help='L-BFGS max iterations per phase')
    parser.add_argument('--width', type=int, default=64, help='Hidden-layer width')
    parser.add_argument('--n-hidden', type=int, default=4, help='Number of residual hidden layers')
    parser.add_argument('--fourier-x', type=int, default=0, help='Fourier features sin/cos(k pi x), k = 1..K; 0 = off')
    parser.add_argument('--init-ckpt', default=None, help='Start from this checkpoint (warm restart with LR warm-up)')
    parser.add_argument('--inlet-ramp', type=float, default=0.0, help='Inlet ramp from the initial to the inflow water [d]; 0 = off')
    parser.add_argument('--causal-eps', type=float, default=0.0, help='Causal weighting epsilon; 0 = off')
    parser.add_argument('--causal-bins', type=int, default=32, help='Time slices for causal weighting')
    parser.add_argument('--batch-col', type=int, default=0, help='Collocation points drawn per epoch; 0 = all')
    parser.add_argument('--batch-ic', type=int, default=0, help='IC points drawn per epoch; 0 = all')
    parser.add_argument('--batch-bc', type=int, default=0, help='Inlet points drawn per epoch; 0 = all')
    parser.add_argument('--skip-lbfgs', action='store_true', help='Skip L-BFGS refinement phases')
    parser.add_argument('--no-plot', action='store_true', help='Skip PINN-vs-CORE2D plotting (faster retrain)')
    parser.add_argument('--weighting', choices=['static', 'adaptive'], default='static', help='Loss weighting mode')
    parser.add_argument('--w-pde', type=float, default=1.0, help='Base weight for PDE loss')
    parser.add_argument('--w-ic', type=float, default=1.0, help='Base weight for IC loss')
    parser.add_argument('--w-bc', type=float, default=1.0, help='Base weight for BC loss')
    parser.add_argument('--weight-ema-beta', type=float, default=0.95, help='EMA beta for adaptive weighting')
    parser.add_argument('--rxn-scale', type=float, default=1.0, help='Scale factor for reaction/mineral PDE residual terms')
    parser.add_argument('--weight-min', type=float, default=0.0, help='Minimum adaptive component weight after normalization')
    parser.add_argument('--weight-max', type=float, default=1e9, help='Maximum adaptive component weight after normalization')
    parser.add_argument('--ic-c1', type=float, default=None, help='Override Case1 IC target for A+')
    parser.add_argument('--ic-c2', type=float, default=None, help='Override Case1 IC target for B-')
    parser.add_argument('--ic-m', type=float, default=None, help='Override Case1 IC target for mineral M')
    parser.add_argument('--bc-c1', type=float, default=None, help='Override Case1 BC target for A+')
    parser.add_argument('--bc-c2', type=float, default=None, help='Override Case1 BC target for B-')
    parser.add_argument('--auto-ic-from-core', action='store_true', help='Auto-derive aqueous IC targets from CORE2D t=0 values at observation nodes')
    parser.add_argument('--ic-anchor-weight', type=float, default=0.0, help='Extra multiplicative emphasis on IC loss: L_ic *= (1 + value)')
    parser.add_argument('--validate-core-bc', action='store_true', help='Fail fast if CORE2D left-boundary concentrations do not match configured BC targets')
    parser.add_argument('--bc-match-tol', type=float, default=1e-3, help='Tolerance for BC consistency check vs CORE2D outputs')
    parser.add_argument('--select-best-by-core', action='store_true', help='Evaluate against CORE2D during phase 2 and save best checkpoint by mean(A+,B-) MAE')
    parser.add_argument('--core-eval-every', type=int, default=500, help='CORE2D validation interval (phase 2 epochs) when --select-best-by-core is enabled')
    parser.add_argument('--use-best-core-as-final', action='store_true', help='When best-core selection is enabled, replace model_final.pt with model_best_core.pt')
    parser.add_argument('--reproduce-notebook-v4', action='store_true', help='LEGACY, not used in the paper: notebook-style Case1 training with hard-coded constants that differ from the decks')
    parser.add_argument('--repro-epochs', type=int, default=50000, help='Epochs per phase for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-n-train', type=int, default=100000, help='Interior points for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-n-early', type=int, default=0, help='Extra interior points sampled at early times (t in [0, --repro-early-tmax])')
    parser.add_argument('--repro-early-tmax', type=float, default=20.0, help='Upper early-time bound for --repro-n-early points')
    parser.add_argument('--repro-n-inlet', type=int, default=0, help='Extra interior points sampled near inlet (x in [0, --repro-inlet-xmax])')
    parser.add_argument('--repro-inlet-xmax', type=float, default=2.0, help='Upper inlet-x bound for --repro-n-inlet points')
    parser.add_argument('--repro-phase2-loss-pde-w', type=float, default=1.0, help='Multiplicative weight for PDE loss term in phase 2 total loss')
    parser.add_argument('--repro-phase2-loss-ic-w', type=float, default=1.0, help='Multiplicative weight for IC loss term in phase 2 total loss')
    parser.add_argument('--repro-phase2-loss-bc-w', type=float, default=1.0, help='Multiplicative weight for BC loss term in phase 2 total loss')
    parser.add_argument('--repro-phase2-pde-c-w', type=float, default=100.0, help='Coefficient for phase-2 aqueous PDE residuals (C1,C2)')
    parser.add_argument('--repro-phase2-pde-m-w', type=float, default=1000.0, help='Coefficient for phase-2 mineral PDE residual')
    parser.add_argument('--repro-phase2-ab-anchor-w', type=float, default=0.0, help='Extra MSE anchor weight on AB(t) from CORE2D OUTmit during phase 2')
    parser.add_argument('--repro-ab-anchor-nodes', type=int, nargs='*', default=[42, 71], help='Node ids used for AB anchor when enabled')
    parser.add_argument('--repro-ab-anchor-tmin', type=float, default=20.0, help='Minimum time for AB anchor points from OUTmit')
    parser.add_argument('--repro-n-bc', type=int, default=50000, help='Boundary points for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-n-ic', type=int, default=50000, help='Initial points for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-t-total', type=float, default=150.0, help='Total time horizon for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-k-react', type=float, default=0.001, help='Reaction rate for --reproduce-notebook-v4 mode')
    parser.add_argument('--repro-init-ckpt', type=str, default=None, help='Checkpoint to initialize notebook-repro model before training')
    parser.add_argument('--repro-skip-phase1', action='store_true', help='Skip notebook-repro phase 1 and continue phase 2 from initialized weights')
    args = parser.parse_args()
    INLET_RAMP, CAUSAL_EPS, CAUSAL_BINS = args.inlet_ramp, args.causal_eps, args.causal_bins
    BATCH_COL, BATCH_IC, BATCH_BC = args.batch_col, args.batch_ic, args.batch_bc
    NET_WIDTH, NET_HIDDEN, FOURIER_X = args.width, args.n_hidden, args.fourier_x

    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)

    # Da sweep: --k-react picks the harmonized run whose kinetics.dat gives that
    # rate, and ALL inputs (k, waters, T, ...) are re-read from that deck.  The
    # module-level globals are rebound; functions read them at call time.
    if args.k_react is not None:
        load_inputs(pick_run(find_runs(HARMONIZED_DIR, 'K1_', 'AB'), args.k_react))
        print(f"--k-react {args.k_react:g}: deck {DECK_DIR.name}  t_rxn={t_rxn:.3g} d  "
              f"Da={Da:.3g}  M_ic={M_ic:.3g}")
    args.core2d_spt = args.core2d_spt or str(DECK_DIR / 'OUTspt.out')
    args.core2d_mit = args.core2d_mit or str(DECK_DIR / 'OUTmit.out')
    if Path(args.core2d_spt).resolve().parent != DECK_DIR.resolve():
        print(f"WARNING: comparing against {args.core2d_spt}, which is NOT the deck the "
              f"inputs were read from ({DECK_DIR})")
    print(f"CORE2D reference: {args.core2d_spt}")

    diagnose_stiffness()

    if args.reproduce_notebook_v4:
        print("\n" + "="*65)
        print("Case 1 notebook-reproduction mode")
        print("="*65)
        model, repro_ckpt, repro_t_total = train_notebook_repro(
            model_dir=args.model_dir,
            epochs=args.repro_epochs,
            n_train=args.repro_n_train,
            n_early=args.repro_n_early,
            n_inlet=args.repro_n_inlet,
            n_bc=args.repro_n_bc,
            n_ic=args.repro_n_ic,
            t_total=args.repro_t_total,
            k_react_repro=args.repro_k_react,
            early_t_max=args.repro_early_tmax,
            inlet_x_max=args.repro_inlet_xmax,
            init_ckpt=args.repro_init_ckpt,
            skip_phase1=args.repro_skip_phase1,
            phase2_loss_pde_weight=args.repro_phase2_loss_pde_w,
            phase2_loss_ic_weight=args.repro_phase2_loss_ic_w,
            phase2_loss_bc_weight=args.repro_phase2_loss_bc_w,
            phase2_pde_c_weight=args.repro_phase2_pde_c_w,
            phase2_pde_m_weight=args.repro_phase2_pde_m_w,
            phase2_ab_anchor_weight=args.repro_phase2_ab_anchor_w,
            ab_anchor_outmit_path=args.core2d_mit,
            ab_anchor_nodes=tuple(args.repro_ab_anchor_nodes),
            ab_anchor_tmin=args.repro_ab_anchor_tmin,
        )
        print(f"Reproduction checkpoint: {repro_ckpt}")
        if args.no_plot:
            print("Skipping notebook-repro comparison plotting (--no-plot).")
        else:
            compare_notebook_repro_vs_core2d(
                model=model,
                core2d_file_spt=args.core2d_spt,
                core2d_file_mit=args.core2d_mit,
                save_prefix=args.save_prefix,
                t_total=repro_t_total,
            )
        print("\nDone (notebook-reproduction mode).")
        raise SystemExit(0)

    ic_c1 = C1_ic if args.ic_c1 is None else args.ic_c1
    ic_c2 = C2_ic if args.ic_c2 is None else args.ic_c2
    ic_m = M_ic if args.ic_m is None else args.ic_m
    bc_c1 = C1_bc if args.bc_c1 is None else args.bc_c1
    bc_c2 = C2_bc if args.bc_c2 is None else args.bc_c2
    if args.auto_ic_from_core:
        try:
            df_spt_ic = pd.read_csv(args.core2d_spt, sep=r'\s+', header=None, skiprows=12, encoding='latin1')
            df_spt_ic.columns = ['node','X','T','Tc','Time','A+','B-','C']
            obs_nodes_for_ic = [21, 42, 71]
            ic_a_vals = []
            ic_b_vals = []
            for node_id in obs_nodes_for_ic:
                src = df_spt_ic[df_spt_ic['node'] == node_id]
                if src.empty:
                    continue
                row0 = src[src['Time'] == src['Time'].min()].iloc[0]
                ic_a_vals.append(float(row0['A+']))
                ic_b_vals.append(float(row0['B-']))
            if len(ic_a_vals) == 0 or len(ic_b_vals) == 0:
                raise RuntimeError('No observation-node IC rows found in CORE2D spt file')
            ic_c1 = float(np.mean(ic_a_vals))
            ic_c2 = float(np.mean(ic_b_vals))
            print(f"Auto IC from CORE2D: C1_ic_target={ic_c1:.6f}, C2_ic_target={ic_c2:.6f}")
        except Exception as exc:
            raise RuntimeError(f"Failed --auto-ic-from-core using {args.core2d_spt}: {exc}")

    print(f"Training IC targets: C1={ic_c1:.6f}, C2={ic_c2:.6f}, M={ic_m:.6f}, ic_anchor_weight={args.ic_anchor_weight:.3f}")
    print(f"Training BC targets: C1={bc_c1:.6f}, C2={bc_c2:.6f}")

    if args.validate_core_bc:
        try:
            df_spt_bc = pd.read_csv(args.core2d_spt, sep=r'\s+', header=None, skiprows=12, encoding='latin1')
            df_spt_bc.columns = ['node','X','T','Tc','Time','A+','B-','C']
            x_left = float(df_spt_bc['X'].astype(float).min())
            if x_left > (x_min + 1e-8):
                raise RuntimeError(
                    f"CORE2D output does not include boundary node at x={x_min}. "
                    f"Found minimum X={x_left:.6f}. BC validation needs boundary rows in OUTspt.out."
                )
            left = df_spt_bc[np.isclose(df_spt_bc['X'].astype(float).to_numpy(), x_left)]
            if left.empty:
                raise RuntimeError('No left-boundary rows found in CORE2D spt output')
            core_bc_c1 = float(left['A+'].astype(float).median())
            core_bc_c2 = float(left['B-'].astype(float).median())
            d1 = abs(core_bc_c1 - bc_c1)
            d2 = abs(core_bc_c2 - bc_c2)
            print(f"CORE2D BC check @ X={x_left:.6f}: A+={core_bc_c1:.6f}, B-={core_bc_c2:.6f} (tol={args.bc_match_tol:g})")
            if d1 > args.bc_match_tol or d2 > args.bc_match_tol:
                raise RuntimeError(
                    f"BC mismatch vs CORE2D output: |A+|={d1:.6g}, |B-|={d2:.6g}. "
                    f"Re-run CORE2D with matching BCs or pass aligned --bc-c1/--bc-c2."
                )
        except Exception as exc:
            raise RuntimeError(f"Failed CORE2D BC validation using {args.core2d_spt}: {exc}")

    if args.train:
        print("\n" + "="*65)
        print("Case 1: AB(s) -> A+ + B-  — Training (full domain)")
        print("="*65)
        model = train(
            n_epochs_p2=args.epochs,
            hard_ic_tau=args.hard_ic_tau,
            init_ckpt=args.init_ckpt,
            lr_p2=args.lr,
            model_dir=args.model_dir,
            n_uniform=args.n_uniform,
            n_early=args.n_early,
            n_ic=args.n_ic,
            n_bc=args.n_bc,
            lbfgs_iters=args.lbfgs_iters,
            skip_lbfgs=args.skip_lbfgs,
            weighting=args.weighting,
            w_pde=args.w_pde,
            w_ic=args.w_ic,
            w_bc=args.w_bc,
            weight_ema_beta=args.weight_ema_beta,
            rxn_scale=args.rxn_scale,
            weight_min=args.weight_min,
            weight_max=args.weight_max,
            c1_ic_target=ic_c1,
            c2_ic_target=ic_c2,
            m_ic_target=ic_m,
            c1_bc_target=bc_c1,
            c2_bc_target=bc_c2,
            ic_anchor_weight=args.ic_anchor_weight,
            select_best_by_core=args.select_best_by_core,
            core2d_spt_path=args.core2d_spt,
            core_eval_every=args.core_eval_every,
            use_best_core_as_final=args.use_best_core_as_final,
        )
        print(f"\nModel saved to {args.model_dir}/model_final.pt")
    else:
        model = model_from_ckpt(os.path.join(args.model_dir, 'model_final.pt'))
        model.eval()

    if args.no_plot:
        print("Skipping PINN-vs-CORE2D plotting (--no-plot).")
    else:
        plot_vs_core2d(
            model,
            core2d_file_spt=args.core2d_spt,
            core2d_file_mit=args.core2d_mit,
            save_prefix=args.save_prefix,
            model_dir=args.model_dir,
        )

    print("\nDone.")

    print("\nDone.")