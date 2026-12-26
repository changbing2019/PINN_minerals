"""
NOTE (published version, 2026-12-26). The networks of the paper were trained with the command-line options
given in README.md. All physical inputs (domain, velocity, dispersion, waters, K, k, stoichiometry) are read
from the CORE2D deck through analysis/decks.py and checked by analysis/check_consistency.py. Parts of the
header below record the development history and earlier defaults (training phases, loss weights, Da);
where they disagree with the code or README.md, the code and README.md apply.

PINN for 1D Mineral Dissolution with Kinetic Reaction  — CASE 2
================================================================
Case 2: Single mineral A2B(s) with 2:1 dissolution stoichiometry
  Reaction:  A2B(s) -> 2A+ + B2-
  Ion activity product: Omega = C_A^2 * C_B / Keq
  Stoichiometry in PDEs: dC_A/dt uses 2*R,  dC_B/dt uses R

Parameters:
  Keq    = 0.005
  r_kin  = 0.1  day^-1
  V      = 0.1  dm/day
  D      = 0.1  dm2/day
  BC:    C_A=0.1, C_B=0.1
  IC:    C_A=0.1, C_B=0.5, P_AB=1.0

Fixes retained from Case 1:
  FIX 1: Mineral ODE constrained in Phase 1 (dm/dt = 0, no reaction)
  FIX 2: Temporal decomposition — split [0,T] into N_windows sub-windows
  FIX 3: Adaptive early-time collocation — oversample t in [0, 5*t_rxn]
  FIX 4: Smooth reaction mask — sigmoid replaces hard boolean threshold
  FIX 5: Loss weight normalisation — divide mineral/reaction loss by k_react^2
  FIX 6: Coordinate normalisation — x in [0,1], t in [0,1]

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

device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print(f"Using device: {device}")
torch.manual_seed(42)
np.random.seed(42)


def mineral_to_delta(pred_series, baseline):
    return pred_series - baseline

# ─────────────────────────────────────────────────────────────────────────────
# 1. Physical Parameters  — Case 2: A2B(s) -> 2A+ + B2-
# ─────────────────────────────────────────────────────────────────────────────
# ALL PHYSICAL INPUTS ARE READ FROM THE CORE2D DECK (single source of truth):
#   analysis/decks.py parses test2.inp, caso_CHE.inp, MASTER25.DAT, kinetics.dat.
# Do not type values here -- change the deck (harmonized/build_and_run.sh) instead.
# The deck is harmonized/K2_k1e-3: the 1-D EQUILIBRIUM Case-2 deck with the
# mineral(s) switched to kinetic, so K2 and E2 share waters, K, mesh and time.
# k = k_eff from kinetics.dat (1.15741d-05 mol m-2 s-1 -> 1.0e-3 /day, linear;
# fitted from CORE2D output and re-verified by harmonized/check_runs.py).
import sys
from pathlib import Path
_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent / 'analysis'))
from decks import load_kinetic_deck  # noqa: E402

DECK_DIR = _HERE / 'harmonized' / 'K2_k1e-3'
_DECK = load_kinetic_deck(DECK_DIR, ['A2B'])
x_min, x_max = 0.0, _DECK.Lx
T_total = _DECK.T
V, D = _DECK.V, _DECK.D_L
keq = _DECK.minerals['A2B'].K
k_react = _DECK.minerals['A2B'].k_eff

# Stoichiometry A2B -> 2A+ + B2-, from MASTER25.DAT.  Omega = C_A^2 C_B / K is
# hard-coded in the residuals, so refuse a deck with different stoichiometry.
_stoich = _DECK.minerals['A2B'].stoich
nu_A, nu_B = _stoich['A+'], _stoich['B-2']
if (nu_A, nu_B) != (2.0, 1.0):
    raise ValueError(f"A2B stoichiometry in deck is {_stoich}; the script assumes 2 A+ + 1 B-2")

# Initial / inflow waters -- caso_CHE.inp 'INITIAL AND BOUDARY WATER TYPES'
C1_ic, C2_ic = _DECK.initial_water['A+'], _DECK.initial_water['B-2']
C1_bc, C2_bc = _DECK.boundary_waters[0]['A+'], _DECK.boundary_waters[0]['B-2']
# (CORE2D also carries an inert tracer 'C'; it takes part in no reaction.)

# Mineral reference amount.  CORE2D's 0.900 is a VOLUME FRACTION (manual,
# Card_32 VOL(K)) -- the mineral is never exhausted.  M_ic is only an offset for
# dM = M - M_ic (compared with OUTmit) and must exceed the largest dissolution,
# k*(1 - Omega_inflow)*T, so the non-negative output and the mineral mask never bind.
M_ic = max(2.0, 1.25 * max(0.0, 1.0 - C1_bc**2 * C2_bc / keq) * k_react * T_total)

# Derived
t_rxn = 1.0 / k_react    # reaction timescale
Da    = k_react * x_max / V
print(f"Reaction timescale t_rxn = {t_rxn:.3f} days")
print(f"Damkohler number   Da    = {Da:.3g}  (transport-dominated when Da << 1)")
# Case 2: Omega = C_A^2 * C_B / Keq
print(f"Initial Omega = C1^2*C2/Keq = {C1_ic**2*C2_ic/keq:.4f}  (1.0 = equilibrium)")

# ─────────────────────────────────────────────────────────────────────────────
# 2. Network Architecture (same as original)
# ─────────────────────────────────────────────────────────────────────────────

class PINNModel(nn.Module):
    """
    Residual-connected network.
    Input:  [x_norm, t_norm] in [0,1]^2
    Output: [C1, C2, M]  all non-negative via Softplus
    """
    def __init__(self, n_hidden=4, width=64, u_ic=None, hard_ic_tau_n=0.0):
        super().__init__()
        self.inp = nn.Linear(2, width)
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
        z = self.act(self.inp(torch.cat([x, t], dim=1)))
        for layer in self.res:
            z = z + layer(z)   # residual connection
        u = F.softplus(self.out(z))
        if self.hard_ic_tau_n > 0:
            g = 1.0 - torch.exp(-t / self.hard_ic_tau_n)
            u = (1.0 - g) * self.u_ic + g * u
        return u

    def _load_from_state_dict(self, state_dict, prefix, *args, **kwargs):
        if prefix + 'hard_ic_tau_n' not in state_dict:     # soft-IC checkpoint
            state_dict[prefix + 'hard_ic_tau_n'] = torch.tensor(0.0)
            state_dict[prefix + 'u_ic'] = self.u_ic.clone()
        super()._load_from_state_dict(state_dict, prefix, *args, **kwargs)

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
        # C1 (A+), C2 (B2-): pure ADR, no reaction
        res_c1 = dc1_dt + V * dc1_dx - D * dc1_dxx
        res_c2 = dc2_dt + V * dc2_dx - D * dc2_dxx
        # FIX 1: constrain mineral to be constant (dm/dt = 0)
        res_m  = dm_dt   # should be zero in Phase 1

        return {
            'c1':      torch.mean((t_scale * res_c1)**2),
            'c2':      torch.mean((t_scale * res_c2)**2),
            'm_phase1': torch.mean(res_m**2),
        }

    else:
        # ── Phase 2: full reactive system ────────────────────────────────────
        # Case 2 stoichiometry: A2B -> 2A+ + B2-
        # Ion activity product: Omega = C_A^2 * C_B / Keq
        Omega = (c1**2) * c2 / keq

        # FIX 4: smooth mask instead of hard boolean
        mask = smooth_mineral_mask(m)

        # Net dissolution rate (mol mineral / L / day), masked
        # SIGN FIX (2026-12-18): R is the DISSOLUTION rate (R > 0 dissolves the mineral and
        # releases ions, as the equations below assume), so R = k (1 - Omega).  It was
        # k (Omega - 1), which reversed the reaction: undersaturated inflow precipitated
        # the mineral (1-D K2 PINN: integral dM +0.22 vs CORE2D -1.12, sign agreement 0).
        R = k_react * (1.0 - Omega) * mask

        # ADR + reaction:
        #   dC_A/dt + ... = -nu_A * R  (A+ released: 2 per formula unit)
        #   dC_B/dt + ... = -nu_B * R  (B2- released: 1 per formula unit)
        # Sign convention: R > 0 means dissolution (precipitation suppressed)
        res_c1 = dc1_dt + V * dc1_dx - D * dc1_dxx - nu_A * R
        res_c2 = dc2_dt + V * dc2_dx - D * dc2_dxx - nu_B * R

        # Mineral ODE: dM/dt = -R  (mineral consumed at rate R)
        res_m  = dm_dt + R

        # FIX 5: normalise by k_react^2 to balance loss scales
        weight_rxn = rxn_scale / (k_react**2)

        return {
            'c1':   red((t_scale * res_c1)**2),
            'c2':   red((t_scale * res_c2)**2),
            'm':    red(res_m**2) * weight_rxn,
        }

# ─────────────────────────────────────────────────────────────────────────────
# 5. IC / BC Losses
# ─────────────────────────────────────────────────────────────────────────────

def ic_loss(model, x_ic, t_ic):
    out = model(x_ic, t_ic)
    c1, c2, m = out[:,0:1], out[:,1:2], out[:,2:3]
    return (torch.mean((c1 - C1_ic)**2) +
            torch.mean((c2 - C2_ic)**2) +
            torch.mean((m  - M_ic )**2))

def bc_loss(model, x_bc_n, t_bc):
    out = model(x_bc_n, t_bc)
    c1, c2 = out[:,0:1], out[:,1:2]
    return (torch.mean((c1 - C1_bc)**2) +
            torch.mean((c2 - C2_bc)**2))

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
    Oversample early time [0, 5*t_rxn] and near-inlet x in [0, 2dm]
    to resolve the initial transient without temporal windowing.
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
          print_every=2000, model_dir='./models_case2',
          n_uniform=100000, n_early=20000,
          n_ic=30000, n_bc=30000,
          lbfgs_iters=300, skip_lbfgs=False,
          weighting='static', w_pde=1.0, w_ic=1.0, w_bc=1.0,
          weight_ema_beta=0.95, rxn_scale=1.0):
    """
    Training over the full [0, T_total] domain.
    Single phase (2026-12-14): the full reactive system is trained from the start.
    No temporal windowing — simpler, no window-interface artifacts.
    """
    os.makedirs(model_dir, exist_ok=True)
    model = PINNModel(n_hidden=4, width=64, u_ic=[C1_ic, C2_ic, M_ic],
                      hard_ic_tau_n=hard_ic_tau / T_total).to(device)
    print('IC: ' + (f'hard, tau = {hard_ic_tau} d' if hard_ic_tau > 0 else 'soft (loss term)'))
    if init_ckpt:
        sd = torch.load(init_ckpt, map_location=device)
        model.load_state_dict({k.replace('_orig_mod.', ''): v for k, v in sd.items()})
        print(f'Initialised from {init_ckpt}')
    print(f'Recipe: inlet ramp {INLET_RAMP} d, causal eps {CAUSAL_EPS} ({CAUSAL_BINS} bins), '
          f'batches col/ic/bc {BATCH_COL}/{BATCH_IC}/{BATCH_BC} (0 = full)')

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
        return (torch.mean((out[:, 0:1] - C1_ic)**2) +
                torch.mean((out[:, 1:2] - C2_ic)**2) +
                torch.mean((out[:, 2:3] - M_ic )**2))

    def loss_bc(model):
        i = _batch(n_bc, BATCH_BC)
        tb = t_bc_n[i]
        out = model(x_bc_n[i], tb)
        r = torch.clamp(tb * T_total / INLET_RAMP, 0.0, 1.0) if INLET_RAMP > 0 else 1.0
        return (torch.mean((out[:, 0:1] - (C1_ic + r * (C1_bc - C1_ic)))**2) +
                torch.mean((out[:, 1:2] - (C2_ic + r * (C2_bc - C2_ic)))**2))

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
    print(f"  Saved -> {ckpt}")
    return model

# ─────────────────────────────────────────────────────────────────────────────
# 8. Prediction
# ─────────────────────────────────────────────────────────────────────────────

@torch.no_grad()
def predict_timeseries(x_phys, t_range=(0, T_total), n_t=500,
                       model_dir='./models_case2'):
    """Predict concentration time-series at a fixed x location."""
    model_tmp = PINNModel(n_hidden=4, width=64).to(device)
    ckpt = os.path.join(model_dir, 'model_final.pt')
    model_tmp.load_state_dict(torch.load(ckpt, map_location=device))
    model_tmp.eval()

    t_arr = np.linspace(t_range[0], t_range[1], n_t)
    x_n = torch.tensor(np.full(n_t, x_phys / x_max).reshape(-1, 1),
                        dtype=torch.float32, device=device)
    t_n = torch.tensor((t_arr / T_total).reshape(-1, 1),
                        dtype=torch.float32, device=device)
    out = model_tmp(x_n, t_n).cpu().numpy()
    return t_arr, out[:, 0], out[:, 1], out[:, 2]



def plot_vs_core2d(model, core2d_file_spt, core2d_file_mit,
                   save_prefix='fixed_pinn', model_dir='./models_case2'):
    """
    Compare PINN results against CORE2D output files.
    """
    # Load CORE2D results
    try:
        df_spt = pd.read_csv(core2d_file_spt, sep=r'\s+', header=None,
                              skiprows=12, encoding='latin1')
        df_spt.columns = ['node','X','T','Tc','Time','A+','B2-','C']
        df_mit = pd.read_csv(core2d_file_mit, sep=r'\s+', header=None,
                              skiprows=12, encoding='latin1')
        df_mit.columns = ['node','X','Y','Tc','Time','A2B']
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
            ['A+', 'B2-', 'A2B'],
            ['A+ (mol/L)', 'B2- (mol/L)', 'Change in mineral A2B (mol/L)'])):

        for (node_id, x_pos), col in zip(obs_nodes, cols):
            # PINN prediction
            t_arr, c1p, c2p, mp = predict_timeseries(x_pos, model_dir=model_dir)
            if var == 'A+':
                vals = c1p
            elif var == 'B2-':
                vals = c2p
            else:
                vals = mineral_to_delta(mp, M_ic)

            ax.plot(t_arr, vals, color=col, lw=2,
                    label=f'PINN x={x_pos}', linestyle='-', marker='o',
                    markersize=2, markevery=50)

            # CORE2D
            if has_core2d:
                src = df_spt if var != 'A2B' else df_mit
                col_name = var if var != 'A2B' else 'A2B'
                df_node = src[src['node'] == node_id][['Time', col_name]]
                ax.plot(df_node['Time'], df_node[col_name],
                        color=col, lw=2, linestyle='--',
                        label=f'CORE2D x={x_pos}')

        ax.set_xlabel('Time (days)'); ax.set_ylabel(ylabel)
        ax.set_title(ylabel.split(' (')[0])
        ax.set_xlim(0, T_total)
        ax.legend(fontsize=7); ax.grid(True, alpha=0.3)

    plt.suptitle(f'PINN vs CORE2D — Case 2: A2B(s)->2A++B2-  r_kin={k_react} day⁻¹\n'
                 f'Temporal decomposition + adaptive collocation',
                 fontweight='bold')
    plt.tight_layout()
    plt.savefig(f'{save_prefix}_comparison.png', dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_prefix}_comparison.png")


# ─────────────────────────────────────────────────────────────────────────────
# 10. Quick Diagnostic: show what goes wrong without fixes
# ─────────────────────────────────────────────────────────────────────────────

def diagnose_stiffness():
    """Print a summary of Case 2 setup and potential issues."""
    print("\n" + "="*65)
    print("DIAGNOSTIC: Case 2 — A2B(s) -> 2A+ + B2-")
    print("="*65)
    Omega_i = C1_ic**2 * C2_ic / keq   # Case 2: C_A^2 * C_B / Keq
    Omega_b = C1_bc**2 * C2_bc / keq
    R_i = k_react * (Omega_i - 1)
    R_b = k_react * (Omega_b - 1)

    print(f"\n1. STIFFNESS")
    print(f"   t_rxn = 1/k_react = {t_rxn:.3f} days")
    print(f"   T_total = {T_total:.0f} days")
    print(f"   Damkohler Da = {Da:.3g}  (stiff when Da >> 1)")
    print(f"   Only ~{int(250000*t_rxn/T_total)} of 250000 LHS points in critical")
    print(f"   [0, {t_rxn:.2f}d] window")

    print(f"\n2. INITIAL CONDITIONS CHECK")
    print(f"   IC Omega = C_A^2*C_B/Keq = {Omega_i:.4f}  (1.0 = equilibrium)")
    print(f"   BC Omega = C_A^2*C_B/Keq = {Omega_b:.4f}")
    print(f"   |R| at initial water = {abs(R_i):.3f} mol/L/day")
    print(f"   |R| at BC water      = {abs(R_b):.3f} mol/L/day")
    print(f"   Advection scale      ~ {V*(C1_ic - C1_bc)/x_max:.4f} mol/L/day")
    if abs(R_i) > 0:
        print(f"   Reaction:transport   ~ {abs(R_i)/(V*(C1_ic-C1_bc)/x_max + 1e-10):.1f}x")

    print(f"\n3. STOICHIOMETRY")
    print(f"   A2B -> 2A+ + B2-")
    print(f"   nu_A = {nu_A} (moles A+ per mole dissolved)")
    print(f"   nu_B = {nu_B} (moles B2- per mole dissolved)")
    print(f"   dC_A/dt PDE uses {nu_A}*R;  dC_B/dt uses {nu_B}*R")

    print(f"\n4. HARD MASK DISCONTINUITY (FIXED)")
    print(f"   reaction_mask = sigmoid smooth, not hard boolean")
    deplete_str = f"~{0.5/abs(R_i):.3f} days" if abs(R_i) > 0 else "N/A (R=0 at initial conditions)"
    print(f"   Mineral depletes to <1e-4 in {deplete_str}")

    print(f"\nFIXES APPLIED IN THIS FILE:")
    fixes = [
        "Single-phase training: full reactive system from the start (phase 1 removed 2026-12-14)",
        "FIX 2: Temporal decomposition (10 windows x 10 days)",
        "FIX 3: 20000 extra early-time points in [0, 5*t_rxn]",
        "FIX 4: Smooth sigmoid mask replaces hard boolean",
        "FIX 5: Mineral/reaction loss weight divided by k_react^2",
        "FIX 6: Coordinates normalised to [0,1] per window",
    ]
    for f in fixes:
        print(f"   {f}")


# ─────────────────────────────────────────────────────────────────────────────
# 11. Main
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Case 2 kinetic PINN retrain/reproduce')
    parser.add_argument('--train', action='store_true', help='Retrain model before comparison')
    parser.add_argument('--epochs', type=int, default=30000, help='Training epochs (single phase: full reactive system)')
    parser.add_argument('--hard-ic-tau', type=float, default=0.0,
                        help='hard initial condition with time scale tau [d] (e.g. 0.5); default 0 = soft IC loss (hard IC scored worse, 2026-12-14)')
    parser.add_argument('--model-dir', default='./models_case2', help='Model directory')
    parser.add_argument('--core2d-spt', default=str(DECK_DIR / 'OUTspt.out'), help='CORE2D outspt path')
    parser.add_argument('--core2d-mit', default=str(DECK_DIR / 'OUTmit.out'), help='CORE2D outmit path')
    parser.add_argument('--save-prefix', default='./Case2/case2_pinn', help='Output figure prefix')
    parser.add_argument('--n-uniform', type=int, default=100000, help='Uniform collocation points')
    parser.add_argument('--n-early', type=int, default=20000, help='Early-time collocation points')
    parser.add_argument('--n-ic', type=int, default=30000, help='Initial-condition points')
    parser.add_argument('--n-bc', type=int, default=30000, help='Boundary-condition points')
    parser.add_argument('--lbfgs-iters', type=int, default=300, help='L-BFGS max iterations per phase')
    parser.add_argument('--init-ckpt', default=None, help='Start from this checkpoint (warm restart with LR warm-up)')
    parser.add_argument('--inlet-ramp', type=float, default=0.0, help='Inlet ramp from the initial to the inflow water [d]; 0 = off')
    parser.add_argument('--causal-eps', type=float, default=0.0, help='Causal weighting epsilon; 0 = off')
    parser.add_argument('--causal-bins', type=int, default=32, help='Time slices for causal weighting')
    parser.add_argument('--batch-col', type=int, default=0, help='Collocation points drawn per epoch; 0 = all')
    parser.add_argument('--batch-ic', type=int, default=0, help='IC points drawn per epoch; 0 = all')
    parser.add_argument('--batch-bc', type=int, default=0, help='Inlet points drawn per epoch; 0 = all')
    parser.add_argument('--lr', type=float, default=1e-3, help='Adam learning rate (cosine-annealed to 1%%)')
    parser.add_argument('--skip-lbfgs', action='store_true', help='Skip L-BFGS refinement phases')
    parser.add_argument('--no-plot', action='store_true', help='Skip PINN-vs-CORE2D plotting (faster retrain)')
    parser.add_argument('--weighting', choices=['static', 'adaptive'], default='static', help='Loss weighting mode')
    parser.add_argument('--w-pde', type=float, default=1.0, help='Base weight for PDE loss')
    parser.add_argument('--w-ic', type=float, default=1.0, help='Base weight for IC loss')
    parser.add_argument('--w-bc', type=float, default=1.0, help='Base weight for BC loss')
    parser.add_argument('--weight-ema-beta', type=float, default=0.95, help='EMA beta for adaptive weighting')
    parser.add_argument('--rxn-scale', type=float, default=1.0, help='Scale factor for reaction/mineral PDE residual terms')
    args = parser.parse_args()
    INLET_RAMP, CAUSAL_EPS, CAUSAL_BINS = args.inlet_ramp, args.causal_eps, args.causal_bins
    BATCH_COL, BATCH_IC, BATCH_BC = args.batch_col, args.batch_ic, args.batch_bc

    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)

    diagnose_stiffness()

    if args.train:
        print("\n" + "="*65)
        print("Case 2: A2B(s) -> 2A+ + B2-  — Training (full domain)")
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
        )
        print(f"\nModel saved to {args.model_dir}/model_final.pt")
    else:
        model = PINNModel(n_hidden=4, width=64).to(device)
        ckpt = os.path.join(args.model_dir, 'model_final.pt')
        model.load_state_dict(torch.load(ckpt, map_location=device))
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