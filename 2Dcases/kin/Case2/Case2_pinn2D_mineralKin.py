"""
NOTE (published version, 2026-12-26). The networks of the paper were trained with the command-line options
given in README.md. All physical inputs (domain, velocity, dispersion, waters, K, k, stoichiometry) are read
from the CORE2D deck through analysis/decks.py and checked by analysis/check_consistency.py. Parts of the
header below record the development history and earlier defaults (training phases, loss weights, Da);
where they disagree with the code or README.md, the code and README.md apply.

Case2_pinn2D_mineralKin.py
==========================
2D kinetic mineral dissolution PINN — Case 2: A2B(s) -> 2A+ + B2-
Extended from the 1D Jupyter notebook (core2dv4_mineralKin_case2_v2.ipynb).

Problem definition (from slide)
---------------------------------
HARMONIZED 2026-12-14: the reference is 2Dcases/harmonized/K2_k1e-3, i.e. the
2-D EQUILIBRIUM Case-2 deck with the mineral switched to kinetic (log K =
-2.30103, K = 0.005; the old kinetic deck used K = 0.1).  Both waters are at
equilibrium; transverse mixing makes Omega rise to 1.57, so A2B PRECIPITATES
and never dissolves.  Equilibrium twin: 2Dcases/harmonized/E2_ref.

Domain     : x in [0,10] dm,  y in [0,4] dm,  t in [0,300] days
Reaction   : A2B(s) -> 2A+ + B2-
             Omega = CA^2 * CB / Keq
             Keq = 0.005,  k_react = 0.001 d-1
Flow       : Vx = 0.1 dm/day,  Vy = 0
Dispersion : Dxx = 0.5 dm2/day,  Dyy = 0.2 dm2/day

Inlet BC at x=0 (three y-bands):
  y in [0,   1.4)    outer:  CA=0.1,    CB=0.5  (same as IC, Omega = 1)
  y in [1.4, 2.6]    plume:  CA=0.2236, CB=0.1  (Omega = 1, different A/B ratio)
  y in (2.6, 4.0]    outer:  CA=0.1,    CB=0.5  (same as IC)

IC    : CA=0.1, CB=0.5, M=1.0  everywhere   (Omega = 1; M is an offset)
Walls : y=0, y=Ly  -> dCA/dy = dCB/dy = 0  (no-flux)
Outflow: x=Lx      -> dCA/dx = dCB/dx = 0  (free outflow)

PDEs (reactive ADR in 2D, stoichiometry 2:1)
  dCA/dt + Vx*dCA/dx - Dxx*d2CA/dx2 - Dyy*d2CA/dy2 + 2*R = 0
  dCB/dt + Vx*dCB/dx - Dxx*d2CB/dx2 - Dyy*d2CB/dy2 + R   = 0
  dM/dt  - R = 0
  R = k_react * (CA^2*CB/Keq - 1) * mask(M)

Changes from Case 1 2D
-----------------------
1. Reaction:   CA*CB/Keq  ->  CA^2*CB/Keq   (A2B stoichiometry)
2. PDE terms:  pde_CA += R  ->  pde_CA += 2*R   (nu_A=2)
3. Keq:        0.1  ->  0.005
4. Loss weights: PDE terms equal weight (from Case 2 notebook — no 100x/1000x)
5. Model dir / save prefix updated to case2
"""

import os, time
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import pandas as pd
from scipy.stats import qmc

torch.manual_seed(42)
np.random.seed(42)

device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print(f"Using device: {device}")

# ─────────────────────────────────────────────────────────────────────────────
# 1. Physical Parameters
# ─────────────────────────────────────────────────────────────────────────────
# ALL PHYSICAL INPUTS ARE READ FROM THE CORE2D DECK (single source of truth):
#   analysis/decks.py parses test2d.inp, caso_CHE.inp, MASTER25.DAT, kinetics.dat.
# Do not type values here -- change the deck (2Dcases/harmonized/build_and_run.sh).
#
# Plume band: CORE2D prescribes the plume water at the inlet NODES y = 1.4..2.6
# and the linear elements ramp to the ambient nodes at 1.2 / 2.8, so the plume
# carries an effective width of 1.40 dm (measured from the tracer: 1.400 dm at
# every x).  The PINN's sharp step therefore sits at the mass-equivalent edges
# 1.3 / 2.7 dm (deck.plume_band_effective), not at the nodes (1.2 dm wide, 14 %
# too little plume mass).
import sys
from pathlib import Path
_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parent.parent.parent / 'analysis'))
from decks import load_kinetic_deck  # noqa: E402
sys.path.insert(0, str(_HERE.parent))
from exact_transport import ExactTransport  # noqa: E402
import math

HARMONIZED_DIR = _HERE.parent.parent / 'harmonized'
DECK_DIR = HARMONIZED_DIR / 'K2_k1e-3'
_DECK = load_kinetic_deck(DECK_DIR, ['A2B'])
CORE2D_DIR = str(DECK_DIR)

x_min, x_max = 0.0, _DECK.Lx
y_min, y_max = 0.0, _DECK.Ly
t_min, t_max = 0.0, _DECK.T
Vx, Dxx, Dyy = _DECK.V, _DECK.D_L, _DECK.D_T
keq, k_react = _DECK.minerals['A2B'].K, _DECK.minerals['A2B'].k_eff
if _DECK.minerals['A2B'].stoich != {'A+': 2.0, 'B-2': 1.0}:
    raise ValueError(f"A2B stoichiometry in deck is {_DECK.minerals['A2B'].stoich}; script assumes 2 A+ + 1 B-2")
y_lo, y_hi = _DECK.plume_band_effective
PLUME_RAMP = _DECK.plume_ramp

# initial water = ambient inflow (boundary water 1); plume = boundary water 2.
# M_ic is only an offset for dM = M - M_ic (0.900 in the deck is a volume
# fraction).  Precipitation-only system, so the mineral mask never binds.
CA_ic, CB_ic, M_ic = _DECK.initial_water['A+'], _DECK.initial_water['B-2'], 1.0
CA_outer, CB_outer = _DECK.boundary_waters[0]['A+'], _DECK.boundary_waters[0]['B-2']
CA_plume, CB_plume = _DECK.boundary_waters[1]['A+'], _DECK.boundary_waters[1]['B-2']
if (CA_outer, CB_outer) != (CA_ic, CB_ic):
    raise ValueError("ambient inflow differs from the initial water; the IC/BC code assumes they are equal")

print(f"Omega_IC    = {CA_ic**2*CB_ic/keq:.3f}  (IC saturation index, should be 1.0)")
print(f"Omega_outer = {CA_outer**2*CB_outer/keq:.3f}  (outer BC, at equilibrium)")
print(f"Omega_plume = {CA_plume**2*CB_plume/keq:.3f}  (plume BC; mixing with outer water -> Omega > 1, precipitation)")

# Training options ported from 2-D Case 1 (2026-12-16; see the notes there):
#  INLET_RAMP [d]  : inlet switches linearly from the initial to the inflow water over
#                    this time, so IC and inlet BC agree at the x = 0, t = 0 corner.
#  CAUSAL_EPS      : causal weighting (Wang, Sankaran & Perdikaris 2022); the PDE
#                    residual is averaged in CAUSAL_BINS time slices and slice i is
#                    weighted exp(-eps * sum_{k<i} L_k).  0 = off.
# Case 1 recipe ("causal, then plain", 7/31 acceptance failures vs 10 baseline):
#   --epochs 80000 --inlet-ramp 1 --causal-eps 1, then
#   --epochs 40000 --lr 2e-4 --inlet-ramp 1 --init-ckpt <first>/phase2_model.pth
INLET_RAMP  = 0.0
# Log-time input (2026-12-21, as in Case 1), 0 = off: the network also sees
# s = log(1 + t/tau) / log(1 + T/tau) scaled to [-1, 1], so the first days (when the x = 2 dm
# nodes respond) are not squeezed into ~1 % of the time input.  Set by --log-time-tau.
LOG_TIME_TAU = 0.0
CAUSAL_EPS  = 0.0
CAUSAL_BINS = 32
# Exact-transport baseline (2026-12-24, as in 2-D Case 1), off by default.  The plume mixing
# fraction a(x, y, t) obeys the linear transport problem exactly (../exact_transport.py), so with
# EXACT_BASELINE the aqueous outputs are
#     CA = CA_ic + a (CA_plume - CA_ic) + s N_A,     CB = CB_ic + a (CB_plume - CB_ic) + s N_B,
# the network learns only the reaction-driven correction (s = CORR_SCALE), and the PDE residual
# applies the transport operator to the correction only.  The inlet switches instantly, as in
# CORE2D, so --inlet-ramp must be 0.  TIE_CORRECTION: A2B removes 2 A+ per B2-, so A - 2B is
# conservative and the correction is (2 s N, s N) -- A - 2B is then exact.
EXACT_BASELINE = False
TIE_CORRECTION = False
CORR_SCALE = 0.05

# ─────────────────────────────────────────────────────────────────────────────
# 2. Network  (3 inputs: x,y,t — only change from 1D notebook)
# ─────────────────────────────────────────────────────────────────────────────
class PINN2D(nn.Module):
    """
    Same residual MLP as the 1D notebook, extended to 3 inputs (x, y, t).
    Outputs softplus-transformed [CA, CB, M] to ensure positivity.
    """
    def __init__(self, n_hidden=5, width=192, hard_ic_tau=0.0, log_tau=None, exact_baseline=None, tie=None):
        super().__init__()
        exact_baseline = EXACT_BASELINE if exact_baseline is None else bool(exact_baseline)
        tie = TIE_CORRECTION if tie is None else bool(tie)
        log_tau = LOG_TIME_TAU if log_tau is None else float(log_tau)
        self.sts = nn.Sequential(nn.Linear(3 + (1 if log_tau > 0 else 0), width), nn.Tanh())
        self.register_buffer('log_tau', torch.tensor(log_tau))
        self.stc = nn.ModuleList([
            nn.Sequential(nn.Linear(width, width), nn.Tanh())
            for _ in range(n_hidden - 1)
        ])
        self.ste = nn.Linear(width, 3)
        # Inputs are scaled to [-1, 1] inside forward(); raw x, y, t span
        # 0-10, 0-4 and 0-300, which saturates the first tanh layer.  The bounds
        # live in the state_dict, so a checkpoint records the domain it was
        # trained on, and a checkpoint from before this change refuses to load.
        self.register_buffer('in_lo', torch.tensor([x_min, y_min, t_min], dtype=torch.float32))
        self.register_buffer('in_hi', torch.tensor([x_max, y_max, t_max], dtype=torch.float32))
        # Hard initial condition (2026-12-14), off when hard_ic_tau = 0:
        #     u = (1 - g) * u_ic + g * softplus(N),   g(t) = 1 - exp(-t / tau)
        # u = u_ic exactly at t = 0 and stays positive (a convex mix of positives).
        # Both are buffers, so a checkpoint records how it was trained.
        self.register_buffer('u_ic', torch.tensor([CA_ic, CB_ic, M_ic], dtype=torch.float32))
        self.register_buffer('hard_ic_tau', torch.tensor(float(hard_ic_tau)))
        # exact-transport baseline (see EXACT_BASELINE); its tables are buffers of self.base
        self.base = None
        if exact_baseline:
            self.base = ExactTransport(Vx, Dxx, Dyy, x_max, y_max, PLUME_RAMP)
            self.register_buffer('base_w', torch.tensor(
                [CA_ic, CB_ic, CA_plume - CA_ic, CB_plume - CB_ic, CORR_SCALE, float(tie)], dtype=torch.float32))
            with torch.no_grad():      # untrained model = exact transport without reaction, M = M_ic
                self.ste.weight.zero_(); self.ste.bias.zero_()
                self.ste.bias[2] = math.log(math.expm1(M_ic))

    @classmethod
    def from_state_dict(cls, sd):
        """A model of the size and inputs a saved state_dict was trained with."""
        return cls(n_hidden=1 + len({k.split('.')[1] for k in sd if k.startswith('stc.')}),
                   width=sd['sts.0.weight'].shape[0],
                   log_tau=float(sd['log_tau']) if 'log_tau' in sd else 0.0,
                   exact_baseline='base_w' in sd,
                   tie=bool(sd['base_w'][5]) if 'base_w' in sd else False)

    def _load_from_state_dict(self, state_dict, prefix, *args, **kwargs):
        if prefix + 'in_lo' not in state_dict:
            raise RuntimeError("checkpoint predates input normalization (2026-12-14); "
                               "it was trained on raw x, y, t and must be retrained")
        if prefix + 'log_tau' not in state_dict:         # checkpoint from before 2026-12-21
            state_dict[prefix + 'log_tau'] = torch.tensor(0.0)
        if prefix + 'hard_ic_tau' not in state_dict:     # soft-IC checkpoint
            state_dict[prefix + 'hard_ic_tau'] = torch.tensor(0.0)
            state_dict[prefix + 'u_ic'] = self.u_ic.clone()
        super()._load_from_state_dict(state_dict, prefix, *args, **kwargs)

    def _raw(self, x, y, t):
        """last-layer output (before any transform)"""
        inp = torch.cat([x, y, t], dim=1)
        inp = 2.0 * (inp - self.in_lo) / (self.in_hi - self.in_lo) - 1.0
        if self.log_tau > 0:
            s = (torch.log1p((t - self.in_lo[2]) / self.log_tau)
                 / torch.log1p((self.in_hi[2] - self.in_lo[2]) / self.log_tau))
            inp = torch.cat([inp, 2.0 * s - 1.0], dim=1)
        z   = self.sts(inp)
        for layer in self.stc:
            z = z + layer(z)
        return self.ste(z)

    def _correction(self, o):
        w = self.base_w
        if w[5] > 0:                    # tied: (2 s N, s N), A - 2B conservative
            cB = w[4] * o[:, 0:1]
            return torch.cat([2.0 * cB, cB], dim=1)
        return w[4] * o[:, 0:2]

    def _with_baseline(self, o, a):
        w = self.base_w
        corr = self._correction(o)
        return torch.cat([w[0] + a * w[2] + corr[:, 0:1], w[1] + a * w[3] + corr[:, 1:2],
                          F.softplus(o[:, 2:3])], dim=1)

    def parts(self, x, y, t):
        """(full output, aqueous correction) with the baseline evaluated without a graph: the
        baseline solves the transport PDE exactly, so pde_loss differentiates the correction only."""
        with torch.no_grad():
            a = self.base(x, y, t)
        o = self._raw(x, y, t)
        return self._with_baseline(o, a), self._correction(o)

    def forward(self, x, y, t):
        o = self._raw(x, y, t)
        if self.base is not None:
            return self._with_baseline(o, self.base(x, y, t))
        u = F.softplus(o)
        if self.hard_ic_tau > 0:
            g = 1.0 - torch.exp(-t / self.hard_ic_tau)
            u = (1.0 - g) * self.u_ic + g * u
        return u

# ─────────────────────────────────────────────────────────────────────────────
# 3. Reaction term  (identical to notebook, unchanged)
# ─────────────────────────────────────────────────────────────────────────────
def reaction_rate(ca, cb, m):
    """
    R = k*(CA*CB/keq - 1) * mask
    mask: blocks dissolution if M < eps (no mineral left to dissolve),
          but allows precipitation (R<0) freely — same logic as notebook.
    """
    R    = k_react * (ca**2 * cb / keq - 1.0)   # Case 2: Omega = CA^2*CB/Keq
    mask = (~((R < 0) & (m < 1e-4))).float()
    return R * mask

# ─────────────────────────────────────────────────────────────────────────────
# 4. Gradient helper
# ─────────────────────────────────────────────────────────────────────────────
def grad(u, v):
    return torch.autograd.grad(
        u.sum(), v, create_graph=True, retain_graph=True)[0]

# ─────────────────────────────────────────────────────────────────────────────
# 5. PDE Loss  (2D version — adds Dyy*d2C/dy2 term)
# ─────────────────────────────────────────────────────────────────────────────
def pde_loss(model, x, y, t, phase2=False, per_point=False):
    """
    Phase 1: conservative ADR only (no reaction) — same as notebook Phase 1.
    Phase 2: full reactive system with kinetic mineral dissolution.

    2D PDEs:
      dCA/dt + Vx*dCA/dx - Dxx*d2CA/dx2 - Dyy*d2CA/dy2 [+ R] = 0
      dCB/dt + Vx*dCB/dx - Dxx*d2CB/dx2 - Dyy*d2CB/dy2 [+ R] = 0
      dM/dt  [- R] = 0
    """
    net = getattr(model, '_orig_mod', model)
    if getattr(net, 'base', None) is not None:
        # exact baseline: transport operator on the correction only (the baseline's is 0)
        out, corr = net.parts(x, y, t)
        ta, tb = corr[:, 0:1], corr[:, 1:2]
    else:
        out = model(x, y, t)
        ta, tb = out[:, 0:1], out[:, 1:2]
    ca, cb, m = out[:, 0:1], out[:, 1:2], out[:, 2:3]

    # Time derivatives
    dca_dt = grad(ta, t)
    dcb_dt = grad(tb, t)

    # Spatial first derivatives
    dca_dx = grad(ta, x);   dca_dy = grad(ta, y)
    dcb_dx = grad(tb, x);   dcb_dy = grad(tb, y)

    # Spatial second derivatives
    dca_dxx = grad(dca_dx, x);  dca_dyy = grad(dca_dy, y)
    dcb_dxx = grad(dcb_dx, x);  dcb_dyy = grad(dcb_dy, y)

    # ADR residuals (no reaction)
    res_ca = dca_dt + Vx*dca_dx - Dxx*dca_dxx - Dyy*dca_dyy
    res_cb = dcb_dt + Vx*dcb_dx - Dxx*dcb_dxx - Dyy*dcb_dyy

    # NONDIMENSIONAL RESIDUAL (2026-12-14).  The solute residuals are in mol/L/day
    # and were ~1e-3 when the PDE was not satisfied at all (residual = 99 % of the
    # largest term in the 1-D 5k K1 check), so next to the IC/BC errors (mol/L) the
    # optimiser could ignore them.  Multiplying by the time scale t_max puts them in
    # mol/L, like the IC/BC errors and the mineral residual / k.
    if not phase2:
        r2 = (t_max * res_ca)**2 + (t_max * res_cb)**2
        return r2 if per_point else r2.mean()

    # Add reaction terms (Phase 2) — stoichiometry 2A+ + B2-
    R = reaction_rate(ca, cb, m)
    res_ca = res_ca + 2.0 * R   # nu_A = 2
    res_cb = res_cb + R         # nu_B = 1

    # Mineral ODE
    dm_dt  = grad(m, t)
    res_m  = dm_dt - R
    # Monotonicity: harmonized deck is precipitation-only (Omega >= 1
    # everywhere), so penalise dm/dt < 0.  The old deck dissolved and
    # penalised dm/dt > 0, which would now suppress the true solution.
    mono_w = 10.0 / (k_react ** 2)
    mono_pt = mono_w * F.relu(-dm_dt) ** 2

    # Stoichiometry-aware weights for Case 2:
    # C_A gets 2x weight to match its 2*R source term — equal weights
    # caused a ~35% C_A underestimate in the first run.
    # Mineral weight 10x (originally added against spurious precipitation in
    # the old, dissolving deck).
    w_m = 10.0 / (k_react ** 2)
    # per-point squared residual; its mean is the PDE loss (per_point: causal weighting)
    r2 = (2.0 * (t_max * res_ca)**2 + 1.0 * (t_max * res_cb)**2
          + w_m * res_m**2 + mono_pt)
    return r2 if per_point else r2.mean()


def causal_pde_loss(r2, t):
    """Causally weighted mean of the per-point squared residual r2 (see CAUSAL_EPS).
    Returns (loss, smallest slice weight)."""
    edges = torch.linspace(t_min, t_max, CAUSAL_BINS + 1, device=r2.device)
    idx = torch.clamp(torch.bucketize(t.detach().flatten(), edges[1:-1]), 0, CAUSAL_BINS - 1)
    r2 = r2.flatten()
    sums = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, r2)
    cnt = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, torch.ones_like(r2))
    L = sums / cnt.clamp(min=1.0)
    prev = torch.cat([torch.zeros(1, device=r2.device), torch.cumsum(L, 0)[:-1]])
    w = torch.exp(-CAUSAL_EPS * prev).detach()
    return (w * L).mean(), float(w.min())

# ─────────────────────────────────────────────────────────────────────────────
# 6. Initial Condition Loss
# ─────────────────────────────────────────────────────────────────────────────
def ic_loss(model, x0, y0, t0):
    """IC: CA=0.1, CB=0.5, M=1.0 everywhere at t=0."""
    out = model(x0, y0, t0)
    ca, cb, m = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    return ((ca - CA_ic)**2 + (cb - CB_ic)**2 + (m - M_ic)**2).mean()

# ─────────────────────────────────────────────────────────────────────────────
# 7. Boundary Condition Losses
# ─────────────────────────────────────────────────────────────────────────────
def plume_fraction(y):
    """CORE2D's inlet profile: 1 at the plume nodes, 0 at the ambient nodes and
    linear in between (linear elements), e.g. 0 at y = 1.2, 1 on 1.4..2.6, 0 at
    2.8.  A sharp step cannot be fitted by a smooth network (the old sharpening
    term kept the inlet loss at ~1) and is not what CORE2D solves either; this
    ramp is, and it carries the mass-equivalent 1.3 / 2.7 dm plume width."""
    a0, p0, p1, a1 = PLUME_RAMP
    return (torch.clamp((y - a0) / (p0 - a0), 0.0, 1.0)
            * torch.clamp((a1 - y) / (a1 - p1), 0.0, 1.0))


def bc_inlet_loss(model, y_inlet, t_inlet):
    """
    Dirichlet BC at x=0: three bands in y.
    Outer bands (y<1.4, y>2.6): CA=CA_outer, CB=CB_outer
    Plume band  (1.4<=y<=2.6):  CA=CA_plume, CB=CB_plume
    """
    x_inlet = torch.zeros_like(y_inlet)
    out = model(x_inlet, y_inlet, t_inlet)
    ca, cb = out[:, 0:1], out[:, 1:2]

    # CORE2D's inlet profile: plume nodes, ambient nodes, linear ramp between
    f = plume_fraction(y_inlet)
    ca_target = CA_outer + f * (CA_plume - CA_outer)
    cb_target = CB_outer + f * (CB_plume - CB_outer)
    if INLET_RAMP > 0:      # switch from the initial water over INLET_RAMP days
        r = torch.clamp(t_inlet / INLET_RAMP, 0.0, 1.0)
        ca_target = CA_ic + r * (ca_target - CA_ic)
        cb_target = CB_ic + r * (cb_target - CB_ic)
    return ((ca - ca_target)**2 + (cb - cb_target)**2).mean()


def bc_outflow_loss(model, y_out, t_out):
    """
    Neumann BC at x=Lx: dCA/dx = dCB/dx = 0 (free outflow).
    Same as notebook's right-boundary condition.
    """
    x_out = torch.full_like(y_out, x_max, requires_grad=True)
    out   = model(x_out, y_out, t_out)
    ca, cb = out[:, 0:1], out[:, 1:2]
    dca_dx = grad(ca, x_out)
    dcb_dx = grad(cb, x_out)
    return (dca_dx**2 + dcb_dx**2).mean()


def bc_wall_loss(model, x_wall, t_wall, y_wall):
    """
    Neumann BC at y=0 and y=Ly: dCA/dy = dCB/dy = 0 (no-flux walls).
    New in 2D — not needed in 1D.
    """
    y_w = y_wall.clone().requires_grad_(True)
    out = model(x_wall, y_w, t_wall)
    ca, cb = out[:, 0:1], out[:, 1:2]
    dca_dy = grad(ca, y_w)
    dcb_dy = grad(cb, y_w)
    return (dca_dy**2 + dcb_dy**2).mean()

# ─────────────────────────────────────────────────────────────────────────────
# 8. Sampling  (3D: x, y, t — key change from 1D)
# ─────────────────────────────────────────────────────────────────────────────
def build_collocation(n=50000):
    """
    LHS over 3D domain (x,y,t).  Interface clustering at y=1.4 and y=2.6
    so the plume boundaries are well-resolved.
    """
    n_lhs   = int(0.70 * n)
    n_iface = int(0.20 * n)
    n_early = n - n_lhs - n_iface

    # Bulk LHS
    sampler  = qmc.LatinHypercube(d=3)
    lhs      = sampler.random(n_lhs)
    lhs_sc   = qmc.scale(lhs, [x_min, y_min, t_min], [x_max, y_max, t_max])
    x_b = torch.tensor(lhs_sc[:, 0:1], dtype=torch.float32)
    y_b = torch.tensor(lhs_sc[:, 1:2], dtype=torch.float32)
    t_b = torch.tensor(lhs_sc[:, 2:3], dtype=torch.float32)

    # Interface clustering near y_lo and y_hi
    y_if = np.concatenate([
        np.random.normal(y_lo, 0.05, (n_iface//2, 1)),
        np.random.normal(y_hi, 0.05, (n_iface - n_iface//2, 1))
    ]).clip(y_min, y_max)
    x_if = np.random.uniform(x_min, x_max, (n_iface, 1))
    t_if = np.random.uniform(t_min, t_max, (n_iface, 1))
    x_if = torch.tensor(x_if, dtype=torch.float32)
    y_if = torch.tensor(y_if, dtype=torch.float32)
    t_if = torch.tensor(t_if, dtype=torch.float32)

    # Early-time emphasis (t < 20 days, reaction transient)
    # 5. Early-time t < 20d (fast plume arrival transient)
    x_e = torch.rand(n_early, 1) * x_max
    y_e = torch.rand(n_early, 1) * y_max
    t_e = torch.rand(n_early, 1) * 20.0

    x = torch.cat([x_b, x_if, x_e]).to(device).requires_grad_(True)
    y = torch.cat([y_b, y_if, y_e]).to(device).requires_grad_(True)
    t = torch.cat([t_b, t_if, t_e]).to(device).requires_grad_(True)
    return x, y, t


def build_ic(n=30000):
    """IC points: random (x,y) at t=0."""
    x = torch.rand(n, 1) * x_max
    y = torch.rand(n, 1) * y_max
    t = torch.zeros(n, 1)
    return x.to(device), y.to(device), t.to(device)


def build_bc_inlet(n=20000):
    """Inlet BC points: x=0, random (y,t). Interface-clustered in y."""
    n_iface = n // 3
    n_rest  = n - n_iface

    y_rest  = torch.rand(n_rest, 1) * y_max
    t_rest  = torch.rand(n_rest, 1) * t_max

    y_if = torch.cat([
        torch.tensor(np.random.normal(y_lo, 0.04, (n_iface//2, 1)),
                     dtype=torch.float32),
        torch.tensor(np.random.normal(y_hi, 0.04, (n_iface - n_iface//2, 1)),
                     dtype=torch.float32),
    ]).clamp(y_min, y_max)
    t_if = torch.rand(n_iface, 1) * t_max

    y_in = torch.cat([y_rest, y_if], dim=0)[:n]
    t_in = torch.cat([t_rest, t_if], dim=0)[:n]
    return y_in.to(device), t_in.to(device)


def build_bc_outflow(n=10000):
    """Outflow BC: x=Lx, random (y,t)."""
    y = torch.rand(n, 1) * y_max
    t = torch.rand(n, 1) * t_max
    return y.to(device), t.to(device)


def build_bc_walls(n=10000):
    """Wall BCs: y=0 and y=Ly, random (x,t)."""
    x = torch.rand(n, 1) * x_max
    t = torch.rand(n, 1) * t_max
    y_bot = torch.zeros(n // 2, 1)
    y_top = torch.full((n - n // 2, 1), y_max)
    y_w   = torch.cat([y_bot, y_top])
    x_w   = torch.cat([x[:n//2], x[n//2:]])
    t_w   = torch.cat([t[:n//2], t[n//2:]])
    return x_w.to(device), t_w.to(device), y_w.to(device)

# ─────────────────────────────────────────────────────────────────────────────
# 9. Training
# ─────────────────────────────────────────────────────────────────────────────
def train(n_epochs=50000,
          lr=1e-3,
          model_dir='./models_2d_case2',
          hard_ic_tau=0.0,
          init_ckpt=None,
          lbfgs_iters=0,
          bc_inlet_w=3.0):

    os.makedirs(model_dir, exist_ok=True)
    # 5 x 192 and 3x inlet weight as in 2-D Cases 1 and 3 (was 4 x 128, weight 1;
    # changed 2026-12-16 so all 2-D kinetic cases use the same network and recipe)
    model = PINN2D(n_hidden=5, width=192, hard_ic_tau=hard_ic_tau).to(device)
    if init_ckpt:
        sd = torch.load(init_ckpt, weights_only=True, map_location=device)
        model.load_state_dict({k.replace('_orig_mod.', ''): v for k, v in sd.items()}, strict=True)
        print(f"  Initialised from {init_ckpt}")

    # Try torch.compile (no Triton needed)
    try:
        model = torch.compile(model, backend='eager')
        print("torch.compile(eager) enabled")
    except Exception as e:
        print(f"torch.compile skipped: {e}")

    # Mini-batch sampling every epoch (keeps each epoch fast, ~8k pts total)
    # This replaces the 50k static tensor approach: ~6x faster per epoch.
    # The 3D domain needs more points than 1D, so we use 6k collocation.
    causal_wmin = [1.0]

    def total_loss(phase2):
        x_col, y_col, t_col = build_collocation(n=6000)
        x_ic,  y_ic,  t_ic  = build_ic(n=2000)
        y_in,  t_in          = build_bc_inlet(n=2000)
        y_out, t_out         = build_bc_outflow(n=1000)
        x_wall, t_wall, y_wall_vals = build_bc_walls(n=1000)
        if CAUSAL_EPS > 0:
            L_pde, causal_wmin[0] = causal_pde_loss(
                pde_loss(model, x_col, y_col, t_col, phase2=phase2, per_point=True), t_col)
        else:
            L_pde = pde_loss(model, x_col, y_col, t_col, phase2=phase2)
        L_ic   = ic_loss(model, x_ic, y_ic, t_ic)
        L_bc   = (bc_inlet_w * bc_inlet_loss(model, y_in, t_in) +
                  bc_outflow_loss(model, y_out, t_out) +
                  bc_wall_loss(model, x_wall, t_wall, y_wall_vals))
        return L_pde + L_ic + L_bc, L_pde, L_ic, L_bc

    def run_phase(n_epochs, lr, phase2, label, save_path):
        opt   = torch.optim.Adam(model.parameters(), lr=lr)
        if init_ckpt:   # warm-up: a fresh Adam at full lr wrecks a converged model
            warm = min(2000, max(1, n_epochs // 10))
            sched = torch.optim.lr_scheduler.SequentialLR(opt, [
                torch.optim.lr_scheduler.LinearLR(opt, start_factor=0.01, total_iters=warm),
                torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, n_epochs - warm), eta_min=lr*0.01)],
                milestones=[warm])
        else:
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(
                        opt, T_max=n_epochs, eta_min=lr*0.01)
        t0 = time.perf_counter()

        for ep in range(1, n_epochs+1):
            opt.zero_grad(set_to_none=True)
            loss, lp, li, lb = total_loss(phase2)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step(); sched.step()

            if ep % 1000 == 0:
                elapsed = time.perf_counter() - t0
                eta = (n_epochs - ep) / (ep / elapsed)
                print(f"  {label} ep{ep:6d}/{n_epochs} | "
                      f"loss={loss.item():.3e}  pde={lp.item():.3e}  "
                      f"ic={li.item():.3e}  bc={lb.item():.3e} | "
                      f"ETA {eta/60:.1f} min"
                      + (f" | causal w_min={causal_wmin[0]:.2f}" if CAUSAL_EPS > 0 else ""))

        elapsed = time.perf_counter() - t0
        print(f"  {label} done in {elapsed/60:.1f} min  "
              f"({elapsed/n_epochs*1000:.1f} ms/epoch)")

        torch.save(model.state_dict(), save_path)
        print(f"  Saved -> {save_path}")

    # Phase 1 (conservative-transport warm start) was REMOVED on 2026-12-14: the network
    # trains on the full reactive system from the start.  With equal epochs the warm start
    # made no meaningful difference in the 2-D Case 1 ablation (28 vs 29 of 31 acceptance
    # checks failed either way).
    print(f"\nTraining: full reactive system  ({n_epochs} epochs)")
    run_phase(n_epochs, lr, phase2=True,  label="P2",
              save_path=os.path.join(model_dir, 'phase2_model.pth'))

    # ── Optional L-BFGS polish (off by default since 2026-12-16: in 2-D Case 1 it made
    #    the causal-then-plain model worse, 11 vs 7 of 31 acceptance checks failed) ──
    if lbfgs_iters <= 0:
        return model
    print(f"\nL-BFGS final polish (fixed 8k-pt batch, {lbfgs_iters} iter)...")
    x_fix, y_fix, t_fix = build_collocation(n=8000)
    x_ic_f, y_ic_f, t_ic_f = build_ic(n=3000)
    y_in_f, t_in_f = build_bc_inlet(n=2000)
    y_out_f, t_out_f = build_bc_outflow(n=1000)
    xw_f, tw_f, yw_f = build_bc_walls(n=1000)

    def fixed_loss():
        Lp = pde_loss(model, x_fix, y_fix, t_fix, phase2=True)
        Li = ic_loss(model, x_ic_f, y_ic_f, t_ic_f)
        Lb = (bc_inlet_w * bc_inlet_loss(model, y_in_f, t_in_f) +
              bc_outflow_loss(model, y_out_f, t_out_f) +
              bc_wall_loss(model, xw_f, tw_f, yw_f))
        return Lp + Li + Lb

    lbfgs = torch.optim.LBFGS(model.parameters(), lr=0.1,
                               max_iter=lbfgs_iters, history_size=50,
                               line_search_fn='strong_wolfe')
    def closure():
        lbfgs.zero_grad(); loss = fixed_loss(); loss.backward(); return loss
    lbfgs.step(closure)
    torch.save(model.state_dict(),
               os.path.join(model_dir, 'phase2_lbfgs_model.pth'))
    print("  L-BFGS done. Saved phase2_lbfgs_model.pth")
    return model

# ─────────────────────────────────────────────────────────────────────────────
# 10. Prediction & Plotting
# ─────────────────────────────────────────────────────────────────────────────

# ─────────────────────────────────────────────────────────────────────────────
# CORE2D file parsers
# ─────────────────────────────────────────────────────────────────────────────

def parse_outspt(path):
    """OUTspt.out — breakthrough curves at fixed nodes.
    Columns: node, x, y, time, A+, B-2"""
    import pandas as pd
    rows = []
    with open(path, 'rb') as f:
        raw = f.read()
    for line in raw.decode('latin1').splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = line.split()
        if len(p) >= 7:
            try:
                rows.append({'node': int(p[0]), 'x': float(p[1]),
                             'y': float(p[2]), 'time': float(p[4]),
                             'A+': float(p[5]), 'B-2': float(p[6])})
            except ValueError:
                pass
    return pd.DataFrame(rows)


def parse_outmit(path):
    """OUTmit.out — cumulative mineral change at fixed nodes.
    Columns: node, x, y, time, A2B (negative = dissolution)"""
    import pandas as pd
    rows = []
    with open(path, 'rb') as f:
        raw = f.read()
    for line in raw.decode('latin1').splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = line.split()
        if len(p) >= 6:
            try:
                rows.append({'node': int(p[0]), 'x': float(p[1]),
                             'y': float(p[2]), 'time': float(p[4]),
                             'A2B': float(p[5])})
            except ValueError:
                pass
    return pd.DataFrame(rows)


def parse_outspx(path):
    """OUTspx.out — full 2D spatial field at every saved time.
    Columns: node, x, y, time, A+, B-2"""
    import pandas as pd
    rows = []
    with open(path, 'rb') as f:
        raw = f.read()
    lines = raw.decode('latin1').splitlines()
    time_idx = [i for i, l in enumerate(lines) if '# Time' in l]
    for ti, t0 in enumerate(time_idx):
        t_val = float(lines[t0].split('==>')[1].strip())
        end   = time_idx[ti + 1] if ti + 1 < len(time_idx) else len(lines)
        for line in lines[t0 + 4: end]:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            p = line.split()
            if len(p) >= 6:
                try:
                    rows.append({'node': int(p[0]), 'x': float(p[1]),
                                 'y': float(p[2]), 'time': t_val,
                                 'A+': float(p[4]), 'B-2': float(p[5])})
                except ValueError:
                    pass
    return pd.DataFrame(rows)

def load_model(model_dir='./models_2d_case2', phase='phase2'):
    sd = torch.load(os.path.join(model_dir, f'{phase}_model.pth'),
                    weights_only=True, map_location=device)
    sd = {k.replace('_orig_mod.', ''): v for k, v in sd.items()}
    m = PINN2D.from_state_dict(sd).to(device)
    m.load_state_dict(sd); m.eval()   # strict: a mismatch must fail, not load nothing
    return m


@torch.no_grad()
def plot_2d_snapshots(model_dir='./models_2d_case2',
                      save_prefix='./case1_2d'):
    """
    2D spatial maps (x-y) of CA, CB, M at three times.
    Shows the transverse plume spreading.
    """
    model = load_model(model_dir)
    nx, ny = 100, 40
    xs = np.linspace(x_min, x_max, nx)
    ys = np.linspace(y_min, y_max, ny)
    XX, YY = np.meshgrid(xs, ys)

    fig, axes = plt.subplots(3, 3, figsize=(15, 10))
    t_plot = [15.0, 100.0, 300.0]

    for col, t_val in enumerate(t_plot):
        xf = torch.tensor(XX.ravel()[:, None], dtype=torch.float32, device=device)
        yf = torch.tensor(YY.ravel()[:, None], dtype=torch.float32, device=device)
        tf = torch.full_like(xf, t_val)

        out = model(xf, yf, tf).detach().cpu().numpy()
        CA = out[:, 0].reshape(ny, nx)
        CB = out[:, 1].reshape(ny, nx)
        M  = out[:, 2].reshape(ny, nx)

        for row, (Z, lbl, cmap) in enumerate([
            (CA,   f'C_A  t={t_val:.0f}d', 'Reds'),
            (CB,   f'C_B  t={t_val:.0f}d', 'Blues'),
            (M-1,  f'dM   t={t_val:.0f}d', 'RdBu'),
        ]):
            ax = axes[row, col]
            im = ax.contourf(XX, YY, Z, levels=30, cmap=cmap)
            fig.colorbar(im, ax=ax)
            ax.axhline(y_lo, color='k', lw=0.8, ls='--')
            ax.axhline(y_hi, color='k', lw=0.8, ls='--')
            ax.set_xlabel('x [dm]'); ax.set_ylabel('y [dm]')
            ax.set_title(lbl, fontsize=9)

    fig.suptitle('Case 2 (2D): A2B(s)->2A+B2-  Keq=0.1  k=0.001 d⁻¹', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_snapshots.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_snapshots.png")


@torch.no_grad()
def plot_breakthrough(model_dir='./models_2d_case2',
                      outspt=None, outmit=None,
                      save_prefix='./case2_2d'):
    """
    Breakthrough curves at the exact (x,y) of each CORE2D node.
    Parses OUTspt.out (A+, B-2) and OUTmit.out (dM = cumulative mineral).
    Node coordinates are read directly from OUTspt.out.
    """
    model = load_model(model_dir)
    t_arr = np.linspace(0, t_max, 500)

    has_ref = False
    df_spt = df_mit = None
    if outspt and outmit:
        try:
            df_spt    = parse_outspt(outspt)
            df_mit    = parse_outmit(outmit)
            has_ref   = True
            nodes_info = (df_spt[['node','x','y']]
                          .drop_duplicates().set_index('node'))
            print(f"  CORE2D nodes: {nodes_info.to_dict('index')}")
        except Exception as e:
            print(f"  CORE2D files not loaded: {e}")

    if has_ref:
        obs_points = [(int(nid),
                       float(nodes_info.loc[nid,'x']),
                       float(nodes_info.loc[nid,'y']))
                      for nid in sorted(df_spt['node'].unique())]
    else:
        obs_points = [(221, 2.0, 2.0), (431, 4.0, 2.0), (746, 7.0, 2.0)]

    colors = ['#1b9e77', '#d95f02', '#7570b3']
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    for ax, (var, ylabel) in zip(axes, [
            ('A+', 'C_A (mol/L)'), ('B-2', 'C_B (mol/L)'), ('dM', 'dM (mol/L)')]):
        for (node_id, x0, y0), col in zip(obs_points, colors):
            lbl = f'x={x0:.0f},y={y0:.0f}'
            xf = torch.full((500,1), x0, dtype=torch.float32, device=device)
            yf = torch.full((500,1), y0, dtype=torch.float32, device=device)
            tf = torch.tensor(t_arr[:,None], dtype=torch.float32, device=device)
            out = model(xf, yf, tf).cpu().numpy()
            ca, cb, m_pred = out[:,0], out[:,1], out[:,2]
            pinn_vals = ca if var=='A+' else (cb if var=='B-2' else m_pred - M_ic)
            ax.plot(t_arr, pinn_vals, color=col, lw=2,
                    marker='o', markersize=2, markevery=50,
                    label=f'PINN {lbl}')
            if has_ref:
                if var in ('A+', 'B-2'):
                    df_n = df_spt[df_spt['node']==node_id][['time', var]]
                    ax.plot(df_n['time'], df_n[var], '--', color=col, lw=2,
                            label=f'CORE2D {lbl}')
                else:
                    df_n = df_mit[df_mit['node']==node_id][['time','A2B']]
                    ax.plot(df_n['time'], df_n['A2B'], '--', color=col, lw=2,
                            label=f'CORE2D {lbl}')
        ax.set_xlabel('Time (days)'); ax.set_ylabel(ylabel)
        ax.set_title(ylabel)
        ax.set_xlim(0, t_max); ax.legend(fontsize=7); ax.grid(True, alpha=0.3)

    fig.suptitle(
        'Case 2 (2D): A2B->2A+B2-  PINN vs CORE2D\n'
        f'Nodes 221/431/746 all at y=2.0 dm (plume centre)',
        fontsize=10, fontweight='bold')
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_breakthrough.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_breakthrough.png")
def plot_transverse_profile(model_dir='./models_2d_case2',
                             save_prefix='./case1_2d'):
    """
    Transverse (y) profiles of CA, CB at x=5 dm for several times.
    Shows the plume spreading and outer-band chemistry.
    """
    model  = load_model(model_dir)
    ys     = np.linspace(y_min, y_max, 200)
    x0     = 5.0
    t_vals = [10.0, 30.0, 100.0, 200.0, 300.0]
    cmap   = plt.cm.viridis(np.linspace(0, 1, len(t_vals)))

    fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=False)

    for t_val, col in zip(t_vals, cmap):
        xf = torch.full((200,1), x0,   dtype=torch.float32, device=device)
        yf = torch.tensor(ys[:,None],   dtype=torch.float32, device=device)
        tf = torch.full((200,1), t_val, dtype=torch.float32, device=device)
        out = model(xf, yf, tf).detach().cpu().numpy()
        ca, cb, m = out[:,0], out[:,1], out[:,2]

        axes[0].plot(ys, ca, color=col, lw=1.5, label=f't={t_val:.0f}d')
        axes[1].plot(ys, cb, color=col, lw=1.5)
        axes[2].plot(ys, m - M_ic, color=col, lw=1.5)

    for ax, lbl in zip(axes, ['C_A', 'C_B', 'dM (mineral change)']):
        ax.axvline(y_lo, color='k', lw=0.8, ls='--', alpha=0.6)
        ax.axvline(y_hi, color='k', lw=0.8, ls='--', alpha=0.6)
        ax.set_xlabel('y [dm]'); ax.set_ylabel(lbl)
        ax.set_title(f'{lbl} at x={x0} dm')
        ax.grid(True, alpha=0.3)
    axes[0].legend(fontsize=7, loc='upper right')

    fig.suptitle('Case 2 (2D): transverse profiles at x=5 dm', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_transverse.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_transverse.png")

# ─────────────────────────────────────────────────────────────────────────────
# 11. Main
# ─────────────────────────────────────────────────────────────────────────────
if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description="2-D kinetic Case 2 PINN")
    ap.add_argument('--epochs', type=int, default=50000, help='training epochs (single phase: full reactive system)')
    ap.add_argument('--lr', type=float, default=1e-3)
    ap.add_argument('--hard-ic-tau', type=float, default=0.0,
                    help='hard initial condition with time scale tau [d] (e.g. 0.5); default 0 = soft IC loss (hard IC scored worse, 2026-12-14)')
    ap.add_argument('--log-time-tau', type=float, default=0.0,
                    help='add log(1+t/tau)/log(1+T/tau) as a network input, tau in days (recipe: 1); 0 = off')
    ap.add_argument('--inlet-ramp', type=float, default=0.0,
                    help='inlet switch time [d] from initial to inflow water (recipe: 1.0); 0 = instant')
    ap.add_argument('--causal-eps', type=float, default=0.0,
                    help='causal weighting tolerance (recipe: 1.0 for the first stage); 0 = off')
    ap.add_argument('--exact-baseline', action='store_true',
                    help='aqueous outputs = exact transport of the plume water + learned correction (needs --inlet-ramp 0)')
    ap.add_argument('--tie-correction', action='store_true',
                    help='with --exact-baseline: one correction, (2 s, s) for (A+, B2-) (A - 2B conservative, exact)')
    ap.add_argument('--corr-scale', type=float, default=0.05,
                    help='with --exact-baseline: output scale of the correction [mol/L]')
    ap.add_argument('--init-ckpt', default=None, help='continue training from this checkpoint (LR warm-up)')
    ap.add_argument('--lbfgs-iters', type=int, default=0, help='L-BFGS polish iterations after Adam; 0 = none')
    ap.add_argument('--bc-inlet-w', type=float, default=3.0, help='inlet BC loss weight (Case 1: 3)')
    ap.add_argument('--model-dir', default='./models_2d_case2')
    ap.add_argument('--save-prefix', default='./case2_2d')
    ap.add_argument('--seed', type=int, default=42,
                    help='random seed for weights and sampling (default 42 = the module-level seed)')
    args = ap.parse_args()
    if args.seed != 42:   # 42 is already set at import; reseed only for other seeds so seed-42 runs are unchanged
        torch.manual_seed(args.seed)
        np.random.seed(args.seed)
    print(f"Seed: {args.seed}")
    INLET_RAMP = args.inlet_ramp
    LOG_TIME_TAU = args.log_time_tau
    EXACT_BASELINE, TIE_CORRECTION, CORR_SCALE = args.exact_baseline, args.tie_correction, args.corr_scale
    if TIE_CORRECTION and not EXACT_BASELINE:
        ap.error('--tie-correction needs --exact-baseline')
    if EXACT_BASELINE and (INLET_RAMP > 0 or args.hard_ic_tau > 0):
        ap.error('--exact-baseline switches the inlet instantly; use --inlet-ramp 0 and soft IC')
    CAUSAL_EPS = args.causal_eps
    print("=" * 65)
    print("Case 2 — 2D PINN  (A2B kinetic dissolution: A2B->2A+B2-)")
    print(f"  Domain : x=[0,{x_max}] dm, y=[0,{y_max}] dm, t=[0,{t_max}] days")
    print(f"  Plume  : y in [{y_lo},{y_hi}] dm  CA={CA_plume}, CB={CB_plume}")
    print(f"  Outer  : CA={CA_outer}, CB={CB_outer}  (= IC everywhere)")
    print(f"  Keq={keq}  k_react={k_react}  Vx={Vx}  Dxx={Dxx}  Dyy={Dyy}")
    print("=" * 65)

    t_start = time.perf_counter()
    model_dir   = args.model_dir
    save_prefix = args.save_prefix
    print("  Inlet  : " + (f"linear ramp from the initial water over {INLET_RAMP} d" if INLET_RAMP > 0 else "instant switch at t = 0")
          + f", weight {args.bc_inlet_w}")
    print("  Extras : " + (f"causal eps = {CAUSAL_EPS}" if CAUSAL_EPS > 0 else "causal weighting off")
          + (f"; L-BFGS {args.lbfgs_iters} iter" if args.lbfgs_iters > 0 else "; no L-BFGS"))
    print("  Inputs : x, y, t" + (f" + log(1+t/{LOG_TIME_TAU:g})" if LOG_TIME_TAU > 0 else ""))
    print("  Output : " + (f"exact transport baseline + correction (scale {CORR_SCALE}"
                           + (", tied (2s, s))" if TIE_CORRECTION else ")") if EXACT_BASELINE else "softplus(network)"))
    print("  IC     : " + (f"hard, tau = {args.hard_ic_tau} d" if args.hard_ic_tau > 0 else "soft (loss term)"))

    model = train(
        n_epochs    = args.epochs,
        lr          = args.lr,
        model_dir   = model_dir,
        hard_ic_tau = args.hard_ic_tau,
        init_ckpt   = args.init_ckpt,
        lbfgs_iters = args.lbfgs_iters,
        bc_inlet_w  = args.bc_inlet_w,
    )

    print(f"\nTotal training time: {(time.perf_counter()-t_start)/60:.1f} min")

    plot_2d_snapshots (model_dir=model_dir, save_prefix=save_prefix)  # case2
    plot_breakthrough (model_dir=model_dir,
                       outspt=f'{CORE2D_DIR}/OUTspt.out',
                       outmit=f'{CORE2D_DIR}/OUTmit.out',
                       save_prefix=save_prefix)
    plot_transverse_profile(model_dir=model_dir, save_prefix=save_prefix)  # case2

    print("\nDone.")
