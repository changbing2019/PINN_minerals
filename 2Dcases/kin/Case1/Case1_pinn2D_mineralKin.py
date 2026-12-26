"""
NOTE (published version, 2026-12-26). The networks of the paper were trained with the command-line options
given in README.md. All physical inputs (domain, velocity, dispersion, waters, K, k, stoichiometry) are read
from the CORE2D deck through analysis/decks.py and checked by analysis/check_consistency.py. Parts of the
header below record the development history and earlier defaults (training phases, loss weights, Da);
where they disagree with the code or README.md, the code and README.md apply.

Case1_pinn2D_mineralKin.py
==========================
2D kinetic mineral dissolution PINN — Case 1: AB(s) -> A+ + B-
Extended from the 1D Jupyter notebook (core2dv4_mineralKin_exp1_v4.ipynb).

Problem definition (from slide)
---------------------------------
HARMONIZED 2026-12-14: the reference is 2Dcases/harmonized/K1_k1e-3, i.e. the
2-D EQUILIBRIUM Case-1 deck with the mineral switched to kinetic.  Both waters
are at equilibrium (Omega = 1); the reaction is driven only by transverse mixing
of the plume and the ambient water, so AB PRECIPITATES (Omega up to 1.22) and
never dissolves.  Equilibrium twin: 2Dcases/harmonized/E1_ref.

Domain     : x in [0,10] dm,  y in [0,4] dm,  t in [0,300] days
Reaction   : AB(s) -> A+ + B-     Keq = CA*CB = 0.1,  k_react = 0.001 d-1
Flow       : Vx = 0.1 dm/day,  Vy = 0
Dispersion : Dxx = 0.5 dm2/day,  Dyy = 0.2 dm2/day  (alpha_L 5, alpha_T 2 dm)

Inlet BC at x=0 (three y-bands):
  y in [0,   1.4)    outer:  CA=0.5, CB=0.2  (same as IC, Omega = 1)
  y in [1.4, 2.6]    plume:  CA=0.2, CB=0.5  (Omega = 1, different A/B ratio)
  y in (2.6, 4.0]    outer:  CA=0.5, CB=0.2  (same as IC, Omega = 1)

IC    : CA=0.5, CB=0.2, M=1.0  everywhere   (M is an offset: compare M - M_ic)
Walls : y=0, y=Ly  -> dCA/dy = dCB/dy = 0  (no-flux)
Outflow: x=Lx      -> dCA/dx = dCB/dx = 0  (free outflow, same as notebook)

PDEs (reactive ADR in 2D)
  dCA/dt + Vx*dCA/dx - Dxx*d2CA/dx2 - Dyy*d2CA/dy2 + R = 0
  dCB/dt + Vx*dCB/dx - Dxx*d2CB/dx2 - Dyy*d2CB/dy2 + R = 0
  dM/dt  - R = 0
  R = k_react * (CA*CB/Keq - 1) * mask(M)

Changes from 1D notebook
-------------------------
1. Network input: (x,t) [2] -> (x,y,t) [3]
2. PDE: added Dyy*d2C/dy2 transverse dispersion term
3. Inlet BC: single value -> three y-bands (plume + outer)
4. Added wall BCs: dC/dy=0 at y=0 and y=Ly
5. Sampling: 2D (x,t) -> 3D (x,y,t) with interface clustering at y=1.4, y=2.6
6. Outputs: 2D spatial maps + breakthrough curves at (x=2,y=2), (x=4,y=2), (x=7,y=2)

Training strategy (faithfully reproduced from notebook)
---------------------------------------------------------
Phase 1: conservative ADR  (no reaction)  — Adam 20k + L-BFGS
Phase 2: full reactive system              — Adam 50k + L-BFGS
Loss weights: 100*PDE_species + 1000*PDE_mineral + IC + BC (same as notebook)
"""

import os, time, math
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

HARMONIZED_DIR = _HERE.parent.parent / 'harmonized'
DEFAULT_DECK = HARMONIZED_DIR / 'K1_k1e-3'


def load_inputs(deck_dir):
    """(Re)bind every physical parameter of this case from a CORE2D deck."""
    global CORE2D_DIR, x_min, x_max, y_min, y_max, t_min, t_max, Vx, Dxx, Dyy
    global keq, k_react, y_lo, y_hi, PLUME_RAMP, CA_ic, CB_ic, M_ic
    global CA_outer, CB_outer, CA_plume, CB_plume
    deck = load_kinetic_deck(deck_dir, ['AB'])
    CORE2D_DIR = str(Path(deck_dir))
    x_min, x_max = 0.0, deck.Lx
    y_min, y_max = 0.0, deck.Ly
    t_min, t_max = 0.0, deck.T
    Vx, Dxx, Dyy = deck.V, deck.D_L, deck.D_T
    keq, k_react = deck.minerals['AB'].K, deck.minerals['AB'].k_eff
    y_lo, y_hi = deck.plume_band_effective
    PLUME_RAMP = deck.plume_ramp
    # initial water = ambient inflow (boundary water 1); plume = boundary water 2
    CA_ic, CB_ic = deck.initial_water['A+'], deck.initial_water['B-']
    CA_outer, CB_outer = deck.boundary_waters[0]['A+'], deck.boundary_waters[0]['B-']
    CA_plume, CB_plume = deck.boundary_waters[1]['A+'], deck.boundary_waters[1]['B-']
    if (CA_outer, CB_outer) != (CA_ic, CB_ic):
        raise ValueError("ambient inflow differs from the initial water; the IC/BC code assumes they are equal")
    # M_ic is only an offset for dM = M - M_ic (0.900 in the deck is a volume
    # fraction).  Precipitation-only system, so the mineral mask never binds.
    M_ic = 1.0


load_inputs(DEFAULT_DECK)

print(f"Omega_IC    = {CA_ic*CB_ic/keq:.3f}  (at equilibrium)")
print(f"Omega_outer = {CA_outer*CB_outer/keq:.3f}  (outer BC)")
print(f"Omega_plume = {CA_plume*CB_plume/keq:.3f}  (plume BC; mixing with outer water -> Omega > 1, precipitation)")

# ─────────────────────────────────────────────────────────────────────────────
# 2. Network  (3 inputs: x,y,t — only change from 1D notebook)
# ─────────────────────────────────────────────────────────────────────────────
# Inlet ramp [d] (2026-12-15), 0 = instant switch as in CORE2D.  CORE2D switches the
# inlet from the initial to the inflow water at t = 0; the network cannot fit that
# jump at the x = 0, t = 0 corner, where the IC (initial water) and the inlet BC
# (inflow water) disagree, and smears it over weeks.  With a ramp the inlet target
# goes linearly from the initial water at t = 0 to the inflow water at t = INLET_RAMP,
# so IC and BC agree at the corner.  Set by --inlet-ramp.
INLET_RAMP = 0.0
# Fourier features in y (2026-12-15), 0 = off.  The inlet plume is a box 1.4 dm wide
# with 0.2-dm edges in a 4-dm domain; a plain tanh MLP fits it as a smooth 2-dm hump
# (spectral bias), so too little plume water enters.  With FOURIER_Y = K the first
# layer also sees cos(k*pi*y/y_max), k = 1..K: shortest wavelength 2*y_max/K, and each
# feature has zero slope at the no-flux walls y = 0 and y_max.  Set by --fourier-y.
FOURIER_Y = 0
# Fourier features in x (2026-12-21), 0 = off: sin and cos(k*pi*x/Lx), k = 1..K, added to
# the inputs.  The 1-D fix for the smeared near-inlet layer (1-D K1 Da 10: 8/28 -> 2/28
# failed).  Set by --fourier-x.
FOURIER_X = 0
# Log-time input (2026-12-21), 0 = off.  With D_L = 0.5 dm^2/d the x = 2 dm nodes respond
# within ~4 d, the first 1.3 % of the normalised time axis, and the t = 0 IC near the inlet
# is smeared (A+ 0.35 vs 0.5 at x = 0).  With LOG_TIME_TAU = tau [d] the network also sees
# s = log(1 + t/tau) / log(1 + T/tau) (scaled to [-1, 1]): the first 4 d span ~28 % of s at
# tau = 1 d, and ds/dt stays finite at t = 0.  Set by --log-time-tau.
LOG_TIME_TAU = 0.0
HARD_IC_TAU = 0.0   # [d]; > 0 builds the IC into the output (see PINN2D), 0 = soft IC loss; set by --hard-ic-tau
# Hard inlet BC (2026-12-16), 0 = off (soft inlet loss).  With HARD_INLET_LAMBDA = L [dm]
# the aqueous outputs are  u = (1 - h) * g(y, t) + h * softplus(N),  h = 1 - exp(-x / L),
# where g is the inlet target (plume_fraction profile, with the INLET_RAMP switch), so
# the inlet holds exactly and u stays positive.  In every soft-inlet run the inlet term
# dominated the final loss (8-20x the PDE term) and the front reached x = 2 dm late.
# L should be well below the dispersion length Dxx/Vx = 5 dm; set by --hard-inlet-lambda.
HARD_INLET_LAMBDA = 0.0
# Exact-transport baseline (2026-12-23), off by default.  The plume mixing fraction a(x, y, t)
# obeys the linear transport problem exactly (no reaction), and its exact solution is known
# (../exact_transport.py; matches CORE2D's inert tracer to NSE >= 0.998 at the nodes).  With
# EXACT_BASELINE the aqueous outputs are
#     CA = CA_ic + a (CA_plume - CA_ic) + s N_A,     CB = CB_ic + a (CB_plume - CB_ic) + s N_B,
# so the inlet switch at t = 0 -- the near-inlet transient the network kept smearing -- is in
# the baseline, and the network learns only the reaction-driven correction (s = CORR_SCALE).
# The baseline satisfies the transport PDE, walls, outflow and IC exactly, so the PDE residual
# applies the transport operator to the correction only (pde_loss).  The inlet switches
# instantly, as in CORE2D, so --inlet-ramp must be 0.  TIE_CORRECTION (K1, 1:1 stoichiometry,
# equal dispersion): A - B is conservative, so N_B = N_A and A - B is exact.
EXACT_BASELINE = False
TIE_CORRECTION = False
CORR_SCALE = 0.05


class PINN2D(nn.Module):
    """
    Same residual MLP as the 1D notebook, extended to 3 inputs (x, y, t).
    Outputs softplus-transformed [CA, CB, M] to ensure positivity.
    """
    def __init__(self, n_hidden=4, width=128, n_fourier=None, n_fourier_x=None, log_tau=None,
                 exact_baseline=None, tie=None):
        super().__init__()
        exact_baseline = EXACT_BASELINE if exact_baseline is None else bool(exact_baseline)
        tie = TIE_CORRECTION if tie is None else bool(tie)
        n_fourier = FOURIER_Y if n_fourier is None else int(n_fourier)
        n_fx = FOURIER_X if n_fourier_x is None else int(n_fourier_x)
        log_tau = LOG_TIME_TAU if log_tau is None else float(log_tau)
        n_in = 3 + n_fourier + 2 * n_fx + (1 if log_tau > 0 else 0)
        self.sts = nn.Sequential(nn.Linear(n_in, width), nn.Tanh())
        # wave numbers of the y features (in the state_dict; empty when off)
        self.register_buffer('fourier_k', torch.arange(1, n_fourier + 1, dtype=torch.float32) * math.pi)
        # x features and the log-time scale (2026-12-21; empty / 0 when off)
        self.register_buffer('fourier_kx', torch.arange(1, n_fx + 1, dtype=torch.float32) * math.pi)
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
        # u = u_ic exactly at t = 0 and stays positive (a convex mix of positives),
        # so the IC can no longer be traded against the inlet BC at the x = 0, t = 0
        # corner, where the soft-IC models smeared the inlet switch over ~60 d.
        # Both live in the state_dict, so a checkpoint records how it was trained.
        self.register_buffer('u_ic', torch.tensor([CA_ic, CB_ic, M_ic], dtype=torch.float32))
        self.register_buffer('hard_ic_tau', torch.tensor(float(HARD_IC_TAU)))
        # Hard inlet BC (see HARD_INLET_LAMBDA).  The inlet target is stored in the
        # state_dict (outer/plume/initial waters, CORE2D node ramp, switch time), so
        # a checkpoint evaluates the same without the training script's globals.
        self.register_buffer('hard_in_lambda', torch.tensor(float(HARD_INLET_LAMBDA)))
        self.register_buffer('hard_in_par', self._inlet_par())
        # exact-transport baseline (see EXACT_BASELINE); its tables are buffers of self.base
        self.base = None
        if exact_baseline:
            self.base = ExactTransport(Vx, Dxx, Dyy, x_max, y_max, PLUME_RAMP)
            self.register_buffer('base_w', torch.tensor(
                [CA_ic, CB_ic, CA_plume - CA_ic, CB_plume - CB_ic, CORR_SCALE, float(tie)], dtype=torch.float32))
            # start from the baseline: zero last layer -> correction 0 and M = M_ic everywhere, so an
            # untrained model is the exact transport solution with no reaction (training adds the
            # reaction).  Zero last-layer weights still receive gradients (activations x upstream).
            with torch.no_grad():
                self.ste.weight.zero_()
                self.ste.bias.zero_()
                self.ste.bias[2] = math.log(math.expm1(M_ic))      # softplus^-1(M_ic)

    @classmethod
    def from_state_dict(cls, sd):
        """A model of the size and input features a saved state_dict was trained with."""
        n_hidden = 1 + len({k.split('.')[1] for k in sd if k.startswith('stc.')})
        return cls(n_hidden=n_hidden, width=sd['sts.0.weight'].shape[0],
                   n_fourier=sd['fourier_k'].numel() if 'fourier_k' in sd else 0,
                   n_fourier_x=sd['fourier_kx'].numel() if 'fourier_kx' in sd else 0,
                   log_tau=float(sd['log_tau']) if 'log_tau' in sd else 0.0,
                   exact_baseline='base_w' in sd,
                   tie=bool(sd['base_w'][5]) if 'base_w' in sd else False)

    @staticmethod
    def _inlet_par():
        return torch.tensor([CA_outer, CB_outer, CA_plume, CB_plume, CA_ic, CB_ic,
                             *PLUME_RAMP, INLET_RAMP], dtype=torch.float32)

    def inlet_target(self, y, t):
        """[CA, CB] at x = 0 from the stored parameters (same as bc_inlet_loss)."""
        q = self.hard_in_par
        f = (torch.clamp((y - q[6]) / (q[7] - q[6]), 0.0, 1.0)
             * torch.clamp((q[9] - y) / (q[9] - q[8]), 0.0, 1.0))
        tgt = torch.cat([q[0] + f * (q[2] - q[0]), q[1] + f * (q[3] - q[1])], dim=1)
        if q[10] > 0:
            r = torch.clamp(t / q[10], 0.0, 1.0)
            tgt = q[4:6] + r * (tgt - q[4:6])
        return tgt

    def _load_from_state_dict(self, state_dict, prefix, *args, **kwargs):
        if prefix + 'in_lo' not in state_dict:
            raise RuntimeError("checkpoint predates input normalization (2026-12-14); "
                               "it was trained on raw x, y, t and must be retrained")
        if prefix + 'fourier_k' not in state_dict:       # checkpoint without Fourier features
            state_dict[prefix + 'fourier_k'] = torch.zeros(0)
        if prefix + 'fourier_kx' not in state_dict:      # checkpoint from before 2026-12-21
            state_dict[prefix + 'fourier_kx'] = torch.zeros(0)
            state_dict[prefix + 'log_tau'] = torch.tensor(0.0)
        if prefix + 'hard_ic_tau' not in state_dict:     # soft-IC checkpoint
            state_dict[prefix + 'hard_ic_tau'] = torch.tensor(0.0)
            state_dict[prefix + 'u_ic'] = self.u_ic.clone()
        if prefix + 'hard_in_lambda' not in state_dict:  # soft-inlet checkpoint
            state_dict[prefix + 'hard_in_lambda'] = torch.tensor(0.0)
            state_dict[prefix + 'hard_in_par'] = self.hard_in_par.clone()
        super()._load_from_state_dict(state_dict, prefix, *args, **kwargs)

    def _correction(self, o):
        w = self.base_w
        cA = w[4] * o[:, 0:1]
        cB = cA if w[5] > 0 else w[4] * o[:, 1:2]
        return torch.cat([cA, cB], dim=1)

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

    def _raw(self, x, y, t):
        """last-layer output (before any transform)"""
        inp = torch.cat([x, y, t], dim=1)
        inp = 2.0 * (inp - self.in_lo) / (self.in_hi - self.in_lo) - 1.0
        if self.fourier_k.numel():
            yy = (y - self.in_lo[1]) / (self.in_hi[1] - self.in_lo[1])
            inp = torch.cat([inp, torch.cos(yy * self.fourier_k)], dim=1)
        if self.fourier_kx.numel():
            xx = (x - self.in_lo[0]) / (self.in_hi[0] - self.in_lo[0])
            inp = torch.cat([inp, torch.sin(xx * self.fourier_kx), torch.cos(xx * self.fourier_kx)], dim=1)
        if self.log_tau > 0:
            s = (torch.log1p((t - self.in_lo[2]) / self.log_tau)
                 / torch.log1p((self.in_hi[2] - self.in_lo[2]) / self.log_tau))
            inp = torch.cat([inp, 2.0 * s - 1.0], dim=1)
        z = self.sts(inp)
        for layer in self.stc:
            z = z + layer(z)
        return self.ste(z)

    def forward(self, x, y, t):
        o = self._raw(x, y, t)
        if self.base is not None:
            return self._with_baseline(o, self.base(x, y, t))
        u = F.softplus(o)
        if self.hard_ic_tau > 0:
            g = 1.0 - torch.exp(-t / self.hard_ic_tau)
            u = (1.0 - g) * self.u_ic + g * u
        if self.hard_in_lambda > 0:
            h = 1.0 - torch.exp(-(x - self.in_lo[0]) / self.hard_in_lambda)
            u = torch.cat([(1.0 - h) * self.inlet_target(y, t) + h * u[:, 0:2], u[:, 2:3]], dim=1)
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
    R    = k_react * (ca * cb / keq - 1.0)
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

    # Add reaction term (Phase 2)
    R = reaction_rate(ca, cb, m)
    res_ca = res_ca + R
    res_cb = res_cb + R

    # Mineral ODE
    dm_dt  = grad(m, t)
    res_m  = dm_dt - R

    # 100x all PDE terms, 10x monotonicity.
    # Harmonized decks: Omega >= 1 everywhere (mixing of two Omega=1 waters),
    # so AB only PRECIPITATES -- penalise dm/dt < 0 (the old decks dissolved
    # and penalised dm/dt > 0, which would now suppress the true solution).
    # The mineral residual is O(k) (~2e-4 at k = 1e-3).  Weighted 100x it added
    # ~1e-6 to a loss of ~1, so M was effectively unconstrained and the 5k-epoch
    # check dissolved AB where CORE2D precipitates it.  Scale by 1/k^2, as the
    # 1-D scripts (FIX 5) and 2-D Case 2 do, so the term is O((Omega-1)^2) for any k.
    w_m  = 10.0 / k_react**2
    # per-point squared residual; its mean is the PDE loss (per_point: for causal
    # weighting and RAR-D sampling, 2026-12-15)
    r2 = ((t_max * res_ca)**2 + (t_max * res_cb)**2
          + w_m * res_m**2 + w_m * F.relu(-dm_dt)**2)
    return r2 if per_point else r2.mean()


# ─────────────────────────────────────────────────────────────────────────────
# 5b. Causal weighting and RAR-D resampling (2026-12-15; both off by default)
# ─────────────────────────────────────────────────────────────────────────────
# Causal training (Wang, Sankaran & Perdikaris 2022, "Respecting causality is all you
# need for training PINNs"): the PDE residual is averaged in CAUSAL_BINS time slices,
# L_i, and slice i is weighted by w_i = exp(-CAUSAL_EPS * sum_{k<i} L_k) (no gradient
# through w), so later times only count once earlier times are resolved.
CAUSAL_EPS  = 0.0      # 0 = off; set by --causal-eps
CAUSAL_BINS = 32
# RAR-D (Wu et al. 2023, residual-based adaptive distribution): every RAR_EVERY epochs
# a uniform pool of RAR_POOL points is scored by |residual|, and RAR_KEEP points are
# drawn with p ~ |r|^k / mean(|r|^k) + c (k = 1, c = 1).  Each epoch then uses
# RAR_FRAC of its collocation batch from that set and the rest from the usual sampler,
# so the cost per epoch is unchanged.
RAR_EVERY = 0          # 0 = off; set by --rar-every
RAR_POOL, RAR_KEEP, RAR_FRAC, RAR_K, RAR_C = 60000, 20000, 0.5, 1.0, 1.0


def causal_pde_loss(r2, t):
    """Causally weighted mean of the per-point squared residual r2 (see above).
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


def rar_d_sample(model):
    """Draw RAR_KEEP collocation points from a uniform pool, p ~ |r|^k/mean + c."""
    xs, ys, ts, rs = [], [], [], []
    for _ in range(RAR_POOL // 10000):
        x = (torch.rand(10000, 1, device=device) * (x_max - x_min) + x_min).requires_grad_(True)
        y = (torch.rand(10000, 1, device=device) * (y_max - y_min) + y_min).requires_grad_(True)
        t = (torch.rand(10000, 1, device=device) * (t_max - t_min) + t_min).requires_grad_(True)
        r = pde_loss(model, x, y, t, phase2=True, per_point=True).detach().sqrt().flatten()
        xs.append(x.detach()); ys.append(y.detach()); ts.append(t.detach()); rs.append(r)
    r = torch.cat(rs) ** RAR_K
    p = r / r.mean() + RAR_C
    i = torch.multinomial(p / p.sum(), RAR_KEEP, replacement=True)
    return torch.cat(xs)[i], torch.cat(ys)[i], torch.cat(ts)[i]

# ─────────────────────────────────────────────────────────────────────────────
# 6. Initial Condition Loss
# ─────────────────────────────────────────────────────────────────────────────
def ic_loss(model, x0, y0, t0):
    """IC: CA=CA_ic, CB=CB_ic, M=M_ic everywhere at t=0."""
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
    """Dirichlet BC at x = 0: ambient water outside the plume, plume water on
    it, with CORE2D's linear ramp between the bracketing nodes (plume_fraction)."""
    x_inlet = torch.zeros_like(y_inlet)
    out = model(x_inlet, y_inlet, t_inlet)
    ca, cb = out[:, 0:1], out[:, 1:2]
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
    Five-population stratified sampler targeting identified undersampled regions.
      40% bulk LHS        — global 3D coverage
      15% interface       — y near 1.4/2.6, all (x,t)
      15% downstream      — x > 5 dm (dissolution front undersampled)
      15% late-time       — t > 80d  (slow mineral ODE convergence)
      15% early-time      — t < 20d  (fast plume arrival transient)
    """
    n_bulk  = int(0.40 * n)
    n_iface = int(0.15 * n)
    n_down  = int(0.15 * n)
    n_late  = int(0.15 * n)
    n_early = n - n_bulk - n_iface - n_down - n_late

    # 1. Bulk LHS
    sampler = qmc.LatinHypercube(d=3)
    lhs     = sampler.random(n_bulk)
    lhs_sc  = qmc.scale(lhs, [x_min, y_min, t_min], [x_max, y_max, t_max])
    x_b = torch.tensor(lhs_sc[:, 0:1], dtype=torch.float32)
    y_b = torch.tensor(lhs_sc[:, 1:2], dtype=torch.float32)
    t_b = torch.tensor(lhs_sc[:, 2:3], dtype=torch.float32)

    # 2. Interface clustering
    y_if = np.concatenate([
        np.random.normal(y_lo, 0.02, (n_iface // 2, 1)),
        np.random.normal(y_hi, 0.02, (n_iface - n_iface // 2, 1))
    ]).clip(y_min, y_max)
    x_if = torch.rand(n_iface, 1) * x_max
    y_if = torch.tensor(y_if, dtype=torch.float32)
    t_if = torch.rand(n_iface, 1) * t_max

    # 3. Near-inlet (x<2) AND downstream (x>5) — split 50/50
    #    Near-inlet: species PDE must be accurate where CB gradient is steep
    #    Downstream: dissolution front propagation
    n_near = n_down // 2; n_far = n_down - n_near
    x_d = torch.cat([torch.rand(n_near,1)*2.0,
                      5.0 + torch.rand(n_far,1)*(x_max-5.0)])
    y_d = torch.rand(n_down, 1) * y_max
    t_d = torch.rand(n_down, 1) * t_max

    # 4. Late-time t > 80d (slow mineral ODE steady-state)
    x_l = torch.rand(n_late, 1) * x_max
    y_l = torch.rand(n_late, 1) * y_max
    t_l = 80.0 + torch.rand(n_late, 1) * (t_max - 80.0)

    # 5. Early-time t < 20d (fast plume arrival transient)
    x_e = torch.rand(n_early, 1) * x_max
    y_e = torch.rand(n_early, 1) * y_max
    t_e = torch.rand(n_early, 1) * 20.0

    x = torch.cat([x_b, x_if, x_d, x_l, x_e]).to(device).requires_grad_(True)
    y = torch.cat([y_b, y_if, y_d, y_l, y_e]).to(device).requires_grad_(True)
    t = torch.cat([t_b, t_if, t_d, t_l, t_e]).to(device).requires_grad_(True)
    return x, y, t
def build_ic(n=40000):
    """IC points: random (x,y) at t=0."""
    x = torch.rand(n, 1) * x_max
    y = torch.rand(n, 1) * y_max
    t = torch.zeros(n, 1)
    return x.to(device), y.to(device), t.to(device)


def build_bc_inlet(n=30000):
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


def build_bc_outflow(n=15000):
    """Outflow BC: x=Lx, random (y,t)."""
    y = torch.rand(n, 1) * y_max
    t = torch.rand(n, 1) * t_max
    return y.to(device), t.to(device)


def build_bc_walls(n=15000):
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
def train(n_epochs=80000,
          lr=1e-3,
          model_dir='./models_2d_case1',
          init_ckpt=None,
          lbfgs_iters=0):
    """
    Mini-batch training — best-performing 2D configuration.

    Static tensors + L-BFGS caused regression: C_A spatial collapse and
    C_B over-depletion. This is because in 2D:
    - The 3-band inlet BC (step function in y) is not well-served by static
      tensors: L-BFGS finds degenerate minima with high BC weight.
    - 1000x mineral weight + L-BFGS collapses dm/dt to zero.
    Mini-batch avoids these degenerate local minima.

    Best weights (from extensive tuning):
      PDE: 100x for all terms (species + mineral)
      Monotonicity: 10x (suppress dissolution; precipitation-only system)
      Inlet BC: 3x (enough to enforce, not so much CB bleeds into interior)
    """
    os.makedirs(model_dir, exist_ok=True)
    model = PINN2D(n_hidden=5, width=192).to(device)
    if init_ckpt:      # continue training a saved model (2026-12-15)
        sd = torch.load(init_ckpt, weights_only=True, map_location=device)
        sd = {k.replace('_orig_mod.', ''): v for k, v in sd.items()}
        model.load_state_dict(sd)          # strict
        print(f"Initialised from {init_ckpt}")

    try:
        model = torch.compile(model, backend='eager')
        print("torch.compile(eager) enabled")
    except Exception as e:
        print(f"torch.compile skipped: {e}")

    rar = {}            # RAR-D set: {'x','y','t'} once built
    causal_wmin = [1.0]

    def total_loss(phase2):
        n_col = 6000
        if rar:
            n_ad = int(RAR_FRAC * n_col)
            x_col, y_col, t_col = build_collocation(n=n_col - n_ad)
            j = torch.randint(0, rar['x'].shape[0], (n_ad,), device=device)
            x_col = torch.cat([x_col, rar['x'][j].clone().requires_grad_(True)])
            y_col = torch.cat([y_col, rar['y'][j].clone().requires_grad_(True)])
            t_col = torch.cat([t_col, rar['t'][j].clone().requires_grad_(True)])
        else:
            x_col, y_col, t_col = build_collocation(n=n_col)
        x_ic,  y_ic,  t_ic  = build_ic(n=2000)
        y_in,  t_in          = build_bc_inlet(n=2000)
        y_out, t_out         = build_bc_outflow(n=1000)
        x_wall, t_wall, y_wall_vals = build_bc_walls(n=1000)
        if CAUSAL_EPS > 0:
            L_pde, causal_wmin[0] = causal_pde_loss(
                pde_loss(model, x_col, y_col, t_col, phase2=phase2, per_point=True), t_col)
        else:
            L_pde = pde_loss(model, x_col, y_col, t_col, phase2=phase2)
        L_ic    = ic_loss(model, x_ic, y_ic, t_ic)
        L_bc_in = bc_inlet_loss(model, y_in, t_in)
        L_bc    = (3.0 * L_bc_in +
                   bc_outflow_loss(model, y_out, t_out) +
                   bc_wall_loss(model, x_wall, t_wall, y_wall_vals))
        return L_pde + L_ic + L_bc, L_pde, L_ic, L_bc

    def run_phase(n_epochs, lr, phase2, label, save_path):
        if n_epochs <= 0:            # e.g. --epochs-p1 0: no conservative warm start
            torch.save(model.state_dict(), save_path)
            print(f"  {label} skipped (0 epochs)")
            return
        opt   = torch.optim.Adam(model.parameters(), lr=lr)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(
                    opt, T_max=n_epochs, eta_min=lr*0.01)
        if init_ckpt:
            # Continuing a trained model: a fresh Adam takes ~lr-sized steps on every
            # weight before its moment estimates settle, which raised the 80k model's
            # PDE loss ~700x in 3 steps (2026-12-15).  Warm up linearly from 1 % of lr.
            warm = min(2000, max(1, n_epochs // 10))
            sched = torch.optim.lr_scheduler.SequentialLR(opt, [
                torch.optim.lr_scheduler.LinearLR(opt, start_factor=0.01, total_iters=warm),
                torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, n_epochs - warm), eta_min=lr*0.01)],
                milestones=[warm])
            print(f"  warm-up: lr rises from {lr*0.01:.1e} to {lr:.1e} over {warm} epochs, then cosine")
        t0 = time.perf_counter()

        for ep in range(1, n_epochs+1):
            if RAR_EVERY and (ep == 1 or ep % RAR_EVERY == 0) and (init_ckpt or ep > RAR_EVERY // 2):
                x_r, y_r, t_r = rar_d_sample(model)
                rar.update(x=x_r, y=y_r, t=t_r)
                if ep % (10 * RAR_EVERY) == 0 or len(rar) and ep <= RAR_EVERY:
                    print(f"  RAR-D refresh at ep {ep}: share of points with t < 20 d = "
                          f"{float((t_r < 20).float().mean()):.1%}, x < 2 dm = {float((x_r < 2).float().mean()):.1%}")
            opt.zero_grad(set_to_none=True)
            loss, lp, li, lb = total_loss(phase2)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step(); sched.step()

            if ep % 1000 == 0:
                elapsed = time.perf_counter() - t0
                rate = ep / elapsed
                eta = (n_epochs - ep) / rate
                print(f"  {label} ep{ep:6d}/{n_epochs} | "
                      f"loss={loss.item():.3e}  pde={lp.item():.3e}  "
                      f"ic={li.item():.3e}  bc={lb.item():.3e} | "
                      f"{rate:.1f} ep/s  ETA {eta/60:.1f} min"
                      + (f" | causal w_min={causal_wmin[0]:.2f}" if CAUSAL_EPS > 0 else ""))

        elapsed = time.perf_counter() - t0
        print(f"  {label} Adam done in {elapsed/60:.1f} min  "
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

    # Optional L-BFGS polish on one fixed batch (2026-12-15).  The old docstring above
    # reports that L-BFGS on static tensors regressed in 2-D, but that was with the
    # unscaled loss; the result goes to a SEPARATE file so the Adam model is kept and
    # both can be scored.  If L-BFGS makes the fixed-batch loss worse or NaN, the Adam
    # weights are restored.
    if lbfgs_iters > 0:
        print(f"\nL-BFGS polish: {lbfgs_iters} iterations on a fixed batch")
        torch.manual_seed(1234)
        x_c, y_c, t_c = build_collocation(n=16000)
        x_i, y_i, t_i = build_ic(n=4000)
        y_n, t_n = build_bc_inlet(n=4000)
        y_o, t_o = build_bc_outflow(n=2000)
        x_w, t_w, y_w = build_bc_walls(n=2000)
        def fixed_loss():
            return (pde_loss(model, x_c, y_c, t_c, phase2=True) + ic_loss(model, x_i, y_i, t_i)
                    + 3.0 * bc_inlet_loss(model, y_n, t_n) + bc_outflow_loss(model, y_o, t_o)
                    + bc_wall_loss(model, x_w, t_w, y_w))
        before = fixed_loss().item()
        adam_state = {k: v.clone() for k, v in model.state_dict().items()}
        lbfgs = torch.optim.LBFGS(model.parameters(), lr=1.0, max_iter=lbfgs_iters,
                                  history_size=50, line_search_fn='strong_wolfe')
        def closure():
            lbfgs.zero_grad(); loss = fixed_loss(); loss.backward(); return loss
        t0 = time.perf_counter()
        lbfgs.step(closure)
        after = fixed_loss().item()
        print(f"  fixed-batch loss {before:.3e} -> {after:.3e}  ({(time.perf_counter()-t0)/60:.1f} min)")
        if not (after < before):          # also catches NaN
            model.load_state_dict(adam_state)
            print("  L-BFGS did not improve the loss: Adam weights restored")
        torch.save(model.state_dict(), os.path.join(model_dir, 'phase2_lbfgs_model.pth'))
        print(f"  Saved -> {os.path.join(model_dir, 'phase2_lbfgs_model.pth')}")

    return model

# ─────────────────────────────────────────────────────────────────────────────
# 10. CORE2D file parsers
# ─────────────────────────────────────────────────────────────────────────────

def parse_outspt(path):
    """
    Parse OUTspt.out — breakthrough curves at fixed nodes over time.
    Returns DataFrame with columns: node, x, y, time, A+, B-, C
    Node coordinates come directly from the file (do NOT assume y values).
    """
    import pandas as pd
    rows = []
    with open(path, 'rb') as f:
        raw = f.read()
    for line in raw.decode('latin1').splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = line.split()
        if len(p) >= 8:
            try:
                rows.append({
                    'node': int(p[0]),
                    'x':    float(p[1]),
                    'y':    float(p[2]),
                    'time': float(p[4]),
                    'A+':   float(p[5]),
                    'B-':   float(p[6]),
                    'C':    float(p[7]),
                })
            except ValueError:
                pass
    return pd.DataFrame(rows)


def parse_outspx(path):
    """
    Parse OUTspx.out — full 2D spatial field of A+, B- at every saved time.
    Returns DataFrame with columns: node, x, y, time, A+, B-
    """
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
                    rows.append({
                        'node': int(p[0]),
                        'x':    float(p[1]),
                        'y':    float(p[2]),
                        'time': t_val,
                        'A+':   float(p[4]),
                        'B-':   float(p[5]),
                    })
                except ValueError:
                    pass
    return pd.DataFrame(rows)


def parse_outmix(path):
    """
    Parse OUTmix.out — cumulative mineral dissolution/precipitation vs space.
    Returns DataFrame with columns: node, x, y, time, dM
    dM is negative for dissolution (mineral consumed), positive for precipitation.
    """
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
            if len(p) >= 5:
                try:
                    rows.append({
                        'node': int(p[0]),
                        'x':    float(p[1]),
                        'y':    float(p[2]),
                        'time': t_val,
                        'dM':   float(p[4]),
                    })
                except ValueError:
                    pass
    return pd.DataFrame(rows)


# ─────────────────────────────────────────────────────────────────────────────
# 11. Prediction & Plotting
# ─────────────────────────────────────────────────────────────────────────────
def load_model(model_dir='./models_2d_case1', phase='phase2'):
    sd = torch.load(os.path.join(model_dir, f'{phase}_model.pth'),
                    weights_only=True, map_location=device)
    sd = {k.replace('_orig_mod.', ''): v for k, v in sd.items()}
    m = PINN2D.from_state_dict(sd).to(device)
    m.load_state_dict(sd); m.eval()   # strict: a mismatch must fail, not load nothing
    return m


@torch.no_grad()
def plot_2d_snapshots(model_dir='./models_2d_case1',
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

        out = model(xf, yf, tf).cpu().numpy()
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

    fig.suptitle('Case 1 (2D): AB(s)->A+B  k=0.001 d⁻¹', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_snapshots.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_snapshots.png")


@torch.no_grad()
def plot_breakthrough(model_dir='./models_2d_case1',
                      outspt=None, outmix=None,
                      save_prefix='./case1_2d'):
    """
    Breakthrough curves vs time at the exact (x,y) of each CORE2D node.

    Parses OUTspt.out (A+, B- vs time) and OUTmix.out (dM vs space/time).
    Node coordinates are read directly from the files — not assumed:
      Node 211: x=2.0, y=0.0  (bottom wall, outer band)
      Node 421: x=4.0, y=0.0  (bottom wall, outer band)
      Node 741: x=7.0, y=1.0  (outer band)
    PINN is queried at these exact (x, y) coordinates for a fair comparison.

    dM from CORE2D: OUTmix.out gives cumulative dissolution/precipitation at
    each node. We pick the same (x,y) nodes as OUTspt for consistency.
    """
    model = load_model(model_dir)
    t_arr = np.linspace(0, t_max, 500)

    # ── Load CORE2D files ────────────────────────────────────────────────────
    has_ref = False
    df_spt = df_mix_all = None
    if outspt and outmix:
        try:
            df_spt     = parse_outspt(outspt)
            df_mix_all = parse_outmix(outmix)
            has_ref    = True
            # Read node coordinates directly from the file
            nodes_info = df_spt[['node','x','y']].drop_duplicates().set_index('node')
            print(f"  CORE2D nodes loaded: {nodes_info.to_dict('index')}")
        except Exception as e:
            print(f"  CORE2D files not loaded: {e}")

    # Observation points: read from spt if available, else use defaults
    if has_ref:
        obs_points = [
            (int(nid),
             float(nodes_info.loc[nid,'x']),
             float(nodes_info.loc[nid,'y']))
            for nid in sorted(df_spt['node'].unique())
        ]
    else:
        # Fallback defaults — nodes 221/431/746 at plume centre y=2.0
        obs_points = [(221, 2.0, 2.0), (431, 4.0, 2.0), (746, 7.0, 2.0)]

    colors = ['#1b9e77', '#d95f02', '#7570b3']

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    titles = ['C_A (A+)', 'C_B (B-)', 'dM (mineral)']

    for ax, (var, ylabel) in zip(axes, [
            ('A+', 'C_A (mol/L)'),
            ('B-', 'C_B (mol/L)'),
            ('dM', 'dM (mol/L)')]):

        for (node_id, x0, y0), col in zip(obs_points, colors):
            lbl = f'x={x0:.0f}, y={y0:.0f}'

            # ── PINN prediction at this exact (x, y) ─────────────────────
            xf = torch.full((500, 1), x0, dtype=torch.float32, device=device)
            yf = torch.full((500, 1), y0, dtype=torch.float32, device=device)
            tf = torch.tensor(t_arr[:, None], dtype=torch.float32, device=device)
            out = model(xf, yf, tf).cpu().numpy()
            ca, cb, m_pred = out[:, 0], out[:, 1], out[:, 2]

            if var == 'A+':
                pinn_vals = ca
            elif var == 'B-':
                pinn_vals = cb
            else:
                pinn_vals = m_pred - M_ic

            ax.plot(t_arr, pinn_vals, color=col, lw=2,
                    marker='o', markersize=2, markevery=50,
                    label=f'PINN {lbl}')

            # ── CORE2D reference ──────────────────────────────────────────
            if has_ref:
                if var in ('A+', 'B-'):
                    df_n = df_spt[df_spt['node'] == node_id][['time', var]]
                    ax.plot(df_n['time'], df_n[var], '--', color=col, lw=2,
                            label=f'CORE2D node {node_id} {lbl}')
                else:
                    # dM: find the closest node in OUTmix by (x,y)
                    sample = df_mix_all[
                        df_mix_all['x'].between(x0 - 0.15, x0 + 0.15) &
                        df_mix_all['y'].between(y0 - 0.15, y0 + 0.15)
                    ].groupby('time')['dM'].mean().reset_index()
                    ax.plot(sample['time'], sample['dM'], '--', color=col, lw=2,
                            label=f'CORE2D node {node_id} {lbl}')

        ax.set_xlabel('Time (days)'); ax.set_ylabel(ylabel)
        ax.set_title(ylabel)
        ax.set_xlim(0, t_max); ax.legend(fontsize=7); ax.grid(True, alpha=0.3)

    fig.suptitle(
        'Case 1 (2D): PINN vs CORE2D\n'
        'Nodes 221/431/746 — coordinates read from OUTspt.out (see legend)',
        fontsize=10, fontweight='bold')
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_breakthrough.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_breakthrough.png")


@torch.no_grad()
def plot_transverse_profile(model_dir='./models_2d_case1',
                             outspx=None,
                             save_prefix='./case1_2d'):
    """
    Transverse (y) profiles of CA, CB, dM at x=5 dm for several times.
    Compares PINN to CORE2D OUTspx.out + OUTmix.out profiles at the same x.
    """
    model  = load_model(model_dir)
    ys     = np.linspace(y_min, y_max, 200)
    x0     = 5.0
    t_vals = [10.0, 30.0, 100.0, 200.0, 300.0]
    cmap   = plt.cm.viridis(np.linspace(0, 1, len(t_vals)))

    # Load CORE2D spatial data if available
    has_ref = False
    if outspx:
        try:
            df_spx = parse_outspx(outspx)
            has_ref = True
        except Exception as e:
            print(f"  OUTspx not loaded: {e}")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=False)

    for t_val, col in zip(t_vals, cmap):
        # PINN
        xf = torch.full((200, 1), x0,  dtype=torch.float32, device=device)
        yf = torch.tensor(ys[:, None], dtype=torch.float32, device=device)
        tf = torch.full((200, 1), t_val, dtype=torch.float32, device=device)
        out = model(xf, yf, tf).cpu().numpy()
        ca, cb = out[:, 0], out[:, 1]

        axes[0].plot(ys, ca, color=col, lw=2,  label=f't={t_val:.0f}d')
        axes[1].plot(ys, cb, color=col, lw=2)

        # CORE2D overlay (dashed, same color)
        if has_ref:
            t_close = df_spx['time'].unique()
            t_match = t_close[np.argmin(np.abs(t_close - t_val))]
            row = df_spx[
                (df_spx['time'] == t_match) &
                df_spx['x'].between(x0 - 0.15, x0 + 0.15)
            ].sort_values('y')
            if len(row):
                axes[0].plot(row['y'], row['A+'], color=col, lw=1.5, ls='--')
                axes[1].plot(row['y'], row['B-'], color=col, lw=1.5, ls='--')

    for ax, lbl in zip(axes, ['C_A', 'C_B']):
        ax.axvline(y_lo, color='k', lw=0.8, ls='--', alpha=0.5)
        ax.axvline(y_hi, color='k', lw=0.8, ls='--', alpha=0.5)
        ax.set_xlabel('y [dm]'); ax.set_ylabel(lbl)
        ax.set_title(f'{lbl} at x={x0} dm')
        ax.grid(True, alpha=0.3)

    # Custom legend: solid=PINN, dashed=CORE2D, colors=times
    from matplotlib.lines import Line2D
    time_handles = [Line2D([0],[0], color=c, lw=2, label=f't={t:.0f}d')
                    for t, c in zip(t_vals, cmap)]
    style_handles = [Line2D([0],[0], color='k', lw=2, ls='-',  label='PINN'),
                     Line2D([0],[0], color='k', lw=2, ls='--', label='CORE2D')]
    axes[0].legend(handles=time_handles + style_handles, fontsize=7,
                   loc='upper right', ncol=2)

    fig.suptitle(f'Case 1 (2D): transverse profiles at x={x0} dm  '
                 f'(solid=PINN, dashed=CORE2D)', fontsize=10)
    fig.tight_layout()
    fig.savefig(f'{save_prefix}_transverse.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_prefix}_transverse.png")


@torch.no_grad()
def plot_spatial_comparison(model_dir='./models_2d_case1',
                             outspx=None, outmix=None,
                             t_compare=150.0,
                             save_prefix='./case1_2d'):
    """
    Side-by-side 2D spatial maps: PINN vs CORE2D at a chosen time.
    Uses OUTspx.out for A+/B- and OUTmix.out for dM.
    """
    model = load_model(model_dir)

    # PINN on fine grid
    nx, ny = 51, 21          # match CORE2D grid spacing (0.2 dm)
    xs = np.linspace(x_min, x_max, nx)
    ys = np.linspace(y_min, y_max, ny)
    XX, YY = np.meshgrid(xs, ys)
    xf = torch.tensor(XX.ravel()[:, None], dtype=torch.float32, device=device)
    yf = torch.tensor(YY.ravel()[:, None], dtype=torch.float32, device=device)
    tf = torch.full_like(xf, t_compare)
    out = model(xf, yf, tf).cpu().numpy()
    CA_pinn = out[:, 0].reshape(ny, nx)
    CB_pinn = out[:, 1].reshape(ny, nx)
    dM_pinn = (out[:, 2] - M_ic).reshape(ny, nx)

    # CORE2D on its native grid
    has_ref = False
    if outspx and outmix:
        try:
            df_spx = parse_outspx(outspx)
            df_mix = parse_outmix(outmix)
            t_avail = df_spx['time'].unique()
            t_use   = t_avail[np.argmin(np.abs(t_avail - t_compare))]
            slab_spx = df_spx[df_spx['time'] == t_use].copy()
            slab_mix = df_mix[df_mix['time'] == t_use].copy()
            xs_c = np.sort(slab_spx['x'].unique())
            ys_c = np.sort(slab_spx['y'].unique())
            XX_c, YY_c = np.meshgrid(xs_c, ys_c)
            pivot_ca = slab_spx.pivot_table(index='y', columns='x', values='A+').values
            pivot_cb = slab_spx.pivot_table(index='y', columns='x', values='B-').values
            pivot_dm = slab_mix.pivot_table(index='y', columns='x', values='dM').values
            has_ref  = True
        except Exception as e:
            print(f"  Spatial CORE2D not loaded: {e}")

    nrows = 2 if has_ref else 1
    fig, axes = plt.subplots(nrows, 3, figsize=(15, 4 * nrows))
    if nrows == 1:
        axes = axes[np.newaxis, :]

    row_labels = ['PINN', 'CORE2D'] if has_ref else ['PINN']
    pinn_fields = [(CA_pinn, XX, YY), (CB_pinn, XX, YY), (dM_pinn, XX, YY)]
    if has_ref:
        ref_fields = [(pivot_ca, XX_c, YY_c), (pivot_cb, XX_c, YY_c),
                      (pivot_dm, XX_c, YY_c)]
    cmaps  = ['Reds', 'Blues', 'RdBu']
    titles = [f'C_A  t={t_compare:.0f}d', f'C_B  t={t_compare:.0f}d',
              f'dM   t={t_compare:.0f}d']

    for row_i, (row_lbl, row_fields) in enumerate(
            zip(row_labels,
                [pinn_fields, ref_fields] if has_ref else [pinn_fields])):
        for col_i, (Z, Xg, Yg) in enumerate(row_fields):
            ax  = axes[row_i, col_i]
            im  = ax.contourf(Xg, Yg, Z, levels=30, cmap=cmaps[col_i])
            fig.colorbar(im, ax=ax)
            ax.axhline(y_lo, color='k', lw=0.7, ls='--')
            ax.axhline(y_hi, color='k', lw=0.7, ls='--')
            ax.set_xlabel('x [dm]'); ax.set_ylabel('y [dm]')
            ax.set_title(f'{row_lbl}: {titles[col_i]}', fontsize=9)

    fig.suptitle(f'Case 1 (2D): spatial comparison at t={t_compare:.0f} d', fontsize=11)
    fig.tight_layout()
    fname = f'{save_prefix}_spatial_compare_t{int(t_compare)}.png'
    fig.savefig(fname, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {fname}")


# ─────────────────────────────────────────────────────────────────────────────
# 12. Main
# ─────────────────────────────────────────────────────────────────────────────
if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description="2-D kinetic Case 1 PINN (inputs read from a CORE2D deck)")
    ap.add_argument('--deck', default=None,
                    help="harmonized run name (e.g. K1_k1e-2 for the Da = 1 sweep) or a deck folder")
    ap.add_argument('--epochs', type=int, default=80000, help='training epochs (single phase: full reactive system)')
    ap.add_argument('--lr', type=float, default=1e-3, help='Adam learning rate (cosine-annealed to 1%%)')
    ap.add_argument('--causal-eps', type=float, default=0.0,
                    help='causal weighting tolerance (Wang et al. 2022), e.g. 1.0; 0 = off')
    ap.add_argument('--rar-every', type=int, default=0,
                    help='RAR-D: re-draw half of the collocation points from the residual every N epochs (e.g. 2000); 0 = off')
    ap.add_argument('--init-ckpt', default=None, help='continue training from this checkpoint')
    ap.add_argument('--lbfgs-iters', type=int, default=0,
                    help='L-BFGS polish after Adam, saved as phase2_lbfgs_model.pth (e.g. 500); 0 = none')
    ap.add_argument('--fourier-y', type=int, default=0,
                    help='add cos(k*pi*y/y_max), k = 1..K, as network inputs (e.g. 24); 0 = off')
    ap.add_argument('--fourier-x', type=int, default=0,
                    help='add sin/cos(k*pi*x/Lx), k = 1..K, as network inputs (e.g. 12); 0 = off')
    ap.add_argument('--log-time-tau', type=float, default=0.0,
                    help='add log(1+t/tau)/log(1+T/tau) as a network input, tau in days (e.g. 1); 0 = off')
    ap.add_argument('--inlet-ramp', type=float, default=0.0,
                    help='inlet switches from the initial to the inflow water linearly over this many days (e.g. 1); 0 = instant')
    ap.add_argument('--exact-baseline', action='store_true',
                    help='aqueous outputs = exact transport of the plume water + learned correction (needs --inlet-ramp 0)')
    ap.add_argument('--tie-correction', action='store_true',
                    help='with --exact-baseline: one correction for A+ and B- (A - B conservative, exact)')
    ap.add_argument('--corr-scale', type=float, default=0.05,
                    help='with --exact-baseline: output scale of the correction [mol/L]')
    ap.add_argument('--hard-inlet-lambda', type=float, default=0.0,
                    help='hard inlet BC length scale [dm], e.g. 0.5; 0 = soft inlet loss')
    ap.add_argument('--hard-ic-tau', type=float, default=0.0,
                    help='hard initial condition with time scale tau [d] (e.g. 0.5); default 0 = soft IC loss (hard IC scored worse, 2026-12-14)')
    ap.add_argument('--model-dir', default='./models_2d_case1')
    ap.add_argument('--save-prefix', default='./case1_2d')
    ap.add_argument('--seed', type=int, default=42,
                    help='random seed for weights and sampling (default 42 = the module-level seed)')
    args = ap.parse_args()
    if args.seed != 42:   # 42 is already set at import; reseed only for other seeds so seed-42 runs are unchanged
        torch.manual_seed(args.seed)
        np.random.seed(args.seed)
    print(f"Seed: {args.seed}")
    HARD_IC_TAU = args.hard_ic_tau
    HARD_INLET_LAMBDA = args.hard_inlet_lambda
    INLET_RAMP = args.inlet_ramp
    EXACT_BASELINE, TIE_CORRECTION, CORR_SCALE = args.exact_baseline, args.tie_correction, args.corr_scale
    if TIE_CORRECTION and not EXACT_BASELINE:
        ap.error('--tie-correction needs --exact-baseline')
    if EXACT_BASELINE and (INLET_RAMP > 0 or args.hard_ic_tau > 0 or args.hard_inlet_lambda > 0):
        ap.error('--exact-baseline switches the inlet instantly; use --inlet-ramp 0 and soft IC / inlet')
    FOURIER_Y = args.fourier_y
    FOURIER_X = args.fourier_x
    LOG_TIME_TAU = args.log_time_tau
    CAUSAL_EPS = args.causal_eps
    RAR_EVERY = args.rar_every
    if args.deck:
        d = Path(args.deck)
        load_inputs(d if d.is_dir() else HARMONIZED_DIR / args.deck)

    print("=" * 65)
    print("Case 1 — 2D PINN  (kinetic mineral dissolution)")
    print(f"  Domain : x=[0,{x_max}] dm, y=[0,{y_max}] dm, t=[0,{t_max}] days")
    print(f"  Plume  : y in [{y_lo},{y_hi}] dm  CA={CA_plume}, CB={CB_plume}")
    print(f"  Outer  : CA={CA_outer}, CB={CB_outer}  (= IC everywhere)")
    print(f"  Keq={keq}  k_react={k_react}  Vx={Vx}  Dxx={Dxx}  Dyy={Dyy}")
    print(f"  Extras : causal eps = {CAUSAL_EPS}" if CAUSAL_EPS > 0 else "  Extras : causal weighting off", end="")
    print(f"; RAR-D every {RAR_EVERY} epochs" if RAR_EVERY else "; RAR-D off")
    print(f"  Inputs : x, y, t" + (f" + cos(k*pi*y/{y_max}), k = 1..{FOURIER_Y}" if FOURIER_Y else "")
          + (f" + sin/cos(k*pi*x/{x_max}), k = 1..{FOURIER_X}" if FOURIER_X else "")
          + (f" + log(1+t/{LOG_TIME_TAU:g})" if LOG_TIME_TAU > 0 else ""))
    print("  Output : " + (f"exact transport baseline + correction (scale {CORR_SCALE}"
                           + (", tied A/B)" if TIE_CORRECTION else ")") if EXACT_BASELINE else "softplus(network)"))
    print(f"  Inlet  : " + (f"linear ramp from the initial water over {INLET_RAMP} d" if INLET_RAMP > 0 else "instant switch at t = 0"))
    print(f"  Inlet BC: " + (f"hard, lambda = {HARD_INLET_LAMBDA} dm" if HARD_INLET_LAMBDA > 0 else "soft (loss term)"))
    print(f"  IC     : " + (f"hard, tau = {HARD_IC_TAU} d" if HARD_IC_TAU > 0 else "soft (loss term)"))
    print("=" * 65)

    t_start = time.perf_counter()
    model_dir   = args.model_dir
    save_prefix = args.save_prefix

    # ── CORE2D output of the same deck the inputs were read from ────────────
    core2d_spt = f'{CORE2D_DIR}/OUTspt.out'   # breakthrough curves (nodes 221/431/746)
    core2d_spx = f'{CORE2D_DIR}/OUTspx.out'   # full 2D spatial field
    core2d_mix = f'{CORE2D_DIR}/OUTmix.out'   # cumulative mineral change

    model = train(
        n_epochs    = args.epochs,
        lr          = args.lr,
        model_dir   = model_dir,
        init_ckpt   = args.init_ckpt,
        lbfgs_iters = args.lbfgs_iters,
    )

    print(f"\nTotal training time: {(time.perf_counter()-t_start)/60:.1f} min")

    plot_2d_snapshots(model_dir=model_dir, save_prefix=save_prefix)

    plot_breakthrough(model_dir=model_dir,
                      outspt=core2d_spt,
                      outmix=core2d_mix,
                      save_prefix=save_prefix)

    plot_transverse_profile(model_dir=model_dir,
                            outspx=core2d_spx,
                            save_prefix=save_prefix)

    # Spatial side-by-side
    for t_cmp in [50.0, 150.0, 300.0]:
        plot_spatial_comparison(model_dir=model_dir,
                                outspx=core2d_spx,
                                outmix=core2d_mix,
                                t_compare=t_cmp,
                                save_prefix=save_prefix)

    print("\nDone.")

