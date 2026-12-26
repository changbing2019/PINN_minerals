from __future__ import annotations

import argparse
import os
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import qmc


torch.manual_seed(42)
np.random.seed(42)

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# HARMONIZED 2026-12-14: the reference deck is 2Dcases/harmonized/K3_k1e-3, the
# 2-D EQUILIBRIUM Case-3 deck with both minerals switched to kinetic.  All
# waters are at equilibrium for both minerals (Omega_AB = Omega_CB = 1); the
# reaction is driven only by transverse mixing, so AB and CB both PRECIPITATE
# (Omega up to 1.22 / 1.21) and never dissolve.  Equilibrium twin:
# 2Dcases/harmonized/E3_ref (re-run with NWMIN = 2 so it reports CB too).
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
DECK_DIR = HARMONIZED_DIR / 'K3_k1e-3'
_DECK = load_kinetic_deck(DECK_DIR, ['AB', 'CB'])
CORE2D_DIR = str(DECK_DIR)

x_min, x_max = 0.0, _DECK.Lx
y_min, y_max = 0.0, _DECK.Ly
t_min, t_max = 0.0, _DECK.T
Vx, Dxx, Dyy = _DECK.V, _DECK.D_L, _DECK.D_T

keq_ab, k_ab = _DECK.minerals['AB'].K, _DECK.minerals['AB'].k_eff
keq_cb, k_cb = _DECK.minerals['CB'].K, _DECK.minerals['CB'].k_eff
for _m, _want in (('AB', {'A+': 1.0, 'B-': 1.0}), ('CB', {'C+': 1.0, 'B-': 1.0})):
    if _DECK.minerals[_m].stoich != _want:
        raise ValueError(f"{_m} stoichiometry in deck is {_DECK.minerals[_m].stoich}; script assumes {_want}")

# initial water = ambient inflow (boundary water 1); plume = boundary water 2.
# MAB_ic/MCB_ic are only offsets for dM = M - M_ic (0.900 / 0.500 in the deck
# are volume fractions); precipitation-only, so the mineral mask never binds.
CA_ic, CB_ic, CC_ic = (_DECK.initial_water[s] for s in ('A+', 'B-', 'C+'))
MAB_ic, MCB_ic = 0.9, 0.5

y_lo, y_hi = _DECK.plume_band_effective
PLUME_RAMP = _DECK.plume_ramp

CA_outer, CB_outer, CC_outer = (_DECK.boundary_waters[0][s] for s in ('A+', 'B-', 'C+'))
CA_plume, CB_plume, CC_plume = (_DECK.boundary_waters[1][s] for s in ('A+', 'B-', 'C+'))
if (CA_outer, CB_outer, CC_outer) != (CA_ic, CB_ic, CC_ic):
    raise ValueError("ambient inflow differs from the initial water; the IC/BC code assumes they are equal")


# Training options ported from 2-D Case 1 (2026-12-16; see the notes there):
#  INLET_RAMP [d] : inlet switches linearly from the initial to the inflow water over
#                   this time, so IC and inlet BC agree at the x = 0, t = 0 corner.
#  CAUSAL_EPS     : causal weighting (Wang, Sankaran & Perdikaris 2022); the PDE residual
#                   is averaged in CAUSAL_BINS time slices and slice i is weighted
#                   exp(-eps * sum_{k<i} L_k).  0 = off.
#  RESAMPLE       : draw a fresh batch of n_col / n_ic / ... points every epoch, as
#                   Cases 1 and 2 do, instead of one static set.
# Case 1 recipe ("causal, then plain", 7/31 acceptance failures vs 10 baseline), with
# Case 1's batch and inlet weight:
#   --train --skip-lbfgs --resample --n-col 6000 --n-ic 2000 --n-bc-in 2000 --n-bc-out 1000
#   --n-bc-wall 1000 --bc-inlet-w 3 --inlet-ramp 1 --epochs 80000 --causal-eps 1, then the
#   same with --epochs 40000 --lr 2e-4 --causal-eps 0 --init-ckpt <first>/phase2_model.pth
INLET_RAMP = 0.0
# Log-time input (2026-12-21, as in Case 1), 0 = off: the network also sees
# s = log(1 + t/tau) / log(1 + T/tau) scaled to [-1, 1], so the first days (when the x = 2 dm
# nodes respond) are not squeezed into ~1 % of the time input.  Set by --log-time-tau.
LOG_TIME_TAU = 0.0
CAUSAL_EPS = 0.0
CAUSAL_BINS = 32
RESAMPLE = False
# Exact-transport baseline (2026-12-24, as in 2-D Case 1), off by default.  The plume mixing
# fraction a(x, y, t) obeys the linear transport problem exactly (../exact_transport.py), so with
# EXACT_BASELINE the aqueous outputs are  C_i = C_i,ic + a (C_i,plume - C_i,ic) + s N_i,
# the network learns only the reaction-driven correction (s = CORR_SCALE), and the PDE residual
# applies the transport operator to the correction only.  The inlet switches instantly, as in
# CORE2D, so --inlet-ramp must be 0.  TIE_CORRECTION: AB removes A+ and B-, CB removes C+ and
# B-, so A - B + C is conservative; the correction is (s N_AB, s (N_AB + N_CB), s N_CB) and
# A - B + C is then exact.
EXACT_BASELINE = False
TIE_CORRECTION = False
CORR_SCALE = 0.05


class PINN2D(nn.Module):
    def __init__(self, n_hidden: int = 5, width: int = 192, hard_ic_tau: float = 0.0, log_tau=None,
                 exact_baseline=None, tie=None):
        super().__init__()
        exact_baseline = EXACT_BASELINE if exact_baseline is None else bool(exact_baseline)
        tie = TIE_CORRECTION if tie is None else bool(tie)
        log_tau = LOG_TIME_TAU if log_tau is None else float(log_tau)
        self.sts = nn.Sequential(nn.Linear(3 + (1 if log_tau > 0 else 0), width), nn.Tanh())
        self.register_buffer('log_tau', torch.tensor(log_tau))
        self.stc = nn.ModuleList(
            [nn.Sequential(nn.Linear(width, width), nn.Tanh()) for _ in range(n_hidden - 1)]
        )
        self.ste = nn.Linear(width, 5)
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
        self.register_buffer('u_ic', torch.tensor([CA_ic, CB_ic, CC_ic, MAB_ic, MCB_ic], dtype=torch.float32))
        self.register_buffer('hard_ic_tau', torch.tensor(float(hard_ic_tau)))
        # exact-transport baseline (see EXACT_BASELINE); its tables are buffers of self.base
        self.base = None
        if exact_baseline:
            self.base = ExactTransport(Vx, Dxx, Dyy, x_max, y_max, PLUME_RAMP)
            self.register_buffer('base_w', torch.tensor(
                [CA_ic, CB_ic, CC_ic, CA_plume - CA_ic, CB_plume - CB_ic, CC_plume - CC_ic,
                 CORR_SCALE, float(tie)], dtype=torch.float32))
            with torch.no_grad():      # untrained model = exact transport without reaction, M = M_ic
                self.ste.weight.zero_(); self.ste.bias.zero_()
                self.ste.bias[3] = math.log(math.expm1(MAB_ic))
                self.ste.bias[4] = math.log(math.expm1(MCB_ic))

    @classmethod
    def from_state_dict(cls, sd):
        """NOTE (published version, 2026-12-26). The networks of the paper were trained with the command-line options
given in README.md. All physical inputs (domain, velocity, dispersion, waters, K, k, stoichiometry) are read
from the CORE2D deck through analysis/decks.py and checked by analysis/check_consistency.py. Parts of the
header below record the development history and earlier defaults (training phases, loss weights, Da);
where they disagree with the code or README.md, the code and README.md apply.

A model of the size and inputs a saved state_dict was trained with."""
        return cls(n_hidden=1 + len({k.split('.')[1] for k in sd if k.startswith('stc.')}),
                   width=sd['sts.0.weight'].shape[0],
                   log_tau=float(sd['log_tau']) if 'log_tau' in sd else 0.0,
                   exact_baseline='base_w' in sd,
                   tie=bool(sd['base_w'][7]) if 'base_w' in sd else False)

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
        z = self.sts(inp)
        for layer in self.stc:
            z = z + layer(z)
        return self.ste(z)

    def _correction(self, o):
        w = self.base_w
        if w[7] > 0:                    # tied: (s N_AB, s (N_AB + N_CB), s N_CB), A - B + C conservative
            cA, cC = w[6] * o[:, 0:1], w[6] * o[:, 2:3]
            return torch.cat([cA, cA + cC, cC], dim=1)
        return w[6] * o[:, 0:3]

    def _with_baseline(self, o, a):
        w = self.base_w
        corr = self._correction(o)
        return torch.cat([w[0:3] + a * w[3:6] + corr, F.softplus(o[:, 3:5])], dim=1)

    def parts(self, x, y, t):
        """(full output, aqueous correction) with the baseline evaluated without a graph: the
        baseline solves the transport PDE exactly, so pde_loss differentiates the correction only."""
        with torch.no_grad():
            a = self.base(x, y, t)
        o = self._raw(x, y, t)
        return self._with_baseline(o, a), self._correction(o)

    def forward(self, x: torch.Tensor, y: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
        o = self._raw(x, y, t)
        if self.base is not None:
            return self._with_baseline(o, self.base(x, y, t))
        u = F.softplus(o)
        if self.hard_ic_tau > 0:
            g = 1.0 - torch.exp(-t / self.hard_ic_tau)
            u = (1.0 - g) * self.u_ic + g * u
        return u


def grad(u: torch.Tensor, v: torch.Tensor) -> torch.Tensor:
    return torch.autograd.grad(u.sum(), v, create_graph=True, retain_graph=True)[0]


def reaction_rates(
    ca: torch.Tensor,
    cb: torch.Tensor,
    cc: torch.Tensor,
    mab: torch.Tensor,
    mcb: torch.Tensor,
    k_ab_eff: float,
    k_cb_eff: float,
) -> tuple[torch.Tensor, torch.Tensor]:
    r_ab = k_ab_eff * ((ca * cb / keq_ab) - 1.0)
    r_cb = k_cb_eff * ((cc * cb / keq_cb) - 1.0)
    mask_ab = (~((r_ab < 0) & (mab < 1e-4))).float()
    mask_cb = (~((r_cb < 0) & (mcb < 1e-4))).float()
    return r_ab * mask_ab, r_cb * mask_cb


def pde_loss(
    model: PINN2D,
    x: torch.Tensor,
    y: torch.Tensor,
    t: torch.Tensor,
    phase2: bool,
    phase2_cb_w: float,
    phase2_cc_w: float,
    phase2_mcb_w: float,
    k_ab_eff: float,
    k_cb_eff: float,
    mono_ab_pos_w: float,
    mono_cb_pos_w: float,
    mono_cb_neg_w: float,
    mono_ab_neg_w: float = 0.0,
    per_point: bool = False,
) -> tuple[torch.Tensor, torch.Tensor]:
    # per_point: return per-point terms (their means are the usual loss), for causal weighting
    red = (lambda v: v) if per_point else (lambda v: v.mean())
    net = getattr(model, '_orig_mod', model)
    if getattr(net, 'base', None) is not None:
        # exact baseline: transport operator on the correction only (the baseline's is 0)
        out, corr = net.parts(x, y, t)
        ta, tb, tc = corr[:, 0:1], corr[:, 1:2], corr[:, 2:3]
    else:
        out = model(x, y, t)
        ta, tb, tc = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    ca, cb, cc = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    mab, mcb = out[:, 3:4], out[:, 4:5]

    dca_dt = grad(ta, t)
    dcb_dt = grad(tb, t)
    dcc_dt = grad(tc, t)

    dca_dx = grad(ta, x)
    dcb_dx = grad(tb, x)
    dcc_dx = grad(tc, x)
    dca_dy = grad(ta, y)
    dcb_dy = grad(tb, y)
    dcc_dy = grad(tc, y)

    dca_dxx = grad(dca_dx, x)
    dcb_dxx = grad(dcb_dx, x)
    dcc_dxx = grad(dcc_dx, x)
    dca_dyy = grad(dca_dy, y)
    dcb_dyy = grad(dcb_dy, y)
    dcc_dyy = grad(dcc_dy, y)

    dmab_dt = grad(mab, t)
    dmcb_dt = grad(mcb, t)

    res_ca = dca_dt + Vx * dca_dx - Dxx * dca_dxx - Dyy * dca_dyy
    res_cb = dcb_dt + Vx * dcb_dx - Dxx * dcb_dxx - Dyy * dcb_dyy
    res_cc = dcc_dt + Vx * dcc_dx - Dxx * dcc_dxx - Dyy * dcc_dyy

    if not phase2:
        # NONDIMENSIONAL RESIDUAL (2026-12-14).  The solute residuals are in mol/L/day
        # and were ~1e-3 when the PDE was not satisfied at all (residual = 99 % of the
        # largest term in the 1-D 5k K1 check), so next to the IC/BC errors (mol/L) the
        # optimiser could ignore them.  Multiplying by the time scale t_max puts them in
        # mol/L, like the IC/BC errors and the mineral residual / k.
        species = red((t_max * res_ca) ** 2 + (t_max * res_cb) ** 2 + (t_max * res_cc) ** 2)
        # same 1/k^2 scale as phase 2, so pde_mineral_w means the same in both phases
        minerals = red(dmab_dt ** 2 / k_ab_eff ** 2 + dmcb_dt ** 2 / k_cb_eff ** 2)
        return species, minerals

    r_ab, r_cb = reaction_rates(ca, cb, cc, mab, mcb, k_ab_eff=k_ab_eff, k_cb_eff=k_cb_eff)
    res_ca = res_ca + r_ab
    res_cb = res_cb + r_ab + r_cb
    res_cc = res_cc + r_cb
    res_mab = dmab_dt - r_ab
    res_mcb = dmcb_dt - r_cb

    species = red((t_max * res_ca) ** 2 + phase2_cb_w * (t_max * res_cb) ** 2
                  + phase2_cc_w * (t_max * res_cc) ** 2)
    # Mineral residuals are O(k) (~1e-4); divide by k so each term is
    # O(Omega - 1) whatever the rate (same idea as the 1-D FIX 5).
    s_ab, s_cb = 1.0 / k_ab_eff ** 2, 1.0 / k_cb_eff ** 2
    minerals = red(s_ab * res_mab ** 2 + phase2_mcb_w * s_cb * res_mcb ** 2)
    # *_pos_w penalise precipitation (dm/dt > 0), *_neg_w dissolution.
    mono = red(
        mono_ab_pos_w * s_ab * F.relu(dmab_dt) ** 2
        + mono_ab_neg_w * s_ab * F.relu(-dmab_dt) ** 2
        + mono_cb_pos_w * s_cb * F.relu(dmcb_dt) ** 2
        + mono_cb_neg_w * s_cb * F.relu(-dmcb_dt) ** 2
    )
    return species + mono, minerals


def causal_pde_loss(r2: torch.Tensor, t: torch.Tensor) -> tuple[torch.Tensor, float]:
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


def ic_loss(model: PINN2D, x0: torch.Tensor, y0: torch.Tensor, t0: torch.Tensor) -> torch.Tensor:
    out = model(x0, y0, t0)
    ca, cb, cc = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    mab, mcb = out[:, 3:4], out[:, 4:5]
    return (
        ((ca - CA_ic) ** 2).mean()
        + ((cb - CB_ic) ** 2).mean()
        + ((cc - CC_ic) ** 2).mean()
        + ((mab - MAB_ic) ** 2).mean()
        + ((mcb - MCB_ic) ** 2).mean()
    )


def plume_fraction(y):
    """CORE2D's inlet profile: 1 at the plume nodes, 0 at the ambient nodes and
    linear in between (linear elements), e.g. 0 at y = 1.2, 1 on 1.4..2.6, 0 at
    2.8.  A sharp step cannot be fitted by a smooth network (the old sharpening
    term kept the inlet loss at ~1) and is not what CORE2D solves either; this
    ramp is, and it carries the mass-equivalent 1.3 / 2.7 dm plume width."""
    a0, p0, p1, a1 = PLUME_RAMP
    return (torch.clamp((y - a0) / (p0 - a0), 0.0, 1.0)
            * torch.clamp((a1 - y) / (a1 - p1), 0.0, 1.0))


def bc_inlet_loss(model: PINN2D, y_inlet: torch.Tensor, t_inlet: torch.Tensor) -> torch.Tensor:
    x_inlet = torch.zeros_like(y_inlet)
    out = model(x_inlet, y_inlet, t_inlet)
    ca, cb, cc = out[:, 0:1], out[:, 1:2], out[:, 2:3]

    f = plume_fraction(y_inlet)   # CORE2D's nodal profile with linear ramps
    ca_t = CA_outer + f * (CA_plume - CA_outer)
    cb_t = CB_outer + f * (CB_plume - CB_outer)
    cc_t = CC_outer + f * (CC_plume - CC_outer)
    if INLET_RAMP > 0:   # switch from the initial water over INLET_RAMP days
        r = torch.clamp(t_inlet / INLET_RAMP, 0.0, 1.0)
        ca_t = CA_ic + r * (ca_t - CA_ic)
        cb_t = CB_ic + r * (cb_t - CB_ic)
        cc_t = CC_ic + r * (cc_t - CC_ic)
    return ((ca - ca_t) ** 2).mean() + ((cb - cb_t) ** 2).mean() + ((cc - cc_t) ** 2).mean()


def bc_outflow_loss(model: PINN2D, y_out: torch.Tensor, t_out: torch.Tensor) -> torch.Tensor:
    x_out = torch.full_like(y_out, x_max, requires_grad=True)
    out = model(x_out, y_out, t_out)
    ca, cb, cc = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    dca_dx = grad(ca, x_out)
    dcb_dx = grad(cb, x_out)
    dcc_dx = grad(cc, x_out)
    return (dca_dx ** 2).mean() + (dcb_dx ** 2).mean() + (dcc_dx ** 2).mean()


def bc_wall_loss(model: PINN2D, x_wall: torch.Tensor, t_wall: torch.Tensor, y_wall: torch.Tensor) -> torch.Tensor:
    y_w = y_wall.clone().requires_grad_(True)
    out = model(x_wall, y_w, t_wall)
    ca, cb, cc = out[:, 0:1], out[:, 1:2], out[:, 2:3]
    dca_dy = grad(ca, y_w)
    dcb_dy = grad(cb, y_w)
    dcc_dy = grad(cc, y_w)
    return (dca_dy ** 2).mean() + (dcb_dy ** 2).mean() + (dcc_dy ** 2).mean()


def build_collocation(n: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    n_bulk = int(0.40 * n)
    n_iface = int(0.15 * n)
    n_down = int(0.15 * n)
    n_late = int(0.15 * n)
    n_early = n - n_bulk - n_iface - n_down - n_late

    lhs = qmc.LatinHypercube(d=3).random(n_bulk)
    lhs_sc = qmc.scale(lhs, [x_min, y_min, t_min], [x_max, y_max, t_max])
    x_b = torch.tensor(lhs_sc[:, 0:1], dtype=torch.float32)
    y_b = torch.tensor(lhs_sc[:, 1:2], dtype=torch.float32)
    t_b = torch.tensor(lhs_sc[:, 2:3], dtype=torch.float32)

    y_if = np.concatenate(
        [
            np.random.normal(y_lo, 0.02, (n_iface // 2, 1)),
            np.random.normal(y_hi, 0.02, (n_iface - n_iface // 2, 1)),
        ]
    ).clip(y_min, y_max)
    x_if = torch.rand(n_iface, 1) * x_max
    y_if_t = torch.tensor(y_if, dtype=torch.float32)
    t_if = torch.rand(n_iface, 1) * t_max

    n_near = n_down // 2
    n_far = n_down - n_near
    x_d = torch.cat([torch.rand(n_near, 1) * 2.0, 5.0 + torch.rand(n_far, 1) * (x_max - 5.0)])
    y_d = torch.rand(n_down, 1) * y_max
    t_d = torch.rand(n_down, 1) * t_max

    x_l = torch.rand(n_late, 1) * x_max
    y_l = torch.rand(n_late, 1) * y_max
    t_l = 80.0 + torch.rand(n_late, 1) * (t_max - 80.0)

    # 5. Early-time t < 20d (fast plume arrival transient)
    x_e = torch.rand(n_early, 1) * x_max
    y_e = torch.rand(n_early, 1) * y_max
    t_e = torch.rand(n_early, 1) * 20.0

    x = torch.cat([x_b, x_if, x_d, x_l, x_e]).to(device).requires_grad_(True)
    y = torch.cat([y_b, y_if_t, y_d, y_l, y_e]).to(device).requires_grad_(True)
    t = torch.cat([t_b, t_if, t_d, t_l, t_e]).to(device).requires_grad_(True)
    return x, y, t


def build_ic(n: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    x = torch.rand(n, 1, device=device) * x_max
    y = torch.rand(n, 1, device=device) * y_max
    t = torch.zeros(n, 1, device=device)
    return x, y, t


def build_bc_inlet(n: int) -> tuple[torch.Tensor, torch.Tensor]:
    n_iface = n // 3
    n_rest = n - n_iface

    y_rest = torch.rand(n_rest, 1) * y_max
    t_rest = torch.rand(n_rest, 1) * t_max
    y_if = torch.cat(
        [
            torch.tensor(np.random.normal(y_lo, 0.04, (n_iface // 2, 1)), dtype=torch.float32),
            torch.tensor(np.random.normal(y_hi, 0.04, (n_iface - n_iface // 2, 1)), dtype=torch.float32),
        ]
    ).clamp(y_min, y_max)
    t_if = torch.rand(n_iface, 1) * t_max

    y = torch.cat([y_rest, y_if], dim=0)[:n].to(device)
    t = torch.cat([t_rest, t_if], dim=0)[:n].to(device)
    return y, t


def build_static_tensors(
    n_col: int,
    n_ic: int,
    n_bc_in: int,
    n_bc_out: int,
    n_bc_wall: int,
) -> tuple[torch.Tensor, ...]:
    print(
        f"  Building static tensors (col={n_col}, ic={n_ic}, "
        f"inlet={n_bc_in}, out={n_bc_out}, wall={n_bc_wall})"
    )
    x_col, y_col, t_col = build_collocation(n_col)
    x_ic, y_ic, t_ic = build_ic(n_ic)
    y_in, t_in = build_bc_inlet(n_bc_in)
    y_out, t_out = build_bc_outflow(n_bc_out)
    x_w, t_w, y_w = build_bc_walls(n_bc_wall)
    print("  Static tensors ready.")
    return x_col, y_col, t_col, x_ic, y_ic, t_ic, y_in, t_in, y_out, t_out, x_w, t_w, y_w


def build_bc_outflow(n: int) -> tuple[torch.Tensor, torch.Tensor]:
    y = torch.rand(n, 1, device=device) * y_max
    t = torch.rand(n, 1, device=device) * t_max
    return y, t


def build_bc_walls(n: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    x = torch.rand(n, 1) * x_max
    t = torch.rand(n, 1) * t_max
    y_bot = torch.zeros(n // 2, 1)
    y_top = torch.full((n - n // 2, 1), y_max)
    y = torch.cat([y_bot, y_top])
    x = torch.cat([x[: n // 2], x[n // 2 :]])
    t = torch.cat([t[: n // 2], t[n // 2 :]])
    return x.to(device), t.to(device), y.to(device)


def train(
    n_epochs: int,
    lr: float,
    n_col: int,
    n_ic: int,
    n_bc_in: int,
    n_bc_out: int,
    n_bc_wall: int,
    model_dir: str,
    lbfgs_iters: int,
    skip_lbfgs: bool,
    print_every: int,
    phase2_cb_w: float,
    phase2_cc_w: float,
    phase2_mcb_w: float,
    init_ckpt: str | None,
    loss_pde_w: float,
    loss_ic_w: float,
    loss_bc_w: float,
    bc_inlet_w: float,
    bc_outflow_w: float,
    bc_wall_w: float,
    k_ab_eff: float,
    k_cb_eff: float,
    mono_ab_pos_w: float,
    mono_cb_pos_w: float,
    mono_cb_neg_w: float,
    mono_ab_neg_w: float,
    model_hidden: int,
    model_width: int,
    transport_only: bool,
    hard_ic_tau: float = 0.0,
) -> PINN2D:
    os.makedirs(model_dir, exist_ok=True)
    model = PINN2D(n_hidden=model_hidden, width=model_width, hard_ic_tau=hard_ic_tau).to(device)
    print("IC: " + (f"hard, tau = {hard_ic_tau} d" if hard_ic_tau > 0 else "soft (loss term)"))
    try:
        model = torch.compile(model, backend="eager")
    except Exception:
        pass

    tensors = build_static_tensors(n_col, n_ic, n_bc_in, n_bc_out, n_bc_wall)
    causal_wmin = [1.0]

    pde_species_w = 1.0     # residuals are nondimensional now (x t_max); was 100 on raw residuals
    # Mineral residuals are now scaled by 1/k^2 inside pde_loss (O(1e-2)), so the
    # old 1000x (which compensated for O(1e-8) residuals, but not nearly enough)
    # becomes 10x, the same as 2-D Case 2 (phase 1's dm/dt = 0 term uses the same scale).
    pde_mineral_w = 10.0

    def total_loss(phase2: bool) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        if RESAMPLE:    # fresh batch every epoch (as in Cases 1 and 2)
            x_col, y_col, t_col = build_collocation(n_col)
            x_ic, y_ic, t_ic = build_ic(n_ic)
            y_in, t_in = build_bc_inlet(n_bc_in)
            y_out, t_out = build_bc_outflow(n_bc_out)
            x_w, t_w, y_w = build_bc_walls(n_bc_wall)
        else:
            x_col, y_col, t_col, x_ic, y_ic, t_ic, y_in, t_in, y_out, t_out, x_w, t_w, y_w = tensors
        lp_species, lp_mineral = pde_loss(
            model,
            x_col,
            y_col,
            t_col,
            phase2=phase2,
            phase2_cb_w=phase2_cb_w,
            phase2_cc_w=phase2_cc_w,
            phase2_mcb_w=phase2_mcb_w,
            k_ab_eff=k_ab_eff,
            k_cb_eff=k_cb_eff,
            mono_ab_pos_w=mono_ab_pos_w,
            mono_cb_pos_w=mono_cb_pos_w,
            mono_cb_neg_w=mono_cb_neg_w,
            mono_ab_neg_w=mono_ab_neg_w,
            per_point=CAUSAL_EPS > 0,
        )
        lp = pde_species_w * lp_species + pde_mineral_w * lp_mineral
        if CAUSAL_EPS > 0:
            lp, causal_wmin[0] = causal_pde_loss(lp, t_col)
        li = ic_loss(model, x_ic, y_ic, t_ic)
        lb = (
            bc_inlet_w * bc_inlet_loss(model, y_in, t_in)
            + bc_outflow_w * bc_outflow_loss(model, y_out, t_out)
            + bc_wall_w * bc_wall_loss(model, x_w, t_w, y_w)
        )
        total = loss_pde_w * lp + loss_ic_w * li + loss_bc_w * lb
        return total, lp, li, lb

    def run_phase(epochs: int, lr: float, phase2: bool, label: str, save_name: str, do_lbfgs: bool) -> None:
        opt = torch.optim.Adam(model.parameters(), lr=lr)
        if init_ckpt:   # warm-up: a fresh Adam at full lr wrecks a converged model
            warm = min(2000, max(1, epochs // 10))
            sched = torch.optim.lr_scheduler.SequentialLR(opt, [
                torch.optim.lr_scheduler.LinearLR(opt, start_factor=0.01, total_iters=warm),
                torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, epochs - warm), eta_min=lr * 0.01)],
                milestones=[warm])
        else:
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, epochs), eta_min=lr * 0.01)
        t0 = time.perf_counter()
        for ep in range(1, epochs + 1):
            opt.zero_grad(set_to_none=True)
            loss, lp, li, lb = total_loss(phase2=phase2)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            if ep % print_every == 0 or ep == epochs:
                elapsed = max(1e-9, time.perf_counter() - t0)
                eta = (epochs - ep) / (ep / elapsed)
                print(
                    f"  {label} ep{ep:6d}/{epochs} | loss={loss.item():.3e} "
                    f"pde={lp.item():.3e} ic={li.item():.3e} bc={lb.item():.3e} | ETA {eta/60:.1f} min"
                    + (f" | causal w_min={causal_wmin[0]:.2f}" if CAUSAL_EPS > 0 else "")
                )
        if do_lbfgs and not skip_lbfgs and lbfgs_iters > 0:
            print(f"  {label}: L-BFGS({lbfgs_iters} iter, lr=1.0)...")
            lbfgs = torch.optim.LBFGS(model.parameters(), lr=1.0, max_iter=lbfgs_iters, history_size=50, line_search_fn="strong_wolfe")

            def closure() -> torch.Tensor:
                lbfgs.zero_grad()
                loss, *_ = total_loss(phase2=phase2)
                loss.backward()
                return loss

            lbfgs.step(closure)
            print(f"  {label}: L-BFGS done.")

        torch.save(model.state_dict(), os.path.join(model_dir, save_name))

    print(f"Using device: {device}")
    print(f"Omega_ic_ab={CA_ic*CB_ic/keq_ab:.3f}, Omega_ic_cb={CC_ic*CB_ic/keq_cb:.3f}")
    print(f"Omega_plume_ab={CA_plume*CB_plume/keq_ab:.3f}, Omega_plume_cb={CC_plume*CB_plume/keq_cb:.3f}")

    if init_ckpt:
        print(f"Loading init checkpoint: {init_ckpt}")
        state = torch.load(init_ckpt, map_location=device, weights_only=True)
        state = {k.replace("_orig_mod.", ""): v for k, v in state.items()}
        # load into the module inside the torch.compile wrapper, strictly (strict=False on
        # the wrapper silently loaded nothing: keys there carry '_orig_mod.')
        getattr(model, "_orig_mod", model).load_state_dict(state)

    # Phase 1 (conservative-transport warm start) was REMOVED on 2026-12-14: the network
    # trains on the full reactive system from the start.  With equal epochs the warm start
    # made no meaningful difference in the 2-D Case 1 ablation (28 vs 29 of 31 acceptance
    # checks failed either way).
    if transport_only:   # diagnostic: conservative transport only, no reactions
        print(f"\nTransport-only diagnostic ({n_epochs} epochs)")
        run_phase(n_epochs, lr, phase2=False, label="P1", save_name="phase1_model.pth", do_lbfgs=True)
        return model

    print(f"\nTraining: full reactive system ({n_epochs} epochs)")
    run_phase(n_epochs, lr, phase2=True, label="P2", save_name="phase2_model.pth", do_lbfgs=False)

    if not skip_lbfgs and lbfgs_iters > 0:
        print(f"  P2-LBFGS: {lbfgs_iters} iter on static tensors...")
        lbfgs = torch.optim.LBFGS(model.parameters(), lr=1.0, max_iter=lbfgs_iters, history_size=50, line_search_fn="strong_wolfe")

        def closure_phase2() -> torch.Tensor:
            lbfgs.zero_grad()
            loss, *_ = total_loss(phase2=True)
            loss.backward()
            return loss

        lbfgs.step(closure_phase2)
        torch.save(model.state_dict(), os.path.join(model_dir, "phase2_lbfgs_model.pth"))

    return model


def parse_outspt(path: str) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []
    with open(path, "rb") as file:
        raw = file.read()
    for line in raw.decode("latin1").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) >= 8:
            try:
                rows.append(
                    {
                        "node": int(parts[0]),
                        "x": float(parts[1]),
                        "y": float(parts[2]),
                        "time": float(parts[4]),
                        "A+": float(parts[5]),
                        "B-": float(parts[6]),
                        "C+": float(parts[7]),
                    }
                )
            except ValueError:
                continue
    return pd.DataFrame(rows)


def parse_outmit(path: str) -> pd.DataFrame:
    rows: list[dict[str, float | int]] = []
    current_cols: list[str] | None = None
    with open(path, "rb") as file:
        raw = file.read()
    for line in raw.decode("latin1").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            if stripped.startswith("# Node"):
                current_cols = stripped.lstrip("#").split()
            continue
        parts = stripped.split()
        if current_cols is None:
            continue
        expected = len(current_cols)
        if len(parts) < expected:
            continue
        vals: list[float] = []
        ok = True
        for token in parts[:expected]:
            try:
                vals.append(float(token))
            except ValueError:
                ok = False
                break
        if not ok:
            continue

        row: dict[str, float | int] = {}
        for col, val in zip(current_cols, vals):
            key = "node" if col == "Node" else "x" if col == "X(dm)" else "y" if col == "Y(dm)" else "time" if col == "Time" else col
            row[key] = int(val) if key == "node" else float(val)
        rows.append(row)

    df = pd.DataFrame(rows)
    for mineral in ["AB", "CB"]:
        if mineral not in df.columns:
            df[mineral] = np.nan
    keys = ["node", "x", "y", "time"]
    df = df.groupby(keys, as_index=False).first()
    return df


def load_model(model_dir: str, phase: str) -> PINN2D:
    state = torch.load(os.path.join(model_dir, f"{phase}_model.pth"), map_location=device, weights_only=True)
    state = {k.replace("_orig_mod.", ""): v for k, v in state.items()}
    width = 192
    hidden = 5
    if "sts.0.weight" in state and isinstance(state["sts.0.weight"], torch.Tensor):
        width = int(state["sts.0.weight"].shape[0])
    stc_ids: list[int] = []
    for key in state:
        if key.startswith("stc.") and key.endswith(".0.weight"):
            parts = key.split(".")
            if len(parts) >= 2 and parts[1].isdigit():
                stc_ids.append(int(parts[1]))
    if stc_ids:
        hidden = max(stc_ids) + 2

    model = PINN2D.from_state_dict(state).to(device)
    model.load_state_dict(state)   # strict: a mismatch must fail, not load nothing
    model.eval()
    return model


@torch.no_grad()
def plot_breakthrough(model_dir: str, phase: str, outspt: str, outmit: str, save_prefix: str, transport_only: bool = False) -> None:
    model = load_model(model_dir, phase)
    t_arr = np.linspace(0, t_max, 500)
    df_spt = parse_outspt(outspt)
    df_mit = parse_outmit(outmit) if not transport_only else pd.DataFrame()

    nodes_info = df_spt[["node", "x", "y"]].drop_duplicates().sort_values("node")
    obs = [(int(row.node), float(row.x), float(row.y)) for row in nodes_info.itertuples(index=False)]
    colors = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]

    if transport_only:
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        panels = [
            ("A+", "A+ (mol/L)"),
            ("B-", "B- (mol/L)"),
            ("C+", "C+ (mol/L)"),
        ]
    else:
        fig, axes = plt.subplots(1, 5, figsize=(25, 5))
        panels = [
            ("A+", "A+ (mol/L)"),
            ("B-", "B- (mol/L)"),
            ("C+", "C+ (mol/L)"),
            ("dM_AB", "dM_AB (mol/L)"),
            ("dM_CB", "dM_CB (mol/L)"),
        ]

    for axis, (var, ylabel) in zip(axes, panels):
        for idx, (node_id, x_val, y_val) in enumerate(obs):
            color = colors[idx % len(colors)]
            x_t = torch.full((len(t_arr), 1), x_val, dtype=torch.float32, device=device)
            y_t = torch.full((len(t_arr), 1), y_val, dtype=torch.float32, device=device)
            t_t = torch.tensor(t_arr[:, None], dtype=torch.float32, device=device)
            pred = model(x_t, y_t, t_t).cpu().numpy()
            ca, cb, cc, mab, mcb = pred[:, 0], pred[:, 1], pred[:, 2], pred[:, 3], pred[:, 4]
            if var == "A+":
                y_pred = ca
                y_ref = df_spt[df_spt["node"] == node_id][["time", "A+"]]
                ref_col = "A+"
            elif var == "B-":
                y_pred = cb
                y_ref = df_spt[df_spt["node"] == node_id][["time", "B-"]]
                ref_col = "B-"
            elif var == "C+":
                y_pred = cc
                y_ref = df_spt[df_spt["node"] == node_id][["time", "C+"]]
                ref_col = "C+"
            elif var == "dM_AB":
                y_pred = mab - MAB_ic
                y_ref = df_mit[df_mit["node"] == node_id][["time", "AB"]]
                ref_col = "AB"
            else:
                y_pred = mcb - MCB_ic
                y_ref = df_mit[df_mit["node"] == node_id][["time", "CB"]]
                ref_col = "CB"

            axis.plot(t_arr, y_pred, color=color, lw=2, label=f"PINN n{node_id}")
            axis.plot(y_ref["time"], y_ref[ref_col], "--", color=color, lw=2, label=f"CORE2D n{node_id}")

        axis.set_xlabel("Time (days)")
        axis.set_ylabel(ylabel)
        axis.set_xlim(0, t_max)
        axis.grid(alpha=0.3)

    axes[0].legend(fontsize=7)
    if transport_only:
        fig.suptitle("Case 3 (2D, transport-only): PINN vs CORE2D breakthrough", fontsize=12, fontweight="bold")
    else:
        fig.suptitle("Case 3 (2D): PINN vs CORE2D breakthrough", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(f"{save_prefix}_breakthrough.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="2D PINN for kinetic Case 3 (AB + CB)")
    parser.add_argument("--train", action="store_true", help="Run training before plotting")
    parser.add_argument("--phase", choices=["phase1", "phase2", "phase2_lbfgs"], default="phase2")
    parser.add_argument("--epochs", type=int, default=50000, help="training epochs (single phase: full reactive system)")
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--n-col", type=int, default=60000)
    parser.add_argument("--n-ic", type=int, default=30000)
    parser.add_argument("--n-bc-in", type=int, default=20000)
    parser.add_argument("--n-bc-out", type=int, default=10000)
    parser.add_argument("--n-bc-wall", type=int, default=10000)
    parser.add_argument("--lbfgs-iters", type=int, default=500)
    parser.add_argument("--skip-lbfgs", action="store_true")
    parser.add_argument("--print-every", type=int, default=1000)
    parser.add_argument("--phase2-cb-w", type=float, default=1.0)
    parser.add_argument("--phase2-cc-w", type=float, default=1.0)
    parser.add_argument("--phase2-mcb-w", type=float, default=1.0)
    parser.add_argument("--loss-pde-w", type=float, default=1.0)
    parser.add_argument("--loss-ic-w", type=float, default=1.0)
    parser.add_argument("--loss-bc-w", type=float, default=1.0)
    parser.add_argument("--bc-inlet-w", type=float, default=5.0)
    parser.add_argument("--bc-outflow-w", type=float, default=1.0)
    parser.add_argument("--bc-wall-w", type=float, default=1.0)
    parser.add_argument("--k-ab-eff", type=float, default=k_ab)
    parser.add_argument("--k-cb-eff", type=float, default=k_cb)
    # Harmonized deck: both minerals only precipitate -> penalise dissolution
    # (the old deck dissolved AB, and these defaults were pos=1 / neg=0).
    parser.add_argument("--mono-ab-pos-w", type=float, default=0.0)
    parser.add_argument("--mono-ab-neg-w", type=float, default=1.0)
    parser.add_argument("--mono-cb-pos-w", type=float, default=0.0)
    parser.add_argument("--mono-cb-neg-w", type=float, default=1.0)
    parser.add_argument("--init-ckpt", default=None)
    parser.add_argument("--exact-baseline", action="store_true",
                        help="aqueous outputs = exact transport of the plume water + learned correction (needs --inlet-ramp 0)")
    parser.add_argument("--tie-correction", action="store_true",
                        help="with --exact-baseline: corrections (s_AB, s_AB + s_CB, s_CB) (A - B + C conservative, exact)")
    parser.add_argument("--corr-scale", type=float, default=0.05,
                        help="with --exact-baseline: output scale of the correction [mol/L]")
    parser.add_argument("--log-time-tau", type=float, default=0.0,
                        help="add log(1+t/tau)/log(1+T/tau) as a network input, tau in days (recipe: 1); 0 = off")
    parser.add_argument("--inlet-ramp", type=float, default=0.0,
                        help="inlet switch time [d] from initial to inflow water (recipe: 1.0); 0 = instant")
    parser.add_argument("--causal-eps", type=float, default=0.0,
                        help="causal weighting tolerance (recipe: 1.0 for the first stage); 0 = off")
    parser.add_argument("--resample", action="store_true",
                        help="fresh n-col/n-ic/... batch every epoch (recipe) instead of one static set")
    parser.add_argument("--model-hidden", type=int, default=5)
    parser.add_argument("--model-width", type=int, default=192)
    parser.add_argument("--hard-ic-tau", type=float, default=0.0,
                        help="hard initial condition with time scale tau [d] (e.g. 0.5); default 0 = soft IC loss (hard IC scored worse, 2026-12-14)")
    parser.add_argument("--model-dir", default="./models_2d_case3")
    parser.add_argument("--outspt", default=f"{CORE2D_DIR}/OUTspt.out")
    parser.add_argument("--outmit", default=f"{CORE2D_DIR}/OUTmit.out")
    parser.add_argument("--save-prefix", default="./case3_2d")
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--transport-only", action="store_true", help="Train/plot transport only (no mineral reactions)")
    parser.add_argument('--seed', type=int, default=42,
                    help='random seed for weights and sampling (default 42 = the module-level seed)')
    args = parser.parse_args()
    if args.seed != 42:   # 42 is already set at import; reseed only for other seeds so seed-42 runs are unchanged
        torch.manual_seed(args.seed)
        np.random.seed(args.seed)
    print(f"Seed: {args.seed}")
    global INLET_RAMP, CAUSAL_EPS, RESAMPLE, LOG_TIME_TAU, EXACT_BASELINE, TIE_CORRECTION, CORR_SCALE
    INLET_RAMP, CAUSAL_EPS, RESAMPLE = args.inlet_ramp, args.causal_eps, args.resample
    LOG_TIME_TAU = args.log_time_tau
    EXACT_BASELINE, TIE_CORRECTION, CORR_SCALE = args.exact_baseline, args.tie_correction, args.corr_scale
    if TIE_CORRECTION and not EXACT_BASELINE:
        parser.error("--tie-correction needs --exact-baseline")
    if EXACT_BASELINE and (INLET_RAMP > 0 or args.hard_ic_tau > 0 or args.transport_only):
        parser.error("--exact-baseline switches the inlet instantly; use --inlet-ramp 0, soft IC, full reactive mode")

    print("=" * 70)
    print("Case 3 — 2D kinetic PINN (AB + CB)")
    print(f"Domain: x=[{x_min},{x_max}] y=[{y_min},{y_max}] t=[{t_min},{t_max}] days")
    print(f"IC: A+={CA_ic}, B-={CB_ic}, C+={CC_ic}, AB={MAB_ic}, CB={MCB_ic}")
    print(f"Plume BC: A+={CA_plume}, B-={CB_plume}, C+={CC_plume} for y in [{y_lo},{y_hi}]")
    print("Inlet: " + (f"linear ramp from the initial water over {INLET_RAMP} d" if INLET_RAMP > 0 else "instant switch at t = 0")
          + f", weight {args.bc_inlet_w}")
    print("Output: " + (f"exact transport baseline + correction (scale {CORR_SCALE}"
                        + (", tied (s_AB, s_AB + s_CB, s_CB))" if TIE_CORRECTION else ")") if EXACT_BASELINE
                        else "softplus(network)"))
    print("Inputs: x, y, t" + (f" + log(1+t/{LOG_TIME_TAU:g})" if LOG_TIME_TAU > 0 else ""))
    print("Extras: " + (f"causal eps = {CAUSAL_EPS}" if CAUSAL_EPS > 0 else "causal weighting off")
          + ("; batch resampled every epoch" if RESAMPLE else "; static batch")
          + ("; no L-BFGS" if args.skip_lbfgs or args.lbfgs_iters <= 0 else f"; L-BFGS {args.lbfgs_iters} iter"))
    if args.transport_only:
        print("Mode: transport-only (reactions/mineral dynamics disabled in training and plotting)")
    print("=" * 70)

    if args.train:
        start = time.perf_counter()
        train(
            n_epochs=args.epochs,
            lr=args.lr,
            n_col=args.n_col,
            n_ic=args.n_ic,
            n_bc_in=args.n_bc_in,
            n_bc_out=args.n_bc_out,
            n_bc_wall=args.n_bc_wall,
            model_dir=args.model_dir,
            lbfgs_iters=args.lbfgs_iters,
            skip_lbfgs=args.skip_lbfgs,
            print_every=args.print_every,
            phase2_cb_w=args.phase2_cb_w,
            phase2_cc_w=args.phase2_cc_w,
            phase2_mcb_w=args.phase2_mcb_w,
            init_ckpt=args.init_ckpt,
            loss_pde_w=args.loss_pde_w,
            loss_ic_w=args.loss_ic_w,
            loss_bc_w=args.loss_bc_w,
            bc_inlet_w=args.bc_inlet_w,
            bc_outflow_w=args.bc_outflow_w,
            bc_wall_w=args.bc_wall_w,
            k_ab_eff=args.k_ab_eff,
            k_cb_eff=args.k_cb_eff,
            mono_ab_pos_w=args.mono_ab_pos_w,
            mono_cb_pos_w=args.mono_cb_pos_w,
            mono_cb_neg_w=args.mono_cb_neg_w,
            mono_ab_neg_w=args.mono_ab_neg_w,
            model_hidden=args.model_hidden,
            model_width=args.model_width,
            transport_only=args.transport_only,
            hard_ic_tau=args.hard_ic_tau,
        )
        print(f"Training completed in {(time.perf_counter() - start)/60:.1f} min")

    if not args.no_plot:
        plot_breakthrough(
            model_dir=args.model_dir,
            phase=args.phase,
            outspt=args.outspt,
            outmit=args.outmit,
            save_prefix=args.save_prefix,
            transport_only=args.transport_only,
        )
        print(f"Saved: {args.save_prefix}_breakthrough.png")


if __name__ == "__main__":
    main()
