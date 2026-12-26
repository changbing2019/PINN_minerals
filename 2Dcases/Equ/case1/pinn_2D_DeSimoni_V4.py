"""
NOTE (published version, 2026-12-26). The network output a is the fraction of the AMBIENT water (a = 1 in the
initial water, a = 1 - f(y) at the inlet, u = a u_ambient + (1 - a) u_plume). The paper writes the mixing ratio
as the plume fraction, 1 - a; the transport equation and the De Simoni rate are the same for both. The paper's
network was trained in case1/ with the options given in README.md (exact walls, inlet weight 300, initial-
condition weight 150); case2/model and case3/model hold copies of it, and these scripts supply the chemistry
(compute_species) of E2 and E3.

pinn_2D_DeSimoni_V4.py
======================
PINN for the 2-D reactive-transport benchmark (De Simoni et al., 2007).

Problem definition (matches the slide exactly)
-----------------------------------------------
Domain        : 10 × 4 dm,  t ∈ [0, 300] days
Reaction      : AB(s) ⇌ A⁺ + B⁻   Keq = CA · CB = 0.1

Inlet BC (x=0)
  y < 1.4 dm        → end-member 1: CA=0.5, CB=0.2  → a = 1
  1.4 ≤ y ≤ 2.6 dm  → end-member 2: CA=0.2, CB=0.5  → a = 0
  y > 2.6 dm        → end-member 1: CA=0.5, CB=0.2  → a = 1
  (CORE2D ramps linearly to the ambient nodes y = 1.2 / 2.8: effective band 1.3 - 2.7 dm; see PLUME_RAMP)

Initial condition (t=0)
  Entire domain filled with end-member 1: CA=0.5, CB=0.2  → a = 1
  (P_AB = 1.0 everywhere; mineral present, equilibrium everywhere)

Wall BCs (y=0, y=Ly)  : ∂a/∂y = 0  (zero-flux / no-flow)
Outlet BC (x=Lx)      : ∂a/∂x = 0  (convective outflow)

Key improvements over V2/V4
----------------------------
1.  Correct IC: a=1 everywhere (domain starts as end-member 1, not end-member 2).
2.  Correct inlet BC: a=1 for outer bands, a=0 for centre plume — with heavy
    interface-clustering to resolve the sharp discontinuity.
3.  Zero-flux Neumann BCs at y=0 and y=Ly.
4.  Outflow Neumann BC at x=Lx.
5.  PDE + near-inlet emphasis both enter the total loss.
6.  Time normalised consistently: t_norm ∈ [0,1], 1/Tmax factor once in PDE.
7.  Fourier-feature embedding for sharper interface resolution.
8.  Cosine-annealing LR schedule + gradient clipping for stable training.
9.  Four diagnostic figures: 2-D snapshots, transverse profiles vs analytical
    steady-state, breakthrough curves, and loss history.
"""

import os
import torch
import torch.nn as nn
import numpy as np
import matplotlib
matplotlib.use("Agg")          # headless-safe
import matplotlib.pyplot as plt

# ──────────────────────────────────────────────
# Device
# ──────────────────────────────────────────────
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Using device: {device}")

# ──────────────────────────────────────────────
# Physical parameters
# ──────────────────────────────────────────────
Vx   = 0.10     # advection velocity [m/day]
Dxx  = 0.50     # longitudinal dispersion [m²/day]
Dyy  = 0.20     # transverse dispersion   [m²/day]
K    = 0.10     # equilibrium constant for A + B ⇌ AB(s)

Lx   = 10.0     # domain length  [m]
Ly   =  4.0     # domain width   [m]
Tmax = 300.0    # simulation time [days]

# End-member compositions (must satisfy CA*CB = K at equilibrium)
# End-member 1 (outer bands, enters at y < y_lo and y > y_hi)
CA1, CB1 = 0.5, 0.2          # CA1*CB1 = 0.10 = K  ✓
# End-member 2 (centre plume, enters at y_lo ≤ y ≤ y_hi)
CA2, CB2 = 0.2, 0.5          # CA2*CB2 = 0.10 = K  ✓

# Conservative component: u = CA - CB
u1 = CA1 - CB1   # =  0.30  (end-member 1)
u2 = CA2 - CB2   # = -0.30  (end-member 2)

# Plume boundaries (y-coords of the two inflow interfaces)
# Plume band (fixed 2026-12-15).  CORE2D's inlet is nodal: plume water on the nodes
# y = 1.4 ... 2.6, ambient water on y = 1.2 and 2.8 and below/above, and linear in
# between (linear elements).  The mass-equivalent band is therefore 1.3 - 2.7 dm
# (1.4 dm wide), not the nodal 1.4 - 2.6 (1.2 dm, 14 % too little plume mass) that
# these scripts used.  y_lo / y_hi are the effective edges (used for sampling and the
# analytical comparison); the inlet BC follows the ramp itself (_a_inlet).  Values
# from the deck: analysis/decks.py plume_band_effective / plume_ramp.
y_lo, y_hi = 1.3, 2.7
PLUME_RAMP = (1.2, 1.4, 2.6, 2.8)   # ambient node, first plume node, last plume node, ambient node

# Training options ported from the 2-D kinetic scripts (2026-12-17; all off by default,
# so a plain run trains as before).  Set from the command line in __main__.
#  INLET_RAMP [d] : inlet switches linearly from end-member 1 (a = 1, the IC) to the
#                   CORE2D profile over this time, so IC and inlet BC agree at the corner.
#  CAUSAL_EPS     : causal weighting (Wang, Sankaran & Perdikaris 2022): the PDE
#                   residual is averaged in CAUSAL_BINS time slices and slice i is weighted
#                   exp(-eps * sum_{k<i} L_k).
#  N_COL ... N_OUT: points drawn per epoch (defaults = the original batch).
# Kinetic recipe ("causal, then plain"): --epochs 80000 --causal-eps 1 --inlet-ramp 1, then
# --epochs 40000 --lr 2e-4 --inlet-ramp 1 --init-ckpt <first final .pth>; kinetic batch
# --n-col 6000 --n-bc 2000 --n-ic 2000 --n-neu 1000 --n-out 1000.
INLET_RAMP = 0.0
CAUSAL_EPS = 0.0
CAUSAL_BINS = 32
N_COL, N_BC, N_IC, N_NEU, N_OUT = 25000, 8000, 8000, 4000, 3000
# Hard boundary conditions (2026-12-24; off by default).  The diagnosis of the recipe model
# (analysis/figures_2d/equ_diagnosis/) found plume water leaking through the soft no-flow walls
# (~45 % of the inflow at late times) and a smeared soft inlet letting in 25-30 % too much.
#  HARD_WALLS  : y enters the network as (1 - cos(pi y / Ly)) / 2  ->  da/dy = 0 exactly on both walls.
#  HARD_INLET  : a = a_in(y, t) e + N (1 - e), e = exp(-x / INLET_BLEND)  ->  a = a_in exactly at x = 0.
HARD_WALLS = False
HARD_INLET = False
INLET_BLEND = 0.5      # [dm]
# Inlet-sharpening options (2026-12-25; all off by default -> trains and loads as before).  About half
# of the scored mineral integral sits on the first node column past the inlet (x = 0.2 dm), where a
# smeared inlet underestimates |grad a|^2.
#  BC_WEIGHT   : weight of the inlet Dirichlet loss (was fixed at 20).
#  N_INLET_COL : extra collocation points per epoch in x < 0.6 dm, clustered on the plume edges.
#  FF_HI_N     : extra Fourier features with scale FF_HI_SIGMA on (x, y) only (multi-scale features).
#  X_STRETCH   : x enters the network as log(1 + x/l) / log(1 + Lx/l), l = X_STRETCH [dm] (0 = linear).
BC_WEIGHT = 20.0
IC_WEIGHT = 10.0       # initial-condition loss weight (was fixed at 10)
N_INLET_COL = 0
FF_HI_N = 0
FF_HI_SIGMA = 10.0
X_STRETCH = 0.0


def causal_mean(r2, t_norm):
    """Causally weighted mean of r2 over time slices of t_norm in [0, 1] (see CAUSAL_EPS).
    Returns (loss, smallest slice weight)."""
    edges = torch.linspace(0.0, 1.0, CAUSAL_BINS + 1, device=r2.device)
    idx = torch.clamp(torch.bucketize(t_norm.detach().flatten(), edges[1:-1]), 0, CAUSAL_BINS - 1)
    r2 = r2.flatten()
    sums = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, r2)
    cnt = torch.zeros(CAUSAL_BINS, device=r2.device).index_add(0, idx, torch.ones_like(r2))
    L = sums / cnt.clamp(min=1.0)
    prev = torch.cat([torch.zeros(1, device=r2.device), torch.cumsum(L, 0)[:-1]])
    w = torch.exp(-CAUSAL_EPS * prev).detach()
    return (w * L).mean(), float(w.min())

# ──────────────────────────────────────────────
# Network architecture
# ──────────────────────────────────────────────
class PINN(nn.Module):
    """
    Fourier-feature enhanced MLP.
    Inputs: (x, y, t) normalised to [0,1].
    Output: mixing ratio a ∈ (0,1) via Sigmoid.
    """
    def __init__(self, hidden=256, n_layers=5, n_fourier=64):
        super().__init__()
        # Fourier feature embedding
        self.B = nn.Parameter(
            torch.randn(3, n_fourier) * 2.0,
            requires_grad=False
        )
        B2 = torch.randn(3, FF_HI_N) * FF_HI_SIGMA
        B2[2] = 0.0                                   # high-frequency features in x and y only
        self.B2 = nn.Parameter(B2, requires_grad=False)
        in_dim = 2 * (n_fourier + FF_HI_N)

        layers = [nn.Linear(in_dim, hidden), nn.Tanh()]
        for _ in range(n_layers - 1):
            layers += [nn.Linear(hidden, hidden), nn.Tanh()]
        layers += [nn.Linear(hidden, 1), nn.Sigmoid()]

        self.net = nn.Sequential(*layers)
        self._init_weights()
        # [hard walls, hard inlet, inlet blend length (dm), inlet ramp (d)] - saved with the model
        self.register_buffer("hard", torch.tensor([float(HARD_WALLS), float(HARD_INLET),
                                                   float(INLET_BLEND), float(INLET_RAMP)]))
        self.register_buffer("xmap", torch.tensor([float(X_STRETCH)]))
        self._cache_hard()

    def _cache_hard(self):
        h = [float(v) for v in self.hard.cpu()]
        self.hard_walls, self.hard_inlet, self.inlet_blend, self.inlet_ramp = h[0] > 0, h[1] > 0, h[2], h[3]
        self.x_stretch = float(self.xmap[0])

    def load_state_dict(self, state_dict, strict=True, **kw):
        sd = dict(state_dict)
        if "hard" not in sd:          # checkpoints from before the hard-BC option: all off
            sd["hard"] = torch.zeros(4)
        if "xmap" not in sd:
            sd["xmap"] = torch.zeros(1)
        if "B2" not in sd:            # checkpoints from before the multi-scale option
            sd["B2"] = torch.zeros(3, 0)
        if sd["B2"].shape != self.B2.shape:   # rebuild the first layer for the checkpoint's feature count
            self.B2 = nn.Parameter(torch.zeros_like(sd["B2"]).to(self.B.device), requires_grad=False)
            self.net[0] = nn.Linear(2 * (self.B.shape[1] + sd["B2"].shape[1]), self.net[0].out_features).to(self.B.device)
        out = super().load_state_dict(sd, strict=strict, **kw)
        self._cache_hard()
        return out

    def _init_weights(self):
        for m in self.modules():
            if isinstance(m, nn.Linear):
                nn.init.xavier_normal_(m.weight)
                nn.init.zeros_(m.bias)

    def _normalise(self, x, y, t):
        xn = (torch.log1p(x / self.x_stretch) / np.log1p(Lx / self.x_stretch)) if self.x_stretch > 0 else x / Lx
        yn = (1.0 - torch.cos(np.pi * y / Ly)) / 2.0 if self.hard_walls else y / Ly
        # t is already in [0,1]
        return torch.cat([xn, yn, t], dim=1)   # (N,3)

    def forward(self, x, y, t):
        inp = self._normalise(x, y, t)          # (N,3)
        z   = inp @ self.B                      # (N, n_fourier)
        if self.B2.shape[1] > 0:
            z = torch.cat([z, inp @ self.B2], dim=1)
        z   = torch.cat([torch.sin(z), torch.cos(z)], dim=1)   # (N, 2*n_fourier)
        out = self.net(z)                       # (N,1)
        if self.hard_inlet:
            a_in = _a_inlet(y)
            if self.inlet_ramp > 0:
                r = torch.clamp(t * Tmax / self.inlet_ramp, 0.0, 1.0)
                a_in = 1.0 + r * (a_in - 1.0)
            e = torch.exp(-x / self.inlet_blend)
            out = a_in * e + out * (1.0 - e)
        return out


# ──────────────────────────────────────────────
# Autograd helper
# ──────────────────────────────────────────────
def grad(u, v):
    return torch.autograd.grad(
        u, v,
        grad_outputs=torch.ones_like(u),
        create_graph=True,
        retain_graph=True,
    )[0]


# ──────────────────────────────────────────────
# PDE residual  ∂a/∂t + Vx ∂a/∂x - Dxx ∂²a/∂x² - Dyy ∂²a/∂y² = 0
# Note: t input is normalised to [0,1], so ∂a/∂t_phys = (1/Tmax) ∂a/∂t_norm
# ──────────────────────────────────────────────
def pde_residual(model, x, y, t):
    a    = model(x, y, t)
    a_t  = grad(a, t) / Tmax          # chain rule: dt_norm/dt_phys = 1/Tmax
    a_x  = grad(a, x)
    a_y  = grad(a, y)
    a_xx = grad(a_x, x)
    a_yy = grad(a_y, y)
    return a_t + Vx * a_x - Dxx * a_xx - Dyy * a_yy, a


# ──────────────────────────────────────────────
# Collocation sampling (interior)
# ──────────────────────────────────────────────
def sample_col(N):
    """
    Stratified + interface-focused interior sampling.
    Returns x, y, t as (N_total, 1) tensors with requires_grad.
    """
    N_bulk     = int(0.30 * N)
    N_plume    = int(0.35 * N)
    N_near     = int(0.20 * N)
    N_iface    = N - N_bulk - N_plume - N_near

    # --- bulk (uniform coverage) ---
    xb = torch.rand(N_bulk, 1) * Lx
    yb = torch.rand(N_bulk, 1) * Ly
    tb = torch.rand(N_bulk, 1)

    # --- plume core & interfaces ---
    xp = torch.rand(N_plume, 1) * Lx
    n_core  = N_plume // 2
    n_iface = N_plume - n_core
    yp = torch.cat([
        y_lo + (y_hi - y_lo) * torch.rand(n_core, 1),          # plume interior
        torch.cat([
            y_lo + torch.randn(n_iface // 2, 1) * 0.06,        # lower interface
            y_hi + torch.randn(n_iface - n_iface // 2, 1) * 0.06,  # upper interface
        ], dim=0).clamp(0, Ly),
    ], dim=0)
    tp = torch.cat([
        torch.rand(N_plume // 2, 1) ** 2,           # early times
        1 - torch.rand(N_plume - N_plume // 2, 1) ** 2,  # late times
    ], dim=0)

    # --- near-inlet (x < 1.5) ---
    xn = torch.rand(N_near, 1) * 1.5
    yn = torch.rand(N_near, 1) * Ly
    tn = torch.rand(N_near, 1)

    # --- interface clusters (sharp gradient region) ---
    xi = torch.rand(N_iface, 1) * Lx
    yi = torch.cat([
        y_lo + torch.randn(N_iface // 2, 1) * 0.04,
        y_hi + torch.randn(N_iface - N_iface // 2, 1) * 0.04,
    ], dim=0).clamp(0, Ly)
    ti = torch.rand(N_iface, 1)

    # --- inlet boundary layer (N_INLET_COL; x < 0.6 dm, dense at x -> 0, on the plume edges) ---
    m = N_INLET_COL
    xl = 0.6 * torch.rand(m, 1) ** 2
    n_e = int(0.6 * m)
    yl = torch.cat([
        torch.where(torch.rand(n_e, 1) < 0.5, torch.full((n_e, 1), y_lo), torch.full((n_e, 1), y_hi))
        + torch.randn(n_e, 1) * 0.15,
        torch.rand(m - n_e, 1) * Ly,
    ], dim=0)
    tl = torch.cat([torch.rand(m // 2, 1), torch.rand(m - m // 2, 1) ** 2], dim=0)

    x = torch.cat([xb, xp, xn, xi, xl], dim=0).clamp(0, Lx)
    y = torch.cat([yb, yp, yn, yi, yl], dim=0).clamp(0, Ly)
    t = torch.cat([tb, tp, tn, ti, tl], dim=0).clamp(0, 1)

    return (x.to(device).requires_grad_(True),
            y.to(device).requires_grad_(True),
            t.to(device).requires_grad_(True))


# ──────────────────────────────────────────────
# Boundary / initial condition sampling
# ──────────────────────────────────────────────
def _a_inlet(y_vals):
    """Mixing ratio at x = 0 (1 = ambient end-member, 0 = plume), following CORE2D's
    linear ramp between the ambient and plume nodes (see PLUME_RAMP)."""
    a0, p0, p1, a1 = PLUME_RAMP
    f = (torch.clamp((y_vals - a0) / (p0 - a0), 0.0, 1.0)
         * torch.clamp((a1 - y_vals) / (a1 - p1), 0.0, 1.0))
    return 1.0 - f


def sample_bc_inlet(N):
    """Dirichlet BC at x=0."""
    x = torch.zeros(N, 1)
    t = torch.rand(N, 1)

    # Concentrate sampling near the two interfaces
    n_iface = N // 3
    n_rest  = N - n_iface
    y_rest  = torch.rand(n_rest, 1) * Ly
    y_iface = torch.cat([
        y_lo + torch.randn(n_iface // 2, 1) * 0.05,
        y_hi + torch.randn(n_iface - n_iface // 2, 1) * 0.05,
    ], dim=0).clamp(0, Ly)
    y = torch.cat([y_rest, y_iface], dim=0)[:N]

    a = _a_inlet(y)
    if INLET_RAMP > 0:      # switch from end-member 1 (a = 1) over INLET_RAMP days
        r = torch.clamp(t * Tmax / INLET_RAMP, 0.0, 1.0)
        a = 1.0 + r * (a - 1.0)
    return x.to(device), y.to(device), t.to(device), a.to(device)


def sample_ic(N):
    """
    IC: entire domain filled with end-member 1 at t=0  →  a = 1 everywhere.
    (The problem slide states CA_i=0.5, CB_i=0.2, P_AB=1.0, which is end-member 1.)
    Concentrate extra points near the plume interfaces so the network learns
    that a=1 holds right up to y_lo and y_hi at t=0.
    """
    n_bulk  = int(0.7 * N)
    n_iface = N - n_bulk

    # Bulk uniform
    x_b = torch.rand(n_bulk, 1) * Lx
    y_b = torch.rand(n_bulk, 1) * Ly

    # Interface clusters at y_lo and y_hi
    y_i = torch.cat([
        y_lo + torch.randn(n_iface // 2, 1) * 0.06,
        y_hi + torch.randn(n_iface - n_iface // 2, 1) * 0.06,
    ], dim=0).clamp(0, Ly)
    x_i = torch.rand(n_iface, 1) * Lx

    x = torch.cat([x_b, x_i], dim=0)
    y = torch.cat([y_b, y_i], dim=0)
    t = torch.zeros(N, 1)
    a = torch.ones(N, 1)     # a=1: domain starts as end-member 1
    return x.to(device), y.to(device), t.to(device), a.to(device)


def sample_bc_neumann_y(N):
    """Neumann BC: ∂a/∂y = 0 at y=0 and y=Ly (zero flux, no-flow walls)."""
    x = torch.rand(N, 1) * Lx
    t = torch.rand(N, 1)
    y_bot = torch.zeros(N // 2, 1)
    y_top = torch.full((N - N // 2, 1), Ly)
    y = torch.cat([y_bot, y_top], dim=0)
    return (x.to(device).requires_grad_(False),
            y.to(device).requires_grad_(True),
            t.to(device).requires_grad_(False))


def sample_bc_outlet(N):
    """Neumann BC: ∂a/∂x = 0 at x=Lx (outflow condition)."""
    x = torch.full((N, 1), Lx).requires_grad_(True)
    y = torch.rand(N, 1) * Ly
    t = torch.rand(N, 1)
    return (x.to(device).requires_grad_(True),
            y.to(device),
            t.to(device))


# ──────────────────────────────────────────────
# Combined loss
# ──────────────────────────────────────────────
def loss_fn(model):
    # ── PDE interior ──
    x, y, t = sample_col(N_COL)
    res, a   = pde_residual(model, x, y, t)
    # NONDIMENSIONAL RESIDUAL (2026-12-14): pde_residual() returns mol/L/day; times
    # Tmax it is in mol/L, like the IC/BC errors.  Raw, a residual as large as the
    # equation's own terms scored ~1e-6 and the optimiser could ignore the PDE (found in
    # the kinetic scripts).  PDE weights are therefore 1 and 1/3 (were 15 and 5 on the
    # raw residual; the near-inlet : interior ratio is kept).
    res = Tmax * res
    if CAUSAL_EPS > 0:
        loss_pde, wmin = causal_mean(res ** 2, t)
    else:
        loss_pde, wmin = torch.mean(res ** 2), 1.0

    # Near-inlet PDE emphasis
    mask_near = (x.detach() < 1.5).float()
    loss_near = (causal_mean(mask_near * res ** 2, t)[0] if CAUSAL_EPS > 0
                 else torch.mean(mask_near * res ** 2))

    # ── Inlet Dirichlet BC ──
    xb, yb, tb, ab = sample_bc_inlet(N_BC)
    loss_bc = torch.mean((model(xb, yb, tb) - ab) ** 2)

    # ── IC ──
    xi, yi, ti, ai = sample_ic(N_IC)
    loss_ic = torch.mean((model(xi, yi, ti) - ai) ** 2)

    # ── Neumann BC at y=0 and y=Ly ──
    xn, yn, tn = sample_bc_neumann_y(N_NEU)
    a_neu      = model(xn, yn, tn)
    a_y_neu    = torch.autograd.grad(
        a_neu, yn,
        grad_outputs=torch.ones_like(a_neu),
        create_graph=True,
    )[0]
    loss_neu = torch.mean(a_y_neu ** 2)

    # ── Outlet Neumann BC ──
    xo, yo, to_ = sample_bc_outlet(N_OUT)
    a_out  = model(xo, yo, to_)
    a_x_out = torch.autograd.grad(
        a_out, xo,
        grad_outputs=torch.ones_like(a_out),
        create_graph=True,
    )[0]
    loss_out = torch.mean(a_x_out ** 2)

    # ── Weighted total ──
    loss = (
         1.0 * loss_pde
      +  (1/3) * loss_near
      + BC_WEIGHT * loss_bc
      + IC_WEIGHT * loss_ic
      +  2.0 * loss_neu
      +  1.0 * loss_out
    )
    return loss, {
        "pde": loss_pde.item(),
        "near": loss_near.item(),
        "bc": loss_bc.item(),
        "ic": loss_ic.item(),
        "neu": loss_neu.item(),
        "out": loss_out.item(),
        "wmin": wmin,
    }


# ──────────────────────────────────────────────
# Training
# ──────────────────────────────────────────────
def train(n_epochs=40000, lr=1e-3, model_dir="model", init_ckpt=None):
    model = PINN(hidden=256, n_layers=5, n_fourier=64).to(device)
    if init_ckpt:
        model.load_state_dict(torch.load(init_ckpt, map_location=device, weights_only=True), strict=True)
        print(f"  Initialised from {init_ckpt}")
    opt   = torch.optim.Adam(model.parameters(), lr=lr)
    if init_ckpt:   # warm-up: a fresh Adam at full lr wrecks a converged model
        warm = min(2000, max(1, n_epochs // 10))
        sched = torch.optim.lr_scheduler.SequentialLR(opt, [
            torch.optim.lr_scheduler.LinearLR(opt, start_factor=0.01, total_iters=warm),
            torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, n_epochs - warm), eta_min=lr * 0.01)],
            milestones=[warm])
    else:
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=n_epochs, eta_min=lr * 0.01)
    os.makedirs(model_dir, exist_ok=True)

    history = []
    for epoch in range(n_epochs):
        model.train()
        loss, parts = loss_fn(model)
        opt.zero_grad()
        loss.backward()
        # Gradient clipping for stability
        torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
        opt.step()
        sched.step()

        history.append(loss.item())

        if epoch % 1000 == 0:
            print(
                f"Epoch {epoch:5d} | Loss {loss.item():.4e} | "
                f"PDE {parts['pde']:.3e} | BC {parts['bc']:.3e} | "
                f"IC {parts['ic']:.3e} | Neu {parts['neu']:.3e} | LR {sched.get_last_lr()[0]:.2e}"
                + (f" | causal w_min={parts['wmin']:.2f}" if CAUSAL_EPS > 0 else "")
            )

        if epoch % 5000 == 0 and epoch > 0:
            torch.save(model.state_dict(),
                       os.path.join(model_dir, f"pinn_desimoni_v4_ep{epoch}.pth"))

    torch.save(model.state_dict(),
               os.path.join(model_dir, "pinn_desimoni_v4_final.pth"))
    return model, history


# ──────────────────────────────────────────────
# Chemistry: De Simoni equilibrium speciation
#   u = a*u1 + (1-a)*u2
#   u = CA - CB
#   CA * CB = K   (equilibrium)
#   → CB = (-u + sqrt(u²+4K)) / 2
#   → CA = u + CB
# ──────────────────────────────────────────────
def compute_species(a_np):
    u  = a_np * u1 + (1.0 - a_np) * u2
    disc = np.sqrt(u ** 2 + 4.0 * K)
    CB = (-u + disc) / 2.0
    CA = u + CB
    return CA, CB


# ──────────────────────────────────────────────
# Analytical reference (steady-state, large Pe)
# De Simoni eq. 20: a = 0.5*(1 - erf(η/2))
# where η = sqrt(Pe) * y / sqrt(x),  Pe = Vx/Dyy
# adapted for our geometry: plume at y_centre with
# mixing-zone reference coordinate
# ──────────────────────────────────────────────
def analytical_steady(x_val, y_arr):
    """Mixing ratio at steady state along a transverse profile at x=x_val."""
    Pe   = Vx / Dyy
    y_c  = (y_lo + y_hi) / 2.0         # plume centre
    d    = (y_hi - y_lo) / 2.0         # half-width of inflow slot

    # Superposition of two error-function fronts (one per interface)
    eta_lo = np.sqrt(Pe / x_val) * (y_arr - y_lo)
    eta_hi = np.sqrt(Pe / x_val) * (y_arr - y_hi)

    from scipy.special import erf
    a = 0.5 * (1.0 - erf(eta_lo / 2.0)) - 0.5 * (1.0 - erf(eta_hi / 2.0))
    return np.clip(a, 0, 1)


# ──────────────────────────────────────────────
# Plotting helpers
# ──────────────────────────────────────────────
fig_dir = "figures"
os.makedirs(fig_dir, exist_ok=True)


@torch.no_grad()
def plot_2d_snapshots(model):
    """2-D spatial maps of mixing ratio a and species CA, CB at several times."""
    nx, ny = 200, 80
    xs = np.linspace(0, Lx, nx)
    ys = np.linspace(0, Ly, ny)
    XX, YY = np.meshgrid(xs, ys)

    fig, axes = plt.subplots(3, 3, figsize=(15, 10))
    t_vals = [0.05, 0.2, 1.0]   # normalised times (× Tmax for physical)

    for col, t_norm in enumerate(t_vals):
        xf = torch.tensor(XX.ravel()[:, None], dtype=torch.float32, device=device)
        yf = torch.tensor(YY.ravel()[:, None], dtype=torch.float32, device=device)
        tf = torch.full_like(xf, t_norm)

        a_pred = model(xf, yf, tf).cpu().numpy().reshape(ny, nx)
        CA, CB = compute_species(a_pred)

        t_days = t_norm * Tmax
        for row, (field, title, cmap) in enumerate([
            (a_pred, f"Mixing ratio a,  t={t_days:.0f} d", "RdBu"),
            (CA,     f"C_A,             t={t_days:.0f} d", "Reds"),
            (CB,     f"C_B,             t={t_days:.0f} d", "Blues"),
        ]):
            ax = axes[row, col]
            im = ax.contourf(XX, YY, field, levels=40, cmap=cmap)
            fig.colorbar(im, ax=ax)
            ax.set_title(title, fontsize=9)
            ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
            # Mark the plume boundaries
            ax.axhline(y_lo, color="k", lw=0.7, ls="--")
            ax.axhline(y_hi, color="k", lw=0.7, ls="--")

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "2d_snapshots_v4.png"), dpi=150)
    plt.close(fig)
    print("Saved 2d_snapshots_v4.png")


@torch.no_grad()
def plot_transverse_profiles(model):
    """Transverse profiles of a at several x, compared to analytical steady-state."""
    ny  = 200
    ys  = np.linspace(0, Ly, ny)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)

    for ax, x0 in zip(axes, [2.0, 5.0, 9.0]):
        xf = torch.full((ny, 1), x0, dtype=torch.float32, device=device)
        yf = torch.tensor(ys[:, None], dtype=torch.float32, device=device)
        tf = torch.ones(ny, 1, device=device)   # t=1 → steady state

        a_pinn = model(xf, yf, tf).cpu().numpy().flatten()
        a_ss   = analytical_steady(x0, ys)

        ax.plot(ys, a_pinn, label="PINN (t=Tmax)", lw=2)
        ax.plot(ys, a_ss,   label="Analytical SS", lw=1.5, ls="--")
        ax.axvline(y_lo, color="gray", lw=0.8, ls=":")
        ax.axvline(y_hi, color="gray", lw=0.8, ls=":")
        ax.set_title(f"x = {x0} m")
        ax.set_xlabel("y [m]")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.4)

    axes[0].set_ylabel("Mixing ratio a")
    fig.suptitle("Transverse profiles of a (PINN vs analytical steady-state)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "transverse_profiles_v4.png"), dpi=150)
    plt.close(fig)
    print("Saved transverse_profiles_v4.png")


@torch.no_grad()
def plot_breakthrough(model):
    """
    Breakthrough curves of CA and CB at THREE locations along the plume
    centreline (y = centre of plume = 2.0 dm) for x = 2, 4, 7 dm.

    Physics to expect:
    - At t=0 the whole domain is end-member 1 (CA=0.5, CB=0.2).
    - The plume inlet (a=0) continuously injects end-member 2.
    - At the plume centre, a drops from 1 → mixed steady-state value
      that is between 0 and 1 (controlled by transverse dispersion).
    - CA drops from 0.5 toward ~sqrt(K) from above; CB rises from 0.2.
    - Farther downstream (larger x) the transition is slower (later arrival).
    """
    t_phys = np.linspace(0, Tmax, 300)
    t_norm = t_phys / Tmax
    y_centre = (y_lo + y_hi) / 2.0   # = 2.0 dm

    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    colors  = ["#1b9e77", "#d95f02", "#7570b3"]
    x_locs  = [2.0, 4.0, 7.0]

    for ax, x0, col in zip(axes, x_locs, colors):
        xf = torch.full((300, 1), x0,       dtype=torch.float32, device=device)
        yf = torch.full((300, 1), y_centre, dtype=torch.float32, device=device)
        tf = torch.tensor(t_norm[:, None],   dtype=torch.float32, device=device)

        a_pred = model(xf, yf, tf).cpu().numpy()
        CA, CB = compute_species(a_pred)

        ax.plot(t_phys, CA, color=col, lw=2,       label=r"$C_A$")
        ax.plot(t_phys, CB, color=col, lw=2, ls="--", label=r"$C_B$")

        # Mark end-member values
        ax.axhline(CA1, color="gray", lw=0.7, ls=":",  alpha=0.7)
        ax.axhline(CB1, color="gray", lw=0.7, ls="--", alpha=0.7)
        ax.axhline(np.sqrt(K), color="k", lw=0.8, ls="-.",
                   label=r"$\sqrt{K_{eq}}$  (symmetric mixing)")

        ax.set_ylabel("Concentration")
        ax.set_title(f"Plume centre  y={y_centre} dm,  x={x0} dm", fontsize=10)
        ax.legend(fontsize=8, ncol=3, loc="upper right")
        ax.set_ylim(0.15, 0.55)
        ax.grid(True, alpha=0.4)

    axes[-1].set_xlabel("Time [days]")
    fig.suptitle(
        "De Simoni benchmark  –  PINN V4 breakthrough\n"
        r"IC: $C_A^i=0.5,\,C_B^i=0.2$ (end-member 1 everywhere)",
        fontsize=11
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "breakthrough_v4.png"), dpi=150)
    plt.close(fig)
    print("Saved breakthrough_v4.png")


@torch.no_grad()
def plot_loss_history(history):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.semilogy(history)
    ax.set_xlabel("Epoch"); ax.set_ylabel("Total loss")
    ax.set_title("Training loss history")
    ax.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "loss_history_v4.png"), dpi=150)
    plt.close(fig)
    print("Saved loss_history_v4.png")


# ──────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────
if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=40000)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--seed", type=int, default=None, help="torch/numpy seed (sets the Fourier matrix too); default unseeded")
    ap.add_argument("--inlet-ramp", type=float, default=0.0, help="inlet switch time [d] (recipe: 1); 0 = instant")
    ap.add_argument("--causal-eps", type=float, default=0.0, help="causal weighting (recipe: 1 in the first stage); 0 = off")
    ap.add_argument("--init-ckpt", default=None, help="continue from this checkpoint (LR warm-up)")
    ap.add_argument("--hard-walls", action="store_true", help="no-flow walls built into the network")
    ap.add_argument("--hard-inlet", action="store_true", help="inlet condition built into the network")
    ap.add_argument("--inlet-blend", type=float, default=INLET_BLEND, help="hard-inlet blend length [dm]")
    ap.add_argument("--bc-weight", type=float, default=BC_WEIGHT, help="inlet Dirichlet loss weight")
    ap.add_argument("--ic-weight", type=float, default=IC_WEIGHT, help="initial-condition loss weight")
    ap.add_argument("--n-inlet-col", type=int, default=N_INLET_COL, help="extra collocation points at the inlet")
    ap.add_argument("--ff-hi", type=int, default=FF_HI_N, help="extra high-frequency Fourier features in (x, y)")
    ap.add_argument("--ff-hi-sigma", type=float, default=FF_HI_SIGMA)
    ap.add_argument("--x-stretch", type=float, default=X_STRETCH, help="log stretch of x near the inlet, length [dm]")
    ap.add_argument("--n-col", type=int, default=N_COL)
    ap.add_argument("--n-bc", type=int, default=N_BC)
    ap.add_argument("--n-ic", type=int, default=N_IC)
    ap.add_argument("--n-neu", type=int, default=N_NEU)
    ap.add_argument("--n-out", type=int, default=N_OUT)
    ap.add_argument("--model-dir", default="model")
    ap.add_argument("--fig-dir", default=fig_dir)
    args = ap.parse_args()
    INLET_RAMP, CAUSAL_EPS = args.inlet_ramp, args.causal_eps
    HARD_WALLS, HARD_INLET, INLET_BLEND = args.hard_walls, args.hard_inlet, args.inlet_blend
    IC_WEIGHT = args.ic_weight
    BC_WEIGHT, N_INLET_COL, FF_HI_N, FF_HI_SIGMA, X_STRETCH = (args.bc_weight, args.n_inlet_col, args.ff_hi,
                                                              args.ff_hi_sigma, args.x_stretch)
    N_COL, N_BC, N_IC, N_NEU, N_OUT = args.n_col, args.n_bc, args.n_ic, args.n_neu, args.n_out
    fig_dir = args.fig_dir
    os.makedirs(fig_dir, exist_ok=True)
    if args.seed is not None:
        torch.manual_seed(args.seed); np.random.seed(args.seed)
    print(f"Options: seed={args.seed}, inlet ramp={INLET_RAMP} d, causal eps={CAUSAL_EPS}, "
          f"batch col/bc/ic/neu/out={N_COL}/{N_BC}/{N_IC}/{N_NEU}/{N_OUT}, init={args.init_ckpt}, "
          f"model_dir={args.model_dir}, fig_dir={fig_dir}")
    print(f"Hard BCs: walls={HARD_WALLS}, inlet={HARD_INLET} (blend {INLET_BLEND} dm)")
    print(f"Inlet: bc weight={BC_WEIGHT}, ic weight={IC_WEIGHT}, inlet col={N_INLET_COL}, hi-freq features={FF_HI_N} "
          f"(sigma {FF_HI_SIGMA}), x stretch={X_STRETCH} dm")
    print("=" * 60)
    print("De Simoni 2-D reactive-transport PINN  –  V4")
    print(f"  Domain   : [{0},{Lx}] x [{0},{Ly}] dm  x  [0,{Tmax}d]")
    print(f"  Plume    : y ∈ [{y_lo},{y_hi}] dm  (end-member 2, a=0)")
    print(f"  Outer    : y < {y_lo} and y > {y_hi}  (end-member 1, a=1)")
    print(f"  End-mbr 1: CA={CA1}, CB={CB1}  (outer bands + IC)")
    print(f"  End-mbr 2: CA={CA2}, CB={CB2}  (plume inlet)")
    print(f"  IC       : a=1 everywhere  (domain = end-member 1 at t=0)")
    print(f"  K_eq     : {K}  (CA·CB = K at equilibrium)")
    print("=" * 60)

    model, history = train(n_epochs=args.epochs, lr=args.lr, model_dir=args.model_dir,
                           init_ckpt=args.init_ckpt)

    plot_loss_history(history)
    plot_2d_snapshots(model)
    plot_transverse_profiles(model)
    plot_breakthrough(model)

    print(f"\nDone. Figures saved in ./{fig_dir}/")
