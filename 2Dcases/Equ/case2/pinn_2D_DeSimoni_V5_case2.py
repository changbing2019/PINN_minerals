"""
NOTE (published version, 2026-12-26). The network output a is the fraction of the AMBIENT water (a = 1 in the
initial water, a = 1 - f(y) at the inlet, u = a u_ambient + (1 - a) u_plume). The paper writes the mixing ratio
as the plume fraction, 1 - a; the transport equation and the De Simoni rate are the same for both. The paper's
network was trained in case1/ with the options given in README.md (exact walls, inlet weight 300, initial-
condition weight 150); case2/model and case3/model hold copies of it, and these scripts supply the chemistry
(compute_species) of E2 and E3.

pinn_2D_DeSimoni_V5_case2.py
============================
PINN for the 2-D reactive-transport benchmark (De Simoni et al., 2007).
CASE 2: mineral A2B(s)  <->  2A+ + B2-

Problem definition
------------------
Domain        : 10 x 4 dm,  t in [0, 300] days
Reaction      : A2B(s) <-> 2A+ + B2-     Keq = CA^2 * CB = 0.005

Inlet BC (x=0)
  y < 1.4 dm          end-member 1: CA=0.1,    CB=0.5   a = 1
  1.4 <= y <= 2.6 dm  end-member 2: CA=0.2236, CB=0.1   a = 0
  y > 2.6 dm          end-member 1: CA=0.1,    CB=0.5   a = 1
  (CORE2D ramps linearly to the ambient nodes y = 1.2 / 2.8: effective band 1.3 - 2.7 dm; see PLUME_RAMP)

Equilibrium check (both end-members satisfy Keq=0.005):
  EM1: 0.1^2 * 0.5   = 0.005  OK
  EM2: 0.2236^2 * 0.1 = 0.005  OK  (0.2236 = sqrt(0.005/0.1))

Initial condition (t=0)
  Entire domain filled with end-member 1: CA=0.1, CB=0.5  -> a = 1

Wall BCs (y=0, y=Ly)  : da/dy = 0  (zero-flux)
Outlet BC  (x=Lx)     : da/dx = 0  (convective outflow)

Conservative component
  Stoichiometry: 1 mol A2B dissolved -> dCA=+2, dCB=+1
  => u = CA - 2*CB  is invariant under reaction
  u1 = 0.1  - 2*0.5  = -0.900   (end-member 1)
  u2 = 0.2236 - 2*0.1 = +0.0236 (end-member 2)

Speciation (given u, solve for CB then CA)
  CA = u + 2*CB
  (u + 2*CB)^2 * CB = Keq
  4*CB^3 + 4u*CB^2 + u^2*CB - Keq = 0   (cubic, solved with np.roots)

Changes vs Case 1 (V4)
-----------------------
1.  Keq: 0.1 -> 0.005
2.  End-member concentrations updated (swapped role of A and B)
3.  Conservative component: u = CA-CB  ->  u = CA-2*CB  (stoichiometry)
4.  Speciation: closed-form quadratic  ->  cubic via np.roots()
5.  Breakthrough plot y-limits adjusted for new concentration ranges
"""

import os
import numpy as np
import torch
import torch.nn as nn
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ──────────────────────────────────────────────
# Device
# ──────────────────────────────────────────────
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Using device: {device}")

# ──────────────────────────────────────────────
# Physical parameters  (CASE 2)
# ──────────────────────────────────────────────
Vx   = 0.10      # advection velocity     [dm/day]
Dxx  = 0.50      # longitudinal dispersion [dm^2/day]
Dyy  = 0.20      # transverse dispersion   [dm^2/day]
# CHANGE 1: new equilibrium constant for A2B -> 2A+ + B2-
K    = 0.005     # Keq = CA^2 * CB

Lx   = 10.0      # domain length [dm]
Ly   =  4.0      # domain width  [dm]
Tmax = 300.0     # simulation time [days]

# CHANGE 2: end-member concentrations
# End-member 1 (outer bands y<1.4, y>2.6 and initial condition)
CA1, CB1 = 0.1,    0.5     # CA1^2*CB1 = 0.005  OK
# End-member 2 (centre plume 1.4<=y<=2.6)
CA2, CB2 = 0.2236, 0.1     # CA2^2*CB2 = 0.005  OK  (CA2 = sqrt(K/CB2))

# CHANGE 3: conservative component for stoichiometry 2A + B
#   dissolving 1 mol A2B -> dCA=+2, dCB=+1 => CA - 2*CB = const
u1 = CA1 - 2.0 * CB1   # = 0.1 - 1.0 = -0.900
u2 = CA2 - 2.0 * CB2   # = 0.2236 - 0.2 = +0.0236

# Plume boundaries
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
# Hard boundary conditions of the shared mixing-ratio network (2026-12-24): see
# 2Dcases/Equ/case1/pinn_2D_DeSimoni_V4.py.  Read from the checkpoint's 'hard' buffer.
HARD_WALLS = False
HARD_INLET = False
INLET_BLEND = 0.5      # [dm]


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
# Network architecture  (unchanged from V4)
# ──────────────────────────────────────────────
class PINN(nn.Module):
    """
    Fourier-feature enhanced MLP.
    Inputs: (x, y, t) normalised to [0,1].
    Output: mixing ratio a in (0,1) via Sigmoid.
    """
    def __init__(self, hidden=256, n_layers=5, n_fourier=64):
        super().__init__()
        self.B = nn.Parameter(
            torch.randn(3, n_fourier) * 2.0,
            requires_grad=False
        )
        # extra high-frequency features of the E1 script's --ff-hi option (none unless a checkpoint has them)
        self.B2 = nn.Parameter(torch.zeros(3, 0), requires_grad=False)
        in_dim = 2 * n_fourier
        layers = [nn.Linear(in_dim, hidden), nn.Tanh()]
        for _ in range(n_layers - 1):
            layers += [nn.Linear(hidden, hidden), nn.Tanh()]
        layers += [nn.Linear(hidden, 1), nn.Sigmoid()]
        self.net = nn.Sequential(*layers)
        self._init_weights()
        # [hard walls, hard inlet, inlet blend length (dm), inlet ramp (d)] - saved with the model
        self.register_buffer("hard", torch.tensor([float(HARD_WALLS), float(HARD_INLET),
                                                   float(INLET_BLEND), float(INLET_RAMP)]))
        self.register_buffer("xmap", torch.zeros(1))      # E1 script's --x-stretch length [dm]; 0 = linear x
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
        if "B2" not in sd:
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
        yn = (1.0 - torch.cos(np.pi * y / Ly)) / 2.0 if self.hard_walls else y / Ly
        xn = (torch.log1p(x / self.x_stretch) / np.log1p(Lx / self.x_stretch)) if self.x_stretch > 0 else x / Lx
        return torch.cat([xn, yn, t], dim=1)

    def forward(self, x, y, t):
        inp = self._normalise(x, y, t)
        z   = inp @ self.B
        if self.B2.shape[1] > 0:
            z = torch.cat([z, inp @ self.B2], dim=1)
        z   = torch.cat([torch.sin(z), torch.cos(z)], dim=1)
        out = self.net(z)
        if self.hard_inlet:
            a_in = _a_inlet(y)
            if self.inlet_ramp > 0:
                r = torch.clamp(t * Tmax / self.inlet_ramp, 0.0, 1.0)
                a_in = 1.0 + r * (a_in - 1.0)
            e = torch.exp(-x / self.inlet_blend)
            out = a_in * e + out * (1.0 - e)
        return out


# ──────────────────────────────────────────────
# Autograd helper  (unchanged)
# ──────────────────────────────────────────────
def grad(u, v):
    return torch.autograd.grad(
        u, v,
        grad_outputs=torch.ones_like(u),
        create_graph=True,
        retain_graph=True,
    )[0]


# ──────────────────────────────────────────────
# PDE residual  (unchanged — a is still conservative)
# da/dt + Vx*da/dx - Dxx*d2a/dx2 - Dyy*d2a/dy2 = 0
# ──────────────────────────────────────────────
def pde_residual(model, x, y, t):
    a    = model(x, y, t)
    a_t  = grad(a, t) / Tmax
    a_x  = grad(a, x)
    a_y  = grad(a, y)
    a_xx = grad(a_x, x)
    a_yy = grad(a_y, y)
    return a_t + Vx * a_x - Dxx * a_xx - Dyy * a_yy, a


# ──────────────────────────────────────────────
# Collocation sampling  (unchanged)
# ──────────────────────────────────────────────
def sample_col(N):
    N_bulk  = int(0.30 * N)
    N_plume = int(0.35 * N)
    N_near  = int(0.20 * N)
    N_iface = N - N_bulk - N_plume - N_near

    xb = torch.rand(N_bulk, 1) * Lx
    yb = torch.rand(N_bulk, 1) * Ly
    tb = torch.rand(N_bulk, 1)

    xp = torch.rand(N_plume, 1) * Lx
    n_core  = N_plume // 2
    n_if    = N_plume - n_core
    yp = torch.cat([
        y_lo + (y_hi - y_lo) * torch.rand(n_core, 1),
        torch.cat([
            y_lo + torch.randn(n_if // 2, 1) * 0.06,
            y_hi + torch.randn(n_if - n_if // 2, 1) * 0.06,
        ], dim=0).clamp(0, Ly),
    ], dim=0)
    tp = torch.cat([
        torch.rand(N_plume // 2, 1) ** 2,
        1 - torch.rand(N_plume - N_plume // 2, 1) ** 2,
    ], dim=0)

    xn = torch.rand(N_near, 1) * 1.5
    yn = torch.rand(N_near, 1) * Ly
    tn = torch.rand(N_near, 1)

    xi = torch.rand(N_iface, 1) * Lx
    yi = torch.cat([
        y_lo + torch.randn(N_iface // 2, 1) * 0.04,
        y_hi + torch.randn(N_iface - N_iface // 2, 1) * 0.04,
    ], dim=0).clamp(0, Ly)
    ti = torch.rand(N_iface, 1)

    x = torch.cat([xb, xp, xn, xi], dim=0).clamp(0, Lx)
    y = torch.cat([yb, yp, yn, yi], dim=0).clamp(0, Ly)
    t = torch.cat([tb, tp, tn, ti], dim=0).clamp(0, 1)

    return (x.to(device).requires_grad_(True),
            y.to(device).requires_grad_(True),
            t.to(device).requires_grad_(True))


# ──────────────────────────────────────────────
# BC / IC sampling  (unchanged — a values are identical)
# ──────────────────────────────────────────────
def _a_inlet(y_vals):
    """Mixing ratio at x = 0 (1 = ambient end-member, 0 = plume), following CORE2D's
    linear ramp between the ambient and plume nodes (see PLUME_RAMP)."""
    a0, p0, p1, a1 = PLUME_RAMP
    f = (torch.clamp((y_vals - a0) / (p0 - a0), 0.0, 1.0)
         * torch.clamp((a1 - y_vals) / (a1 - p1), 0.0, 1.0))
    return 1.0 - f


def sample_bc_inlet(N):
    x = torch.zeros(N, 1)
    t = torch.rand(N, 1)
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
    """IC: a=1 everywhere (domain = end-member 1: CA=0.1, CB=0.5)."""
    n_bulk  = int(0.7 * N)
    n_iface = N - n_bulk
    x_b = torch.rand(n_bulk, 1) * Lx
    y_b = torch.rand(n_bulk, 1) * Ly
    y_i = torch.cat([
        y_lo + torch.randn(n_iface // 2, 1) * 0.06,
        y_hi + torch.randn(n_iface - n_iface // 2, 1) * 0.06,
    ], dim=0).clamp(0, Ly)
    x_i = torch.rand(n_iface, 1) * Lx
    x = torch.cat([x_b, x_i], dim=0)
    y = torch.cat([y_b, y_i], dim=0)
    t = torch.zeros(N, 1)
    a = torch.ones(N, 1)
    return x.to(device), y.to(device), t.to(device), a.to(device)


def sample_bc_neumann_y(N):
    x = torch.rand(N, 1) * Lx
    t = torch.rand(N, 1)
    y_bot = torch.zeros(N // 2, 1)
    y_top = torch.full((N - N // 2, 1), Ly)
    y = torch.cat([y_bot, y_top], dim=0)
    return (x.to(device).requires_grad_(False),
            y.to(device).requires_grad_(True),
            t.to(device).requires_grad_(False))


def sample_bc_outlet(N):
    x = torch.full((N, 1), Lx)
    y = torch.rand(N, 1) * Ly
    t = torch.rand(N, 1)
    return (x.to(device).requires_grad_(True),
            y.to(device),
            t.to(device))


# ──────────────────────────────────────────────
# Loss  (unchanged)
# ──────────────────────────────────────────────
def loss_fn(model):
    x, y, t = sample_col(N_COL)
    res, _  = pde_residual(model, x, y, t)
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
    mask_near = (x.detach() < 1.5).float()
    loss_near = (causal_mean(mask_near * res ** 2, t)[0] if CAUSAL_EPS > 0
                 else torch.mean(mask_near * res ** 2))

    xb, yb, tb, ab = sample_bc_inlet(N_BC)
    loss_bc = torch.mean((model(xb, yb, tb) - ab) ** 2)

    xi, yi, ti, ai = sample_ic(N_IC)
    loss_ic = torch.mean((model(xi, yi, ti) - ai) ** 2)

    xn, yn, tn = sample_bc_neumann_y(N_NEU)
    a_neu   = model(xn, yn, tn)
    a_y_neu = torch.autograd.grad(
        a_neu, yn, grad_outputs=torch.ones_like(a_neu), create_graph=True)[0]
    loss_neu = torch.mean(a_y_neu ** 2)

    xo, yo, to_ = sample_bc_outlet(N_OUT)
    a_out   = model(xo, yo, to_)
    a_x_out = torch.autograd.grad(
        a_out, xo, grad_outputs=torch.ones_like(a_out), create_graph=True)[0]
    loss_out = torch.mean(a_x_out ** 2)

    loss = (1.0 * loss_pde + (1/3) * loss_near + 20.0 * loss_bc
          + 10.0 * loss_ic  + 2.0 * loss_neu  + 1.0  * loss_out)
    return loss, {
        "pde": loss_pde.item(), "near": loss_near.item(),
        "bc":  loss_bc.item(),  "ic":   loss_ic.item(),
        "neu": loss_neu.item(), "out": loss_out.item(), "wmin": wmin,
    }


# ──────────────────────────────────────────────
# Training  (unchanged)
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
        torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
        opt.step()
        sched.step()
        history.append(loss.item())

        if epoch % 1000 == 0:
            print(
                f"Epoch {epoch:5d} | Loss {loss.item():.4e} | "
                f"PDE {parts['pde']:.3e} | BC {parts['bc']:.3e} | "
                f"IC {parts['ic']:.3e} | Neu {parts['neu']:.3e} | "
                f"LR {sched.get_last_lr()[0]:.2e}"
                + (f" | causal w_min={parts['wmin']:.2f}" if CAUSAL_EPS > 0 else "")
            )
        if epoch % 5000 == 0 and epoch > 0:
            torch.save(model.state_dict(),
                os.path.join(model_dir, f"pinn_case2_ep{epoch}.pth"))

    torch.save(model.state_dict(),
        os.path.join(model_dir, "pinn_case2_final.pth"))
    return model, history


# ──────────────────────────────────────────────
# CHANGE 4: Chemistry — cubic speciation for A2B -> 2A+ + B2-
#
#   u = a*u1 + (1-a)*u2          (linear mixing of component)
#   u = CA - 2*CB                (definition)
#   CA^2 * CB = Keq              (equilibrium)
#
#   Substituting CA = u + 2*CB:
#     (u + 2*CB)^2 * CB = Keq
#     4*CB^3 + 4u*CB^2 + u^2*CB - Keq = 0
#
#   Solved with np.roots(); take smallest real positive root for CB,
#   then CA = u + 2*CB.
# ──────────────────────────────────────────────
def compute_species(a_np):
    """
    Vectorised speciation for A2B -> 2A+ + B2-.
    a_np : numpy array of mixing ratios, any shape.
    Returns CA, CB arrays of the same shape.
    """
    orig_shape = a_np.shape
    a_flat = a_np.ravel()
    u_flat = a_flat * u1 + (1.0 - a_flat) * u2   # conservative component

    CA_out = np.empty_like(u_flat)
    CB_out = np.empty_like(u_flat)

    for i, u_val in enumerate(u_flat):
        # Cubic: 4*CB^3 + 4u*CB^2 + u^2*CB - Keq = 0
        coeffs = [4.0, 4.0 * u_val, u_val ** 2, -K]
        roots  = np.roots(coeffs)
        # Keep real, positive roots; pick the smallest (physically consistent)
        real_pos = sorted(
            [r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 1e-14]
        )
        CB = real_pos[0]
        CA = u_val + 2.0 * CB
        # Failsafe: if CA turns negative, try next root
        for CB_try in real_pos[1:]:
            if CA < 0:
                CB = CB_try
                CA = u_val + 2.0 * CB
        CA_out[i] = CA
        CB_out[i] = CB

    return CA_out.reshape(orig_shape), CB_out.reshape(orig_shape)


# ──────────────────────────────────────────────
# Analytical reference — steady-state mixing ratio
# (formula unchanged; only Dyy and Pe differ)
# ──────────────────────────────────────────────
def analytical_steady(x_val, y_arr):
    from scipy.special import erf
    Pe     = Vx / Dyy
    eta_lo = np.sqrt(Pe / x_val) * (y_arr - y_lo)
    eta_hi = np.sqrt(Pe / x_val) * (y_arr - y_hi)
    a = 0.5 * (1.0 - erf(eta_lo / 2.0)) - 0.5 * (1.0 - erf(eta_hi / 2.0))
    return np.clip(a, 0, 1)


# ──────────────────────────────────────────────
# Plotting helpers
# ──────────────────────────────────────────────
fig_dir = "figures_case2"
os.makedirs(fig_dir, exist_ok=True)


@torch.no_grad()
def plot_2d_snapshots(model):
    """2-D spatial maps of a, CA, CB at three times."""
    nx, ny = 200, 80
    xs = np.linspace(0, Lx, nx)
    ys = np.linspace(0, Ly, ny)
    XX, YY = np.meshgrid(xs, ys)

    fig, axes = plt.subplots(3, 3, figsize=(15, 10))
    t_vals = [0.05, 0.2, 1.0]

    for col, t_norm in enumerate(t_vals):
        xf = torch.tensor(XX.ravel()[:, None], dtype=torch.float32, device=device)
        yf = torch.tensor(YY.ravel()[:, None], dtype=torch.float32, device=device)
        tf = torch.full_like(xf, t_norm)

        a_pred = model(xf, yf, tf).cpu().numpy().reshape(ny, nx)
        CA, CB = compute_species(a_pred)

        t_days = t_norm * Tmax
        for row, (field, title, cmap) in enumerate([
            (a_pred, f"Mixing ratio a,  t={t_days:.0f} d", "RdBu"),
            (CA,     f"C_A  [A+],       t={t_days:.0f} d", "Reds"),
            (CB,     f"C_B  [B2-],      t={t_days:.0f} d", "Blues"),
        ]):
            ax = axes[row, col]
            im = ax.contourf(XX, YY, field, levels=40, cmap=cmap)
            fig.colorbar(im, ax=ax)
            ax.set_title(title, fontsize=9)
            ax.set_xlabel("x [dm]")
            ax.set_ylabel("y [dm]")
            ax.axhline(y_lo, color="k", lw=0.7, ls="--")
            ax.axhline(y_hi, color="k", lw=0.7, ls="--")

    fig.suptitle("Case 2: A2B -> 2A+ + B2-   Keq=0.005", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "2d_snapshots_case2.png"), dpi=150)
    plt.close(fig)
    print("Saved 2d_snapshots_case2.png")


@torch.no_grad()
def plot_transverse_profiles(model):
    """Transverse profiles of a at x=2,5,9 dm vs analytical steady-state."""
    ny = 200
    ys = np.linspace(0, Ly, ny)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)

    for ax, x0 in zip(axes, [2.0, 5.0, 9.0]):
        xf = torch.full((ny, 1), x0,  dtype=torch.float32, device=device)
        yf = torch.tensor(ys[:, None], dtype=torch.float32, device=device)
        tf = torch.ones(ny, 1, device=device)

        a_pinn = model(xf, yf, tf).cpu().numpy().flatten()
        a_ss   = analytical_steady(x0, ys)

        ax.plot(ys, a_pinn, lw=2,       label="PINN (t=Tmax)")
        ax.plot(ys, a_ss,  lw=1.5, ls="--", label="Analytical SS")
        ax.axvline(y_lo, color="gray", lw=0.8, ls=":")
        ax.axvline(y_hi, color="gray", lw=0.8, ls=":")
        ax.set_title(f"x = {x0} dm")
        ax.set_xlabel("y [dm]")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.4)

    axes[0].set_ylabel("Mixing ratio a")
    fig.suptitle("Case 2: transverse profiles of a  (PINN vs analytical SS)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "transverse_profiles_case2.png"), dpi=150)
    plt.close(fig)
    print("Saved transverse_profiles_case2.png")


@torch.no_grad()
def plot_breakthrough(model):
    """
    Breakthrough curves at plume centreline (y=2.0 dm) for x=2, 4, 7 dm.

    Expected behaviour (IC = end-member 1: CA=0.1, CB=0.5):
    - a starts at 1 (EM1) and relaxes toward the mixed steady-state (< 1)
      as the plume (a=0, EM2) penetrates by transverse dispersion.
    - CA rises from 0.1 toward mixed value (~0.13-0.22 depending on x).
    - CB drops from 0.5 toward mixed value.
    - Farther downstream: transition is delayed (larger x = later arrival).
    """
    t_phys   = np.linspace(0, Tmax, 300)
    t_norm   = t_phys / Tmax
    y_centre = (y_lo + y_hi) / 2.0   # = 2.0 dm

    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    colors = ["#1b9e77", "#d95f02", "#7570b3"]

    for ax, x0, col in zip(axes, [2.0, 4.0, 7.0], colors):
        xf = torch.full((300, 1), x0,       dtype=torch.float32, device=device)
        yf = torch.full((300, 1), y_centre, dtype=torch.float32, device=device)
        tf = torch.tensor(t_norm[:, None],   dtype=torch.float32, device=device)

        a_pred = model(xf, yf, tf).cpu().numpy()
        CA, CB = compute_species(a_pred)

        ax.plot(t_phys, CA, color=col, lw=2,        label=r"$C_{A^+}$")
        ax.plot(t_phys, CB, color=col, lw=2, ls="--", label=r"$C_{B^{2-}}$")

        # Reference lines: IC values (end-member 1)
        ax.axhline(CA1, color="gray", lw=0.7, ls=":",  alpha=0.7,
                   label=f"IC: CA={CA1}")
        ax.axhline(CB1, color="gray", lw=0.7, ls="--", alpha=0.7,
                   label=f"IC: CB={CB1}")

        ax.set_ylabel("Concentration")
        ax.set_title(f"Plume centre  y={y_centre} dm,  x={x0} dm", fontsize=10)
        ax.legend(fontsize=8, ncol=2, loc="center right")
        # CHANGE 5: y-limits for Case 2 concentrations
        ax.set_ylim(0.05, 0.60)
        ax.grid(True, alpha=0.4)

    axes[-1].set_xlabel("Time [days]")
    fig.suptitle(
        "Case 2: A2B -> 2A+ + B2-   Keq=0.005\n"
        r"IC: $C_A^i=0.1,\;C_B^i=0.5$  (end-member 1 everywhere)",
        fontsize=11
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "breakthrough_case2.png"), dpi=150)
    plt.close(fig)
    print("Saved breakthrough_case2.png")


@torch.no_grad()
def plot_loss_history(history):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.semilogy(history)
    ax.set_xlabel("Epoch")
    ax.set_ylabel("Total loss")
    ax.set_title("Training loss history — Case 2")
    ax.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "loss_history_case2.png"), dpi=150)
    plt.close(fig)
    print("Saved loss_history_case2.png")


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
    ap.add_argument("--n-col", type=int, default=N_COL)
    ap.add_argument("--n-bc", type=int, default=N_BC)
    ap.add_argument("--n-ic", type=int, default=N_IC)
    ap.add_argument("--n-neu", type=int, default=N_NEU)
    ap.add_argument("--n-out", type=int, default=N_OUT)
    ap.add_argument("--model-dir", default="model")
    ap.add_argument("--fig-dir", default=fig_dir)
    args = ap.parse_args()
    INLET_RAMP, CAUSAL_EPS = args.inlet_ramp, args.causal_eps
    N_COL, N_BC, N_IC, N_NEU, N_OUT = args.n_col, args.n_bc, args.n_ic, args.n_neu, args.n_out
    fig_dir = args.fig_dir
    os.makedirs(fig_dir, exist_ok=True)
    if args.seed is not None:
        torch.manual_seed(args.seed); np.random.seed(args.seed)
    print(f"Options: seed={args.seed}, inlet ramp={INLET_RAMP} d, causal eps={CAUSAL_EPS}, "
          f"batch col/bc/ic/neu/out={N_COL}/{N_BC}/{N_IC}/{N_NEU}/{N_OUT}, init={args.init_ckpt}, "
          f"model_dir={args.model_dir}, fig_dir={fig_dir}")
    print("=" * 60)
    print("De Simoni 2-D PINN  —  Case 2: A2B(s) -> 2A+ + B2-")
    print(f"  Domain   : [0,{Lx}] x [0,{Ly}] dm  x  [0,{Tmax}d]")
    print(f"  Plume    : y in [{y_lo},{y_hi}] dm  (end-member 2, a=0)")
    print(f"  End-mbr 1: CA={CA1}, CB={CB1}  (outer bands + IC)")
    print(f"  End-mbr 2: CA={CA2}, CB={CB2}  (plume inlet)")
    print(f"  Keq      : {K}  (CA^2 * CB)")
    print(f"  u1={u1:.4f}, u2={u2:.4f}  (CA - 2*CB)")
    # Quick self-test
    CA_t, CB_t = compute_species(np.array([[1.0],[0.5],[0.0]]))
    print(f"  Speciation check: a=1 -> CA={CA_t[0,0]:.4f}, CB={CB_t[0,0]:.4f}")
    print(f"                    a=0 -> CA={CA_t[2,0]:.4f}, CB={CB_t[2,0]:.4f}")
    print("=" * 60)

    model, history = train(n_epochs=args.epochs, lr=args.lr, model_dir=args.model_dir,
                           init_ckpt=args.init_ckpt)

    plot_loss_history(history)
    plot_2d_snapshots(model)
    plot_transverse_profiles(model)
    plot_breakthrough(model)

    print(f"\nDone. Figures saved in ./{fig_dir}/")
