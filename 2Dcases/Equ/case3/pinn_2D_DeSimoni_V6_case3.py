"""
NOTE (published version, 2026-12-26). The network output a is the fraction of the AMBIENT water (a = 1 in the
initial water, a = 1 - f(y) at the inlet, u = a u_ambient + (1 - a) u_plume). The paper writes the mixing ratio
as the plume fraction, 1 - a; the transport equation and the De Simoni rate are the same for both. The paper's
network was trained in case1/ with the options given in README.md (exact walls, inlet weight 300, initial-
condition weight 150); case2/model and case3/model hold copies of it, and these scripts supply the chemistry
(compute_species) of E2 and E3.

pinn_2D_DeSimoni_V6_case3.py
============================
PINN for the 2-D reactive-transport benchmark (De Simoni et al., 2007).
CASE 3: two minerals  AB(s)  and  CB(s)

Problem definition
------------------
Domain         : 10 x 4 dm,  t in [0, 300] days
Reactions      : AB(s) -> A+ + B-    Keq_AB = CA*CB = 0.1
                 CB(s) -> C+ + B-    Keq_CB = CC*CB = 0.01

Inlet BC (x=0)
  y < 1.4 dm          end-member 1: CA=0.2, CB=0.5, CC=0.02   a=1
  1.4 <= y <= 2.6 dm  end-member 2: CA=0.5, CB=0.2, CC=0.05   a=0
  y > 2.6 dm          end-member 1: CA=0.2, CB=0.5, CC=0.02   a=1
  (CORE2D ramps linearly to the ambient nodes y = 1.2 / 2.8: effective band 1.3 - 2.7 dm; see PLUME_RAMP)

Equilibrium check (both end-members satisfy BOTH Keq):
  EM1: CA*CB=0.2*0.5=0.10  OK   CC*CB=0.02*0.5=0.010  OK
  EM2: CA*CB=0.5*0.2=0.10  OK   CC*CB=0.05*0.2=0.010  OK

Initial condition (t=0)
  Entire domain = end-member 1: CA=0.2, CB=0.5, CC=0.02  -> a=1

Wall BCs (y=0, y=Ly)  : da/dy = 0  (zero-flux)
Outlet BC  (x=Lx)     : da/dx = 0  (convective outflow)

Conservative component  (1 component for 3 species, 2 reactions)
  Stoichiometric matrix (rows=rxns, cols=A,B,C):
    rxn_AB: [+1, +1,  0]
    rxn_CB: [ 0, +1, +1]
  Null-space of S: u = [1, -1, 1]  =>  u = CA - CB + CC
  Invariant under rxn_AB: 1-1+0 = 0  OK
  Invariant under rxn_CB: 0-1+1 = 0  OK

  u1 = 0.2 - 0.5 + 0.02 = -0.28  (end-member 1)
  u2 = 0.5 - 0.2 + 0.05 = +0.35  (end-member 2)

Speciation  (closed-form, prettier than Case 2!)
  From equilibrium: CA = Keq_AB/CB,  CC = Keq_CB/CB
  Substitute into u = CA - CB + CC:
    Keq_AB/CB - CB + Keq_CB/CB = u
    (Keq_AB + Keq_CB)/CB - CB  = u
  => CB^2 + u*CB - (Keq_AB + Keq_CB) = 0
  => CB = [ -u + sqrt(u^2 + 4*(Keq_AB+Keq_CB)) ] / 2   (positive root)
     CA = Keq_AB / CB
     CC = Keq_CB / CB

Changes vs Case 1 (V4)
-----------------------
1.  Two minerals / two equilibrium constants (Keq_AB=0.1, Keq_CB=0.01)
2.  Three species (CA, CB, CC) — one more than Cases 1 & 2
3.  End-member concentrations updated
4.  Conservative component: u = CA-CB  ->  u = CA-CB+CC
5.  Speciation: quadratic in CB (same form as Case 1 but Keq -> Keq_AB+Keq_CB)
6.  Plots show CA, CB, CC instead of just CA, CB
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
# Physical parameters  (CASE 3)
# ──────────────────────────────────────────────
Vx   = 0.10      # advection velocity      [dm/day]
Dxx  = 0.50      # longitudinal dispersion  [dm^2/day]
Dyy  = 0.20      # transverse dispersion    [dm^2/day]

# CHANGE 1: two equilibrium constants
Keq_AB = 0.1     # CA * CB = Keq_AB
Keq_CB = 0.01    # CC * CB = Keq_CB
K_sum  = Keq_AB + Keq_CB   # = 0.11  (enters quadratic)

Lx   = 10.0      # domain length [dm]
Ly   =  4.0      # domain width  [dm]
Tmax = 300.0     # simulation time [days]

# CHANGE 2: end-member concentrations (3 species now)
CA1, CB1, CC1 = 0.2, 0.5, 0.02   # EM1: outer bands + IC
CA2, CB2, CC2 = 0.5, 0.2, 0.05   # EM2: plume

# CHANGE 3: conservative component  u = CA - CB + CC
u1 = CA1 - CB1 + CC1   # = -0.280
u2 = CA2 - CB2 + CC2   # = +0.350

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
# Network architecture  (unchanged)
# ──────────────────────────────────────────────
class PINN(nn.Module):
    """
    Fourier-feature enhanced MLP.
    Inputs : (x, y, t) normalised to [0,1].
    Output : mixing ratio a in (0,1) via Sigmoid.
    The mixing ratio a satisfies the same conservative transport PDE
    regardless of how many minerals are present.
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
    n_core = N_plume // 2
    n_if   = N_plume - n_core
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
# BC / IC sampling  (unchanged — a values identical)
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
    """IC: a=1 everywhere (domain = end-member 1: CA=0.2, CB=0.5, CC=0.02)."""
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
                os.path.join(model_dir, f"pinn_case3_ep{epoch}.pth"))

    torch.save(model.state_dict(),
        os.path.join(model_dir, "pinn_case3_final.pth"))
    return model, history


# ──────────────────────────────────────────────
# CHANGE 4 & 5: Chemistry — closed-form quadratic speciation
#
# With u = CA - CB + CC  and  CA=Keq_AB/CB,  CC=Keq_CB/CB:
#   Keq_AB/CB - CB + Keq_CB/CB = u
#   (Keq_AB + Keq_CB)/CB - CB  = u
#   CB^2 + u*CB - (Keq_AB + Keq_CB) = 0
#   CB = [ -u + sqrt(u^2 + 4*(Keq_AB+Keq_CB)) ] / 2   (positive root)
#   CA = Keq_AB / CB
#   CC = Keq_CB / CB
# ──────────────────────────────────────────────
def compute_species(a_np):
    """
    Vectorised speciation for Case 3 (two minerals).
    a_np : numpy array of mixing ratios, any shape.
    Returns CA, CB, CC arrays of the same shape.
    """
    u    = a_np * u1 + (1.0 - a_np) * u2      # conservative component
    disc = np.sqrt(u ** 2 + 4.0 * K_sum)      # discriminant
    CB   = (-u + disc) / 2.0                   # positive root of quadratic
    CA   = Keq_AB / CB                         # from AB equilibrium
    CC   = Keq_CB / CB                         # from CB equilibrium
    return CA, CB, CC


# ──────────────────────────────────────────────
# Analytical steady-state mixing ratio  (unchanged formula)
# ──────────────────────────────────────────────
def analytical_steady(x_val, y_arr):
    from scipy.special import erf
    Pe     = Vx / Dyy
    eta_lo = np.sqrt(Pe / x_val) * (y_arr - y_lo)
    eta_hi = np.sqrt(Pe / x_val) * (y_arr - y_hi)
    a = 0.5 * (1.0 - erf(eta_lo / 2.0)) - 0.5 * (1.0 - erf(eta_hi / 2.0))
    return np.clip(a, 0, 1)


# ──────────────────────────────────────────────
# Plotting helpers  (CHANGE 6: now show CA, CB, CC)
# ──────────────────────────────────────────────
fig_dir = "figures_case3"
os.makedirs(fig_dir, exist_ok=True)


@torch.no_grad()
def plot_2d_snapshots(model):
    """2-D spatial maps of a, CA, CB, CC at three times."""
    nx, ny = 200, 80
    xs = np.linspace(0, Lx, nx)
    ys = np.linspace(0, Ly, ny)
    XX, YY = np.meshgrid(xs, ys)

    fig, axes = plt.subplots(4, 3, figsize=(15, 14))
    t_vals = [0.05, 0.2, 1.0]

    for col, t_norm in enumerate(t_vals):
        xf = torch.tensor(XX.ravel()[:, None], dtype=torch.float32, device=device)
        yf = torch.tensor(YY.ravel()[:, None], dtype=torch.float32, device=device)
        tf = torch.full_like(xf, t_norm)

        a_pred      = model(xf, yf, tf).cpu().numpy().reshape(ny, nx)
        CA, CB, CC  = compute_species(a_pred)

        t_days = t_norm * Tmax
        for row, (field, title, cmap) in enumerate([
            (a_pred, f"Mixing ratio a,   t={t_days:.0f} d", "RdBu"),
            (CA,     f"C_A  [A+],        t={t_days:.0f} d", "Reds"),
            (CB,     f"C_B  [B-],        t={t_days:.0f} d", "Blues"),
            (CC,     f"C_C  [C+],        t={t_days:.0f} d", "Greens"),
        ]):
            ax = axes[row, col]
            im = ax.contourf(XX, YY, field, levels=40, cmap=cmap)
            fig.colorbar(im, ax=ax)
            ax.set_title(title, fontsize=9)
            ax.set_xlabel("x [dm]")
            ax.set_ylabel("y [dm]")
            ax.axhline(y_lo, color="k", lw=0.7, ls="--")
            ax.axhline(y_hi, color="k", lw=0.7, ls="--")

    fig.suptitle(
        "Case 3: AB(s)->A+B  &  CB(s)->C+B   "
        "Keq_AB=0.1, Keq_CB=0.01",
        fontsize=11
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "2d_snapshots_case3.png"), dpi=150)
    plt.close(fig)
    print("Saved 2d_snapshots_case3.png")


@torch.no_grad()
def plot_transverse_profiles(model):
    """Transverse profiles of a at x=2,5,9 dm vs analytical steady-state."""
    ny = 200
    ys = np.linspace(0, Ly, ny)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)

    for ax, x0 in zip(axes, [2.0, 5.0, 9.0]):
        xf = torch.full((ny, 1), x0,   dtype=torch.float32, device=device)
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
    fig.suptitle("Case 3: transverse profiles of a  (PINN vs analytical SS)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "transverse_profiles_case3.png"), dpi=150)
    plt.close(fig)
    print("Saved transverse_profiles_case3.png")


@torch.no_grad()
def plot_breakthrough(model):
    """
    Breakthrough curves at plume centreline (y=2.0 dm) for x=2, 4, 7 dm.
    Shows all three species CA, CB, CC.

    Expected behaviour (IC = end-member 1: CA=0.2, CB=0.5, CC=0.02):
    - a starts at 1 (EM1) and decays toward mixed steady-state
    - CA rises from 0.2 (EM1 low) toward mixed value
    - CB drops from 0.5 (EM1 high) toward mixed value
    - CC rises from 0.02 (EM1 low) toward mixed value
    - Farther downstream: transition delayed
    """
    t_phys   = np.linspace(0, Tmax, 300)
    t_norm   = t_phys / Tmax
    y_centre = (y_lo + y_hi) / 2.0   # 2.0 dm

    fig, axes = plt.subplots(3, 1, figsize=(9, 10), sharex=True)
    colors = ["#1b9e77", "#d95f02", "#7570b3"]

    for ax, x0, col in zip(axes, [2.0, 4.0, 7.0], colors):
        xf = torch.full((300, 1), x0,       dtype=torch.float32, device=device)
        yf = torch.full((300, 1), y_centre, dtype=torch.float32, device=device)
        tf = torch.tensor(t_norm[:, None],   dtype=torch.float32, device=device)

        a_pred      = model(xf, yf, tf).cpu().numpy()
        CA, CB, CC  = compute_species(a_pred)

        ax.plot(t_phys, CA, color=col,      lw=2,       label=r"$C_{A^+}$")
        ax.plot(t_phys, CB, color=col,      lw=2, ls="--", label=r"$C_{B^-}$")
        ax.plot(t_phys, CC, color="k",      lw=1.5, ls=":", label=r"$C_{C^+}$")

        # IC reference lines
        ax.axhline(CA1, color="#1b9e77", lw=0.6, ls=":", alpha=0.5)
        ax.axhline(CB1, color="#d95f02",  lw=0.6, ls=":", alpha=0.5)
        ax.axhline(CC1, color="k",        lw=0.6, ls=":", alpha=0.5)

        ax.set_ylabel("Concentration")
        ax.set_title(f"Plume centre  y={y_centre} dm,  x={x0} dm", fontsize=10)
        ax.legend(fontsize=8, ncol=3, loc="center right")
        ax.set_ylim(0.0, 0.60)
        ax.grid(True, alpha=0.4)

    axes[-1].set_xlabel("Time [days]")
    fig.suptitle(
        "Case 3: AB(s)->A+B  &  CB(s)->C+B\n"
        r"IC: $C_A^i=0.2,\;C_B^i=0.5,\;C_C^i=0.02$  (end-member 1)",
        fontsize=11
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "breakthrough_case3.png"), dpi=150)
    plt.close(fig)
    print("Saved breakthrough_case3.png")


@torch.no_grad()
def plot_species_vs_mixing_ratio(model):
    """
    Plot CA, CB, CC as functions of mixing ratio a at steady state (x=5 dm).
    This is the key De Simoni diagram showing nonlinear speciation vs
    the linear (non-reactive) reference.
    """
    a_arr = np.linspace(0, 1, 200)
    CA_eq, CB_eq, CC_eq = compute_species(a_arr)

    # Linear (non-reactive) reference
    CA_lin = a_arr * CA1 + (1 - a_arr) * CA2
    CB_lin = a_arr * CB1 + (1 - a_arr) * CB2
    CC_lin = a_arr * CC1 + (1 - a_arr) * CC2

    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    specs = [
        (CA_eq, CA_lin, r"$C_{A^+}$",  "#e41a1c"),
        (CB_eq, CB_lin, r"$C_{B^-}$",  "#377eb8"),
        (CC_eq, CC_lin, r"$C_{C^+}$",  "#4daf4a"),
    ]
    for ax, (eq, lin, label, col) in zip(axes, specs):
        ax.plot(a_arr, eq,  color=col, lw=2,       label=f"{label} (equil.)")
        ax.plot(a_arr, lin, color=col, lw=1.5, ls="--", label=f"{label} (non-reactive)")
        ax.axvline(0, color="gray", lw=0.5, ls=":")
        ax.axvline(1, color="gray", lw=0.5, ls=":")
        ax.set_xlabel("Mixing ratio  a")
        ax.set_ylabel("Concentration")
        ax.set_title(label)
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.4)

    fig.suptitle(
        "Case 3: equilibrium vs non-reactive speciation as function of a\n"
        "(nonlinearity drives dissolution/precipitation)",
        fontsize=11
    )
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "speciation_vs_a_case3.png"), dpi=150)
    plt.close(fig)
    print("Saved speciation_vs_a_case3.png")


@torch.no_grad()
def plot_loss_history(history):
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.semilogy(history)
    ax.set_xlabel("Epoch")
    ax.set_ylabel("Total loss")
    ax.set_title("Training loss history — Case 3")
    ax.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "loss_history_case3.png"), dpi=150)
    plt.close(fig)
    print("Saved loss_history_case3.png")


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
    print("De Simoni 2-D PINN  —  Case 3: AB(s)+CB(s) two minerals")
    print(f"  Domain    : [0,{Lx}] x [0,{Ly}] dm  x  [0,{Tmax}d]")
    print(f"  Plume     : y in [{y_lo},{y_hi}] dm  (end-member 2, a=0)")
    print(f"  End-mbr 1 : CA={CA1}, CB={CB1}, CC={CC1}  (outer + IC)")
    print(f"  End-mbr 2 : CA={CA2}, CB={CB2}, CC={CC2}  (plume)")
    print(f"  Keq_AB    : {Keq_AB}  (CA*CB)")
    print(f"  Keq_CB    : {Keq_CB}  (CC*CB)")
    print(f"  u = CA-CB+CC:  u1={u1:.4f},  u2={u2:.4f}")

    # Self-test
    CA_t1, CB_t1, CC_t1 = compute_species(np.array([[1.0]]))
    CA_t0, CB_t0, CC_t0 = compute_species(np.array([[0.0]]))
    print(f"  Speciation a=1: CA={CA_t1[0,0]:.4f}, CB={CB_t1[0,0]:.4f}, CC={CC_t1[0,0]:.4f}")
    print(f"  Speciation a=0: CA={CA_t0[0,0]:.4f}, CB={CB_t0[0,0]:.4f}, CC={CC_t0[0,0]:.4f}")
    print("=" * 60)

    # Generate speciation plot (no training needed)
    plot_species_vs_mixing_ratio(None)   # uses analytic speciation only

    model, history = train(n_epochs=args.epochs, lr=args.lr, model_dir=args.model_dir,
                           init_ckpt=args.init_ckpt)

    plot_loss_history(history)
    plot_2d_snapshots(model)
    plot_transverse_profiles(model)
    plot_breakthrough(model)

    print(f"\nDone. Figures saved in ./{fig_dir}/")
