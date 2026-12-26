"""
Exact solution of the linear 2-D transport of the plume mixing fraction a(x, y, t),
used as a baseline under the 2-D kinetic PINNs (2026-12-23).

Problem (what CORE2D solves for an inert tracer in the harmonized 2-D decks):

    a_t + V a_x = D_L a_xx + D_T a_yy,     0 < x < L, 0 < y < Ly, t > 0
    a(x, y, 0) = 0                          initial water everywhere
    a(0, y, t) = f(y)                       inlet, switched on at t = 0 (no ramp)
    a_x(L, y, t) = 0                        free outflow
    a_y(x, 0, t) = a_y(x, Ly, t) = 0        no-flux walls

f(y) is CORE2D's inlet profile: 1 on the plume nodes, 0 on the ambient nodes, linear
in between (`plume_ramp`).  Cosine modes in y satisfy the walls exactly:

    a = sum_n f_n cos(n pi y / Ly) S_n(x, t),   lambda_n = D_T (n pi / Ly)^2

where S_n solves the 1-D problem with first-order decay lambda_n, S_n(0, t) = 1:

  * t <= 1 d: the semi-infinite solution (Bear 1972; van Genuchten & Alves 1982),
        S = 1/2 e^{(V-U)x/2D} erfc((x-Ut)/2sqrt(Dt)) + 1/2 e^{(V+U)x/2D} erfc((x+Ut)/2sqrt(Dt)),
    U = sqrt(V^2 + 4 D lambda).  The outlet is not felt yet (checked: < 1e-8).
  * t >= 2 d: the finite-domain solution with the outflow condition, steady state plus an
    eigenfunction series:  S = c_s(x) + e^{hx - kappa t} sum_m b_m sin(beta_m x) e^{-D beta_m^2 t},
    h = V/2D, kappa = V^2/4D + lambda, beta_m from beta cos(beta L) + h sin(beta L) = 0.
  * 1-2 d: smooth blend (smoothstep) of the two; they agree to ~1e-8 there.

Modes above N_FIN use the semi-infinite form at all times (the outlet term is ~e^{-UL}).

Checked against CORE2D's inert tracer C in harmonized/K1_k1e-3 (a = (C - 0.01)/0.99):
field RMSE 0.004 (x >= 2.5 dm: 1e-4), node NSE 0.998 / 0.99997 / 1.00000 at x = 2 / 4 / 7 dm,
t50 at x = 2 dm 3.97 vs 4.01 d.  The semi-infinite form alone gave RMSE 0.04 downstream.

All tables are torch buffers, so a checkpoint carries its baseline.
"""
import math

import numpy as np
import torch
import torch.nn as nn
from scipy.optimize import brentq

T_SEMI, T_FIN = 1.0, 2.0     # [d] semi-infinite form below T_SEMI, finite-domain above T_FIN


def _trap(f, x, axis=-1):
    return np.trapezoid(f, x, axis=axis) if hasattr(np, "trapezoid") else np.trapz(f, x, axis=axis)


_SQRT_PI = math.sqrt(math.pi)


_NR = (-1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806,
       0.27886807, -1.13520398, 1.48851587, -0.82215223, 0.17087277)


def erfcx_pos(z):
    """Scaled complementary error function e^{z^2} erfc(z) for z >= 0 (Numerical Recipes
    `erfcc` rational approximation, fractional error < 1.2e-7 in exact arithmetic), built
    from plain torch ops: on this CUDA build torch.erfc / special.erfcx / ndtr tails need
    NVRTC or underflow.  Checked against scipy 2026-12-23: max relative error 3.3e-7 (CPU and CUDA)."""
    t = 1.0 / (1.0 + 0.5 * z)
    p = _NR[-1]
    for c in reversed(_NR[:-1]):
        p = c + t * p
    return t * torch.exp(p)


def erfc_(z):
    """erfc for any z, via erf (z < 0) or erfcx_pos (z >= 0)."""
    zp = torch.clamp(z, min=0.0)
    return torch.where(z < 0.0, 1.0 - torch.erf(z), torch.exp(-zp * zp) * erfcx_pos(zp))


class ExactTransport(nn.Module):
    def __init__(self, V, DL, DT, L, Ly, plume_ramp, n_modes=256, n_fin=24, n_eig=120):
        super().__init__()
        a0, p0, p1, a1 = plume_ramp
        n = np.arange(n_modes + 1)
        yq = np.linspace(0.0, Ly, 400001)
        f = np.clip((yq - a0) / (p0 - a0), 0, 1) * np.clip((a1 - yq) / (a1 - p1), 0, 1)
        c = np.array([_trap(f * np.cos(k * np.pi * yq / Ly), yq) for k in n]) / Ly
        c[1:] *= 2.0
        lam = DT * (n * np.pi / Ly) ** 2
        U = np.sqrt(V * V + 4.0 * lam * DL)
        h = V / (2.0 * DL)
        # finite-domain tables for modes 0..n_fin
        nf = n_fin + 1
        r1 = (V + U[:nf]) / (2 * DL)
        r2 = (V - U[:nf]) / (2 * DL)
        P = np.zeros(nf); Q = np.zeros(nf)
        for i in range(nf):     # c_s = P e^{r1 (x-L)} + Q e^{r2 x};  c_s(0) = 1, c_s'(L) = 0
            P[i], Q[i] = np.linalg.solve([[np.exp(-r1[i] * L), 1.0], [r1[i], r2[i] * np.exp(r2[i] * L)]], [1.0, 0.0])
        beta = np.array([brentq(lambda b: b * np.cos(b * L) + h * np.sin(b * L),
                                (m - 0.5) * np.pi / L + 1e-12, m * np.pi / L - 1e-12)
                         for m in range(1, n_eig + 1)])
        xq = np.linspace(0.0, L, 40001)
        S = np.sin(np.outer(beta, xq))
        norm = _trap(S ** 2, xq)
        B = np.zeros((nf, n_eig))
        for i in range(nf):
            cs = P[i] * np.exp(r1[i] * (xq - L)) + Q[i] * np.exp(r2[i] * xq)
            B[i] = _trap(-cs * np.exp(-h * xq) * S, xq) / norm
        f32 = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32)
        self.register_buffer("par", f32([V, DL, DT, L, Ly, h]))
        self.register_buffer("c", f32(c))
        self.register_buffer("kn", f32(n * np.pi / Ly))
        self.register_buffer("U", f32(U))
        self.register_buffer("r1", f32(r1)); self.register_buffer("r2", f32(r2))
        self.register_buffer("P", f32(P)); self.register_buffer("Q", f32(Q))
        self.register_buffer("kappa", f32(h * h * DL + lam[:nf]))
        self.register_buffer("beta", f32(beta))
        self.register_buffer("B", f32(B.T))           # (n_eig, nf), for a matmul

    def forward(self, x, y, t):
        """a(x, y, t) for column tensors x, y, t of shape (n, 1)."""
        return (self.modes(x, t) * self.c * torch.cos(self.kn * y)).sum(dim=1, keepdim=True)

    def modes(self, x, t):
        """S_n(x, t), n = 0..N, shape (n, N+1): a = sum_n c_n cos(k_n y) S_n(x, t).  Lets a caller
        evaluate many y for the same (x, t) (e.g. analysis/equ2d_exact_reference.py)."""
        V, DL, _, L, _, h = self.par
        nf = self.P.numel()
        tc = torch.clamp(t, min=1e-9)
        s = 2.0 * torch.sqrt(DL * tc)
        U = self.U                                           # (N+1,)
        b1 = (x - U * tc) / s
        b2 = (x + U * tc) / s
        semi = (0.5 * torch.exp((V - U) * x / (2 * DL)) * erfc_(b1)
                + 0.5 * torch.exp((V + U) * x / (2 * DL) - b2 * b2) * erfcx_pos(torch.clamp(b2, min=0.0)))
        # finite domain, modes 0..n_fin
        cs = self.P * torch.exp(self.r1 * (x - L)) + self.Q * torch.exp(self.r2 * x)
        E = torch.sin(self.beta * x) * torch.exp(-DL * self.beta ** 2 * tc)      # (n, n_eig)
        fin = cs + torch.exp(h * x - self.kappa * tc) * (E @ self.B)             # (n, nf)
        w = torch.clamp((t - T_SEMI) / (T_FIN - T_SEMI), 0.0, 1.0)
        w = w * w * (3.0 - 2.0 * w)
        low = (1.0 - w) * semi[:, :nf] + w * fin
        return torch.cat([low, semi[:, nf:]], dim=1)
