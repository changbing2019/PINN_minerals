"""Exact-transport baseline: difference between its semi-infinite (t <= 1 d) and finite-domain (t >= 2 d) forms in the
blending interval 1-2 d (2026-12-26), for the 2-D kinetic decks (same geometry and dispersion in all cases).
Output: ../../blend_check.txt

    python blend_check.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "2Dcases/kin"))
import exact_transport as E  # noqa: E402

torch.set_default_dtype(torch.float64)
et = E.ExactTransport(0.1, 0.5, 0.2, 10.0, 4.0, (1.2, 1.4, 2.6, 2.8)).double()
V, DL, _, L, _, h = et.par
nf = et.P.numel()
xs = np.concatenate([np.linspace(0, 1, 101), np.linspace(1, 10, 91)[1:]])
ys = np.linspace(0, 4, 401)
lines, worst = [], 0.0
for t in np.linspace(1.0, 2.0, 11):
    X = torch.tensor(xs).reshape(-1, 1); T = torch.full_like(X, t)
    tc = T; s = 2.0 * torch.sqrt(DL * tc); U = et.U
    b1 = (X - U * tc) / s; b2 = (X + U * tc) / s
    semi = (0.5 * torch.exp((V - U) * X / (2 * DL)) * E.erfc_(b1)
            + 0.5 * torch.exp((V + U) * X / (2 * DL) - b2 * b2) * E.erfcx_pos(torch.clamp(b2, min=0.0)))[:, :nf]
    cs = et.P * torch.exp(et.r1 * (X - L)) + et.Q * torch.exp(et.r2 * X)
    Em = torch.sin(et.beta * X) * torch.exp(-DL * et.beta ** 2 * tc)
    fin = cs + torch.exp(h * X - et.kappa * tc) * (Em @ et.B)
    cosY = torch.cos(et.kn[:nf].reshape(-1, 1) * torch.tensor(ys).reshape(1, -1))      # (nf, ny)
    d = ((semi - fin) * et.c[:nf]) @ cosY                                              # (nx, ny)
    m = float(d.abs().max()); worst = max(worst, m)
    lines.append(f"t = {t:.1f} d: max |a_semi - a_finite| over the domain = {m:.2e}")
lines.append(f"largest difference in the blending interval: {worst:.2e} (plume fraction a, range 0-1)")
txt = "\n".join(lines); print(txt)
(Path(__file__).resolve().parents[2] / "blend_check.txt").write_text(txt + "\n", encoding="utf-8")
