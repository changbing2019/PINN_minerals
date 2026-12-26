"""E1 follow-up: where the precipitate lies (continuous problem) and how the PINN meets the inlet and
wall conditions.

  * P_rate(300 d) of the PINN and of the exact a in x bands [0, .05], [.05, .2], [.2, .6], [.6, 2], [2, 10]
    (Gauss-Legendre in x and t on the panels of audit_A_equ2d_B_gradients.py with extra breaks; y uniform
    trapezoid, 1024 intervals for the exact a, 512 for the PINN)
  * PINN inlet: max |a(0, y, t) - a_in(y)|, int a_y^2 dy at x = 0, 0.05, 0.1 dm (exact for comparison)
  * PINN walls: rms a_y at y = 0 and y = Ly
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from common import gl_panels
from e1_common import E1
from audit_A_equ2d_B_gradients import TB, exact_domain_rate, pinn_domain_rate, trap_y

OUT = Path(__file__).resolve().parent / "results"
BANDS = [0, 0.05, 0.2, 0.6, 2.0, 10.0]

e = E1()
tq, wt = gl_panels(TB, 12)
ye, wye = trap_y(e.Ly, 1024)
yp, wyp = trap_y(e.Ly, 512)
res = {"bands": {}}
for a, b in zip(BANDS[:-1], BANDS[1:]):
    brk = [0, 1e-3, 3e-3, 0.01, 0.03, 0.05] if a == 0 else list(np.linspace(a, b, 4))
    xq, wx = gl_panels(brk, 16)
    pe = float(wt @ exact_domain_rate(e, xq, wx, ye, wye, tq))
    pp = float(wt @ pinn_domain_rate(e, xq, wx, yp, wyp, tq))
    res["bands"][f"{a}-{b}"] = dict(exact=pe, pinn=pp, ratio=pp / pe)
    print(a, b, round(pe, 3), round(pp, 3), round(pp / pe, 3), flush=True)

y, wy = trap_y(e.Ly, 4000)
a_in = 1.0 - np.clip((y - 1.2) / 0.2, 0, 1) * np.clip((2.8 - y) / 0.2, 0, 1)
res["inlet"] = []
for t in (1.0, 10.0, 100.0, 300.0):
    p0 = e.pinn(np.zeros_like(y), y, np.full_like(y, t))
    r = dict(t=t, max_abs_a_minus_target=float(np.abs(p0["a"] - a_in).max()),
             rms_a_minus_target=float(np.sqrt(wy @ (p0["a"] - a_in) ** 2 / e.Ly)),
             target_int_ay2=10.0)
    for x in (0.0, 0.05, 0.1):
        p = e.pinn(np.full_like(y, x), y, np.full_like(y, t))
        q = e.exact(np.full_like(y, x), y, np.full_like(y, t))
        r[f"pinn_int_ay2_x{x}"] = float(wy @ p["ay"] ** 2)
        r[f"exact_int_ay2_x{x}"] = float(wy @ q["ay"] ** 2)
        r[f"pinn_int_rate_x{x}"] = float(wy @ e.rate(p))
        r[f"exact_int_rate_x{x}"] = float(wy @ e.rate(q))
    res["inlet"].append(r)
    print({k: round(v, 4) for k, v in r.items()}, flush=True)

xs = np.linspace(0, 10, 2001)
res["walls"] = []
for t in (10.0, 100.0, 300.0):
    for yw in (0.0, e.Ly):
        p = e.pinn(xs, np.full_like(xs, yw), np.full_like(xs, t))
        res["walls"].append(dict(t=t, y=yw, rms_ay=float(np.sqrt(np.mean(p["ay"] ** 2))),
                                 max_abs_ay=float(np.abs(p["ay"]).max())))
print(res["walls"])
(OUT / "e1_where.json").write_text(json.dumps(res, indent=1))
