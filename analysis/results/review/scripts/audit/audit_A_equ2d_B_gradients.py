"""Task A (iii) and Task B: 2-D equilibrium case E1 (PINN of the mixing ratio a, paper checkpoint
2Dcases/Equ/case1/model/pinn_desimoni_v4_final.pth) against the exact series solution.

A (iii)  Mineral two ways, for the PINN and for the exact a:
           P_rate     = int_0^T int S''(a) (D_L a_x^2 + D_T a_y^2) dA dt     (De Simoni; paper's method)
           P_implied  = I - O - W - [int c(a(T)) dA - int c(a(0)) dA]       (solute balance of c = c_B(a), c_A(a))
         with I, O the advective + dispersive fluxes V c - D_L c'(a) a_x at x = 0, L and W the wall fluxes.
         For any a, S + P_rate - (I - O - W) = int int S'(a) res(a) dA dt, so P_rate - P_implied is the
         transport residual of the network weighted by S'(a); it vanishes for the exact a.
B        Transverse lines x = 0.2, 0.4, 1.0, 2.0 dm at t = 100, 300 d: int a_y^2 dy, int a_x^2 dy,
         int rate dy, 10-90 % width of the plume fraction 1 - a at each band edge; domain integral of the
         rate at 100 and 300 d.

Quadrature: x Gauss-Legendre on panels [0, .01, .03, .1, .3, 1, 2, 3, 5, 7, 10] (16 nodes/panel, check 8);
y uniform trapezoid (exact solution 1024 intervals, which integrates products of its 256 cosine modes
exactly; PINN 512, check 256); t Gauss-Legendre on panels [0, 1e-4, 1e-3, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20,
50, 100, 150, 200, 250, 300] d (12 nodes/panel, check 6).  Exact gradients: autograd (fluxes, lines) and
forward-mode AD of the mode functions S_n(x, t) (domain rate integral).

    python audit_A_equ2d_B_gradients.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import torch
from torch.func import jvp

from common import col, gl_panels, read_masol
from e1_common import E1

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
XB = [0, 0.01, 0.03, 0.1, 0.3, 1, 2, 3, 5, 7, 10]
TB = [0, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 150, 200, 250, 300]
LINES_X, LINES_T = (0.2, 0.4, 1.0, 2.0), (100.0, 300.0)


def trap_y(Ly, n):
    y = np.linspace(0.0, Ly, n + 1)
    w = np.full(n + 1, Ly / n)
    w[[0, -1]] *= 0.5
    return y, w


# ---------------------------------------------------------------------------
def exact_domain_rate(e, xq, wx, yq, wy, times, chunk=32):
    """int rate dA of the exact a at each time, via the mode functions (forward-mode AD in x)."""
    et = e.et
    c, kn = et.c.detach().numpy(), et.kn.detach().numpy()
    cosY, sinY = np.cos(np.outer(kn, yq)), np.sin(np.outer(kn, yq))        # (N+1, ny)
    out = []
    for i in range(0, len(times), chunk):
        t = times[i:i + chunk]
        X, T = np.meshgrid(xq, t, indexing="xy")                            # (nt, nx)
        xx, tt = col(X.ravel()), col(T.ravel())
        S, Sx = jvp(lambda z: et.modes(z, tt), (xx,), (torch.ones_like(xx),))
        S, Sx = S.detach().numpy() * c, Sx.detach().numpy() * c
        f = S @ cosY                                                         # plume fraction
        fx = Sx @ cosY
        fy = -(S * kn) @ sinY
        r = e.chem.curvature(1.0 - f) * (e.DL * fx ** 2 + e.DT * fy ** 2)    # (nt*nx, ny)
        r = (r @ wy).reshape(len(t), len(xq))
        out.append(r @ wx)
    return np.concatenate(out)


def pinn_domain_rate(e, xq, wx, yq, wy, times):
    X, Y = [a.ravel() for a in np.meshgrid(xq, yq, indexing="ij")]
    w = np.outer(wx, wy).ravel()
    return np.array([w @ e.rate(e.pinn(X, Y, np.full_like(X, t))) for t in times])


def balance(e, which, xq, wx, yq, wy, tq, wt):
    """Solute balance of c_A(a), c_B(a): storage, fluxes, implied mineral (per unit water volume)."""
    ev = getattr(e, which)
    X, Y = [a.ravel() for a in np.meshgrid(xq, yq, indexing="ij")]
    wXY = np.outer(wx, wy).ravel()
    a0 = ev(X, Y, np.zeros_like(X), need_x=False, need_y=False)["a"]
    aT = ev(X, Y, np.full_like(X, e.T), need_x=False, need_y=False)["a"]
    Yb, Tb = [a.ravel() for a in np.meshgrid(yq, tq, indexing="ij")]
    wYT = np.outer(wy, wt).ravel()
    b0 = ev(np.zeros_like(Yb), Yb, Tb, need_y=False)
    bL = ev(np.full_like(Yb, e.L), Yb, Tb, need_y=False)
    Xw, Tw = [a.ravel() for a in np.meshgrid(xq, tq, indexing="ij")]
    wXT = np.outer(wx, wt).ravel()
    w0 = ev(Xw, np.zeros_like(Xw), Tw, need_x=False)
    w1 = ev(Xw, np.full_like(Xw, e.Ly), Tw, need_x=False)
    res = {}
    for k, s in enumerate(e.solutes):
        flux = lambda b: e.V * e.conc(b["a"], k) - e.DL * e.dconc(b["a"], k) * b["ax"]
        r = dict(storage=wXY @ (e.conc(aT, k) - e.conc(a0, k)),
                 in_adv=wYT @ (e.V * e.conc(b0["a"], k)),
                 in_disp=wYT @ (-e.DL * e.dconc(b0["a"], k) * b0["ax"]),
                 outflow=wYT @ flux(bL),
                 walls=wXT @ (e.DT * e.dconc(w0["a"], k) * w0["ay"] - e.DT * e.dconc(w1["a"], k) * w1["ay"]))
        r["net_in"] = r["in_adv"] + r["in_disp"] - r["outflow"] - r["walls"]
        r["mineral_implied"] = r["net_in"] - r["storage"]
        res[s] = r
    return res


# ---------------------------------------------------------------------------
def width_10_90(y, f):
    """10-90 % width of the rise of f at the lower (y < 2) and upper (y > 2) band edge."""
    out = []
    for m in (y <= 2.0 + 1e-12, y >= 2.0 - 1e-12):
        yy, ff = y[m], f[m]
        if yy[0] > 1.0:                       # upper edge: mirror so f rises with yy
            yy, ff = (4.0 - yy)[::-1], ff[::-1]
        g = (ff - ff.min()) / (ff.max() - ff.min())
        cross = lambda lev: float(np.interp(lev, np.maximum.accumulate(g), yy))
        out.append(cross(0.9) - cross(0.1))
    return out


def lines(e):
    y, wy = trap_y(e.Ly, 4000)
    rows = []
    for t in LINES_T:
        for x in LINES_X:
            r = dict(x=x, t=t)
            for lab in ("pinn", "exact"):
                v = getattr(e, lab)(np.full_like(y, x), y, np.full_like(y, t))
                r[f"{lab}_int_ay2"] = wy @ v["ay"] ** 2
                r[f"{lab}_int_ax2"] = wy @ v["ax"] ** 2
                r[f"{lab}_int_rate"] = wy @ e.rate(v)
                r[f"{lab}_int_rate_T"] = wy @ (e.chem.curvature(v["a"]) * e.DT * v["ay"] ** 2)
                r[f"{lab}_width_lo"], r[f"{lab}_width_hi"] = width_10_90(y, 1.0 - v["a"])
                r[f"{lab}_f_centre"] = float(1.0 - v["a"][np.argmin(np.abs(y - 2.0))])
                r[f"{lab}_f_wall"] = float(1.0 - v["a"][0])
            for q in ("int_ay2", "int_ax2", "int_rate", "width_lo", "width_hi", "f_centre"):
                r[f"ratio_{q}"] = r[f"pinn_{q}"] / r[f"exact_{q}"]
            rows.append(r)
    return rows


def core2d_e1(e):
    """CORE2D (E1_ref): its own solute balance (OUTmasol) and the 300-d mineral (OUTmix)."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from audit_A_kinetic import core2d
    return core2d(Path(__file__).resolve().parents[5] / "2Dcases/harmonized/E1_ref", 2)


if __name__ == "__main__":
    e = E1()
    res = {"ckpt": str(e.ckpt), "hard_flags": e.hard}
    res["B_lines"] = lines(e)
    for r in res["B_lines"]:
        print({k: round(v, 4) for k, v in r.items()}, flush=True)
    for lev, (nx, nt, nyp) in (("fine", (16, 12, 512)), ("check", (8, 6, 256))):
        xq, wx = gl_panels(XB, nx)
        tq, wt = gl_panels(TB, nt)
        ye, wye = trap_y(e.Ly, 1024)
        yp, wyp = trap_y(e.Ly, nyp)
        # domain-integrated rate: quadrature times plus the two Task-B times
        rp = pinn_domain_rate(e, xq, wx, yp, wyp, tq)
        rx = exact_domain_rate(e, xq, wx, ye, wye, tq)
        k100 = tq <= 100.0
        d = dict(P_rate_pinn_300=float(wt @ rp), P_rate_exact_300=float(wt @ rx),
                 P_rate_pinn_100=float(wt[k100] @ rp[k100]), P_rate_exact_100=float(wt[k100] @ rx[k100]))
        bt = np.array(LINES_T)
        d["rate_domain_pinn"] = dict(zip(map(str, bt), pinn_domain_rate(e, xq, wx, yp, wyp, bt).tolist()))
        d["rate_domain_exact"] = dict(zip(map(str, bt), exact_domain_rate(e, xq, wx, ye, wye, bt).tolist()))
        d["balance_pinn"] = balance(e, "pinn", xq, wx, yp, wyp, tq, wt)
        d["balance_exact"] = balance(e, "exact", xq, wx, ye, wye, tq, wt)
        res[lev] = d
        print(lev, json.dumps(d, indent=1, default=float), flush=True)
        np.savez(OUT / f"e1_rate_series_{lev}.npz", t=tq, w=wt, pinn=rp, exact=rx)
    res["core2d"] = core2d_e1(e)
    z = np.load(Path(__file__).resolve().parents[5] / "analysis/results/fig6_cache_E1-2D.npz")
    inner = z["xs"] > z["xs"].min()
    integ = lambda M: np.trapz(np.trapz(M[:, inner, :], z["ys"], axis=2), z["xs"][inner], axis=1)
    res["fig6_grid"] = {k: dict(zip(map(str, z["times"][[20, 60]]), integ(z[k])[[20, 60]].tolist()))
                        for k in ("core", "exact", "pinn")}
    print(json.dumps(res["core2d"], indent=1), json.dumps(res["fig6_grid"], indent=1))
    (OUT / "audit_A_equ2d_B_gradients.json").write_text(json.dumps(res, indent=1, default=float))
