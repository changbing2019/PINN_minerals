"""Task A (i), (ii): mass balance of components A and B (C + P) for the kinetic PINNs
K1-1D-Da1 and K1-2D-Da0.1 (exact-transport baseline), and for the CORE2D runs.

Balance over 0-300 d, per unit water volume (porosity cancels):
    storage  S = int [C(T) - C(0)] dV
    mineral  P = int [M(T) - M(0)] dV                    (PINN's own M(0); M_ic offset cancels)
    inflow   I = int_0^T int_{x=0} (V C - D_L C_x) dy dt
    outflow  O = int_0^T int_{x=L} (V C - D_L C_x) dy dt
    walls    W = int_0^T int (D_T C_y|_{y=0} - D_T C_y|_{y=Ly}) dx dt   (2-D, outward)
    imbalance = S + P - (I - O - W)
Derivatives by autograd of the float64 network.  Composite Gauss-Legendre in x and t with panels
refined at the inlet and at early times; in y (2-D) the uniform trapezoid rule with 1024 intervals,
which integrates the 256 cosine modes of the exact-transport baseline exactly (Gauss-Legendre in y
cannot: the truncated mode sum of a_x at x = 0 oscillates on a 0.016-dm scale).  Each run repeated
with half the nodes per panel / 512 intervals (quadrature check).

CORE2D: storage, entering and leaving from its own OUTmasol.out (its "entering" is advective only,
V C_in), mineral from the 300-d OUTmix snapshot; the dispersive flux through the Dirichlet inlet is
estimated from the 5-d snapshots (second-order one-sided difference on the nodes, trapezoid in time,
[0, 5] d by the 5-d value).  The same coarse estimator applied to the PINN on CORE2D's nodes gives
its error against the PINN's fine quadrature.

    python audit_A_kinetic.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import torch

from common import CKPTS, ROOT, col, gl_panels, kinetic_1d_model, kinetic_2d_model, read_masol, ra

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
from acceptance import Reference  # noqa: E402

XB = [0, 0.01, 0.03, 0.1, 0.3, 1, 2, 3, 5, 7, 10]
TB = [0, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 150, 200, 250, 300]
YB = [0, 0.6, 1.2, 1.3, 1.4, 2.0, 2.6, 2.7, 2.8, 3.4, 4.0]


def grads(out, *vars_):
    return [torch.autograd.grad(out.sum(), v, retain_graph=True)[0] for v in vars_]


# ---------------------------------------------------------------------------
def pinn_1d(name, n):
    g, model, run = kinetic_1d_model(name)
    L, T, V, D = g["x_max"], g["T_total"], g["V"], g["D"]

    def ev(x, t, need_x=False):
        x = col(x).requires_grad_(need_x)
        out = model(x / L, col(t) / T)
        res = {"A": out[:, 0:1], "B": out[:, 1:2], "M": out[:, 2:3]}
        if need_x:
            for k in ("A", "B"):
                res[k + "_x"] = grads(res[k], x)[0]
        return {k: v.detach().numpy().ravel() for k, v in res.items()}

    xq, wx = gl_panels(XB, n)
    tq, wt = gl_panels(TB, n)
    e0, eT = ev(xq, np.zeros_like(xq)), ev(xq, np.full_like(xq, T))
    b0 = ev(np.zeros_like(tq), tq, True)
    bL = ev(np.full_like(tq, L), tq, True)
    rows = {}
    for s in ("A", "B"):
        S = wx @ (eT[s] - e0[s])
        P = wx @ (eT["M"] - e0["M"])
        Ia, Id = wt @ (V * b0[s]), wt @ (-D * b0[s + "_x"])
        Oa, Od = wt @ (V * bL[s]), wt @ (-D * bL[s + "_x"])
        rows[s] = dict(storage=S, mineral=P, mineral_vs_Mic=wx @ (eT["M"] - g["M_ic"]),
                       in_adv=Ia, in_disp=Id, out_adv=Oa, out_disp=Od, walls=0.0)
    ic = dict(A0=float(np.abs(e0["A"] - g["C1_ic"]).max()), M0=float(np.abs(e0["M"] - g["M_ic"]).max()))
    return rows, ic, run


def pinn_2d(name, n):
    g, model, run = kinetic_2d_model(name)
    L, Ly, T = g["x_max"], g["y_max"], g["t_max"]
    V, DL, DT = g["Vx"], g["Dxx"], g["Dyy"]

    def ev(x, y, t, need=()):
        x, y = col(x).requires_grad_("x" in need), col(y).requires_grad_("y" in need)
        out = model(x, y, col(t))
        res = {"A": out[:, 0:1], "B": out[:, 1:2], "M": out[:, 2:3]}
        for k in ("A", "B"):
            if "x" in need:
                res[k + "_x"] = grads(res[k], x)[0]
            if "y" in need:
                res[k + "_y"] = grads(res[k], y)[0]
        return {k: v.detach().numpy().ravel() for k, v in res.items()}

    def batched(fn, *arrs, need=(), bs=40000):
        parts = [fn(*(a[i:i + bs] for a in arrs), need=need) for i in range(0, len(arrs[0]), bs)]
        return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}

    xq, wx = gl_panels(XB, n)
    ny = 1024 if n >= 24 else 512
    yq = np.linspace(0.0, Ly, ny + 1)
    wy = np.full(ny + 1, Ly / ny); wy[[0, -1]] *= 0.5     # trapezoid: exact for cos(k pi y/Ly), k < ny
    tq, wt = gl_panels(TB, n)
    X, Y = [a.ravel() for a in np.meshgrid(xq, yq, indexing="ij")]
    wXY = np.outer(wx, wy).ravel()
    e0 = batched(ev, X, Y, np.zeros_like(X))
    eT = batched(ev, X, Y, np.full_like(X, T))
    Yb, Tb = [a.ravel() for a in np.meshgrid(yq, tq, indexing="ij")]
    wYT = np.outer(wy, wt).ravel()
    b0 = batched(ev, np.zeros_like(Yb), Yb, Tb, need=("x",))
    bL = batched(ev, np.full_like(Yb, L), Yb, Tb, need=("x",))
    Xw, Tw = [a.ravel() for a in np.meshgrid(xq, tq, indexing="ij")]
    wXT = np.outer(wx, wt).ravel()
    w0 = batched(ev, Xw, np.zeros_like(Xw), Tw, need=("y",))
    w1 = batched(ev, Xw, np.full_like(Xw, Ly), Tw, need=("y",))
    rows = {}
    for s in ("A", "B"):
        rows[s] = dict(storage=wXY @ (eT[s] - e0[s]), mineral=wXY @ (eT["M"] - e0["M"]),
                       mineral_vs_Mic=wXY @ (eT["M"] - g["M_ic"]),
                       in_adv=wYT @ (V * b0[s]), in_disp=wYT @ (-DL * b0[s + "_x"]),
                       out_adv=wYT @ (V * bL[s]), out_disp=wYT @ (-DL * bL[s + "_x"]),
                       walls=wXT @ (DT * w0[s + "_y"] - DT * w1[s + "_y"]))
    ic = dict(A0=float(np.abs(e0["A"] - g["CA_ic"]).max()), M0=float(np.abs(e0["M"] - g["M_ic"]).max()))
    # tied correction: A - B is the exact baseline only -> its balance is the baseline's
    return rows, ic, run


def finish(r):
    r = dict(r)
    r["inflow"] = r["in_adv"] + r["in_disp"]
    r["outflow"] = r["out_adv"] + r["out_disp"]
    r["net_in"] = r["inflow"] - r["outflow"] - r["walls"]
    r["imbalance"] = r["storage"] + r["mineral"] - r["net_in"]
    r["imb_rel_mineral"] = r["imbalance"] / abs(r["mineral"])
    r["imb_rel_inflow"] = r["imbalance"] / abs(r["inflow"])
    r["mineral_implied"] = r["net_in"] - r["storage"]
    return r


# ---------------------------------------------------------------------------
def core2d(run, dim, species=("A+", "B-")):
    """CORE2D: storage, entering, leaving from OUTmasol.out (CORE2D's own accounting, rescaled to
    mol/L x dm^dim with the t = 0 inventory); mineral from the OUTmix snapshot at 300 d (trapezoid on
    the nodes); plus storage and advective outflow recomputed from the 5-d snapshots."""
    ref = Reference.load(run, list(species), ["AB"])
    f = ref.fields
    ms = read_masol(Path(run) / "OUTmasol.out")
    t0, tT = min(ms), max(ms)
    snap = lambda t: f[np.isclose(f.time, t)]
    xs = np.sort(f.x.unique())
    ys = np.sort(f.y.unique())

    def integ(s, q):
        gpiv = s.pivot_table(index="x", columns="y", values=q).to_numpy()
        ax = np.trapz(gpiv, xs, axis=0)
        return float(ax[0]) if dim == 1 else float(np.trapz(ax, ys))

    vol = 10.0 if dim == 1 else 40.0
    out = {}
    for k, s in enumerate(species):
        c_ic = float(snap(0.0).pipe(lambda d: d[d.x > d.x.min()])[s].mean())
        scale = ms[t0]["solute"][k] / (c_ic * vol)        # CORE2D units per (mol/L x dm^dim)
        S = (ms[tT]["solute"][k] - ms[t0]["solute"][k]) / scale
        I, O = ms[tT]["entering"][k] / scale, ms[tT]["leaving"][k] / scale
        P = integ(snap(300.0), "AB")
        # snapshot recomputation (5-d spacing)
        S_snap = integ(snap(300.0), s) - integ(snap(0.0), s)
        times = np.sort(f.time.unique())
        outlet = f[np.isclose(f.x, xs.max())]
        cL = np.array([integ_line(outlet[np.isclose(outlet.time, t)], s, ys, dim) for t in times])
        O_snap = 0.1 * np.trapz(cL, times)
        r = dict(scale=scale, storage=S, mineral=P, inflow=I, outflow=O, walls=0.0,
                 storage_snap=S_snap, outflow_snap_trapz5d=O_snap)
        r["net_in"] = I - O
        r["imbalance"] = S + P - r["net_in"]
        r["imb_rel_mineral"] = r["imbalance"] / abs(P)
        r["imb_rel_inflow"] = r["imbalance"] / abs(I)
        r["mineral_implied"] = r["net_in"] - S
        out[s[0]] = r
    return out


def integ_line(d, q, ys, dim):
    if dim == 1:
        return float(d[q].iloc[0])
    d = d.sort_values("y")
    return float(np.trapz(d[q].to_numpy(), d.y.to_numpy()))


if __name__ == "__main__":
    res = {}
    for name, fn, dim in (("K1-1D-Da1", pinn_1d, 1), ("K1-2D-Da0.1", pinn_2d, 2)):
        for n in (24, 12):
            rows, ic, run = fn(name, n)
            res[f"{name} PINN n={n}"] = {s: finish(r) for s, r in rows.items()}
            res[f"{name} PINN n={n}"]["ic_misfit"] = ic
            print(name, n, json.dumps(res[f"{name} PINN n={n}"], indent=1, default=float), flush=True)
        res[f"{name} CORE2D"] = core2d(run, dim)
        print(name, "CORE2D", json.dumps(res[f"{name} CORE2D"], indent=1, default=float), flush=True)
    (OUT / "audit_A_kinetic.json").write_text(json.dumps(res, indent=1, default=float))


# ---------------------------------------------------------------------------
# coarse estimator on CORE2D's nodes and 5-d snapshots (applied to CORE2D and to the PINN)
# ---------------------------------------------------------------------------
def grid_cube(f, q, times, xs, ys):
    cube = np.zeros((len(times), len(xs), len(ys)))
    it = np.searchsorted(times, f.time.to_numpy())
    ix = np.searchsorted(xs, f.x.to_numpy())
    iy = np.searchsorted(ys, f.y.to_numpy())
    cube[it, ix, iy] = f[q].to_numpy()
    return cube


def coarse_terms(C, M, times, xs, ys, V, D, c_in=None):
    """C, M: (nt, nx, ny) on the nodes.  Line integrals in y by the trapezoid rule (1-D: ny = 1)."""
    line = (lambda v: v[..., 0]) if len(ys) == 1 else (lambda v: np.trapz(v, ys, axis=-1))
    area = lambda v: np.trapz(line(v), xs, axis=-1)
    dx = xs[1] - xs[0]
    S = area(C[-1]) - area(C[0])
    P = area(M[-1]) - area(M[0])
    cin = line(C[:, 0, :]) if c_in is None else np.full(len(times), c_in)
    I_adv = V * np.trapz(cin, times)
    grad0 = line((-3 * C[:, 0, :] + 4 * C[:, 1, :] - C[:, 2, :]) / (2 * dx))
    fl = -D * grad0
    late = times > 0
    I_disp = np.trapz(fl[late], times[late]) + fl[late][0] * times[late][0]
    O = V * np.trapz(line(C[:, -1, :]), times)
    return dict(storage=S, mineral=P, in_adv=I_adv, in_disp=I_disp, outflow=O)


def coarse_both(name, dim):
    dimc, case, run, sol, mins, twin = ra.CASES[name]
    script, _ = ra.script_and_ckpt(dimc, case, run)
    ref = Reference.load(run, sol, mins)
    f = ref.fields
    times, xs, ys = (np.sort(f[c].unique()) for c in ("time", "x", "y"))
    adapter = pa.kinetic_1d if dim == 1 else pa.kinetic_2d
    pred = adapter(case, script, CKPTS[name], deck=run)
    p = pred(f.x.to_numpy(float), f.y.to_numpy(float), f.time.to_numpy(float))
    fp = f.assign(**{k: np.asarray(p[k], float) for k in ("A+", "B-", "AB")})
    g = pa.load_script(script, deck=run)
    V = g["V"] if dim == 1 else g["Vx"]
    D = g["D"] if dim == 1 else g["Dxx"]
    out = {}
    for lab, src in (("CORE2D", f), ("PINN on CORE2D nodes", fp)):
        M = grid_cube(src, "AB", times, xs, ys)
        if lab == "CORE2D":
            M[:, 0, :] = 0.0
        for s in ("A+", "B-"):
            C = grid_cube(src, s, times, xs, ys)
            r = coarse_terms(C, M, times, xs, ys, V, D)
            r["net_in"] = r["in_adv"] + r["in_disp"] - r["outflow"]
            r["imbalance"] = r["storage"] + r["mineral"] - r["net_in"]
            r["imb_rel_mineral"] = r["imbalance"] / abs(r["mineral"])
            out[f"{lab} {s[0]}"] = r
    return out


if __name__ == "__main__":
    import pinn_adapters as pa  # noqa: F811
    res = json.loads((OUT / "audit_A_kinetic.json").read_text()) if (OUT / "audit_A_kinetic.json").exists() else {}
    for name, dim in (("K1-1D-Da1", 1), ("K1-2D-Da0.1", 2)):
        res[f"{name} coarse"] = coarse_both(name, dim)
        for k, v in res[f"{name} coarse"].items():
            print(name, k, {kk: round(vv, 4) for kk, vv in v.items()})
    (OUT / "audit_A_kinetic.json").write_text(json.dumps(res, indent=1, default=float))
