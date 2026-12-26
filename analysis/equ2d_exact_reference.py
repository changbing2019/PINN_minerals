"""
Semi-analytical reference for the three 2-D equilibrium cases (E1-E3), independent of CORE2D.

Each case mixes only two waters: end-member 1 (ambient inflow AND initial water, a = 1) and
end-member 2 (the plume, a = 0).  With all reactions at equilibrium, every solute is a
function of the mixing ratio a alone (De Simoni et al., 2005, 2007), and a itself obeys the
conservative transport equation

    a_t + V a_x = D_L a_xx + D_T a_yy,    a(x, y, 0) = 1,   a(0, y, t) = 1 - f_inlet(y),

with zero-gradient outflow and walls.  Its exact solution is 1 - (plume fraction) from
2Dcases/kin/exact_transport.py (cosine modes in y, exact 1-D solutions in x; checked against
CORE2D's tracer to RMSE 0.004).

Solutes      c_i(a) from each training script's own compute_species(), tabulated on 20 001
             values of a and splined, so the reference uses exactly the PINN's chemistry.
Mineral      De Simoni rate r = S''(a) (D_L a_x^2 + D_T a_y^2), where S is the solute consumed
             only by that mineral, per unit stoichiometry (E1 AB: B-; E2 A2B: B2-; E3 AB: A+;
             E3's CB is not written by CORE2D).  Derivation: for c = S(a),
             c_t - L c = S'(a)(a_t - L a) - S''(a) grad a . D grad a = -r.
             dM(x, y, t) = int_0^t r dt' by the trapezoid rule on a time grid that is fine at
             early times.  CORE2D's inflow nodes (x = 0) are Dirichlet nodes and never react, so
             the reference sets dM = 0 there too.
Tracer       E1 and E2 carry an inert tracer C (0.01 ambient, 1.0 plume): C = 0.01 + 0.99 (1 - a).

The same mineral integration applied to the PINN's own a(x, y, t) (gradients by autograd) gives
the equilibrium PINNs' mineral prediction, which run_acceptance_equ2d.py does not score.

    python analysis/equ2d_exact_reference.py                 # all three cases
    python analysis/equ2d_exact_reference.py --case E1-2D --check   # + time-grid / mode-count convergence

Outputs (analysis/results/):
    equ2d_exact_reference.{md,csv}       reference scored against CORE2D (acceptance.py thresholds)
    acceptance_equ2d_mineral.{md,csv}    PINNs scored against CORE2D INCLUDING the mineral
    equ2d_three_way.csv                  field NRMSE of every pair (CORE2D, reference, PINN)

--obs centre (2026-12-24) scores against 2Dcases/harmonized/E*_ref instead of 2Dcases/Equ/caseN: the same
decks with identical fields (reference_reproduction.csv, max |diff| 0) but observation nodes on the plume
centre line (2, 2), (4, 2), (7, 2) dm like the kinetic cases, instead of (2, 0), (4, 0), (7, 1) dm.
Outputs then carry the suffix _centre.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))

from acceptance import Reference, evaluate, summarize, write_report, _rmse  # noqa: E402
from exact_transport import ExactTransport  # noqa: E402
from pinn_adapters import load_script  # noqa: E402
from run_acceptance_equ2d import CASES as PINN_CASES  # noqa: E402

torch.set_default_dtype(torch.float64)
torch.set_num_threads(4)      # stay light next to the GPU training jobs

#  name: (mineral written by CORE2D, index into compute_species() of the solute it alone consumes, tracer)
CHEM = {
    "E1-2D": ("AB", 1, "C"),
    "E2-2D": ("A2B", 1, "C"),
    "E3-2D": ("AB", 0, None),
}
TRACER_IC, TRACER_PLUME = 0.01, 1.0
DX_FD = 1e-4          # central difference for a_x of the exact solution [dm]


def time_grid(t_end, n_early=600, n_late=1500):
    """Fine near t = 0 (the inflow front), uniform later."""
    return np.unique(np.concatenate([[0.0], np.geomspace(1e-3, 2.0, n_early), np.linspace(2.0, t_end, n_late)]))


class Chemistry:
    """c_i(a) and S''(a) from a training script's compute_species, splined on a fine a table."""

    def __init__(self, compute_species, names, rate_index, n=20001):
        a = np.linspace(0.0, 1.0, n)
        sp = compute_species(a)
        self.names = names
        self.splines = [CubicSpline(a, np.asarray(c, float)) for c in sp]
        self.d2 = self.splines[rate_index].derivative(2)

    def species(self, a):
        a = np.clip(a, 0.0, 1.0)
        return {n: s(a) for n, s in zip(self.names, self.splines)}

    def curvature(self, a):
        return self.d2(np.clip(a, 0.0, 1.0))


def cumulative(rate, tg):
    """Trapezoid cumulative integral along axis 0 (time)."""
    inc = 0.5 * (rate[1:] + rate[:-1]) * np.diff(tg)[:, None, None]
    return np.concatenate([np.zeros_like(rate[:1]), np.cumsum(inc, axis=0)])


class MineralTable:
    """dM on CORE2D's structured grid (xs x ys) at times tg; looked up at nodes, linear in t."""

    def __init__(self, xs, ys, tg, M):
        self.xs, self.ys, self.tg, self.M = xs, ys, tg, M
        self.M[:, np.isclose(xs, xs.min()), :] = 0.0       # Dirichlet inflow nodes never react

    def __call__(self, x, y, t):
        ix = np.abs(x[:, None] - self.xs[None]).argmin(1)
        iy = np.abs(y[:, None] - self.ys[None]).argmin(1)
        if np.abs(self.xs[ix] - x).max() > 1e-6 or np.abs(self.ys[iy] - y).max() > 1e-6:
            raise ValueError("mineral lookup only at CORE2D grid nodes")
        k = np.clip(np.searchsorted(self.tg, t) - 1, 0, len(self.tg) - 2)
        w = (t - self.tg[k]) / (self.tg[k + 1] - self.tg[k])
        return (1 - w) * self.M[k, ix, iy] + w * self.M[k + 1, ix, iy]


# ---------------------------------------------------------------------------
# exact solution
# ---------------------------------------------------------------------------
def build_exact(g, n_modes=256):
    et = ExactTransport(g["Vx"], g["Dxx"], g["Dyy"], g["Lx"], g["Ly"], g["PLUME_RAMP"], n_modes=n_modes).double()
    et.eval()
    return et


def exact_a(et, x, y, t, batch=20000):
    """Mixing ratio a = 1 - plume fraction at arbitrary points."""
    out = []
    with torch.no_grad():
        for i in range(0, len(x), batch):
            c = [torch.tensor(np.asarray(v[i:i + batch], float)).reshape(-1, 1) for v in (x, y, t)]
            out.append(et(*c).numpy().ravel())
    return 1.0 - np.concatenate(out)


def exact_mineral(et, chem, xs, ys, tg, DL, DT, t_chunk=100):
    """dM(t, x, y) of the exact a on the grid, by mode sums (each (x, t) evaluated once for all y)."""
    c, kn = et.c.numpy(), et.kn.numpy()
    cosY, sinY = np.cos(np.outer(ys, kn)), np.sin(np.outer(ys, kn))       # (ny, N+1)
    xx = np.asarray(xs, float)
    rate = np.empty((len(tg), len(xs), len(ys)))

    def S(x, t):
        X, T = np.meshgrid(x, t, indexing="xy")                               # (nt, nx)
        with torch.no_grad():
            m = et.modes(torch.tensor(X.reshape(-1, 1)), torch.tensor(T.reshape(-1, 1))).numpy()
        return m.reshape(len(t), len(x), -1)                                  # (nt, nx, N+1)

    for i in range(0, len(tg), t_chunk):
        t = tg[i:i + t_chunk]
        s0 = S(xx, t)
        sx = (S(xx + DX_FD, t) - S(np.maximum(xx - DX_FD, 0.0), t)) / (xx + DX_FD - np.maximum(xx - DX_FD, 0.0))[:, None]
        f = (s0 * c) @ cosY.T                                                 # plume fraction (nt, nx, ny)
        fx = (sx * c) @ cosY.T
        fy = -(s0 * c * kn) @ sinY.T
        rate[i:i + t_chunk] = chem.curvature(1.0 - f) * (DL * fx ** 2 + DT * fy ** 2)
    return cumulative(rate, tg)


# ---------------------------------------------------------------------------
# PINN
# ---------------------------------------------------------------------------
def load_pinn(script, ckpt):
    g = load_script(script)
    torch.set_default_dtype(torch.float64)        # load_script ran the training script's top level
    model = g["PINN"](hidden=256, n_layers=5, n_fourier=64)
    sd = torch.load(ckpt, map_location="cpu", weights_only=True)
    model.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in sd.items()}, strict=True)
    return g, model.float().eval()


def pinn_a(model, Tmax, x, y, t, batch=20000):
    out = []
    with torch.no_grad():
        for i in range(0, len(x), batch):
            c = [torch.tensor(np.asarray(v[i:i + batch], np.float32)).reshape(-1, 1) for v in (x, y, np.asarray(t) / Tmax)]
            out.append(model(*c).numpy().ravel())
    return np.concatenate(out).astype(float)


def pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT, batch=50000):
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    rate = np.empty((len(tg), len(xs), len(ys)))
    xg = torch.tensor(X.ravel(), dtype=torch.float32).reshape(-1, 1)
    yg = torch.tensor(Y.ravel(), dtype=torch.float32).reshape(-1, 1)
    per = max(1, batch // xg.shape[0])
    for i in range(0, len(tg), per):
        t = tg[i:i + per]
        x = xg.repeat(len(t), 1).requires_grad_(True)
        y = yg.repeat(len(t), 1).requires_grad_(True)
        tt = torch.tensor(np.repeat(t / Tmax, xg.shape[0]), dtype=torch.float32).reshape(-1, 1)
        a = model(x, y, tt)
        ax, ay = torch.autograd.grad(a.sum(), (x, y))
        a, ax, ay = (v.detach().double().numpy().reshape(len(t), len(xs), len(ys)) for v in (a, ax, ay))
        rate[i:i + per] = chem.curvature(a) * (DL * ax ** 2 + DT * ay ** 2)
    return cumulative(rate, tg)


# ---------------------------------------------------------------------------
def make_predict(a_fn, chem, mineral, table, tracer):
    def predict(x, y, t):
        a = a_fn(x, y, t)
        out = chem.species(a)
        if tracer:
            out[tracer] = TRACER_IC + (TRACER_PLUME - TRACER_IC) * (1.0 - a)
        out[mineral] = table(x, y, t)
        return out
    return predict


CENTRE_RUNS = {"E1-2D": ROOT / "2Dcases/harmonized/E1_ref", "E2-2D": ROOT / "2Dcases/harmonized/E2_ref",
               "E3-2D": ROOT / "2Dcases/harmonized/E3_ref"}


def run_case(name, check=False, obs="wall"):
    script, ckpt, run, solutes = PINN_CASES[name]
    if obs == "centre":
        run = CENTRE_RUNS[name]
    mineral, ridx, tracer = CHEM[name]
    g, model = load_pinn(script, ckpt)
    chem = Chemistry(g["compute_species"], solutes, ridx)
    DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])

    ref = Reference.load(run, solutes + ([tracer] if tracer else []), [mineral], Tmax)
    xs, ys = np.sort(ref.fields.x.unique()), np.sort(ref.fields.y.unique())
    tg = time_grid(Tmax)
    et = build_exact(g)
    print(f"{name}: exact mineral on {len(xs)} x {len(ys)} nodes x {len(tg)} times ...", flush=True)
    M_ex = MineralTable(xs, ys, tg, exact_mineral(et, chem, xs, ys, tg, DL, DT))
    print(f"{name}: PINN mineral ...", flush=True)
    M_pn = MineralTable(xs, ys, tg, pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT))

    if check:        # convergence of the reference: twice the time points; 128 instead of 256 modes
        last = M_ex.M[-1]
        tg2 = time_grid(Tmax, 1200, 3000)
        d_t = np.abs(exact_mineral(et, chem, xs, ys, tg2, DL, DT)[-1] - last)
        et128 = build_exact(g, 128)
        d_n = np.abs(exact_mineral(et128, chem, xs, ys, tg, DL, DT)[-1] - last)
        inner = ~np.isclose(xs, xs.min())
        tot = np.trapz(np.trapz(last[inner], ys, axis=1), xs[inner])
        for lab, d in (("2x time points", d_t), ("128 modes", d_n)):
            print(f"  {lab}: max |change| in dM(t_end) {d[inner].max():.3g} (dM max {last.max():.3g}), "
                  f"integral change {np.trapz(np.trapz(d[inner], ys, axis=1), xs[inner]) / tot:.2e} (relative bound)")

    pred_ex = make_predict(lambda x, y, t: exact_a(et, x, y, t), chem, mineral, M_ex, tracer)
    pred_pn = make_predict(lambda x, y, t: pinn_a(model, Tmax, x, y, t), chem, mineral, M_pn, tracer)

    res_ex = evaluate(name + " exact", pred_ex, run, solutes + ([tracer] if tracer else []), [mineral], t_end=Tmax)
    res_pn = evaluate(name, pred_pn, run, solutes, [mineral], t_end=Tmax)
    res_pn["ckpt"] = str(ckpt)

    # three-way field NRMSE on CORE2D's snapshot nodes (normalised by CORE2D's range)
    f = ref.fields
    keep = ~np.isclose(f.x.to_numpy(), xs.min())
    px = pred_ex(f.x.to_numpy(float), f.y.to_numpy(float), f.time.to_numpy(float))
    pp = pred_pn(f.x.to_numpy(float), f.y.to_numpy(float), f.time.to_numpy(float))
    rows = []
    for q in solutes + ([tracer] if tracer else []) + [mineral]:
        m = keep if q == mineral else np.ones(len(f), bool)
        rng = ref.field_range(q)
        c2 = f[q].to_numpy()[m]
        rows.append(dict(case=name, quantity=q,
                         nodes="without inflow nodes" if q == mineral else "all",
                         core2d_vs_exact=_rmse(c2, px[q][m]) / rng,
                         pinn_vs_exact=_rmse(pp[q][m], px[q][m]) / rng if q != tracer else np.nan,
                         pinn_vs_core2d=_rmse(pp[q][m], c2) / rng if q != tracer else np.nan))
    if True:   # domain integral of dM at t_end, without inflow nodes
        last = f[(f.time == f.time.max()).to_numpy() & keep]
        integ = lambda v: np.trapz(np.trapz(pd.DataFrame({"x": last.x, "y": last.y, "v": v}).pivot_table(
            index="x", columns="y", values="v").to_numpy(), ys, axis=1), np.sort(last.x.unique()))
        lx, ly, lt = last.x.to_numpy(float), last.y.to_numpy(float), last.time.to_numpy(float)
        rows.append(dict(case=name, quantity=f"int dM {mineral} (t_end)", nodes="without inflow nodes",
                         core2d=integ(last[mineral].to_numpy()), exact=integ(M_ex(lx, ly, lt)),
                         pinn=integ(M_pn(lx, ly, lt))))
    return res_ex, res_pn, pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", choices=list(CHEM), action="append")
    ap.add_argument("--check", action="store_true", help="convergence of the reference (time grid, modes)")
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--obs", choices=["wall", "centre"], default="wall",
                    help="observation nodes: original decks (wall) or harmonized E*_ref (centre line)")
    args = ap.parse_args()
    sfx = "_centre" if args.obs == "centre" else ""
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ex, pn, tw = zip(*(run_case(n, args.check, args.obs) for n in (args.case or list(CHEM))))
    ex, pn, tw = (pd.concat(v, ignore_index=True) for v in (ex, pn, tw))
    ex.to_csv(out / f"equ2d_exact_reference{sfx}.csv", index=False)
    write_report(ex, out / f"equ2d_exact_reference{sfx}.md",
                 title="Semi-analytical 2-D equilibrium reference (exact transport + De Simoni) against CORE2D")
    pn.to_csv(out / f"acceptance_equ2d_mineral{sfx}.csv", index=False)
    write_report(pn, out / f"acceptance_equ2d_mineral{sfx}.md",
                 title="2-D equilibrium PINN acceptance against CORE2D, with the De Simoni mineral")
    tw.to_csv(out / f"equ2d_three_way{sfx}.csv", index=False)
    pd.set_option("display.width", 200)
    print("\nReference vs CORE2D:\n" + summarize(ex).to_string(index=False))
    print("\nPINN vs CORE2D (with mineral):\n" + summarize(pn).to_string(index=False))
    print("\nThree-way:\n" + tw.to_string(index=False))


if __name__ == "__main__":
    main()
