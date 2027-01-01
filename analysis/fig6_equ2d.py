"""
Manuscript Figure 6: 2-D equilibrium case E1, precipitated mineral from CORE2D, the semi-analytical
reference (exact transport + De Simoni rate, Section 4.4) and the PINN (2026-12-24).

  (a)-(c) dP of AB at t = 300 d near the inlet (0 <= x <= 3 dm): CORE2D, reference, PINN
  (d)     PINN - reference
  (e)     transverse profiles of dP at x = 0.4 and 1.0 dm, t = 300 d
  (f)     domain integral of dP over time

Everything is evaluated on CORE2D's 51 x 21 nodes with the functions of equ2d_exact_reference.py,
so the numbers are the ones scored in analysis/results/equ2d_exact_reference.md.  Inflow nodes
(x = 0) are excluded (dP = 0 there in CORE2D by construction).  The heavy part (time integration
of the two rates) is cached in analysis/results/fig6_cache_<case>.npz; delete it to recompute.

Run with the pytorchgpu Python:  python analysis/fig6_equ2d.py [--case E1-2D] [--n 6]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import equ2d_exact_reference as ex  # noqa: E402
from acceptance import Reference  # noqa: E402

OUT = ROOT / "figures"
INK, MUTED = "#191919", "#666666"
C_REF, C_PINN = "#257de0", "#f47230"          # palette slots 1, 2
X_ZOOM = 3.0
PROFILE_X = (0.4, 1.0)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#444444", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "legend.frameon": False})


def compute(name):
    cache = HERE / "results" / f"fig6_cache_{name}.npz"
    script, ckpt, run, solutes = ex.PINN_CASES[name]
    mineral, ridx, tracer = ex.CHEM[name]
    ref = Reference.load(run, solutes, [mineral], 300.0)
    f = ref.fields
    xs, ys = np.sort(f.x.unique()), np.sort(f.y.unique())
    times = np.sort(f.time.unique())
    if cache.exists():
        z = np.load(cache)
        return dict(z), mineral
    g, model = ex.load_pinn(script, ckpt)
    chem = ex.Chemistry(g["compute_species"], solutes, ridx)
    DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
    tg = ex.time_grid(Tmax)
    et = ex.build_exact(g)
    print(f"{name}: reference mineral ...", flush=True)
    M_ex = ex.MineralTable(xs, ys, tg, ex.exact_mineral(et, chem, xs, ys, tg, DL, DT))
    print(f"{name}: PINN mineral ...", flush=True)
    M_pn = ex.MineralTable(xs, ys, tg, ex.pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT))
    # CORE2D snapshots on the (time, x, y) grid
    core = np.zeros((len(times), len(xs), len(ys)))
    ix = np.searchsorted(xs, f.x.to_numpy()); iy = np.searchsorted(ys, f.y.to_numpy())
    it = np.searchsorted(times, f.time.to_numpy())
    core[it, ix, iy] = f[mineral].to_numpy()
    core[:, 0, :] = 0.0
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    exact = np.stack([M_ex(X.ravel(), Y.ravel(), np.full(X.size, t)).reshape(X.shape) for t in times])
    pinn = np.stack([M_pn(X.ravel(), Y.ravel(), np.full(X.size, t)).reshape(X.shape) for t in times])
    out = dict(xs=xs, ys=ys, times=times, core=core, exact=exact, pinn=pinn)
    np.savez_compressed(cache, **out)
    return out, mineral


def integral(M, xs, ys):
    inner = xs > xs.min()
    return np.trapz(np.trapz(M[:, inner, :], ys, axis=2), xs[inner], axis=1)


def figure(name, n):
    d, mineral = compute(name)
    xs, ys, times = d["xs"], d["ys"], d["times"]
    core, exact, pinn = d["core"][-1], d["exact"][-1], d["pinn"][-1]
    zx = xs <= X_ZOOM + 1e-9
    vmax = float(np.percentile(np.concatenate([core[zx][1:].ravel(), exact[zx][1:].ravel()]), 99))

    fig = plt.figure(figsize=(7.48, 5.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.38, left=0.07, right=0.925, top=0.95, bottom=0.08)
    top = gs[0].subgridspec(1, 7, width_ratios=[1, 1, 1, 0.06, 0.32, 1, 0.06], wspace=0.1)
    bot = gs[1].subgridspec(1, 2, wspace=0.28)

    X, Y = np.meshgrid(xs[zx], ys, indexing="ij")
    maps = [(core, "(a) CORE2D"), (exact, "(b) Semi-analytical"), (pinn, "(c) PINN")]
    for k, (M, title) in enumerate(maps):
        ax = fig.add_subplot(top[0, k])
        im = ax.pcolormesh(X, Y, M[zx], cmap="Oranges", vmin=0, vmax=vmax, shading="gouraud", rasterized=True)
        ax.set_aspect("equal"); ax.set_xlim(0, X_ZOOM); ax.set_ylim(0, 4)
        ax.set_title(title, loc="left", fontsize=8, pad=3)
        ax.set_xlabel("x (dm)")
        if k == 0:
            ax.set_ylabel("y (dm)")
        else:
            ax.set_yticklabels([])
        ax.tick_params(labelsize=7)
    cb = fig.colorbar(im, cax=fig.add_subplot(top[0, 3]), extend="max")
    cb.set_label(f"ΔP {mineral} at 300 d (mol L$^{{-1}}$)", fontsize=7); cb.ax.tick_params(labelsize=6.5)
    cb.outline.set_linewidth(0.5)

    err = pinn - exact
    lim = float(np.percentile(np.abs(err[zx][1:]), 99))
    ax = fig.add_subplot(top[0, 5])
    im = ax.pcolormesh(X, Y, err[zx], cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), shading="gouraud", rasterized=True)
    ax.set_aspect("equal"); ax.set_xlim(0, X_ZOOM); ax.set_ylim(0, 4)
    ax.set_title("(d) PINN − semi-analytical", loc="left", fontsize=8, pad=3)
    ax.set_xlabel("x (dm)"); ax.set_yticklabels([]); ax.tick_params(labelsize=7)
    cb = fig.colorbar(im, cax=fig.add_subplot(top[0, 6]), extend="both")
    cb.set_label("difference (mol L$^{-1}$)", fontsize=7); cb.ax.tick_params(labelsize=6.5)
    cb.outline.set_linewidth(0.5)

    # (e) transverse profiles
    ax = fig.add_subplot(bot[0, 0])
    for xp, ls in zip(PROFILE_X, ("-", (0, (4, 2)))):
        i = int(np.abs(xs - xp).argmin())
        ax.plot(ys, core[i], "o", ms=3.2, mfc="white", mec=INK, mew=0.8, zorder=3)
        ax.plot(ys, exact[i], color=C_REF, lw=1.3, ls=ls)
        ax.plot(ys, pinn[i], color=C_PINN, lw=1.3, ls=ls)
    ax.legend(handles=[Line2D([], [], color=MUTED, lw=1.3, label=f"x = {PROFILE_X[0]:g} dm"),
                       Line2D([], [], color=MUTED, lw=1.3, ls=(0, (4, 2)), label=f"x = {PROFILE_X[1]:g} dm")],
              loc="upper right", fontsize=7, handlelength=2.4)
    ax.set_xlim(0, 4); ax.set_xlabel("y (dm)"); ax.set_ylabel(f"ΔP {mineral} at 300 d (mol L$^{{-1}}$)")
    ax.set_title("(e) Transverse profiles", loc="left", fontsize=8, pad=3)
    ax.tick_params(labelsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    # (f) domain integral over time
    ax = fig.add_subplot(bot[0, 1])
    ax.plot(times, integral(d["core"], xs, ys), "o", ms=3.2, mfc="white", mec=INK, mew=0.8, markevery=2, zorder=3)
    ax.plot(times, integral(d["exact"], xs, ys), color=C_REF, lw=1.3)
    ax.plot(times, integral(d["pinn"], xs, ys), color=C_PINN, lw=1.3)
    ax.set_xlim(0, 300); ax.set_xticks([0, 100, 200, 300]); ax.set_xlabel("Time (d)")
    ax.set_ylabel(f"∫ΔP {mineral} dA (mol L$^{{-1}}$ dm$^2$)")
    ax.set_title("(f) Total precipitated mineral", loc="left", fontsize=8, pad=3)
    ax.tick_params(labelsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    h = [Line2D([], [], lw=0, marker="o", ms=3.2, mfc="white", mec=INK, label="CORE2D"),
         Line2D([], [], color=C_REF, lw=1.3, label="Semi-analytical solution"),
         Line2D([], [], color=C_PINN, lw=1.3, label="PINN")]
    ax.legend(handles=h, loc="upper left", fontsize=7)
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"Figure_{n}.pdf", dpi=600)
    fig.savefig(OUT / f"Figure_{n}.png", dpi=600)
    print("written", OUT / f"Figure_{n}.pdf")
    tot = [integral(d[k], xs, ys)[-1] for k in ("core", "exact", "pinn")]
    print(f"integral at 300 d  CORE2D {tot[0]:.3f}  reference {tot[1]:.3f}  PINN {tot[2]:.3f}; "
          f"colour max (99th pct) {vmax:.3g}; node max CORE2D {core[1:].max():.3g} reference {exact[1:].max():.3g}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="E1-2D", choices=list(ex.CHEM))
    ap.add_argument("--n", type=int, default=6)
    a = ap.parse_args()
    figure(a.case, a.n)
