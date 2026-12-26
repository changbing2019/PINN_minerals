"""
PINN vs CORE2D comparison figures for the eight 2-D cases (current default models).

For each case two PNGs in analysis/figures_2d/:
  <case>_breakthrough.png : every species at the three CORE2D observation nodes,
                            CORE2D (solid) vs PINN (dashed)
  <case>_fields.png       : one species at three times: CORE2D | PINN | PINN - CORE2D
and one overview, overview_fields_A+.png: A+ at t = 100 d in all eight cases.

    python analysis/plot_2d_comparison.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from acceptance import Reference  # noqa: E402
from pinn_adapters import kinetic_2d  # noqa: E402
from run_acceptance import CASES as KCASES, script_and_ckpt  # noqa: E402
from run_acceptance_equ2d import CASES as ECASES, equilibrium_2d  # noqa: E402

OUT = HERE / "figures_2d"
K2D = ROOT / "2Dcases" / "kin"

# reference palette (dataviz skill): series slots 1-2, blue sequential, blue<->red diverging
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
C_CORE, C_PINN = "#257de0", "#f47230"
SEQ = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
DIV = LinearSegmentedColormap.from_list("div", ["#1757ac", "#6aabf1", "#efefef", "#f18a59", "#c22f30"])

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 9, "axes.spines.top": False,
    "axes.spines.right": False, "savefig.dpi": 150, "savefig.bbox": "tight",
})

# kinetic: recipe models (causal 80k -> plain 40k); equilibrium: default models (recipe seed 2)
KIN = {
    "K1-2D-Da0.1": K2D / "Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K1-2D-Da1": K2D / "Case1/models_K1_k1e-2_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K1-2D-Da10": K2D / "Case1/models_K1_k1e-1_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K2-2D": K2D / "Case2/models_K2_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K3-2D": K2D / "Case3/models_K3_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline, 2026-12-24
}
LABEL = {"AB": "ΔAB", "A2B": "ΔA2B", "CB": "ΔCB"}


def load_case(name):
    if name in KIN:
        dim, case, run, sol, mins, _ = KCASES[name]
        script, _ = script_and_ckpt(dim, case, run)
        return kinetic_2d(case, script, KIN[name], deck=run), Reference.load(run, sol, mins)
    script, ckpt, run, sol = ECASES[name]
    pred = equilibrium_2d(script, ckpt, sol)
    return pred, Reference.load(run, sol, (), t_end=pred.t_end)


def breakthrough(name, pred, ref):
    qs, nodes = ref.quantities, ref.nodes
    fig, axes = plt.subplots(len(qs), len(nodes), figsize=(3.1 * len(nodes), 1.9 * len(qs) + 0.5),
                             sharex=True, squeeze=False)
    t = np.linspace(0, ref.series.time.max(), 400)
    for j, nd in enumerate(nodes):
        s = ref.series[ref.series.node == nd].sort_values("time")
        x0, y0 = float(s.x.iloc[0]), float(s.y.iloc[0])
        p = pred(np.full_like(t, x0), np.full_like(t, y0), t)
        for i, q in enumerate(qs):
            ax = axes[i, j]
            ax.plot(s.time, s[q], color=C_CORE, lw=2, label="CORE2D")
            ax.plot(t, p[q], color=C_PINN, lw=2, ls=(0, (4, 2)), label="PINN")
            ax.grid(True, color=GRID, lw=0.6)
            if i == 0:
                ax.set_title(f"x = {x0:g} dm, y = {y0:g} dm")
            if j == 0:
                ax.set_ylabel(LABEL.get(q, q) + (" [mol/L]" if q in ref.solutes else ""))
            if i == len(qs) - 1:
                ax.set_xlabel("time [d]")
    axes[0, 0].legend(frameon=False, loc="best")
    fig.suptitle(f"{name}: breakthrough at the CORE2D observation nodes", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / f"{name}_breakthrough.png")
    plt.close(fig)


def grid_of(df, q):
    xs, ys = np.sort(df.x.unique()), np.sort(df.y.unique())
    z = df.pivot_table(index="y", columns="x", values=q).reindex(index=ys, columns=xs).to_numpy()
    return xs, ys, z


def pick_times(ref, want=(10, 50, 150)):
    tt = np.sort(ref.fields.time.unique())
    return sorted({float(tt[np.argmin(abs(tt - w))]) for w in want})


def fields(name, pred, ref, q):
    times = pick_times(ref)
    fig, axes = plt.subplots(len(times), 3, figsize=(11, 2.0 * len(times) + 0.8), squeeze=False)
    snaps = []
    for tm in times:
        d = ref.fields[np.isclose(ref.fields.time, tm)]
        xs, ys, zc = grid_of(d, q)
        X, Y = np.meshgrid(xs, ys)
        zp = pred(X.ravel(), Y.ravel(), np.full(X.size, tm))[q].reshape(X.shape)
        snaps.append((tm, xs, ys, zc, zp))
    vmin = min(min(np.nanmin(s[3]), np.nanmin(s[4])) for s in snaps)
    vmax = max(max(np.nanmax(s[3]), np.nanmax(s[4])) for s in snaps)
    dmax = max(np.nanmax(abs(s[4] - s[3])) for s in snaps) or 1.0
    ext = lambda xs, ys: [xs[0], xs[-1], ys[0], ys[-1]]
    for i, (tm, xs, ys, zc, zp) in enumerate(snaps):
        im0 = axes[i, 0].imshow(zc, origin="lower", extent=ext(xs, ys), cmap=SEQ, vmin=vmin, vmax=vmax, aspect="auto")
        axes[i, 1].imshow(zp, origin="lower", extent=ext(xs, ys), cmap=SEQ, vmin=vmin, vmax=vmax, aspect="auto")
        im2 = axes[i, 2].imshow(zp - zc, origin="lower", extent=ext(xs, ys), cmap=DIV, vmin=-dmax, vmax=dmax, aspect="auto")
        axes[i, 0].set_ylabel(f"t = {tm:g} d\ny [dm]")
        for a in axes[i]:
            a.set_xlabel("x [dm]" if i == len(snaps) - 1 else "")
    for a, ttl in zip(axes[0], ["CORE2D", "PINN", "PINN − CORE2D"]):
        a.set_title(ttl)
    unit = " [mol/L]" if q in ref.solutes else ""
    fig.colorbar(im0, ax=axes[:, :2], shrink=0.85, label=LABEL.get(q, q) + unit)
    fig.colorbar(im2, ax=axes[:, 2], shrink=0.85, label="difference" + unit)
    fig.suptitle(f"{name}: {LABEL.get(q, q)} field", color=INK, fontsize=10)
    fig.savefig(OUT / f"{name}_fields_{q}.png")
    plt.close(fig)


def overview(loaded, q="A+", tw=100.0):
    names = list(loaded)
    fig, axes = plt.subplots(len(names), 3, figsize=(10, 1.55 * len(names) + 0.6), squeeze=False)
    for i, n in enumerate(names):
        pred, ref = loaded[n]
        tt = np.sort(ref.fields.time.unique()); tm = float(tt[np.argmin(abs(tt - tw))])
        xs, ys, zc = grid_of(ref.fields[np.isclose(ref.fields.time, tm)], q)
        X, Y = np.meshgrid(xs, ys)
        zp = pred(X.ravel(), Y.ravel(), np.full(X.size, tm))[q].reshape(X.shape)
        lo, hi = np.nanmin([zc, zp]), np.nanmax([zc, zp])
        dm = np.nanmax(abs(zp - zc))
        e = [xs[0], xs[-1], ys[0], ys[-1]]
        axes[i, 0].imshow(zc, origin="lower", extent=e, cmap=SEQ, vmin=lo, vmax=hi, aspect="auto")
        axes[i, 1].imshow(zp, origin="lower", extent=e, cmap=SEQ, vmin=lo, vmax=hi, aspect="auto")
        im = axes[i, 2].imshow(zp - zc, origin="lower", extent=e, cmap=DIV, vmin=-dm, vmax=dm, aspect="auto")
        fig.colorbar(im, ax=axes[i, 2], shrink=0.9, label="mol/L")
        axes[i, 0].set_ylabel(f"{n}\nt = {tm:g} d", fontsize=8)
        axes[i, 2].text(0.98, 0.92, f"max |Δ| = {dm:.3f}", transform=axes[i, 2].transAxes, ha="right",
                        va="top", fontsize=7, color=INK)
        for a in axes[i]:
            a.set_xticks([] if i < len(names) - 1 else a.get_xticks()); a.set_yticks([])
    for a, ttl in zip(axes[0], ["CORE2D", "PINN", "PINN − CORE2D"]):
        a.set_title(ttl)
    axes[-1, 0].set_xlabel("x [dm]")
    fig.suptitle(f"{q} at t ≈ {tw:g} d, all 2-D cases (each row on its own colour scale)", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / f"overview_fields_{q}.png")
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    loaded = {}
    for name in list(KIN) + list(ECASES):
        pred, ref = load_case(name)
        loaded[name] = (pred, ref)
        breakthrough(name, pred, ref)
        fields(name, pred, ref, "A+")
        for m in ref.minerals:
            fields(name, pred, ref, m)
        print("done", name)
    overview(loaded)
    print("figures in", OUT)


if __name__ == "__main__":
    main()
