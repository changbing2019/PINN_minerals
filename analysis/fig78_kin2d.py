"""
Manuscript Figures 7 and 8: 2-D kinetic cases, PINN with the exact-transport baseline (paper model, Section 3.4)
and PINN without it (inlet ramp 0.25 d, first training run), against CORE2D (2026-12-24).

Figure 7  breakthrough at the observation nodes on the plume centre line (x = 2, 4, 7 dm, y = 2 dm):
          rows Case 1 Da = 0.1, 1, 10, Case 2, Case 3; columns A+, second solute (B-, B2-, C+), dP of a mineral
          (AB, A2B, CB).  CORE2D symbols every 10 d, baseline PINN solid, PINN without baseline dashed.
Figure 8  dP at t = 300 d: rows Case 1 Da = 0.1 (AB), Case 1 Da = 10 (AB), Case 3 (CB); columns CORE2D,
          correction PINN (same colour scale), correction PINN - CORE2D, direct PINN - CORE2D (one symmetric
          colour scale per row for the two differences; layout of 2026-12-31).
          CORE2D's inflow nodes (x = 0, dP = 0 by construction) are excluded from the differences.

Model paths are the ones scored in analysis/results/acceptance_kinetic.md (baseline) and
acceptance_<case>_lt1r025_ctp120k.md (without baseline).
Run with the pytorchgpu Python:  python analysis/fig78_kin2d.py
"""
from __future__ import annotations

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
from acceptance import Reference  # noqa: E402
from pinn_adapters import kinetic_2d  # noqa: E402

OUT = ROOT / "figures"
H2D, K2D = ROOT / "2Dcases" / "harmonized", ROOT / "2Dcases" / "kin"

#  name: (case, deck, solutes, minerals, title)
CASES = {
    "K1-Da0.1": (1, "K1_k1e-3", ["A+", "B-"], ["AB"], "Case 1, Da = 0.1"),
    "K1-Da1":   (1, "K1_k1e-2", ["A+", "B-"], ["AB"], "Case 1, Da = 1"),
    "K1-Da10":  (1, "K1_k1e-1", ["A+", "B-"], ["AB"], "Case 1, Da = 10"),
    "K2":       (2, "K2_k1e-3", ["A+", "B-2"], ["A2B"], "Case 2"),
    "K3":       (3, "K3_k1e-3", ["A+", "B-", "C+"], ["AB", "CB"], "Case 3"),
}
COLS = {"K1-Da0.1": ["A+", "B-", "AB"], "K1-Da1": ["A+", "B-", "AB"], "K1-Da10": ["A+", "B-", "AB"],
        "K2": ["A+", "B-2", "A2B"], "K3": ["A+", "C+", "CB"]}
LABEL = {"A+": "A$^{+}$", "B-": "B$^{-}$", "B-2": "B$^{2-}$", "C+": "C$^{+}$",
         "AB": "ΔP AB", "A2B": "ΔP A$_2$B", "CB": "ΔP CB"}
MINERALS = {"AB", "A2B", "CB"}

T_END = 300.0
TT = np.linspace(0.0, T_END, 601)
MARK_EVERY = 10.0
NODE_COLORS = ["#257de0", "#f47230", "#00b894"]   # palette slots 1-3, as in Figures 3-5
INK, MUTED = "#191919", "#666666"
DASH = (0, (3, 2))
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#444444", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "text.color": INK, "legend.frameon": False})


def model_paths(case, deck):
    d = K2D / f"Case{case}"
    return (d / f"Case{case}_pinn2D_mineralKin.py",
            d / f"models_{deck}_ebtie_causal_then_plain_120k" / "phase2_model.pth",
            d / f"models_{deck}_lt1r025_causal_then_plain_120k" / "phase2_model.pth")


def load(name):
    case, deck, sol, mins, _ = CASES[name]
    ref = Reference.load(H2D / deck, sol, mins, T_END)
    script, ck_eb, ck_pl = model_paths(case, deck)
    preds = [kinetic_2d(case, script, ck, deck=H2D / deck) for ck in (ck_eb, ck_pl)]
    return ref, preds


def thin(t, v):
    idx = np.unique([np.abs(t - s).argmin() for s in np.arange(0, t.max() + 1e-9, MARK_EVERY)])
    return t[idx], v[idx]


def style(ax, show_x):
    ax.set_xlim(0, T_END); ax.set_xticks([0, 100, 200, 300])
    if show_x:
        ax.set_xlabel("Time (d)")
    else:
        ax.set_xticklabels([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7)


def figure7(data):
    fig, axs = plt.subplots(5, 3, figsize=(7.48, 8.4))
    letters = iter("abcdefghijklmno")
    for r, name in enumerate(CASES):
        ref, (p_eb, p_pl) = data[name]
        s = ref.series
        nodes = sorted(ref.nodes, key=lambda n: float(s.loc[s.node == n, "x"].iloc[0]))
        for c, q in enumerate(COLS[name]):
            ax = axs[r, c]
            for i, n in enumerate(nodes):
                g = s[s.node == n]
                x, y = float(g.x.iloc[0]), float(g.y.iloc[0])
                t, v = thin(g.time.to_numpy(), g[q].to_numpy())
                ax.plot(t, v, "o", ms=3.0, mfc="white", mec=NODE_COLORS[i], mew=0.8, zorder=3)
                X, Y = np.full_like(TT, x), np.full_like(TT, y)
                ax.plot(TT, p_eb(X, Y, TT)[q], color=NODE_COLORS[i], lw=1.3, zorder=2)
                ax.plot(TT, p_pl(X, Y, TT)[q], color=NODE_COLORS[i], lw=0.9, ls=DASH, alpha=0.8, zorder=1)
            ax.set_title(f"({next(letters)}) {CASES[name][4]}: {LABEL[q]}", loc="left", fontsize=8, pad=3)
            style(ax, r == 4)
            if c == 0:
                ax.set_ylabel("Concentration (mol L$^{-1}$)", fontsize=7.5)
            elif c == 2:
                ax.set_ylabel("ΔP (mol L$^{-1}$)", fontsize=7.5)
    x_nodes = [2, 4, 7]
    h = [Line2D([], [], color=c, lw=1.3, marker="o", ms=3.0, mfc="white", mec=c, mew=0.8, label=f"x = {x:g} dm")
         for c, x in zip(NODE_COLORS, x_nodes)]
    h += [Line2D([], [], color=MUTED, lw=1.3, label="Correction-based PINN"),
          Line2D([], [], color=MUTED, lw=0.9, ls=DASH, label="Direct PINN"),
          Line2D([], [], color=MUTED, lw=0, marker="o", ms=3.0, mfc="white", mec=MUTED, label="CORE2D")]
    fig.legend(handles=h, loc="upper center", ncol=len(h), bbox_to_anchor=(0.5, 0.997), fontsize=7.2,
               handlelength=2.2, columnspacing=1.1)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.058, top=0.948, wspace=0.3, hspace=0.34)
    save(fig, 7)


def figure8(data):
    """Rows: Case 1 Da = 0.1 (AB), Case 1 Da = 10 (AB), Case 3 (CB). Columns: CORE2D, correction PINN (same colour
    scale), correction PINN - CORE2D and direct PINN - CORE2D (one symmetric scale per row)."""
    rows = [("K1-Da0.1", "AB"), ("K1-Da10", "AB"), ("K3", "CB")]
    fig = plt.figure(figsize=(7.48, 2.6))
    gs = fig.add_gridspec(3, 9, width_ratios=[1, 0.04, 1, 0.045, 0.5, 1, 0.04, 1, 0.045], wspace=0.05,
                          hspace=0.36, left=0.085, right=0.935, top=0.95, bottom=0.13)
    letters = iter("abcdefghijkl")
    for r, (name, q) in enumerate(rows):
        ref, (p_eb, p_pl) = data[name]
        f = ref.fields
        last = f[np.isclose(f.time, f.time.max())]
        xs, ys = np.sort(last.x.unique()), np.sort(last.y.unique())
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        g = last.pivot_table(index="x", columns="y", values=q).reindex(index=xs, columns=ys).to_numpy()
        tt = np.full(X.size, float(last.time.iloc[0]))
        v_eb = p_eb(X.ravel(), Y.ravel(), tt)[q].reshape(X.shape)
        e_eb = v_eb - g
        e_pl = p_pl(X.ravel(), Y.ravel(), tt)[q].reshape(X.shape) - g
        e_eb[0, :] = 0.0; e_pl[0, :] = 0.0                       # CORE2D inflow nodes (dP = 0 by construction)
        v_eb[0, :] = np.nan                                      # not compared at the inflow nodes
        title = CASES[name][4]
        show_x = r == 2
        vmax = float(np.percentile(g[1:], 99.5))
        for k, (v, lab) in enumerate([(g, "CORE2D"), (v_eb, "Correction-based PINN")]):
            ax = fig.add_subplot(gs[r, 2 * k])
            im = ax.pcolormesh(X, Y, v, cmap="Oranges", vmin=0, vmax=vmax, shading="gouraud", rasterized=True)
            decorate(ax, f"({next(letters)}) {lab}", show_x, k == 0)
            if k == 0:
                ax.set_ylabel(f"{title}\ny (dm)", fontsize=7)
        cb = fig.colorbar(im, cax=fig.add_subplot(gs[r, 3]), extend="max")
        cb.set_label(f"{LABEL[q]} (mol L$^{{-1}}$)", fontsize=6.5); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.5)
        lim = float(np.percentile(np.abs(np.concatenate([e_eb[1:].ravel(), e_pl[1:].ravel()])), 99.5))
        ex = int(np.floor(np.log10(lim))) if lim < 0.1 else 0       # colour-bar unit factor
        e_eb, e_pl, lim = e_eb / 10 ** ex, e_pl / 10 ** ex, lim / 10 ** ex
        norm = TwoSlopeNorm(0.0, -lim, lim)
        print(f"{name} {q}: colour limit +-{lim * 10 ** ex:.3g} mol/L; CORE2D max {g[1:].max():.3g}")
        for k, (e, lab) in enumerate([(e_eb, "Correction-based"), (e_pl, "Direct")]):
            ax = fig.add_subplot(gs[r, 5 + 2 * k])
            im = ax.pcolormesh(X, Y, e, cmap="RdBu_r", norm=norm, shading="gouraud", rasterized=True)
            decorate(ax, f"({next(letters)}) {lab} − CORE2D", show_x, False)
            print(f"{name} {q} {lab}: RMSE (x > 0) {10 ** ex * np.sqrt(np.mean(e[1:] ** 2)):.3g}, "
                  f"max |e| {10 ** ex * np.abs(e[1:]).max():.3g}")
        cb = fig.colorbar(im, cax=fig.add_subplot(gs[r, 8]), extend="both")
        unit = "mol L$^{-1}$" if ex == 0 else f"10$^{{{ex}}}$ mol L$^{{-1}}$"
        cb.set_label(unit, fontsize=6.5); cb.ax.tick_params(labelsize=6); cb.outline.set_linewidth(0.5)
    save(fig, 8)


def decorate(ax, title, show_x, show_y):
    ax.set_aspect("equal"); ax.set_xlim(0, 10); ax.set_ylim(0, 4)
    ax.set_xticks([0, 2, 4, 6, 8, 10]); ax.set_yticks([0, 2, 4])
    ax.set_title(title, loc="left", fontsize=6.8, pad=2.5)
    if show_x:
        ax.set_xlabel("x (dm)")
    else:
        ax.set_xticklabels([])
    if show_y:
        ax.set_ylabel("y (dm)")
    else:
        ax.set_yticklabels([])
    ax.tick_params(labelsize=6.5)


def save(fig, n):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"Figure_{n}.pdf", dpi=600)
    fig.savefig(OUT / f"Figure_{n}.png", dpi=600)
    plt.close(fig)
    print("written", OUT / f"Figure_{n}.pdf")


if __name__ == "__main__":
    only8 = "--fig8" in sys.argv
    data = {name: load(name) for name in (["K1-Da0.1", "K1-Da10", "K3"] if only8 else CASES)}
    if not only8:
        figure7(data)
    figure8(data)
