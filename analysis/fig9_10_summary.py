"""
Manuscript Figures 9 and 10 (2026-12-31), from analysis/results/pinn_outputs_* (collect_pinn_outputs.py).

Figure 9   parity plots, PINN against CORE2D at the observation nodes (all output times): columns 1-D equilibrium,
           1-D kinetic, 2-D equilibrium, 2-D correction, 2-D direct PINNs; rows solutes and dP. Each quantity is
           scaled to [0, 1] with the smallest and largest CORE2D values at the observation nodes of its case, so that
           all cases of a formulation share one panel (quantities that do not change at the nodes are left out). Colours mark the node (x = 2, 4,
           7 dm), as in Figures 3-5 and 7.
Figure 10  domain integral of dP (without CORE2D's inflow nodes) against time, PINN and CORE2D, every case.

Run:  python analysis/fig9_10_summary.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE.parent / "figures"
MIN = {"AB", "A2B", "CB", "AB+CB"}
NODE_COLORS = {2.0: "#257de0", 4.0: "#f47230", 7.0: "#00b894"}
INK = "#191919"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#444444", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "legend.frameon": False})

COLS = [("equilibrium PINN", "1D", "1-D equilibrium"), ("kinetic PINN", "1D", "1-D kinetic"),
        ("equilibrium PINN", "2D", "2-D equilibrium"), ("correction PINN", "2D", "2-D correction PINNs"),
        ("direct PINN", "2D", "2-D direct PINNs")]


def save(fig, n):
    fig.savefig(OUT / f"Figure_{n}.pdf", dpi=600)
    fig.savefig(OUT / f"Figure_{n}.png", dpi=600)
    plt.close(fig)
    print("written", OUT / f"Figure_{n}.png")


def figure9():
    z = np.load(RES / "pinn_outputs_nodes.npz")
    keys = {}
    for k in z.files:
        parts = k.split("|")
        if len(parts) == 4 and parts[3] == "core2d":
            keys.setdefault((parts[1], parts[0]), []).append(parts[2])
    fig, axs = plt.subplots(2, 5, figsize=(7.48, 3.35))
    letters = iter("abcdefghij")
    for c, (model, dim, title) in enumerate(COLS):
        cases = sorted(cs for (m, cs) in keys if m == model and dim in cs)
        for r, want_min in enumerate((False, True)):
            ax = axs[r, c]
            n_pts = 0
            for case in cases:
                key = f"{case}|{model}"
                x = z[f"{key}|x"]
                for q in keys[(model, case)]:
                    if (q in MIN) != want_min or q == "C":
                        continue
                    ref, pin = z[f"{key}|{q}|core2d"], z[f"{key}|{q}|pinn"]
                    lo, rng = ref.min(), ref.max() - ref.min()          # CORE2D range over the node series
                    if rng < 1e-3 * z[f"{key}|{q}|range"][0]:
                        print(f"  skipped {key} {q}: no change at the nodes (range {rng:.2g})")
                        continue
                    for xv, col in NODE_COLORS.items():
                        m = np.isclose(x, xv)
                        ax.scatter((ref[m] - lo) / rng, (pin[m] - lo) / rng, s=1.2, color=col, alpha=0.35,
                                   linewidths=0, rasterized=True, zorder=2)
                        n_pts += int(m.sum())
            ax.plot([-0.05, 1.05], [-0.05, 1.05], color=INK, lw=0.7, zorder=3)
            ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.05, 1.05); ax.set_aspect("equal")
            ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
            ax.tick_params(labelsize=6.5)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            ax.set_title(f"({next(letters)}) {title}" if r == 0 else f"({next(letters)})", loc="left",
                         fontsize=7.2, pad=2.5)
            if r == 1:
                ax.set_xlabel("CORE2D (scaled)", fontsize=7)
            if c == 0:
                ax.set_ylabel(("Solutes" if r == 0 else "ΔP") + "\nPINN (scaled)", fontsize=7)
            print(title, "minerals" if want_min else "solutes", n_pts, "points")
    handles = [Line2D([], [], ls="", marker="o", ms=4, color=col, label=f"x = {xv:g} dm")
               for xv, col in NODE_COLORS.items()]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, 1.0),
               handletextpad=0.2, columnspacing=1.2)
    fig.subplots_adjust(left=0.085, right=0.99, bottom=0.12, top=0.86, wspace=0.28, hspace=0.32)
    save(fig, 9)


PANELS = [("E1-1D", "E1"), ("E2-1D", "E2"), ("E3-1D", "E3"), ("K1-1D-Da0.1", "Case 1, Da = 0.1"),
          ("K1-1D-Da1", "Case 1, Da = 1"), ("K1-1D-Da10", "Case 1, Da = 10"), ("K2-1D", "Case 2"),
          ("K3-1D", "Case 3"), ("E1-2D", "E1"), ("E2-2D", "E2"), ("E3-2D", "E3"),
          ("K1-2D-Da0.1", "Case 1, Da = 0.1"), ("K1-2D-Da1", "Case 1, Da = 1"), ("K1-2D-Da10", "Case 1, Da = 10"),
          ("K2-2D", "Case 2"), ("K3-2D", "Case 3")]
QLAB = {"AB": "AB", "A2B": "A$_2$B", "CB": "CB", "AB+CB": "AB + CB"}
MCOL = {"AB": "#257de0", "A2B": "#257de0", "AB+CB": "#257de0", "CB": "#f47230"}


def figure10():
    d = pd.read_csv(RES / "pinn_outputs_integral.csv")
    fig, axs = plt.subplots(4, 4, figsize=(7.48, 6.6))
    letters = iter("abcdefghijklmnop")
    for ax, (case, title) in zip(axs.flat, PANELS):
        g = d[d.case == case]
        dim = "1-D" if "1D" in case else "2-D"
        kind = "equilibrium" if case.startswith("E") else "kinetic"
        for q in g.quantity.unique():
            col = MCOL[q]
            gc = g[(g.quantity == q)]
            main = gc[gc.model.isin(["equilibrium PINN", "kinetic PINN", "correction PINN"])]
            t, ref = main.time.to_numpy(), main.core2d.to_numpy()
            sel = np.isclose(np.mod(t, 20), 0)
            ax.plot(t[sel], ref[sel], ls="", marker="o", ms=2.6, mfc="white", mec=col, mew=0.7, zorder=3)
            ax.plot(t, main.pinn, color=col, lw=1.2, zorder=4)
            for model, ls in (("direct PINN", (0, (3, 2))), ("semi-analytical", (0, (1, 1.2)))):
                gm = gc[gc.model == model]
                if len(gm):
                    ax.plot(gm.time, gm.pinn, color=col if model == "direct PINN" else "#666666", lw=1.0, ls=ls,
                            zorder=2)
            if g.quantity.nunique() > 1:
                ax.text(t[-1] - 8, main.pinn.iloc[-1], QLAB[q], fontsize=6.5, va="bottom" if q == "CB" else "top",
                        ha="right", color=INK)
        ax.axhline(0, color="#bbbbbb", lw=0.5, zorder=1)
        ax.set_title(f"({next(letters)}) {dim} {kind}, {title}", loc="left", fontsize=7, pad=2.5)
        ax.set_xlim(0, 300); ax.set_xticks([0, 100, 200, 300]); ax.tick_params(labelsize=6.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    for r in range(4):
        axs[r, 0].set_ylabel("∫ΔP dx (mol L$^{-1}$ dm)" if r < 2 else "∫∫ΔP dx dy (mol L$^{-1}$ dm$^2$)",
                             fontsize=7)
    for c in range(4):
        axs[3, c].set_xlabel("Time (d)", fontsize=7)
    handles = [Line2D([], [], ls="", marker="o", ms=3.5, mfc="white", mec=INK, label="CORE2D"),
               Line2D([], [], color=INK, lw=1.2, label="PINN (equilibrium, kinetic or correction)"),
               Line2D([], [], color=INK, lw=1.0, ls=(0, (3, 2)), label="Direct PINN"),
               Line2D([], [], color="#666666", lw=1.0, ls=(0, (1, 1.2)), label="Semi-analytical solution")]
    fig.legend(handles=handles, loc="upper center", ncol=4, fontsize=7, bbox_to_anchor=(0.5, 1.0))
    fig.subplots_adjust(left=0.085, right=0.99, bottom=0.065, top=0.93, wspace=0.34, hspace=0.42)
    save(fig, 10)


if __name__ == "__main__":
    figure9()
    figure10()
