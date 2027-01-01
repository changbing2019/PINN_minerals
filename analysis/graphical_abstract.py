"""Graphical abstract for the Journal of Hydrology submission (13 cm x 5 cm, readable at 96 dpi on screen).

Left: precipitated AB(s) at 300 d in 2-D case E1 from the exact (semi-analytical) solution, near the inlet.
main() (2026-12-31): largest solute relative L2 error over the model domain against the error of the precipitated
mineral mass (domain integral of dP at 300 d, inflow nodes excluded) of every 2-D PINN (results/metric_summary.csv).

Data: analysis/results/acceptance_equ2d_mineral_centre.csv (2-D equilibrium PINN),
acceptance_kinetic.csv (2-D kinetic PINNs with the exact-transport baseline, paper models),
acceptance_<case>_lt1r025_ctp120k.csv and _lt1r025s7_ (2-D kinetic PINNs without the baseline, two runs).
The exact dP field is computed with equ2d_exact_reference.py on a fine grid (cached in
results/ga_exact_E1.npz; delete it to recompute).

Usage:  python graphical_abstract.py   ->  figures/graphical_abstract.{png,pdf}
        (main_layout(), the author's three-column design; --scatter draws the solute-vs-mineral-error chart instead)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE.parent / "figures" / "graphical_abstract"
CACHE = RES / "ga_exact_E1.npz"

# validated categorical slots 1-3 (blue, orange, aqua) of the reference palette; text in neutral inks
C_EQ, C_NOBL, C_BL = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#555555", "#d9d9d9"
KEY = "∫ΔM relative error"


# ---------------------------------------------------------------------------------------------------- data
def exact_field():
    if CACHE.exists():
        z = np.load(CACHE)
        return z["xs"], z["ys"], z["M"]
    import equ2d_exact_reference as ex
    script, ckpt, run, solutes = ex.PINN_CASES["E1-2D"]
    mineral, ridx, tracer = ex.CHEM["E1-2D"]
    g, _ = ex.load_pinn(script, ckpt)
    chem = ex.Chemistry(g["compute_species"], solutes, ridx)
    xs = np.linspace(0.02, 3.0, 150)
    ys = np.linspace(0.0, float(g["Ly"]), 161)
    tg = ex.time_grid(float(g["Tmax"]), 200, 400)
    et = ex.build_exact(g)
    M = ex.exact_mineral(et, chem, xs, ys, tg, float(g["Dxx"]), float(g["Dyy"]), t_chunk=50)[-1]
    np.savez(CACHE, xs=xs, ys=ys, M=M)
    return xs, ys, M


def mass_errors():
    """Relative error (%) of the domain integral of dP at 300 d for each 2-D PINN and mineral."""
    rows = []

    def take(f, label):
        d = pd.read_csv(RES / f)
        for r in d[(d.check == KEY) & d.case.str.contains("2D")].itertuples():
            rows.append((label, r.case, r.quantity, 100 * abs(r.value)))

    take("acceptance_equ2d_mineral_centre.csv", "eq")
    take("acceptance_kinetic.csv", "bl")
    for c in ("K1-2D-Da0.1", "K1-2D-Da1", "K1-2D-Da10", "K2-2D", "K3-2D"):
        for s in ("", "s7"):
            take(f"acceptance_{c}_lt1r025{s}_ctp120k.csv", "nobl")
    return pd.DataFrame(rows, columns=["model", "case", "mineral", "err"])


def solute_field_nrmse_eq():
    d = pd.read_csv(RES / "acceptance_equ2d_mineral_centre.csv")
    m = d[(d.check == "field NRMSE") & ~d.quantity.isin(["AB", "A2B", "CB", "C"])]
    return 100 * m.value.max()


# ---------------------------------------------------------------------------------------------------- figure
def main_two_panel():
    xs, ys, M = exact_field()
    err = mass_errors()
    nrmse_max = solute_field_nrmse_eq()
    assert len(err[err.model == "eq"]) == 3 and len(err[err.model == "bl"]) == 6, err

    plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2, "ytick.major.size": 2, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial"})
    fig = plt.figure(figsize=(13 / 2.54, 5 / 2.54))
    from matplotlib.colors import PowerNorm

    def title(x, text):
        fig.text(x, 0.925, text, weight="bold", fontsize=7.5, va="baseline")

    # ---- left: the benchmark (exact precipitation field) ------------------------------------------------
    title(0.05, "Mixing-driven precipitation")
    ax = fig.add_axes([0.065, 0.19, 0.23, 0.66])
    vmax = float(np.percentile(M, 99.5))
    im = ax.pcolormesh(xs, ys, M.T, cmap="Purples", norm=PowerNorm(0.4, vmin=0, vmax=vmax),
                       shading="gouraud", rasterized=True)
    ax.set_xlim(0, 3); ax.set_ylim(0, 4)
    ax.set_xticks([0, 1, 2, 3]); ax.set_yticks([0, 2, 4])
    ax.set_xlabel("x (dm)", labelpad=1); ax.set_ylabel("y (dm)", labelpad=1)
    ax.plot([0, 0], [1.4, 2.6], color="#333333", lw=2.4, solid_capstyle="butt", clip_on=False, zorder=5)
    ax.text(1.05, 2.0, "mixing\nzones", fontsize=6, color=INK, va="center", linespacing=1.05)
    ax.annotate("", xy=(0.4, 2.65), xytext=(1.0, 2.15), arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
    ax.annotate("", xy=(0.4, 1.35), xytext=(1.0, 1.85), arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
    for sp in ax.spines.values():
        sp.set_color(INK2)
    cax = fig.add_axes([0.302, 0.19, 0.008, 0.66])
    ticks = [t for t in (0, 5, 20, 50) if t <= vmax]
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=5.5, length=1.5, pad=1)
    cb.set_label("ΔP (mol L$^{-1}$)", fontsize=5.8, labelpad=1)

    # ---- right: error of the precipitated mineral mass of every 2-D PINN --------------------------------
    title(0.44, "Mineral mass error of the PINNs")
    ax = fig.add_axes([0.44, 0.19, 0.53, 0.66])
    rows = [("eq", C_EQ, "Equilibrium PINN"),
            ("nobl", C_NOBL, "Kinetic PINN"),
            ("bl", C_BL, "Kinetic PINN + conservative-species solution")]
    rng = np.random.default_rng(3)
    for i, (m, col, lab) in enumerate(rows):
        v = err[err.model == m].err.to_numpy()
        yc = 2 - i
        ax.scatter(v, yc + rng.uniform(-0.12, 0.12, len(v)), s=12, color=col, edgecolor="white",
                   linewidth=0.4, zorder=3, clip_on=False)
        ax.text(0.15, yc + 0.27, lab, fontsize=6.3, color=INK, va="bottom", zorder=4,
                bbox=dict(fc="white", ec="none", pad=0.6))
    ax.axvline(10, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.text(10.3, -0.55, "10% limit", fontsize=5.8, color=INK2, va="bottom",
            bbox=dict(fc="white", ec="none", pad=0.4))
    ax.set_xlim(0, 24); ax.set_ylim(-0.6, 2.75)
    ax.set_yticks([]); ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_xlabel("Error vs. CORE2D (%)", labelpad=1)
    ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(INK2)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".png"), dpi=600)
    fig.savefig(OUT.with_suffix(".pdf"))
    print("written", OUT.with_suffix(".png"), OUT.with_suffix(".pdf"))
    print(err.to_string(index=False))


# ---------------------------------------------------------------------------------------------------- single chart
MINERALS = {"AB", "A2B", "CB"}


def per_network():
    """One row per 2-D PINN (paper models; direct PINNs first run): largest solute relative L2 error over the model
    domain (%) and largest mineral-mass error (%) (results/metric_summary.csv, metric_summary.py)."""
    d = pd.read_csv(RES / "metric_summary.csv")
    d = d[d.case.str.contains("2D")]
    m = {"equilibrium PINN": "eq", "correction PINN": "bl", "direct PINN": "nobl"}
    d = d[d.pinn.isin(m)].assign(model=lambda x: x.pinn.map(m))
    return d.rename(columns={"rel_l2_sol": "rel_l2", "intdp_absmax": "mass_err"})[["model", "case", "rel_l2",
                                                                                    "mass_err"]]


def main():
    d = per_network()
    assert (d.model == "eq").sum() == 3 and (d.model == "bl").sum() == 5 and (d.model == "nobl").sum() == 5, d
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2, "ytick.major.size": 2, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
    fig = plt.figure(figsize=(13 / 2.54, 5 / 2.54))
    ax = fig.add_axes([0.085, 0.2, 0.62, 0.66])
    groups = [("eq", C_EQ, "Equilibrium PINN"), ("nobl", C_NOBL, "Kinetic PINN\n(direct)"),
              ("bl", C_BL, "Kinetic PINN\n(correction-based)")]
    for m, col, lab in groups:
        g = d[d.model == m]
        ax.scatter(g.rel_l2, g.mass_err, s=16, color=col, edgecolor="white", linewidth=0.5, zorder=3,
                   clip_on=False)
    ax.set_xlim(0, 4); ax.set_ylim(0, 24)
    ax.set_xticks([0, 1, 2, 3, 4]); ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_xlabel("Solute error (relative L2, %)", labelpad=2)
    ax.set_ylabel("Mineral mass error (%)", labelpad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
    # direct labels in a column to the right of the plot, each level with its group
    lab_y = {"eq": d[d.model == "eq"].mass_err.mean(), "nobl": 10.0, "bl": 3.0}
    for m, col, lab in groups:
        y = lab_y[m]
        fig_y = ax.transData.transform((0, y))[1] / fig.bbox.height
        fig.text(0.735, fig_y, "●", color=col, fontsize=8, va="center", ha="left")
        fig.text(0.765, fig_y, lab, fontsize=6.8, va="center", ha="left", linespacing=1.1)
    fig.text(0.085, 0.925, "Small solute errors do not ensure an accurate mineral mass", weight="bold", fontsize=7.5)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".png"), dpi=600)
    fig.savefig(OUT.with_suffix(".pdf"))
    print("written", OUT.with_suffix(".png"))
    print(d.round(2).to_string(index=False))


# ---------------------------------------------------------------------------------------------------- author's layout
def main_layout():
    """The author's three-column design (2027-01-01), redrawn from the project data: mixing-driven precipitation
    (semi-analytical E1 field) -> the equilibrium and correction-based PINNs -> their 2-D mineral-mass errors against
    the numerical solutions (results/metric_summary.csv). No pass/fail criteria."""
    from matplotlib.colors import PowerNorm
    from matplotlib.patches import FancyArrowPatch
    d = per_network()
    eq = d[d.model == "eq"].mass_err
    bl = d[d.model == "bl"].mass_err
    eq_txt = f"{eq.min():.0f}–{eq.max():.0f}%"
    bl_txt = f"{np.ceil(bl.max()):.0f}%"
    xs, ys, M = exact_field()

    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK})
    fig = plt.figure(figsize=(13 / 2.54, 5 / 2.54))
    W_, H_ = fig.get_size_inches()

    def box(x, y, w, h, edge, fill, r=0.012):
        fig.patches.append(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                          transform=fig.transFigure, fc=fill, ec=edge, lw=0.8, zorder=1))

    def arrow(x0, y0, x1, y1):
        fig.patches.append(FancyArrowPatch((x0, y0), (x1, y1), transform=fig.transFigure, arrowstyle="-|>",
                                           mutation_scale=6, lw=0.8, color=INK2, zorder=2))

    # left: mixing-driven precipitation (semi-analytical solution, 2-D case E1, 300 d)
    fig.text(0.015, 0.90, "Mixing-driven precipitation", weight="bold", fontsize=7.5, va="center")
    ax = fig.add_axes([0.03, 0.20, 0.25, 0.60])
    ax.pcolormesh(xs, ys, M.T, cmap="Purples", norm=PowerNorm(0.22, vmin=0, vmax=float(M.max())),
                  shading="gouraud", rasterized=True)
    ax.set_xlim(0, 2); ax.set_ylim(0, 4)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color(INK2); sp.set_linewidth(0.5)
    ax.plot([0.0, 0.0], [1.4, 2.6], color=INK, lw=2.4, solid_capstyle="butt", clip_on=False, zorder=3)
    ax.annotate("plume", xy=(0.03, 2.0), xytext=(0.36, 2.0), fontsize=6, color=INK, va="center",
                arrowprops=dict(arrowstyle="<-", lw=0.6, color=INK))
    ax.text(1.32, 2.0, "mixing\nzones", fontsize=6, color=INK, va="center", ha="left", linespacing=1.0)
    for yz, yl in ((2.72, 2.12), (1.28, 1.88)):
        ax.plot([0.42, 1.27], [yz, yl], color=INK2, lw=0.5)
    fig.text(0.155, 0.11, "Precipitated mineral at 300 d (2-D case E1)", fontsize=5.6, color=INK2,
             ha="center", va="center")

    # middle: the two formulations; right: their mineral-mass errors against the numerical solutions (2-D)
    rows = [(0.50, C_EQ, "#e9f2fc", "Equilibrium PINN", "learns the mixing ratio \u2192\nderives the mineral rate",
             "Precipitated mineral", f"{eq_txt} too low"),
            (0.14, C_BL, "#e6f7f2", "Correction-based PINN", "known transport solution +\nlearned reaction-induced corrections",
             "Mineral mass change", f"within {bl_txt}")]
    xm, wm, xr, wr, h = 0.355, 0.305, 0.715, 0.27, 0.30
    fig.text(xr + wr, 0.90, "2-D error vs. numerical solutions", weight="bold", fontsize=7, ha="right",
             va="center")
    for y, col, fill, title, body, r1, r2 in rows:
        box(xm, y, wm, h, col, "white")
        box(xm, y + h - 0.095, wm, 0.095, col, fill)
        fig.text(xm + 0.012, y + h - 0.048, title, weight="bold", fontsize=7, va="center", color=INK)
        fig.text(xm + 0.012, y + 0.105, body, fontsize=6.2, va="center", color=INK, linespacing=1.15)
        box(xr, y, wr, h, col, fill)
        fig.text(xr + 0.015, y + h * 0.66, r1, fontsize=6.6, va="center", color=INK)
        fig.text(xr + 0.015, y + h * 0.30, r2, weight="bold", fontsize=9, va="center", color=INK)
        arrow(0.285, 0.50, xm - 0.006, y + h / 2)
        arrow(xm + wm + 0.004, y + h / 2, xr - 0.006, y + h / 2)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".png"), dpi=600)
    fig.savefig(OUT.with_suffix(".pdf"))
    print("written", OUT.with_suffix(".png"), "| equilibrium", eq_txt, "| correction-based", bl_txt)


if __name__ == "__main__":
    import sys
    main() if "--scatter" in sys.argv else main_layout()
