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


# ---------------------------------------------------------------------------------------------------- pictorial layout
def _net(fig, x0, y0, w, h, col, outs):
    """Small fully connected network icon in figure coordinates: inputs x, y, t -> two hidden layers -> outputs."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Ellipse
    layers = [["x", "y", "t"], [None] * 4, [None] * 4, outs]
    xs = [x0 + w * k / 3 for k in range(4)]
    pts = []
    for k, lay in enumerate(layers):
        n = len(lay)
        ys = [y0 + h * (0.5 if n == 1 else 0.08 + 0.84 * (n - 1 - i) / (n - 1)) for i in range(n)]
        pts.append(list(zip([xs[k]] * n, ys)))
    W_, H_ = fig.get_size_inches()
    for a, b in zip(pts[:-1], pts[1:]):
        for p in a:
            for q in b:
                fig.lines.append(Line2D([p[0], q[0]], [p[1], q[1]], transform=fig.transFigure, lw=0.25,
                                        color="#b5b5b5", zorder=1))
    r = 0.028
    for k, lay in enumerate(layers):
        for (px, py), lab in zip(pts[k], lay):
            fill = "white" if k in (0, 3) else col
            fig.patches.append(Ellipse((px, py), 2 * r * H_ / W_, 2 * r, transform=fig.transFigure, fc=fill, ec=col,
                                       lw=0.7, zorder=3))
            if lab:
                if k == 0:
                    fig.text(px - 0.018, py, lab, fontsize=5.5, style="italic", ha="right", va="center", zorder=4)
                else:
                    fig.text(px + 0.018, py, lab, fontsize=6.2, ha="left", va="center", zorder=4)


def _series(fig, rect, case, model, q, col, label):
    d = pd.read_csv(RES / "pinn_outputs_integral.csv")
    g = d[(d.case == case) & (d.model == model) & (d.quantity == q)].sort_values("time")
    ax = fig.add_axes(rect)
    ax.plot(g.time, g.pinn, color=col, lw=1.3, zorder=3)
    ax.plot(g.time[::4], g.core2d[::4], "o", ms=2.2, mfc="white", mec=INK, mew=0.6, zorder=4)
    ax.set_xlim(0, 300); ax.set_ylim(0, None)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2); ax.spines[sp].set_linewidth(0.5)
    ax.set_xlabel("time", fontsize=5.5, labelpad=1, color=INK2)
    ax.set_ylabel("mineral\nmass", fontsize=5.5, labelpad=1, color=INK2, linespacing=0.9)
    ax.text(0.04, 0.96, label, transform=ax.transAxes, fontsize=7.5, weight="bold", va="top", color=INK)
    return ax



def _plume_sketch(ax):
    """Illustration (not a computed field): a plume entering a domain of ambient water, with minerals
    precipitating in the two mixing zones along its edges, most strongly near the inlet."""
    from matplotlib.patches import Rectangle, RegularPolygon
    C_AMB, C_PLM, C_MIN = "#eef2f7", "#bcd9f2", "#e08a2c"
    ax.add_patch(Rectangle((0, 0), 10, 4, fc=C_AMB, ec=INK2, lw=0.5))
    x = np.linspace(0, 10, 200)
    half = 0.6 + 0.09 * x
    ax.fill_between(x, 2 - half, 2 + half, color=C_PLM, lw=0)
    for sgn in (1, -1):                                  # mixing zones: thin bands fading downstream
        for k in range(12):
            w = 0.05 + 0.05 * k
            alpha = 0.55 * (1 - k / 12)
            xx = x[x <= 7.5]
            edge = 2 + sgn * (0.6 + 0.09 * xx)
            ax.fill_between(xx, edge - w * np.exp(-xx / 3), edge + w * np.exp(-xx / 3), color=C_MIN,
                            alpha=alpha / 6, lw=0)
    rng = np.random.default_rng(3)
    for sgn in (1, -1):                                  # mineral crystals, denser near the inlet
        for i in range(16):
            xc = 0.25 + 5.5 * rng.random() ** 1.8
            yc = 2 + sgn * (0.6 + 0.09 * xc) + rng.normal(0, 0.09)
            size = 0.16 * (1 - xc / 7.5) + 0.05
            ax.add_patch(RegularPolygon((xc, yc), 6, radius=size, orientation=rng.random(), fc=C_MIN, ec="#a85f12",
                                        lw=0.3, zorder=3))
    ax.plot([0, 0], [1.4, 2.6], color=INK, lw=2.4, solid_capstyle="butt", clip_on=False, zorder=4)
    ax.text(0.35, 3.72, r"A$^{+}$ + B$^{-}$ $\rightleftharpoons$ AB(s)", fontsize=6, color="#8a4a0b", ha="left",
            va="center", zorder=5)
    ax.text(0.35, 3.36, "equilibrium or kinetic", fontsize=5.4, color="#8a4a0b", ha="left", va="center", zorder=5)
    ax.annotate("plume", xy=(0.15, 2.0), xytext=(1.5, 2.0), fontsize=6, color=INK, va="center", zorder=5,
                arrowprops=dict(arrowstyle="<-", lw=0.6, color=INK))
    ax.text(6.3, 2.0, "reaction\nzones", fontsize=6, color=INK, ha="center", va="center", linespacing=1.0, zorder=5)
    for sgn in (1, -1):
        ax.plot([5.7, 4.2], [2 + sgn * 0.32, 2 + sgn * (0.6 + 0.09 * 4.2 - 0.05)], color=INK2, lw=0.5, zorder=5)
    ax.set_xlim(-0.1, 10.05); ax.set_ylim(-0.05, 4.05); ax.axis("off")


def _curve_sketch(fig, rect, ratio, col, label):
    """Illustration: mineral mass over time, numerical solution (circles) and PINN (line, ratio x numerical)."""
    ax = fig.add_axes(rect)
    t = np.linspace(0, 1, 60)
    m = t ** 1.1
    ax.plot(t, ratio * m, color=col, lw=1.4, zorder=3)
    ax.plot(t[::5], m[::5], "o", ms=2.3, mfc="white", mec=INK, mew=0.6, zorder=4)
    ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.25)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2); ax.spines[sp].set_linewidth(0.5)
    ax.set_xlabel("time", fontsize=5.5, labelpad=1, color=INK2)
    ax.set_ylabel("mineral\nmass", fontsize=5.5, labelpad=1, color=INK2, linespacing=0.9)
    ax.text(0.04, 0.98, label, transform=ax.transAxes, fontsize=7.5, weight="bold", va="top", color=INK)

def main_pictorial():
    """The author's three columns with less text (2027-01-01): an illustration of mixing-driven precipitation ->
    network icons of the equilibrium and correction-based PINNs -> sketched mineral mass over time, PINN against the
    numerical solution. The two percentages are the paper's results (metric_summary.csv); the drawings are
    illustrations, not computed cases (author's choice)."""
    from matplotlib.colors import PowerNorm
    from matplotlib.patches import FancyArrowPatch
    from matplotlib.lines import Line2D
    d = per_network()
    eq, bl = d[d.model == "eq"].mass_err, d[d.model == "bl"].mass_err
    eq_txt, bl_txt = f"{eq.min():.0f}–{eq.max():.0f}% too low", f"within {np.ceil(bl.max()):.0f}%"
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK})
    fig = plt.figure(figsize=(13 / 2.54, 5 / 2.54))

    def arrow(x0, y0, x1, y1):
        fig.patches.append(FancyArrowPatch((x0, y0), (x1, y1), transform=fig.transFigure, arrowstyle="-|>",
                                           mutation_scale=6, lw=0.8, color=INK2, zorder=2))

    # left: mixing-driven precipitation (illustration)
    _plume_sketch(fig.add_axes([0.02, 0.12, 0.27, 0.70]))

    # middle: PINN diagram; its two outputs lead to the two results, the physics loss trains the network
    from matplotlib.patches import FancyBboxPatch as _FB
    fig.text(0.345, 0.92, "PINN", weight="bold", fontsize=7.5, va="center")
    _net(fig, 0.355, 0.21, 0.15, 0.54, "#6b7a8f", ["", ""])
    y_top, y_bot = 0.21 + 0.54 * 0.92, 0.21 + 0.54 * 0.08        # output nodes, aligned with the two plots
    fig.patches.append(_FB((0.575, 0.365), 0.135, 0.235, boxstyle="round,pad=0,rounding_size=0.01",
                           transform=fig.transFigure, fc="#f4f5f7", ec="#6b7a8f", lw=0.7, zorder=1))
    fig.text(0.6425, 0.565, "physics loss", fontsize=6.0, weight="bold", ha="center", va="center")
    for i, line in enumerate(["transport PDE", "rate law", "initial, boundary"]):
        fig.text(0.6425, 0.51 - 0.05 * i, line, fontsize=5.6, ha="center", va="center", color=INK)
    arrow(0.522, 0.515, 0.572, 0.515)
    fig.text(0.547, 0.545, "AD", fontsize=5.2, ha="center", va="center", color=INK2)
    arrow(0.572, 0.445, 0.522, 0.445)
    fig.text(0.547, 0.415, "train", fontsize=5.2, ha="center", va="center", color=INK2)
    arrow(0.298, 0.60, 0.338, 0.60)
    outs = [(y_top, C_EQ, "Equilibrium", "a → mineral rate", 0.575, eq_txt, 0.82),
            (y_bot, C_BL, "Correction-based", "transport + learned δN", 0.11, bl_txt, 0.985)]
    for yo, col, name, note, py, res, ratio in outs:
        arrow(0.522, yo, 0.745, yo)
        fig.text(0.632, yo + 0.045, name, weight="bold", fontsize=6.3, ha="center", va="center", color=col)
        fig.text(0.632, yo - 0.045, note, fontsize=5.6, ha="center", va="center", color=INK)
        _curve_sketch(fig, [0.79, py, 0.195, 0.28], ratio, col, res)
    # legend of the right column
    fig.lines.append(Line2D([0.79, 0.815], [0.93, 0.93], transform=fig.transFigure, color=INK2, lw=1.3))
    fig.text(0.82, 0.93, "PINN", fontsize=6, va="center")
    fig.lines.append(Line2D([0.885], [0.93], transform=fig.transFigure, marker="o", ms=2.6, mfc="white", mec=INK,
                            mew=0.6, lw=0))
    fig.text(0.896, 0.93, "numerical", fontsize=6, va="center")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".png"), dpi=600)
    fig.savefig(OUT.with_suffix(".pdf"))
    print("written", OUT.with_suffix(".png"), "|", eq_txt, "|", bl_txt)


if __name__ == "__main__":
    import sys
    if "--scatter" in sys.argv:
        main()
    elif "--boxes" in sys.argv:
        main_layout()
    else:
        main_pictorial()
