"""Figure 1: schematic of the kinetic PINN, with an inset for the 2-D correction PINN (Section 3.4).

Notation follows the manuscript: inputs (x, y, t); outputs species C_j and minerals P_m (softplus); residual
(ResNet) hidden layers with skip connections; loss terms of Equations (13)-(17), weighted sum Equation (12);
Adam updates of the weights W and biases B for a fixed number of iterations; inset Equation (19).

Output: figures/Figure_1.pdf (vector) and Figure_1.png (600 dpi).
Run:    python analysis/fig1_schematic.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "figures"

INK, INK2, LINE = "#191919", "#555555", "#b5b5b5"
C_NET, C_OUT, C_LOSS, C_CORR = "#257de0", "#257de0", "#f47230", "#00b894"
FILL_NET, FILL_OUT, FILL_LOSS, FILL_CORR = "#eaf2fc", "#eaf2fc", "#fef0e8", "#e6f7f3"

plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "mathtext.fontset": "custom",
                     "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                     "mathtext.cal": "cmsy10"})

W_CM = 16.35                                            # printed width in the manuscript
fig = plt.figure(figsize=(W_CM / 2.54, W_CM / 2.54 * 0.70))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100); ax.set_ylim(0, 70); ax.axis("off")


def box(x, y, w, h, ec, fc, lw=0.9, ls="-", r=1.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", ec=ec, fc=fc, lw=lw, ls=ls))


def arrow(p, q, color=INK2, lw=0.9, cs="arc3", ms=7):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw,
                                 connectionstyle=cs, shrinkA=0, shrinkB=0))


def vdots(x, y, color, d=1.1):
    ax.plot([x, x, x], [y - d, y, y + d], ls="none", marker="o", ms=1.4, color=color, zorder=3)


# ---------------------------------------------------------------- inputs
inputs = [("$x$", 56), ("$y$", 47), ("$t$", 38)]
for lab, y in inputs:
    ax.add_patch(Circle((6, y), 2.6, ec=INK2, fc="white", lw=0.9, zorder=3))
    ax.text(6, y, lab, ha="center", va="center", fontsize=9, zorder=4)
ax.text(6, 63, "Inputs", ha="center", fontsize=7.5, weight="bold")

# ---------------------------------------------------------------- residual network
box(13, 28, 34, 40, C_NET, FILL_NET)
ax.text(30, 64.6, "Residual network (ResNet), tanh", ha="center", fontsize=7.5, weight="bold")
cols = [20, 30, 40]
rows = [57, 51, 45, 35]
for cx in cols:
    for ry in rows:
        ax.add_patch(Circle((cx, ry), 1.9, ec=C_NET, fc="white", lw=0.8, zorder=3))
    vdots(cx, 40.3, C_NET)
for (_, iy) in inputs:                                   # input -> first layer
    for ry in rows:
        ax.plot([8.6, 18.1], [iy, ry], color=LINE, lw=0.35, zorder=1)
for a, b in zip(cols[:-1], cols[1:]):                    # dense connections between layers
    for r1 in rows:
        for r2 in rows:
            ax.plot([a + 1.9, b - 1.9], [r1, r2], color=LINE, lw=0.35, zorder=1)
for a, b in zip(cols[:-1], cols[1:]):                    # skip connections
    arrow((a, 59.3), (b, 59.3), color=C_NET, lw=0.9, cs="arc3,rad=-0.6", ms=6)
ax.text(30, 31.2, "skip connections add each layer's input to its output", ha="center", fontsize=6.3, color=INK2)

# ---------------------------------------------------------------- outputs
outs = [("$C_1$", 58), ("$C_{N_c}$", 49.5), ("$P_1$", 41), ("$P_{N_m}$", 32.5)]
for lab, y in outs:
    ax.add_patch(Ellipse((55, y), 6.4, 5.0, ec=C_OUT, fc=FILL_OUT, lw=0.9, zorder=3))
    ax.text(55, y, lab, ha="center", va="center", fontsize=8, zorder=4)
for y in (53.9, 36.9):
    vdots(55, y, INK2)
for ry in rows:
    for _, oy in outs:
        ax.plot([41.9, 51.8], [ry, oy], color=LINE, lw=0.35, zorder=1)
ax.text(55, 63, "Outputs", ha="center", fontsize=7.5, weight="bold")
ax.text(59.2, 53.7, "species", ha="left", va="center", fontsize=6.3, color=INK2, rotation=90)
ax.text(59.2, 36.8, "minerals", ha="left", va="center", fontsize=6.3, color=INK2, rotation=90)

# ---------------------------------------------------------------- loss terms
box(66, 30, 32.5, 33, C_LOSS, FILL_LOSS)
ax.text(82.25, 64.6, "Loss terms (Eqs. 14–17)", ha="center", fontsize=7.5, weight="bold")
terms = [("$\\mathcal{L}_{\\mathrm{pde}}$", "transport equations"),
         ("$\\mathcal{L}_{\\mathrm{bc}}$", "boundary conditions"),
         ("$\\mathcal{L}_{\\mathrm{ic}}$", "initial conditions"),
         ("$\\mathcal{L}_{\\mathrm{mineral}}$", "mineral rate law")]
for k, (sym, txt) in enumerate(terms):
    y = 57.5 - 7.6 * k
    ax.text(68, y, sym, ha="left", va="center", fontsize=8.5)
    ax.text(78.5, y, txt, ha="left", va="center", fontsize=6.8)
arrow((59.5, 45.5), (65.6, 45.5), color=INK2)
ax.text(62.5, 47.2, "AD", ha="center", fontsize=6.3, color=INK2)

# ---------------------------------------------------------------- total loss and optimizer loop
box(70, 13, 24.5, 9, C_LOSS, "white")
ax.text(82.25, 17.5, "$\\mathcal{L} = \\sum\\, \\lambda_k\\, \\mathcal{L}_k$   (Eq. 12)", ha="center", va="center",
        fontsize=8)
arrow((82.25, 29.6), (82.25, 22.4), color=INK2)
box(43, 13, 20, 9, INK2, "white")
ax.text(53, 17.5, "Adam: update $\\mathbf{W}$, $\\mathbf{B}$", ha="center", va="center", fontsize=7.5)
arrow((69.6, 17.5), (63.4, 17.5), color=INK2)
arrow((47, 22.4), (38, 27.6), color=INK2, cs="arc3,rad=-0.2")
ax.text(53, 10.2, "fixed number of iterations", ha="center", fontsize=6.5, color=INK2)

# ---------------------------------------------------------------- inset: correction PINN
box(1.5, 1.5, 37, 20, C_CORR, FILL_CORR, lw=1.0)
ax.text(3.5, 18.6, "Correction-based PINN (2-D kinetic cases, Eq. 19)", ha="left", va="center", fontsize=6.8, weight="bold")
ax.text(3.5, 13.2, "$C_j \\;=\\;$", ha="left", va="center", fontsize=8.5)
box(10.3, 10.4, 17.4, 5.6, INK2, "white", lw=0.7, r=0.8)
ax.text(19.0, 13.2, "$C_j^{0} + a\\,(C_j^{p} - C_j^{0})$", ha="center", va="center", fontsize=8)
ax.text(28.6, 13.2, "$+$", ha="center", va="center", fontsize=8.5)
box(30.0, 10.4, 6.6, 5.6, C_CORR, "white", lw=0.9, r=0.8)
ax.text(33.3, 13.2, "$\\delta N_j$", ha="center", va="center", fontsize=8.5)
ax.text(19.0, 8.6, "conservative-species solution\nfrom the analytical $a$ (Section 3.4)", ha="center", va="top", fontsize=6.2, color=INK2,
        linespacing=1.1)
ax.text(33.3, 8.6, "network:\nreaction-\ninduced\ncorrection", ha="center", va="top", fontsize=6.2, color=INK2,
        linespacing=1.1)

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "Figure_1.pdf")
fig.savefig(OUT / "Figure_1.png", dpi=600)
print("written", OUT / "Figure_1.pdf")
