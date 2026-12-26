"""
Figure 2 of the manuscript: schematic of the 1-D and 2-D model domains (2026-12-24).

Geometry, waters and observation nodes are those of the harmonized CORE2D decks
(read with analysis/decks.py):
  1-D  L = 10 dm, V = 0.1 dm/d, D = 0.1 dm2/d, observation nodes x = 2, 4, 7 dm
  2-D  10 x 4 dm, V = 0.1 dm/d, D_L = 0.5, D_T = 0.2 dm2/d, plume nodes 1.4-2.6 dm with
       linear transition to ambient at 1.2 / 2.8 dm, observation nodes (2,2), (4,2), (7,2) dm
The shading in panel (b) is the exact plume-water fraction a(x, y, 300 d) from
2Dcases/kin/exact_transport.py (Section 3.6 of the manuscript).

Output: figures/Figure_2.pdf (vector, for submission)
        and Figure_2.png (600 dpi, for the Word draft).
Run with the pytorchgpu Python (needs torch).
"""
import sys
from pathlib import Path

import numpy as np
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))
from exact_transport import ExactTransport  # noqa: E402

OUT = ROOT / "figures"
L, LY, V, DL, DT = 10.0, 4.0, 0.1, 0.5, 0.2
RAMP = (1.2, 1.4, 2.6, 2.8)
OBS1 = [2.0, 4.0, 7.0]
OBS2 = [(2.0, 2.0), (4.0, 2.0), (7.0, 2.0)]

INK, MUTED, EDGE = "#222222", "#555555", "#333333"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                     "axes.edgecolor": EDGE, "axes.linewidth": 0.8,
                     "xtick.color": INK, "ytick.color": INK, "text.color": INK})

# --------------------------------------------------------------------------- plume fraction at 300 d
et = ExactTransport(V, DL, DT, L, LY, RAMP)
xg = np.linspace(0, L, 251)
yg = np.linspace(0, LY, 161)
X, Y = np.meshgrid(xg, yg)
with torch.no_grad():
    a = et(torch.tensor(X.ravel()[:, None], dtype=torch.float32),
           torch.tensor(Y.ravel()[:, None], dtype=torch.float32),
           torch.full((X.size, 1), 300.0)).numpy().reshape(X.shape)
a = np.clip(a, 0, 1)
a[:, 0] = np.clip((yg - RAMP[0]) / (RAMP[1] - RAMP[0]), 0, 1) * np.clip((RAMP[3] - yg) / (RAMP[3] - RAMP[2]), 0, 1)

fig = plt.figure(figsize=(7.48, 4.7))
gs = fig.add_gridspec(2, 3, width_ratios=[0.13, 1.0, 0.035], height_ratios=[0.5, 1.6],
                      left=0.09, right=0.92, bottom=0.09, top=0.93, wspace=0.05, hspace=0.35)


def arrow(ax, p0, p1, **kw):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=9, lw=1.0,
                                 color=kw.pop("color", INK), clip_on=False, **kw))


def obs(ax, x, y):
    ax.plot(x, y, "o", ms=5.5, mfc="white", mec=INK, mew=1.0, zorder=5, clip_on=False)


# --------------------------------------------------------------------------- (a) 1-D column
ax = fig.add_subplot(gs[0, 1])
H = 0.6
ax.add_patch(Rectangle((0, 0), L, H, fc="#f2f2f2", ec=EDGE, lw=1.0))
ax.text(5.5, H / 2, "initial water at t = 0 (Ω = 1)", ha="center", va="center", color=MUTED, fontsize=7)
for x in OBS1:
    obs(ax, x, H / 2)
    ax.text(x, H + 0.12, f"x = {x:g} dm", ha="center", va="bottom", fontsize=7)
arrow(ax, (-1.35, H / 2), (-0.05, H / 2))
ax.text(-0.7, H + 0.12, "inflow water", ha="center", va="bottom", fontsize=7)
arrow(ax, (L + 0.05, H / 2), (L + 1.0, H / 2))
ax.text(L + 0.55, H + 0.12, "∂C/∂x = 0", ha="center", va="bottom", fontsize=7)
ax.text(L, -0.75, "V = 0.1 dm d$^{-1}$,  D = 0.1 dm$^2$ d$^{-1}$", ha="right", va="top", fontsize=7)
ax.set_xlim(0, L); ax.set_ylim(0, H); ax.set_aspect("equal")
ax.set_xticks(range(0, 11, 2)); ax.set_yticks([])
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_bounds(0, L)
ax.set_xlabel("x (dm)", labelpad=1)
ax.text(-1.4, H + 0.75, "(a) 1-D column", fontsize=9, fontweight="bold", va="bottom")

# --------------------------------------------------------------------------- (b) 2-D domain
axi = fig.add_subplot(gs[1, 0])                        # inlet profile f(y)
ax2 = fig.add_subplot(gs[1, 1], sharey=axi)
cax = fig.add_subplot(gs[1, 2])

levels = np.linspace(0, 1, 11)
cf = ax2.contourf(X, Y, a, levels=levels, cmap="Blues", vmin=0, vmax=1.15)
cs = ax2.contour(X, Y, a, levels=[0.1, 0.5, 0.9], colors=[MUTED], linewidths=0.6)
ax2.clabel(cs, fmt=lambda v: f"{v:g}", fontsize=6.5, inline_spacing=2)
for x, y in OBS2:
    obs(ax2, x, y)
    ax2.text(x, y + 0.22, f"({x:g}, {y:g})", ha="center", va="bottom", fontsize=7)
ax2.text(L / 2, LY - 0.12, "no flux", ha="center", va="top", color=MUTED, fontsize=7)
ax2.text(L / 2, 0.12, "no flux", ha="center", va="bottom", color=MUTED, fontsize=7)
ax2.text(L - 0.12, 0.55, "∂C/∂x = 0", ha="right", va="center", color=MUTED, fontsize=7)
arrow(ax2, (1.0, 0.7), (3.2, 0.7))
ax2.text(3.35, 0.7, "V = 0.1 dm d$^{-1}$;  $D_L$ = 0.5,  $D_T$ = 0.2 dm$^2$ d$^{-1}$",
         ha="left", va="center", fontsize=7)
ax2.set_xlim(0, L); ax2.set_ylim(0, LY)
ax2.set_aspect("equal")
ax2.set_xticks(range(0, 11, 2))
ax2.set_xlabel("x (dm)", labelpad=1)
plt.setp(ax2.get_yticklabels(), visible=False)
ax2.tick_params(axis="y", length=0)

yy = np.linspace(0, LY, 801)
f = np.clip((yy - RAMP[0]) / (RAMP[1] - RAMP[0]), 0, 1) * np.clip((RAMP[3] - yy) / (RAMP[3] - RAMP[2]), 0, 1)
axi.fill_betweenx(yy, 0, f, color=plt.cm.Blues(0.75), lw=0)
axi.plot(f, yy, color=INK, lw=1.0)
for yv in RAMP:
    axi.axhline(yv, color=MUTED, lw=0.5, ls=(0, (2, 2)))
axi.set_xlim(1.15, 0)                                   # profile points into the domain
axi.set_xticks([0, 1]); axi.set_xticklabels(["0", "1"])
axi.set_yticks([0, 1.2, 1.4, 2.6, 2.8, 4])
axi.set_yticklabels(["0", "1.2", "1.4", "2.6", "2.8", "4"], fontsize=6.5)
axi.set_ylabel("y (dm)", labelpad=1)
axi.set_xlabel("inlet\nfraction", labelpad=1, fontsize=7)
for s in ("left", "top"):
    axi.spines[s].set_visible(False)
axi.tick_params(axis="y", length=2, pad=1)
axi.text(0.5, 2.0, "plume\nwater", ha="center", va="center", color="white", fontsize=7, fontweight="bold")
for yv in (0.6, 3.4):
    axi.text(0.55, yv, "ambient\nwater", ha="center", va="center", fontsize=6.5, color=INK)
axi.text(1.15, 4.25, "(b) 2-D domain", fontsize=9, fontweight="bold", va="bottom", transform=axi.transData)

cb = fig.colorbar(cf, cax=cax, ticks=[0, 0.5, 1])
cb.set_label("plume-water fraction a at t = 300 d", fontsize=7)
cb.outline.set_linewidth(0.6)
cax.tick_params(labelsize=7)
pos = ax2.get_position(); cpos = cax.get_position()   # align colorbar with the equal-aspect panel

fig.canvas.draw()
pos = ax2.get_position()
cax.set_position([cpos.x0, pos.y0, cpos.width, pos.height])
ipos = axi.get_position()
axi.set_position([ipos.x0, pos.y0, ipos.width, pos.height])

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "Figure_2.pdf")
fig.savefig(OUT / "Figure_2.png", dpi=600)
print("written", OUT / "Figure_2.pdf")
