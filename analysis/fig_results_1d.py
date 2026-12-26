"""
Manuscript Figures 3-5: 1-D PINNs against CORE2D at the observation nodes x = 2, 4, 7 dm (2026-12-24).

  Figure 3  1-D equilibrium E1-E3 (De Simoni formulation; models in mineralreactions_equ/CaseN/model)
  Figure 4  1-D kinetic Case 1 at Da = 0.1, 1, 10, with CORE2D's equilibrium run as the limit
  Figure 5  1-D kinetic Cases 2 and 3

Models are the ones scored in analysis/results (checkpoints listed in MODELS_1D below; 1-D kinetic
from the acceptance_*_ctp120k reports).  PINN = lines, CORE2D = symbols (every 10 d).
Minerals are dP = moles precipitated per litre (CORE2D OUTmit; negative = dissolution).

Run with the pytorchgpu Python:  python analysis/fig_results_1d.py [--fig 3 4 5]
Output: figures/Figure_N.pdf (vector) and .png (600 dpi).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import cases_equ1d  # noqa: E402
from core2d_io import find_core2d_pair, read_core2d  # noqa: E402
from pinn_adapters import kinetic_1d  # noqa: E402
from pinn_loader import load_sequential_mlp  # noqa: E402

OUT = ROOT / "figures"
K1D, H1D, EQU1D = ROOT / "mineralreaction_kin", ROOT / "mineralreaction_kin" / "harmonized", ROOT / "mineralreactions_equ"
MODELS_1D = {   # name: (case, deck, checkpoint)  -- as scored in analysis/results/acceptance_*_ctp120k.md
    "Da0.1": (1, H1D / "K1_k1e-3", K1D / "models_K1_k1e-3_causal_then_plain_120k" / "model_final.pt"),
    "Da1":   (1, H1D / "K1_k1e-2", K1D / "models_K1_k1e-2_causal_then_plain_120k" / "model_final.pt"),
    "Da10":  (1, H1D / "K1_k1e-1", K1D / "models_K1_k1e-1_w128f16_causal_then_plain_120k" / "model_final.pt"),
    "K2":    (2, H1D / "K2_k1e-3", K1D / "models_K2_k1e-3_causal_then_plain_120k" / "model_final.pt"),
    "K3":    (3, H1D / "K3_k1e-3", K1D / "models_K3_k1e-3_causal_then_plain_120k" / "model_final.pt"),
}
EQ_TWIN_K1 = EQU1D / "Case1" / "core2dv4_mineralEqu_run1"

T_END = 300.0
TT = np.linspace(0.0, T_END, 601)
MARK_EVERY = 10.0                                 # d, CORE2D symbols
NODE_COLORS = ["#257de0", "#f47230", "#00b894"]   # palette slots 1-3 (validated all-pairs)
INK, MUTED = "#191919", "#666666"
LABEL = {"A+": "A$^{+}$", "B-": "B$^{-}$", "B-2": "B$^{2-}$", "C+": "C$^{+}$",
         "AB": "ΔP AB", "A2B": "ΔP A$_2$B", "CB": "ΔP CB", "AB+CB": "ΔP AB + CB"}

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#444444", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "text.color": INK, "legend.frameon": False})


# --------------------------------------------------------------------------- data
class Core:
    """CORE2D observation-node series (species from OUTspt, minerals from OUTmit)."""

    def __init__(self, run_dir):
        spt_p, mit_p = find_core2d_pair(run_dir)
        self.spt, self.mit = read_core2d(spt_p), read_core2d(mit_p)
        pos = self.spt.node_positions()
        self.nodes = sorted(self.spt.nodes, key=lambda n: pos[n])
        self.x = [pos[n] for n in self.nodes]

    def get(self, i, q):
        src = self.spt if q in self.spt.species else self.mit
        parts = q.split("+") if q == "AB+CB" else [q]
        t, v = src.series(self.nodes[i], parts[0])
        for p in parts[1:]:
            t2, v2 = src.series(self.nodes[i], p)
            v = v + np.interp(t, t2, v2)
        keep = t <= T_END + 1e-9
        return t[keep], v[keep]


def thin(t, v, every=MARK_EVERY):
    idx = np.unique([np.abs(t - s).argmin() for s in np.arange(0, t.max() + 1e-9, every)])
    return t[idx], v[idx]


# --------------------------------------------------------------------------- drawing helpers
def panel(ax, core, pinn, q, label, twin=None, show_x=True):
    for i, c in enumerate(NODE_COLORS):
        if twin is not None:
            tw, vw = twin.get(i, q)
            ax.plot(tw, vw, color=c, lw=0.8, ls=(0, (3, 2)), alpha=0.55, zorder=1)
        t, v = thin(*core.get(i, q))
        ax.plot(t, v, "o", ms=3.2, mfc="white", mec=c, mew=0.9, zorder=3)
        ax.plot(TT, pinn[i][q], color=c, lw=1.3, zorder=2)
    ax.set_xlim(0, T_END)
    ax.set_xticks([0, 100, 200, 300])
    if show_x:
        ax.set_xlabel("Time (d)")
    else:
        ax.set_xticklabels([])
    ax.set_title(label, loc="left", fontsize=8, pad=3)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7)


def legend(fig, x_nodes, twin=False, y=0.995):
    h = [Line2D([], [], color=c, lw=1.3, marker="o", ms=3.2, mfc="white", mec=c, mew=0.9,
                label=f"x = {x:g} dm") for c, x in zip(NODE_COLORS, x_nodes)]
    h += [Line2D([], [], color=MUTED, lw=1.3, label="PINN"),
          Line2D([], [], color=MUTED, lw=0, marker="o", ms=3.2, mfc="white", mec=MUTED, label="CORE2D")]
    if twin:
        h.append(Line2D([], [], color=MUTED, lw=0.8, ls=(0, (3, 2)), alpha=0.7, label="CORE2D, equilibrium"))
    fig.legend(handles=h, loc="upper center", ncol=len(h), bbox_to_anchor=(0.5, y), fontsize=7.5,
               handlelength=2.2, columnspacing=1.4)


def save(fig, n):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"Figure_{n}.pdf")
    fig.savefig(OUT / f"Figure_{n}.png", dpi=600)
    plt.close(fig)
    print("written", OUT / f"Figure_{n}.pdf")


def conc_label(ax):
    ax.set_ylabel("Concentration (mol L$^{-1}$)")


def min_label(ax):
    ax.set_ylabel("Mineral, ΔP (mol L$^{-1}$)")


# --------------------------------------------------------------------------- PINN predictions
def kinetic_pred(name, core):
    case, deck, ckpt = MODELS_1D[name]
    predict = kinetic_1d(case, K1D / f"Case{case}_pinn_mineralKin.py", ckpt, deck=deck)
    return [predict(np.full_like(TT, x), np.zeros_like(TT), TT) for x in core.x]


def equ_pred(case, core):
    model = load_sequential_mlp(case.model_path, prefix="net", device="cpu")
    out = []
    P = cases_equ1d.mineral_profile(model, case, core.x, TT, n_steps=1201)
    for i, x in enumerate(core.x):
        u, _ = cases_equ1d.predict_u(model, np.full_like(TT, x), TT, case.x_max, case.t_max)
        sp, _ = case.speciation(u)
        d = {case.species_map[k]: v for k, v in sp.items() if k in case.species_map}
        mlab = list(case.mineral_map)[0]
        d["AB+CB" if "total" in mlab else case.mineral_map[mlab][0]] = P[i]
        out.append(d)
    return out


# --------------------------------------------------------------------------- figures
def figure3():
    reg = cases_equ1d.build_registry()
    fig, axs = plt.subplots(3, 3, figsize=(7.48, 6.4))
    letters = iter("abcdefghi")
    for r, (case, tag) in enumerate(zip(reg, ["E1", "E2", "E3"])):
        core = Core(case.core2d_dir)
        pinn = equ_pred(case, core)
        b = "B-2" if tag == "E2" else "B-"
        mq = "AB+CB" if tag == "E3" else list(case.mineral_map.values())[0][0]
        for c, q in enumerate(["A+", b, mq]):
            ax = axs[r, c]
            panel(ax, core, pinn, q, f"({next(letters)}) {tag}: {LABEL[q]}", show_x=(r == 2))
            (min_label if c == 2 else conc_label)(ax) if c != 1 else None
    legend(fig, core.x)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.07, top=0.925, wspace=0.32, hspace=0.3)
    save(fig, 3)


def figure4():
    twin = Core(EQ_TWIN_K1)
    fig, axs = plt.subplots(2, 3, figsize=(7.48, 4.6), sharey="row")
    letters = iter("abcdef")
    cols = [("Da0.1", "Da = 0.1"), ("Da1", "Da = 1"), ("Da10", "Da = 10")]
    preds = []
    for c, (name, title) in enumerate(cols):
        core = Core(MODELS_1D[name][1])
        pinn = kinetic_pred(name, core)
        preds.append(pinn)
        panel(axs[0, c], core, pinn, "A+", f"({next(letters)}) {title}: {LABEL['A+']}", twin=twin, show_x=False)
    for c, (name, title) in enumerate(cols):
        core = Core(MODELS_1D[name][1])
        panel(axs[1, c], core, preds[c], "AB", f"({next(letters)}) {title}: {LABEL['AB']}", twin=twin)
    conc_label(axs[0, 0]); min_label(axs[1, 0])
    legend(fig, core.x, twin=True)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.1, top=0.875, wspace=0.12, hspace=0.25)
    save(fig, 4)


def figure5():
    fig, axs = plt.subplots(3, 3, figsize=(7.48, 6.4))
    letters = iter("abcdefgh")
    core2, core3 = Core(MODELS_1D["K2"][1]), Core(MODELS_1D["K3"][1])
    p2, p3 = kinetic_pred("K2", core2), kinetic_pred("K3", core3)
    layout = [(core2, p2, "Case 2", q) for q in ("A+", "B-2", "A2B")] + \
             [(core3, p3, "Case 3", q) for q in ("A+", "B-", "C+", "AB", "CB")]
    for k, (core, pinn, tag, q) in enumerate(layout):
        r, c = divmod(k, 3)
        panel(axs[r, c], core, pinn, q, f"({next(letters)}) {tag}: {LABEL[q]}",
              show_x=(r == 2 or (r == 1 and c == 2)))
    for r, c in ((0, 0), (1, 0)):
        conc_label(axs[r, c])
    for r, c in ((0, 2), (2, 0)):
        min_label(axs[r, c])
    axs[2, 2].axis("off")
    legend(fig, core3.x)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.07, top=0.925, wspace=0.32, hspace=0.36)
    save(fig, 5)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig", type=int, nargs="*", default=[3, 4, 5])
    a = ap.parse_args()
    torch.set_num_threads(4)
    for n in a.fig:
        {3: figure3, 4: figure4, 5: figure5}[n]()
