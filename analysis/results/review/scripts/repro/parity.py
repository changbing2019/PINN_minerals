"""Task 5: parity plots PINN vs CORE2D for the five 2-D kinetic paper models and the 2-D equilibrium E1 PINN.

All snapshot nodes with t > 0; mineral panels exclude the x = 0 (Dirichlet inflow) nodes.
R2 = 1 - SS_res/SS_tot about the 1:1 line (CORE2D as reference); slope = OLS slope of PINN on CORE2D.
Output: parity_2d.png (300 dpi), parity_2d.pdf, parity_2d_stats.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402
from acceptance import Reference  # noqa: E402

torch.set_num_threads(8)
PANELS = [  # (model, label, mineral)
    ("K1-2D-Da0.1", "Case 1, Da = 0.1", "AB"),
    ("K1-2D-Da1", "Case 1, Da = 1", "AB"),
    ("K1-2D-Da10", "Case 1, Da = 10", "AB"),
    ("K2-2D", "Case 2", "A2B"),
    ("K3-2D", "Case 3", "CB"),
    ("E1-2D", "Equilibrium E1", "AB"),
]
SOL = {"K1": ["A+", "B-"], "K2": ["A+", "B-2"], "K3": ["A+", "B-", "C+"], "E1": ["A+", "B-"]}


def stats(ref, pred):
    ss_res = np.sum((pred - ref) ** 2)
    ss_tot = np.sum((ref - ref.mean()) ** 2)
    slope, icpt = np.polyfit(ref, pred, 1)
    return dict(R2=1 - ss_res / ss_tot, slope=slope, intercept=icpt, r2_pearson=np.corrcoef(ref, pred)[0, 1] ** 2,
                n=len(ref), nrmse=np.sqrt(np.mean((pred - ref) ** 2)) / (ref.max() - ref.min()))


data = {}
CACHE = HERE / "parity_2d_data.npz"
if CACHE.exists():
    z = np.load(CACHE)
    for k in z.files:
        nm, q, w = k.split("|")
        data.setdefault(nm, {}).setdefault(q, [None, None])[int(w)] = z[k]
for name, label, mineral in ([] if data else PANELS):
    if name == "E1-2D":
        import equ2d_exact_reference as E  # sets float64 default; load_pinn returns a float32 model
        script, ckpt, run, solutes = E.PINN_CASES["E1-2D"]
        g, model = E.load_pinn(script, ckpt)
        torch.set_default_dtype(torch.float32)
        torch.set_num_threads(8)
        chem = E.Chemistry(g["compute_species"], solutes, E.CHEM["E1-2D"][1])
        DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
        ref = Reference.load(run, solutes, [mineral], Tmax)
        f = ref.fields
        xs, ys = np.sort(f.x.unique()), np.sort(f.y.unique())
        tg = E.time_grid(Tmax)
        M = E.MineralTable(xs, ys, tg, E.pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT))
        pred = E.make_predict(lambda x, y, t: E.pinn_a(model, Tmax, x, y, t), chem, mineral, M, None)
    else:
        n = C.load_kinetic(name)
        ref = Reference.load(n.run, SOL[name[:2]], [mineral] if name != "K3-2D" else ["AB", "CB"])
        f = ref.fields
        pred = lambda x, y, t, n=n: C.predict_kinetic(n, x, y, t)
    f = f[f.time > 1e-9].reset_index(drop=True)
    p = pred(f.x.to_numpy(float), f.y.to_numpy(float), f.time.to_numpy(float))
    inner = ~np.isclose(f.x.to_numpy(float), f.x.min())
    data[name] = {"A+": (f["A+"].to_numpy(float), np.asarray(p["A+"], float)),
                  mineral: (f[mineral].to_numpy(float)[inner], np.asarray(p[mineral], float)[inner])}
    print(name, "done", flush=True)

if not CACHE.exists():
    np.savez(CACHE, **{f"{n}|{q}|{w}": v[w] for n, d in data.items() for q, v in d.items() for w in (0, 1)})
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "pdf.fonttype": 42, "ps.fonttype": 42})
fig, axes = plt.subplots(3, 4, figsize=(7.48, 5.9), constrained_layout=True)
rows = []
letters = "abcdefghijkl"
k = 0
for i, (name, label, mineral) in enumerate(PANELS):
    for q in ("A+", mineral):
        ax = axes.flat[k]
        ref, pr = data[name][q]
        s = stats(ref, pr)
        rows.append(dict(model=name, quantity=q if q == "A+" else f"dM {q}", **s))
        lo, hi = min(ref.min(), pr.min()), max(ref.max(), pr.max())
        pad = 0.04 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        ax.plot([lo, hi], [lo, hi], color="#0b0b0b", lw=0.7, zorder=3)
        ax.scatter(ref, pr, s=1.0, color="#257de0", alpha=0.25, linewidths=0, rasterized=True, zorder=2)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
        ax.ticklabel_format(axis="both", style="plain", useOffset=False)
        ax.locator_params(nbins=4)
        qlab = r"A$^+$" if q == "A+" else rf"$\Delta${q}"
        unit = "(mol L$^{-1}$)" if q == "A+" else "(mol L$^{-1}$)"
        ax.set_xlabel(f"CORE2D {qlab} {unit}")
        ax.set_ylabel(f"PINN {qlab} {unit}")
        ax.set_title(f"({letters[k]}) {label}", loc="left", fontsize=8)
        ax.text(0.04, 0.96, f"$R^2$ = {s['R2']:.3f}\nslope = {s['slope']:.3f}", transform=ax.transAxes,
                va="top", ha="left", fontsize=7)
        k += 1
fig.savefig(HERE / "parity_2d.png", dpi=300)
fig.savefig(HERE / "parity_2d.pdf", dpi=300)
st = pd.DataFrame(rows)
st.to_csv(HERE / "parity_2d_stats.csv", index=False)
pd.set_option("display.width", 200)
print(st.to_string(index=False))
