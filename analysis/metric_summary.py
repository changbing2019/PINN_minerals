"""Per-case performance metrics (values, no pass/fail) for the manuscript tables and figures.
Reads the scoring files in results/ and writes results/metric_summary.csv.
Domain-wide relative L2 errors come from results/pinn_outputs_domain.csv (collect_pinn_outputs.py).
Columns: largest node NRMSE of solutes and minerals (%), lowest node NSE, largest |t50 error| (%),
error of the domain integral of dP per mineral (%), lowest dP sign agreement (%), largest error ratio rho."""
from pathlib import Path
import re
import numpy as np, pandas as pd
RES = Path(__file__).resolve().parent / "results"
MIN = {"AB", "A2B", "CB", "AB+CB"}
K2D = ["K1-2D-Da0.1", "K1-2D-Da1", "K1-2D-Da10", "K2-2D", "K3-2D"]

def load(n):
    d = pd.read_csv(RES / n); d["threshold"] = d.threshold.astype(float); return d

def summarize(g):
    def v(check, mineral=None):
        r = g[g.check == check]
        if mineral is True: r = r[r.quantity.isin(MIN)]
        if mineral is False: r = r[~r.quantity.isin(MIN) & (r.quantity != "C")]
        return r.value.to_numpy(float)
    f = lambda a, fn: float(fn(a)) if a.size and np.isfinite(a).any() else np.nan
    im = g[g.check == "∫ΔM relative error"]
    signed = []
    for note, q in zip(im.note, im.quantity):     # "∫ΔM CORE2D a, PINN b" -> signed error (PINN - CORE2D)/|CORE2D|
        a, b = [float(v) for v in re.findall(r"CORE2D (\S+), PINN (\S+)", note)[0]]
        signed.append(f"{q}:{100 * (b - a) / abs(a):+.1f}")
    return dict(
        nrmse_sol=100 * f(v("node NRMSE", False), np.nanmax),
        nrmse_min=100 * f(v("node NRMSE", True), np.nanmax),
        nse_min=f(v("node NSE"), np.nanmin),
        t50_max=100 * f(np.abs(v("t50 relative error")), np.nanmax),
        intdp=";".join(f"{q}:{100*x:.2f}" for q, x in zip(im.quantity, im.value)),
        intdp_signed=";".join(signed),
        intdp_absmax=100 * f(np.abs(im.value.to_numpy(float)), np.nanmax),
        sign_min=100 * f(v("ΔM sign agreement"), np.nanmin),
        rho_max=f(v("PINN RMSE / kinetic signal"), np.nanmax),
    )

def main():
    rows = []
    src = [("acceptance_equ1d.csv", "equilibrium PINN"), ("acceptance_kinetic.csv", None),
           ("acceptance_equ2d_mineral_centre.csv", "equilibrium PINN")]
    for fn, form in src:
        for c, g in load(fn).groupby("case", sort=False):
            fm = form or ("kinetic PINN" if "1D" in c else "correction PINN")
            rows.append(dict(case=c, pinn=fm, **summarize(g)))
    for c in K2D:
        rows.append(dict(case=c, pinn="direct PINN", **summarize(load(f"acceptance_{c}_lt1r025_ctp120k.csv"))))
    for c, g in load("equ2d_exact_reference_centre.csv").groupby("case", sort=False):
        rows.append(dict(case=c.replace(" exact", ""), pinn="semi-analytical", **summarize(g)))
    rows.append(dict(case="K1-2D-Da0.1", pinn="conservative control",
                     **summarize(load("acceptance_K1-2D-Da0.1_noreaction.csv"))))
    d = pd.DataFrame(rows)
    dom = pd.read_csv(RES / "pinn_outputs_domain.csv")            # collect_pinn_outputs.py
    dom = dom[dom.quantity != "C"]
    l2 = lambda c, m, kind: dom[(dom.case == c) & (dom.model == m) & (dom.kind == kind)].rel_l2
    d["rel_l2_sol"] = [100 * l2(c, m, "solute").max() for c, m in zip(d.case, d.pinn)]
    d["rel_l2_min"] = [";".join(f"{q}:{100 * v:.1f}" for q, v in dom[(dom.case == c) & (dom.model == m) &
                       (dom.kind == "mineral")][["quantity", "rel_l2"]].itertuples(index=False))
                       for c, m in zip(d.case, d.pinn)]
    d.to_csv(RES / "metric_summary.csv", index=False)
    return d

if __name__ == "__main__":
    pd.set_option("display.width", 250); print(main().round(3).to_string())


# --------------------------------------------------------------------------- manuscript Tables 4 and 5
GROUPS = [("1-D equilibrium PINNs", "equilibrium PINN", ["E1-1D", "E2-1D", "E3-1D"]),
          ("1-D kinetic PINNs", "kinetic PINN", ["K1-1D-Da0.1", "K1-1D-Da1", "K1-1D-Da10", "K2-1D", "K3-1D"]),
          ("2-D equilibrium PINN", "equilibrium PINN", ["E1-2D", "E2-2D", "E3-2D"]),
          ("Semi-analytical solution (2-D equilibrium)", "semi-analytical", ["E1-2D", "E2-2D", "E3-2D"]),
          ("2-D correction PINNs", "correction PINN", ["K1-2D-Da0.1", "K1-2D-Da1", "K1-2D-Da10", "K2-2D", "K3-2D"]),
          ("2-D direct PINNs", "direct PINN", ["K1-2D-Da0.1", "K1-2D-Da1", "K1-2D-Da10", "K2-2D", "K3-2D"]),
          ("Conservative control", "conservative control", ["K1-2D-Da0.1"])]
ROWLAB = {"E1-1D": "E1", "E2-1D": "E2", "E3-1D": "E3^{b}", "E1-2D": "E1", "E2-2D": "E2", "E3-2D": "E3",
          "K1-1D-Da0.1": "Case 1, Da = 0.1", "K1-1D-Da1": "Case 1, Da = 1", "K1-1D-Da10": "Case 1, Da = 10",
          "K2-1D": "Case 2", "K3-1D": "Case 3^{a}", "K1-2D-Da0.1": "Case 1, Da = 0.1", "K1-2D-Da1": "Case 1, Da = 1",
          "K1-2D-Da10": "Case 1, Da = 10", "K2-2D": "Case 2", "K3-2D": "Case 3^{a}"}
SRC = {"equilibrium PINN": {"1D": "acceptance_equ1d.csv", "2D": "acceptance_equ2d_mineral_centre.csv"},
       "kinetic PINN": "acceptance_kinetic.csv", "correction PINN": "acceptance_kinetic.csv",
       "semi-analytical": "equ2d_exact_reference_centre.csv",
       "conservative control": "acceptance_K1-2D-Da0.1_noreaction.csv"}


def pct(v):
    if not np.isfinite(v):
        return "–"
    v = 100 * v
    return "< 0.01" if v < 0.005 else (f"{v:.2f}" if v < 1 else f"{v:.1f}")


def scores(model, case):
    if model == "direct PINN":
        g = load(f"acceptance_{case}_lt1r025_ctp120k.csv")
    else:
        s = SRC[model]
        s = s["1D" if "1D" in case else "2D"] if isinstance(s, dict) else s
        g = load(s)
        g = g[g.case.str.replace(" exact", "") == case]
    return g


def tables():
    dom = pd.read_csv(RES / "pinn_outputs_domain.csv")
    t4, t5 = [], []
    for head, model, cases in GROUPS:
        t4.append([head]); t5.append([head])
        for c in cases:
            g = scores(model, c)
            mins = [q for q in g.quantity.unique() if q in MIN]
            sol = [q for q in g.quantity.unique() if q not in MIN and q != "C"]
            v = lambda check, qs: g[(g.check == check) & g.quantity.isin(qs)].value.to_numpy(float)
            mx = lambda a: np.nanmax(a) if a.size else np.nan
            mn = lambda a: np.nanmin(a) if a.size else np.nan
            f3 = lambda x: "–" if not np.isfinite(x) else f"{x:.3f}".replace("-", "−")
            t4.append([ROWLAB[c], pct(mx(v("node NRMSE", sol))), " / ".join(pct(mx(v("node NRMSE", [q]))) for q in mins),
                       f3(mn(v("node NSE", sol))), " / ".join(f3(mn(v("node NSE", [q]))) for q in mins),
                       pct(mx(np.abs(v("t50 relative error", sol))))])
            dm = dom[(dom.case == c) & (dom.model == model)]
            l2s = dm[(dm.kind == "solute") & (dm.quantity != "C")].rel_l2.max()
            l2m = " / ".join(pct(dm[dm.quantity == q].rel_l2.iloc[0]) for q in mins)
            ints = []
            for q in mins:
                r = g[(g.check == "∫ΔM relative error") & (g.quantity == q)].iloc[0]
                a, b = [float(x) for x in re.findall(r"CORE2D (\S+), PINN (\S+)", r.note)[0]]
                ints.append(("+" if b > a else "−") + pct(r.value))
            sg = v("ΔM sign agreement", mins)
            rho = mx(v("PINN RMSE / kinetic signal", sol))
            t5.append([ROWLAB[c], pct(l2s), l2m, " / ".join(ints), f"{100 * mn(sg):.1f}" if sg.size else "–",
                       "–" if not np.isfinite(rho) else f"{rho:.2f}"])
    import json
    json.dump({"t4": t4, "t5": t5}, open(RES / "metric_tables.json", "w", encoding="utf-8"), ensure_ascii=False, indent=0)
    for t in (t4, t5):
        for r in t:
            print(" | ".join(r))
        print()


if __name__ == "__main__":
    tables()
