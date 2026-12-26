"""
Traceability of manuscript numbers that have no saved source file (2026-12-26).

Every number in Sections 5.1-5.5, the Figure 6 and 8 captions and the Figure S1 caption that is not
already a row of an analysis/results/acceptance_*.csv report is recomputed here from the trained
checkpoints and the CORE2D runs, with the project's own scoring code (acceptance.py, cases_equ1d.py,
run_acceptance_equ1d.py, pinn_adapters.py, fig_results_1d.py, fig78_kin2d.py, equ2d_exact_reference.py)
and, for Table 5, from analysis/results/review/timing_sources.csv.  Nothing is trained.

One function per statement; each docstring quotes the statement (manuscript_updated_v39.docx).
A stated value "agrees" when the recomputed value rounds to it at the precision it is written with
(for a bound such as "within 6 %": the recomputed value, rounded that way, does not exceed it).

    python analysis/trace_numbers.py
    ->  analysis/results/trace_numbers.csv, analysis/results/trace_numbers.md

Run with the pytorchgpu environment (torch, scipy, pandas); about one minute on a CPU.
"""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "analysis"
sys.path.insert(0, str(HERE))

import acceptance  # noqa: E402
from acceptance import Reference, _rmse  # noqa: E402
import cases_equ1d  # noqa: E402
import run_acceptance_equ1d as ra1  # noqa: E402  (also lets Reference.load read the pseudo-mineral "AB+CB")
from pinn_loader import load_sequential_mlp  # noqa: E402
from pinn_adapters import kinetic_1d  # noqa: E402
import fig_results_1d as f1d  # noqa: E402
import fig78_kin2d as f78  # noqa: E402
import equ2d_exact_reference as E  # noqa: E402  (sets torch's default dtype to float64)

OUT = HERE / "results"
T_END = 300.0
EQU2D_RUN2 = ROOT / "2Dcases" / "Equ" / "case1" / "model_inletbc300_s1_120k" / "pinn_desimoni_v4_final.pth"
TIMING = HERE / "results" / "review" / "timing_sources.csv"

ROWS: list[dict] = []
_CACHE: dict = {}


# --------------------------------------------------------------------------- helpers
def rel(p):
    return Path(p).resolve().relative_to(ROOT).as_posix()


def decimals(s: str) -> int:
    s = s.strip().replace("−", "-")
    return len(s.split(".")[1]) if "." in s else 0


def rounds_to(value: float, stated: str) -> bool:
    """value, rounded at the precision of the string `stated`, equals stated."""
    d = decimals(stated)
    return abs(value - float(stated.replace("−", "-"))) <= 0.5 * 10 ** -d + 1e-12


def at_most(value: float, stated: str) -> bool:
    """value, rounded at the precision of `stated`, does not exceed it."""
    d = decimals(stated)
    return round(value, d) <= float(stated.replace("−", "-")) + 1e-12


def add(id_, loc, quote, stated, recomputed, source, ok):
    ROWS.append({"id": id_, "manuscript location": loc, "statement": quote, "stated value": stated,
                 "recomputed value": recomputed, "source files / method": source,
                 "agrees": "yes" if ok else "no"})
    print(f"{id_:8s} {'ok ' if ok else 'NO '} stated {stated} | recomputed {recomputed}", flush=True)


def f32():
    torch.set_default_dtype(torch.float32)


def at_time(df, t):
    return df[np.isclose(df.time.to_numpy(float), t)]


# --------------------------------------------------------------------------- shared data
def equ1d():
    """The three 1-D equilibrium cases: (tag, case, CORE2D reference, predict, mineral column)."""
    if "equ1d" not in _CACHE:
        f32()
        out = []
        for case, tag in zip(cases_equ1d.build_registry(), ("E1", "E2", "E3")):
            model = load_sequential_mlp(case.model_path, prefix="net", device="cpu")
            predict, mineral = ra1.make_predict(case, model)
            ref = Reference.load(case.core2d_dir, list(case.species_map.values()), [mineral], T_END)
            out.append((tag, case, ref, predict, mineral))
        _CACHE["equ1d"] = out
    return _CACHE["equ1d"]


def kin1d(name):
    """CORE2D node series and PINN at the nodes, 1-D kinetic model `name` of MODELS_1D, at t = 300 d."""
    key = ("kin1d", name)
    if key not in _CACHE:
        f32()
        case, deck, ckpt = f1d.MODELS_1D[name]
        predict = kinetic_1d(case, f1d.K1D / f"Case{case}_pinn_mineralKin.py", ckpt, deck=deck)
        sol, mins = {1: (["A+", "B-"], ["AB"]), 2: (["A+", "B-2"], ["A2B"]),
                     3: (["A+", "B-", "C+"], ["AB", "CB"])}[case]
        ref = Reference.load(deck, sol, mins, T_END)
        last = at_time(ref.series, T_END).sort_values("x")
        p = predict(last.x.to_numpy(float), last.y.to_numpy(float), last.time.to_numpy(float))
        _CACHE[key] = (last.reset_index(drop=True), {k: np.asarray(v, float) for k, v in p.items()}, ckpt, deck)
    return _CACHE[key]


def kin2d(name):
    """fig78_kin2d.load(name): CORE2D fields and the PINNs with and without the exact-transport baseline."""
    key = ("kin2d", name)
    if key not in _CACHE:
        f32()
        _CACHE[key] = f78.load(name)
    return _CACHE[key]


def equ2d():
    """E1 (2-D) dP at the 61 snapshot times on CORE2D's 51 x 21 nodes: CORE2D, reference, PINN run 1 and run 2,
    computed exactly as in fig6_equ2d.compute (MineralTable on the CORE2D nodes; inflow nodes set to 0)."""
    if "equ2d" not in _CACHE:
        script, ckpt1, run, solutes = E.PINN_CASES["E1-2D"]
        mineral, ridx, _ = E.CHEM["E1-2D"]
        ref = Reference.load(run, solutes, [mineral], T_END)
        f = ref.fields
        xs, ys, times = np.sort(f.x.unique()), np.sort(f.y.unique()), np.sort(f.time.unique())
        core = np.zeros((len(times), len(xs), len(ys)))
        core[np.searchsorted(times, f.time), np.searchsorted(xs, f.x), np.searchsorted(ys, f.y)] = f[mineral]
        core[:, 0, :] = 0.0
        X, Y = np.meshgrid(xs, ys, indexing="ij")

        def on_nodes(tab):
            return np.stack([tab(X.ravel(), Y.ravel(), np.full(X.size, t)).reshape(X.shape) for t in times])

        out = dict(xs=xs, ys=ys, times=times, core=core, run=run, ckpt1=ckpt1)
        g = None
        for key, ck in (("pinn", ckpt1), ("pinn2", EQU2D_RUN2)):
            g, model = E.load_pinn(script, ck)
            chem = E.Chemistry(g["compute_species"], solutes, ridx)
            DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
            tg = E.time_grid(Tmax)
            out[key] = on_nodes(E.MineralTable(xs, ys, tg, E.pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT)))
        et = E.build_exact(g)
        out["exact"] = on_nodes(E.MineralTable(xs, ys, tg, E.exact_mineral(et, chem, xs, ys, tg, DL, DT)))
        _CACHE["equ2d"] = out
    return _CACHE["equ2d"]


def strip_integral(M, xs, ys, x0, x1):
    """Trapezoid in y, then in x, over the nodes with x0 <= x <= x1 (M: (nx, ny))."""
    m = (xs >= x0 - 1e-9) & (xs <= x1 + 1e-9)
    return float(np.trapz(np.trapz(M[m], ys, axis=1), xs[m]))


SRC_EQU2D = ("2Dcases/Equ/case1/CORE2D (OUTmix); checkpoints 2Dcases/Equ/case1/model/pinn_desimoni_v4_final.pth "
             "(run 1) and model_inletbc300_s1_120k (run 2); equ2d_exact_reference: MineralTable on CORE2D nodes, "
             "trapezoid in y then x")


# =========================================================================== Section 5.1
def s51_mineral_at_nodes():
    """5.1: "the precipitated mineral at 300 d is within 6 % of CORE2D at every node except x = 7 dm in E2 (8 %)"."""
    errs = []
    for tag, case, ref, predict, mineral in equ1d():
        last = at_time(ref.series, T_END).sort_values("x")
        p = predict(last.x.to_numpy(float), last.y.to_numpy(float), last.time.to_numpy(float))[mineral]
        for x, c, q in zip(last.x, last[mineral], p):
            errs.append((tag, float(x), abs(q - c) / abs(c), float(c), float(q)))
    others = [e for e in errs if not (e[0] == "E2" and np.isclose(e[1], 7.0))]
    e2x7 = [e for e in errs if e[0] == "E2" and np.isclose(e[1], 7.0)][0]
    worst = max(others, key=lambda e: e[2])
    detail = "; ".join(f"{t} x={x:g}: {100 * r:.1f} %" for t, x, r, _, _ in errs)
    add("5.1-a", "Sec. 5.1 para 1", "precipitated mineral at 300 d is within 6 % of CORE2D at every node",
        "≤ 6 %", f"max {100 * worst[2]:.1f} % ({worst[0]}, x = {worst[1]:g} dm); all: {detail}",
        "mineralreactions_equ/CaseN (OUTmit at 300 d) vs PINN (run_acceptance_equ1d.make_predict, De Simoni "
        "rate integrated in time); |PINN - CORE2D| / |CORE2D|", at_most(100 * worst[2], "6"))
    add("5.1-b", "Sec. 5.1 para 1", "except x = 7 dm in E2 (8 %)", "8 %",
        f"{100 * e2x7[2]:.1f} % (CORE2D {e2x7[3]:.4g}, PINN {e2x7[4]:.4g} mol/L)", "as 5.1-a",
        rounds_to(100 * e2x7[2], "8"))


def s51_inlet_dissolution():
    """5.1: "at 300 d, ΔP reaches −78 mol L−1 at x = 0.2 dm in E1"."""
    tag, case, ref, predict, mineral = equ1d()[0]
    last = at_time(ref.fields, T_END)
    v = float(last.loc[np.isclose(last.x, 0.2), mineral].iloc[0])
    add("5.1-c", "Sec. 5.1 para 2", "ΔP reaches −78 mol L−1 at x = 0.2 dm in E1", "−78",
        f"{v:.2f} mol/L (CORE2D)", f"{rel(case.core2d_dir)}/OUTmix.out, node x = 0.2 dm, t = 300 d",
        rounds_to(v, "-78"))


def s51_field_nrmse_without_inflow():
    """5.1: "without that node the field NRMSE of every solute is at most 2 %"."""
    vals = []
    for tag, case, ref, predict, mineral in equ1d():
        f = ref.fields
        m = (f.time.to_numpy() > acceptance.T0_TOL) & (f.x.to_numpy() > f.x.min() + 1e-9)
        sub = f[m]
        p = predict(sub.x.to_numpy(float), sub.y.to_numpy(float), sub.time.to_numpy(float))
        for q in case.species_map.values():
            vals.append((tag, q, _rmse(p[q], sub[q].to_numpy()) / ref.field_range(q)))
    worst = max(vals, key=lambda v: v[2])
    detail = "; ".join(f"{t} {q}: {100 * v:.2f} %" for t, q, v in vals)
    add("5.1-d", "Sec. 5.1 para 2", "without that node the field NRMSE of every solute is at most 2 %", "≤ 2 %",
        f"max {100 * worst[2]:.2f} % ({worst[0]} {worst[1]}); {detail}",
        "acceptance field NRMSE (snapshots t > 0, normalised by CORE2D's full field range) without the x = 0 node",
        at_most(100 * worst[2], "2"))


# =========================================================================== Section 5.2
def _nodes(name, q, src="core"):
    last, p, ckpt, deck = kin1d(name)
    v = last[q].to_numpy(float) if src == "core" else p[q]
    return dict(zip(last.x.round(6), v))


def _src1d(name):
    _, _, ckpt, deck = kin1d(name)
    return f"{rel(deck)} (OUTspt/OUTmit at 300 d) and {rel(ckpt)}"


def s52_da01_A():
    """5.2: "A+ at 300 d therefore stays close to the inflow concentration (0.31–0.34 mol L−1 against 0.30)"."""
    c, p = _nodes("Da0.1", "A+"), _nodes("Da0.1", "A+", "pinn")
    lo, hi = min(c.values()), max(c.values())
    ok = rounds_to(lo, "0.31") and rounds_to(hi, "0.34")
    add("5.2-a", "Sec. 5.2 para 2 (Fig. 4)", "A+ at 300 d ... (0.31–0.34 mol L−1 against 0.30)", "0.31–0.34",
        f"CORE2D {lo:.3f}–{hi:.3f}; PINN {min(p.values()):.3f}–{max(p.values()):.3f} (x = 2, 4, 7 dm)",
        _src1d("Da0.1"), ok)


def s52_equilibrium_value():
    """5.2: "and far from the equilibrium value (0.43 mol L−1)"."""
    K, a_in, b_in = 0.1, 0.3, 0.1                  # Table 2: K of AB, 1-D inflow water of Case 1
    u = a_in - b_in
    b = (-u + math.sqrt(u * u + 4 * K)) / 2
    eq = u + b
    tw = Reference.load(f1d.EQ_TWIN_K1, ["A+", "B-"], ["AB"], T_END)
    last = at_time(tw.series, T_END)
    add("5.2-b", "Sec. 5.2 para 2 (Fig. 4)", "far from the equilibrium value (0.43 mol L−1)", "0.43",
        f"inflow water equilibrated with AB(s): {eq:.4f}; CORE2D E1 at x = 2, 4, 7 dm, 300 d: "
        + ", ".join(f"{v:.3f}" for v in last.sort_values('x')['A+']),
        f"A·B = K = 0.1 with A − B = 0.2 (Table 2); {rel(f1d.EQ_TWIN_K1)}/OUTspt.out", rounds_to(eq, "0.43"))


def s52_da01_dP():
    """5.2: "the mineral dissolves slowly along the whole column (ΔP from −0.18 to −0.12 mol L−1 at 300 d)"."""
    c, p = _nodes("Da0.1", "AB"), _nodes("Da0.1", "AB", "pinn")
    v = [c[k] for k in sorted(c)]
    ok = rounds_to(v[0], "-0.18") and rounds_to(v[-1], "-0.12")
    add("5.2-c", "Sec. 5.2 para 2 (Fig. 4)", "ΔP from −0.18 to −0.12 mol L−1 at 300 d (Da = 0.1)", "−0.18 to −0.12",
        "CORE2D " + ", ".join(f"{a:.4f}" for a in v) + "; PINN " + ", ".join(f"{p[k]:.4f}" for k in sorted(p))
        + " (x = 2, 4, 7 dm)", _src1d("Da0.1"), ok)


def s52_da1_dP():
    """5.2: "At Da = 1 ... ΔP = −1.0 mol L−1 at x = 2 dm against −0.11 at 7 dm"."""
    c, p = _nodes("Da1", "AB"), _nodes("Da1", "AB", "pinn")
    add("5.2-d", "Sec. 5.2 para 2 (Fig. 4)", "ΔP = −1.0 mol L−1 at x = 2 dm (Da = 1)", "−1.0",
        f"CORE2D {c[2.0]:.3f}; PINN {p[2.0]:.3f}", _src1d("Da1"), rounds_to(c[2.0], "-1.0"))
    add("5.2-e", "Sec. 5.2 para 2 (Fig. 4)", "against −0.11 at 7 dm (Da = 1)", "−0.11",
        f"CORE2D {c[7.0]:.3f}; PINN {p[7.0]:.3f}", _src1d("Da1"), rounds_to(c[7.0], "-0.11"))


def s52_da10_dP():
    """5.2: "dissolution is confined to the inlet region (−0.42 mol L−1 at x = 2 dm and less than 0.01 in
    magnitude at 4 and 7 dm)"."""
    c, p = _nodes("Da10", "AB"), _nodes("Da10", "AB", "pinn")
    add("5.2-f", "Sec. 5.2 para 2 (Fig. 4)", "−0.42 mol L−1 at x = 2 dm (Da = 10)", "−0.42",
        f"CORE2D {c[2.0]:.3f}; PINN {p[2.0]:.3f}", _src1d("Da10"), rounds_to(c[2.0], "-0.42"))
    mx = max(abs(c[4.0]), abs(c[7.0]))
    add("5.2-g", "Sec. 5.2 para 2 (Fig. 4)", "less than 0.01 in magnitude at 4 and 7 dm (Da = 10)", "< 0.01",
        f"CORE2D {c[4.0]:.2e}, {c[7.0]:.2e}; PINN {p[4.0]:.2e}, {p[7.0]:.2e}", _src1d("Da10"), mx < 0.01)


def s52_case2():
    """5.2: "In Case 2, A2B(s) dissolves along the column (ΔP at 300 d from −0.18 mol L−1 at x = 2 dm to −0.06 at
    7 dm)"."""
    c, p = _nodes("K2", "A2B"), _nodes("K2", "A2B", "pinn")
    ok = rounds_to(c[2.0], "-0.18") and rounds_to(c[7.0], "-0.06")
    add("5.2-h", "Sec. 5.2 para 3 (Fig. 5)", "ΔP at 300 d from −0.18 at x = 2 dm to −0.06 at 7 dm (Case 2)",
        "−0.18 / −0.06", "CORE2D " + ", ".join(f"{c[k]:.3f}" for k in sorted(c)) + "; PINN "
        + ", ".join(f"{p[k]:.3f}" for k in sorted(p)) + " (x = 2, 4, 7 dm)", _src1d("K2"), ok)


def s52_case3():
    """5.2: "AB(s) dissolves (ΔP from −0.26 to −0.24 mol L−1), while C+ ... precipitates with B− as CB(s), most
    strongly near the inlet (1.12 mol L−1 at x = 2 dm)"."""
    c, p = _nodes("K3", "AB"), _nodes("K3", "AB", "pinn")
    v = [c[k] for k in sorted(c)]
    ok = rounds_to(min(v), "-0.26") and rounds_to(max(v), "-0.24")
    add("5.2-i", "Sec. 5.2 para 3 (Fig. 5)", "AB(s) dissolves (ΔP from −0.26 to −0.24 mol L−1) (Case 3)",
        "−0.26 / −0.24", "CORE2D " + ", ".join(f"{a:.3f}" for a in v) + "; PINN "
        + ", ".join(f"{p[k]:.3f}" for k in sorted(p)) + " (x = 2, 4, 7 dm)", _src1d("K3"), ok)
    c, p = _nodes("K3", "CB"), _nodes("K3", "CB", "pinn")
    v = [c[k] for k in sorted(c)]
    add("5.2-j", "Sec. 5.2 para 3 (Fig. 5)", "CB(s) ... most strongly near the inlet (1.12 mol L−1 at x = 2 dm)",
        "1.12", f"CORE2D {c[2.0]:.3f} (x = 4, 7 dm: {v[1]:.3f}, {v[2]:.3f}); PINN {p[2.0]:.3f}", _src1d("K3"),
        rounds_to(c[2.0], "1.12") and c[2.0] == max(v))


# =========================================================================== Section 5.3
def s53_fraction_near_inlet():
    """5.3: "About 96 % of the mineral precipitates within 2 dm of the inlet"."""
    d = equ2d()
    xs, ys = d["xs"], d["ys"]
    fr = {k: strip_integral(d[k][-1], xs, ys, 0.2, 2.0) / strip_integral(d[k][-1], xs, ys, 0.2, 10.0)
          for k in ("core", "exact")}
    add("5.3-a", "Sec. 5.3 para 1", "About 96 % of the mineral precipitates within 2 dm of the inlet", "96 %",
        f"CORE2D {100 * fr['core']:.2f} %, reference {100 * fr['exact']:.2f} % (∫ over 0.2–2 dm / ∫ over 0.2–10 dm, "
        "300 d; 'about': within 1 point)", SRC_EQU2D, abs(100 * fr["core"] - 96) <= 1 and abs(100 * fr["exact"] - 96) <= 1)


def s53_peak_x02():
    """5.3: "At x = 0.2 dm the largest nodal ΔP is 34 mol L−1 in CORE2D and 63 mol L−1 in the reference"
    (also the Figure 6 caption)."""
    d = equ2d()
    c, r = d["core"][-1][1].max(), d["exact"][-1][1].max()
    add("5.3-b", "Sec. 5.3 para 1; Fig. 6 caption", "largest nodal ΔP is 34 mol L−1 in CORE2D and 63 in the reference",
        "34 / 63", f"CORE2D {c:.2f}, reference {r:.2f} (x = 0.2 dm, 300 d; also the maxima over all x > 0: "
        f"{d['core'][-1][1:].max():.2f}, {d['exact'][-1][1:].max():.2f})", SRC_EQU2D,
        rounds_to(c, "34") and rounds_to(r, "63"))


def s53_fig6_colour_cap():
    """Figure 6 caption: "the color scale is capped at the 99th percentile (30 mol L−1)"."""
    d = equ2d()
    zx = d["xs"] <= 3.0 + 1e-9
    v = float(np.percentile(np.concatenate([d["core"][-1][zx][1:].ravel(), d["exact"][-1][zx][1:].ravel()]), 99))
    add("5.3-c", "Fig. 6 caption", "color scale is capped at the 99th percentile (30 mol L−1)", "30",
        f"{v:.2f}", "fig6_equ2d.figure: 99th percentile of CORE2D and reference ΔP, 0.2 ≤ x ≤ 3 dm, 300 d",
        rounds_to(v, "30"))


def s53_peak_x04():
    """5.3: "the PINN peak at x = 0.4 dm is 20 mol L−1 against 23.5 in the reference and 24.6 in CORE2D"."""
    d = equ2d()
    p, r, c = (d[k][-1][2].max() for k in ("pinn", "exact", "core"))
    add("5.3-d", "Sec. 5.3 para 3", "PINN peak at x = 0.4 dm is 20 mol L−1 against 23.5 (reference), 24.6 (CORE2D)",
        "20 / 23.5 / 24.6", f"PINN {p:.2f}, reference {r:.2f}, CORE2D {c:.2f}", SRC_EQU2D,
        rounds_to(p, "20") and rounds_to(r, "23.5") and rounds_to(c, "24.6"))


def s53_deficit_near_inlet():
    """5.3: "About 85 % of the deficit relative to the reference lies within 1 dm of the inlet"."""
    d = equ2d()
    D = d["exact"][-1] - d["pinn"][-1]
    xs, ys = d["xs"], d["ys"]
    fr = strip_integral(D, xs, ys, 0.2, 1.0) / strip_integral(D, xs, ys, 0.2, 10.0)
    add("5.3-e", "Sec. 5.3 para 3", "About 85 % of the deficit relative to the reference lies within 1 dm of the inlet",
        "85 %", f"{100 * fr:.1f} % (∫(reference − PINN) over 0.2–1 dm / over 0.2–10 dm, 300 d)", SRC_EQU2D,
        abs(100 * fr - 85) <= 1)


def s53_interval_integrals():
    """5.3: "the PINN gives 13.4 mol L−1 dm2 between x = 0.2 and 0.6 dm, 14 % less than the reference (15.6), and
    8.4 mol L−1 dm2 between 0.6 and 2 dm, 12 % less than the reference (9.6). CORE2D gives 13.4 and 12.2 ...
    the sum over both intervals agrees with the reference (25.6 against 25.2 mol L−1 dm2)"."""
    d = equ2d()
    xs, ys = d["xs"], d["ys"]
    I = {k: (strip_integral(d[k][-1], xs, ys, 0.2, 0.6), strip_integral(d[k][-1], xs, ys, 0.6, 2.0))
         for k in ("pinn", "exact", "core")}
    p, r, c = I["pinn"], I["exact"], I["core"]
    l1, l2 = 100 * (r[0] - p[0]) / r[0], 100 * (r[1] - p[1]) / r[1]
    add("5.3-f", "Sec. 5.3 para 3", "PINN 13.4 (0.2–0.6 dm) and 8.4 (0.6–2 dm) mol L−1 dm2 at 300 d", "13.4 / 8.4",
        f"{p[0]:.3f} / {p[1]:.3f}", SRC_EQU2D, rounds_to(p[0], "13.4") and rounds_to(p[1], "8.4"))
    add("5.3-g", "Sec. 5.3 para 3", "reference 15.6 and 9.6; PINN 14 % and 12 % less", "15.6 / 9.6; 14 % / 12 %",
        f"{r[0]:.2f} / {r[1]:.2f}; {l1:.1f} % / {l2:.1f} %", SRC_EQU2D,
        rounds_to(r[0], "15.6") and rounds_to(r[1], "9.6") and rounds_to(l1, "14") and rounds_to(l2, "12"))
    add("5.3-h", "Sec. 5.3 para 3", "CORE2D gives 13.4 and 12.2 mol L−1 dm2 in the same intervals", "13.4 / 12.2",
        f"{c[0]:.2f} / {c[1]:.2f}", SRC_EQU2D, rounds_to(c[0], "13.4") and rounds_to(c[1], "12.2"))
    add("5.3-i", "Sec. 5.3 para 3", "the sum over both intervals agrees with the reference (25.6 against 25.2)",
        "25.6 / 25.2", f"CORE2D {sum(c):.2f}, reference {sum(r):.2f}", SRC_EQU2D,
        rounds_to(sum(c), "25.6") and rounds_to(sum(r), "25.2"))


def s53_deficit_linear():
    """5.3: "After the first days the mixing zone is nearly steady, and the deficit grows linearly with time
    (Figure 6f)"."""
    d = equ2d()
    xs, ys, t = d["xs"], d["ys"], d["times"]
    dfc = np.array([strip_integral(d["exact"][k] - d["pinn"][k], xs, ys, 0.2, 10.0) for k in range(len(t))])
    m = t >= 10.0
    a, b = np.polyfit(t[m], dfc[m], 1)
    r2 = 1 - np.sum((dfc[m] - (a * t[m] + b)) ** 2) / np.sum((dfc[m] - dfc[m].mean()) ** 2)
    add("5.3-j", "Sec. 5.3 para 3", "the deficit grows linearly with time (Figure 6f)", "linear",
        f"R² of a straight line through ∫(reference − PINN) for 10–300 d = {r2:.4f}; slope {a:.4f} mol L−1 dm2 d−1, "
        f"deficit {dfc[-1]:.2f} at 300 d", SRC_EQU2D, r2 > 0.99)


def s53_second_run_intervals():
    """5.3: "The second training run ... gave the same E1 integrals over the two intervals (13.4 and 8.4 mol L−1
    dm2)"."""
    d = equ2d()
    xs, ys = d["xs"], d["ys"]
    a, b = (strip_integral(d["pinn2"][-1], xs, ys, 0.2, 0.6), strip_integral(d["pinn2"][-1], xs, ys, 0.6, 2.0))
    tot = strip_integral(d["pinn2"][-1], xs, ys, 0.2, 10.0)
    add("5.3-k", "Sec. 5.3 para 3", "second training run gave the same E1 integrals over the two intervals "
        "(13.4 and 8.4 mol L−1 dm2)", "13.4 / 8.4", f"{a:.3f} / {b:.3f} (run 2; total {tot:.2f})",
        SRC_EQU2D + "; checkpoint " + rel(EQU2D_RUN2), rounds_to(a, "13.4") and rounds_to(b, "8.4"))


# =========================================================================== Section 5.4 / Figure 8
def _fig8_row(name, q):
    """Numbers fig78_kin2d.figure8 prints for one row: colour limit, CORE2D max, RMSE with and without baseline."""
    ref, (p_eb, p_pl) = kin2d(name)
    f = ref.fields
    last = f[np.isclose(f.time, f.time.max())]
    xs, ys = np.sort(last.x.unique()), np.sort(last.y.unique())
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    g = last.pivot_table(index="x", columns="y", values=q).reindex(index=xs, columns=ys).to_numpy()
    tt = np.full(X.size, float(last.time.iloc[0]))
    e_eb = p_eb(X.ravel(), Y.ravel(), tt)[q].reshape(X.shape) - g
    e_pl = p_pl(X.ravel(), Y.ravel(), tt)[q].reshape(X.shape) - g
    lim = float(np.percentile(np.abs(np.concatenate([e_eb[1:].ravel(), e_pl[1:].ravel()])), 99.5))
    return dict(lim=lim, gmax=float(g[1:].max()), rmse_eb=float(np.sqrt(np.mean(e_eb[1:] ** 2))),
                rmse_pl=float(np.sqrt(np.mean(e_pl[1:] ** 2))), t=float(last.time.iloc[0]))


def _src2d(name):
    case, deck, *_ = f78.CASES[name]
    script, ck_eb, ck_pl = f78.model_paths(case, deck)
    return f"2Dcases/harmonized/{deck} (OUTmix, 300 d, x > 0); {rel(ck_eb)}; {rel(ck_pl)}"


def s54_rmse_da10():
    """5.4: "at Da = 10 its RMSE of ΔP at 300 d is 0.27 mol L−1, against 0.05 mol L−1 with the baseline"."""
    r = _fig8_row("K1-Da10", "AB")
    add("5.4-a", "Sec. 5.4 para 3", "at Da = 10 its RMSE of ΔP at 300 d is 0.27 mol L−1, against 0.05 with the "
        "baseline", "0.27 / 0.05", f"without baseline {r['rmse_pl']:.3f}, with baseline {r['rmse_eb']:.3f}",
        _src2d("K1-Da10") + "; RMSE over the 50 × 21 nodes with x > 0 (fig78_kin2d.figure8)",
        rounds_to(r["rmse_pl"], "0.27") and rounds_to(r["rmse_eb"], "0.05"))


def s54_fig8_limits():
    """Figure 8 caption: "Limits of the difference maps: ±0.0096 (b, c), ±1.35 (e, f) and ±0.022 mol L−1 (h, i);
    largest CORE2D values 0.065, 4.4 and 0.12 mol L−1"."""
    rows = [("K1-Da0.1", "AB", "0.0096", "0.065", "b, c"), ("K1-Da10", "AB", "1.35", "4.4", "e, f"),
            ("K3", "CB", "0.022", "0.12", "h, i")]
    for k, (name, q, lim_s, max_s, panels) in enumerate(rows):
        r = _fig8_row(name, q)
        add(f"5.4-b{k + 1}", "Fig. 8 caption", f"limits of the difference maps ±{lim_s} ({panels}); largest CORE2D "
            f"value {max_s} mol L−1", f"±{lim_s} / {max_s}",
            f"±{r['lim']:.3g} / {r['gmax']:.3g} (RMSE with / without baseline {r['rmse_eb']:.3g} / "
            f"{r['rmse_pl']:.3g})", _src2d(name) + "; 99.5th percentile of |PINN − CORE2D| (fig78_kin2d.figure8)",
            rounds_to(r["lim"], lim_s) and rounds_to(r["gmax"], max_s))


# =========================================================================== Figure S1
def s1_r2_without_x02():
    """Figure S1 caption: "The lower value for the E1 mineral comes mainly from the nodes at x = 0.2 dm ... (R² =
    0.93 without these nodes)"; also "there the largest ΔP is 34 mol L⁻¹ in CORE2D, 51 mol L⁻¹ in the PINN and
    63 mol L⁻¹ in the semi-analytical reference"."""
    d = equ2d()
    xs, t = d["xs"], d["times"]
    tm = t > acceptance.T0_TOL

    def r2(ref, pred):
        return 1 - np.sum((pred - ref) ** 2) / np.sum((ref - ref.mean()) ** 2)

    c, p = d["core"][tm][:, 1:], d["pinn"][tm][:, 1:]              # t > 0, x > 0 (as parity.py)
    r_all = r2(c.ravel(), p.ravel())
    keep = ~np.isclose(xs[1:], 0.2)
    r_wo = r2(c[:, keep].ravel(), p[:, keep].ravel())
    stated_all = pd.read_csv(HERE / "results/review/parity_2d_stats.csv").query("model == 'E1-2D' and "
                                                                                "quantity == 'dM AB'").R2.iloc[0]
    add("S1-a", "Suppl. Fig. S1 caption", "R² = 0.93 without these nodes (E1 mineral, x = 0.2 dm removed)", "0.93",
        f"{r_wo:.4f} (control: all nodes {r_all:.4f}, parity_2d_stats.csv {stated_all:.4f}; n = {c[:, keep].size})",
        SRC_EQU2D + "; R² about the 1:1 line as in review/scripts/repro/parity.py", rounds_to(r_wo, "0.93"))
    i = 1                                                          # x = 0.2 dm
    mx = {k: d[k][tm][:, i].max() for k in ("core", "pinn", "exact")}
    add("S1-b", "Suppl. Fig. S1 caption", "at x = 0.2 dm the largest ΔP is 34 (CORE2D), 51 (PINN), 63 (reference)",
        "34 / 51 / 63", f"{mx['core']:.2f} / {mx['pinn']:.2f} / {mx['exact']:.2f}", SRC_EQU2D,
        rounds_to(mx["core"], "34") and rounds_to(mx["pinn"], "51") and rounds_to(mx["exact"], "63"))


# =========================================================================== Table 5 / Section 5.5
def _fmt_range(a, b, d=1):
    return f"{a:.{d}f}–{b:.{d}f}"


def table5_timing():
    """Table 5: "CORE2D run (s) | PINN training | Training time / CORE2D time" for five rows; Section 5.5: "A CORE2D
    run took 1.7–14 s", "the same 2-D kinetic configuration needed 4.8 h for Case 1 at Da = 0.1 and 8.5 h at Da = 1
    and 10", "For a single forward simulation, a PINN therefore took about 90 to 4700 times longer than CORE2D"."""
    ts = pd.read_csv(TIMING)
    core = {}
    for _, r in ts[ts.kind == "CORE2D run"].iterrows():
        v = [float(s) for s in str(r.core2d_cpu_s).split("-")]
        core[r.model] = (min(v), max(v))
    train = {r.model: float(r.train_h) for _, r in ts[ts.kind == "PINN training"].iterrows()}
    kin1 = {"K1_k1e-3": "K1_k1e-3", "K1_k1e-2": "K1_k1e-2", "K1_k1e-1_w128f16": "K1_k1e-1",
            "K2_k1e-3": "K2_k1e-3", "K3_k1e-3": "K3_k1e-3"}
    kin2 = ["K1_k1e-3", "K1_k1e-2", "K1_k1e-1", "K2_k1e-3", "K3_k1e-3"]
    # (row label, [(training hours, (CORE2D s min, max))], stated CORE2D, stated training, unit, stated ratio,
    #  rounding unit of the stated ratios)
    groups = [
        ("1-D equilibrium (E1–E3)",
         [(train[f"1-D equilibrium E{i}"], core[p]) for i, p in
          zip((1, 2, 3), ("mineralreactions_equ/Case1/core2dv4_mineralEqu_run1",
                          "mineralreactions_equ/Case2/core2dv4_mineralEq_run2",
                          "mineralreactions_equ/Case3/core2dv4_mineralEq_run3"))],
         "2.7–3.2", "4.2–4.6", "min", "86–100", 1),
        ("1-D kinetic (five networks)",
         [(train[f"1-D kinetic {k}"], core[f"mineralreaction_kin/harmonized/{d}"]) for k, d in kin1.items()],
         "1.7–1.8", "1.2–1.4", "h", "2500–3000", 100),
        ("2-D equilibrium (one network, first run inletbc300_s2)",
         [(train["2-D equilibrium inletbc300_s2"], core[f"2Dcases/harmonized/E{i}_ref"]) for i in (1, 2, 3)],
         "8.9–14.3", "3.8", "h", "960–1550", 10),
        ("2-D kinetic with baseline (first run, ebtie)",
         [(train[f"2-D kinetic {k} ebtie"], core[f"2Dcases/harmonized/{k}"]) for k in kin2],
         "6.7–7.3", "4.8–9.5", "h", "2600–4700", 100),
        ("2-D kinetic without baseline (first run, lt1r025)",
         [(train[f"2-D kinetic {k} lt1r025"], core[f"2Dcases/harmonized/{k}"]) for k in kin2],
         "6.7–7.3", "4.8–7.2", "h", "2600–3600", 100),
    ]
    all_ratios, all_core = [], []
    for k, (label, pairs, s_core, s_train, unit, s_ratio, step) in enumerate(groups):
        h = np.array([p[0] for p in pairs])
        cmin, cmax = min(p[1][0] for p in pairs), max(p[1][1] for p in pairs)
        ratios = [3600 * hh / c for hh, (c0, c1) in pairs for c in (c0, c1)]
        rmin, rmax = min(ratios), max(ratios)
        all_ratios += ratios
        all_core += [cmin, cmax]
        tr = h * (60 if unit == "min" else 1)
        lo_c, hi_c = s_core.split("–") if "–" in s_core else (s_core, s_core)
        lo_t, hi_t = s_train.split("–") if "–" in s_train else (s_train, s_train)
        lo_r, hi_r = (float(v) for v in s_ratio.split("–"))
        ok_c = rounds_to(cmin, lo_c) and rounds_to(cmax, hi_c)
        ok_t = rounds_to(tr.min(), lo_t) and rounds_to(tr.max(), hi_t)
        ok_r = abs(rmin - lo_r) <= step / 2 and abs(rmax - hi_r) <= step / 2
        add(f"T5-{k + 1}", "Table 5", f"{label}: CORE2D {s_core} s, training {s_train} {unit}, ratio {s_ratio}",
            f"{s_core} s / {s_train} {unit} / {s_ratio}",
            f"{_fmt_range(cmin, cmax, 2)} s / {_fmt_range(tr.min(), tr.max(), 2)} {unit} / {rmin:.0f}–{rmax:.0f}"
            + ("" if ok_c else " [CORE2D range differs]") + ("" if ok_t else " [training range differs]")
            + ("" if ok_r else f" [ratio range differs at the stated rounding of {step}]"),
            "analysis/results/review/timing_sources.csv; ratio = 3600 × training h / CORE2D s for every network "
            "and the CORE2D run(s) of its case(s)", ok_c and ok_t and ok_r)
    lo, hi = min(all_core), max(all_core)
    add("T5-6", "Sec. 5.5", "A CORE2D run took 1.7–14 s", "1.7–14 s", f"{lo:.2f}–{hi:.2f} s",
        "timing_sources.csv (all CORE2D runs of Table 5)", rounds_to(lo, "1.7") and rounds_to(hi, "14"))
    a, b, c = train["2-D kinetic K1_k1e-3 ebtie"], train["2-D kinetic K1_k1e-2 ebtie"], train["2-D kinetic K1_k1e-1 ebtie"]
    add("T5-7", "Sec. 5.5", "the same 2-D kinetic configuration needed 4.8 h for Case 1 at Da = 0.1 and 8.5 h at "
        "Da = 1 and 10", "4.8 / 8.5", f"{a:.2f} / {b:.2f}, {c:.2f}",
        "timing_sources.csv (ebtie runs); breakeven.csv carries 8.44 h for both",
        rounds_to(a, "4.8") and rounds_to(b, "8.5") and rounds_to(c, "8.5"))
    rmin, rmax = min(all_ratios), max(all_ratios)
    add("T5-8", "Sec. 5.5", "a PINN therefore took about 90 to 4700 times longer than CORE2D", "90–4700",
        f"{rmin:.0f}–{rmax:.0f}", "as T5-1 to T5-5", abs(rmin - 90) <= 5 and abs(rmax - 4700) <= 50)


STATEMENTS = [s51_mineral_at_nodes, s51_inlet_dissolution, s51_field_nrmse_without_inflow,
              s52_da01_A, s52_equilibrium_value, s52_da01_dP, s52_da1_dP, s52_da10_dP, s52_case2, s52_case3,
              s54_rmse_da10, s54_fig8_limits,
              s53_fraction_near_inlet, s53_peak_x02, s53_fig6_colour_cap, s53_peak_x04, s53_deficit_near_inlet,
              s53_interval_integrals, s53_deficit_linear, s53_second_run_intervals,
              s1_r2_without_x02, table5_timing]


def write(elapsed):
    df = pd.DataFrame(ROWS)
    df.to_csv(OUT / "trace_numbers.csv", index=False, encoding="utf-8")
    n_no = int((df.agrees == "no").sum())
    lines = ["# Traceability of manuscript numbers without a saved source", "",
             "Written by `analysis/trace_numbers.py` from the checkpoints, the CORE2D runs and "
             "`analysis/results/review/timing_sources.csv` (manuscript_updated_v39.docx, supplementary_material.docx). "
             "A value agrees when the recomputed number rounds to it at the precision it is written with.", "",
             f"{len(df)} statements checked, {n_no} disagree. Run time {elapsed:.0f} s.", "",
             "| id | location | statement | stated | recomputed | source / method | agrees |",
             "|---|---|---|---|---|---|---|"]
    for _, r in df.iterrows():
        cells = [str(r[c]).replace("|", "/") for c in df.columns]
        lines.append("| " + " | ".join(cells[:-1]) + f" | {'yes' if r.agrees == 'yes' else '**no**'} |")
    (OUT / "trace_numbers.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\n{len(df)} statements, {n_no} disagree; written {rel(OUT / 'trace_numbers.csv')} and .md")


if __name__ == "__main__":
    t0 = time.time()
    torch.set_num_threads(8)
    for fn in STATEMENTS:
        fn()
    write(time.time() - t0)
