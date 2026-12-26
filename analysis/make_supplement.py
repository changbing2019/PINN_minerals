"""
Supplementary material for the manuscript (2026-12-24): Tables S1-S6 built directly from the acceptance reports in
analysis/results/, so every number matches the scoring files.

  S1  failed checks of every PINN: under the rules of Section 4.3, with CORE2D's inflow nodes included in the mineral
      checks, and with the t = 0 snapshot included in the field checks
  S2  field-level values with and without the two rules
  S3  node checks (NRMSE, NSE, t50 error) of every PINN reported in the paper
  S4  second training runs and variants (2-D equilibrium network, seed 1; 2-D kinetic PINNs without the baseline, two
      runs; untied baseline correction; no-reaction model)
  S5  CORE2D discretization-error estimate
  S6  semi-analytical reference against CORE2D (2-D equilibrium cases)

Output: analysis/results/supplementary_material.docx
Run:    python analysis/make_supplement.py
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
import docx
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.shared import Pt, Cm

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE / "results" / "supplementary_material.docx"
TITLE = ("A physics-informed neural network approach for simulating multicomponent reactive transport coupled with "
         "mineral reactions")

MINERALS = {"AB", "A2B", "CB", "AB+CB"}
QLAB = {"A+": "A⁺", "B-": "B⁻", "B-2": "B²⁻", "C+": "C⁺", "C": "C (tracer)", "AB": "ΔP AB", "A2B": "ΔP A₂B",
        "CB": "ΔP CB", "AB+CB": "ΔP AB + CB"}
LABEL = {
    "E1-1D": "1-D equilibrium, E1", "E2-1D": "1-D equilibrium, E2", "E3-1D": "1-D equilibrium, E3",
    "K1-1D-Da0.1": "1-D kinetic, Case 1, Da = 0.1", "K1-1D-Da1": "1-D kinetic, Case 1, Da = 1",
    "K1-1D-Da10": "1-D kinetic, Case 1, Da = 10", "K2-1D": "1-D kinetic, Case 2", "K3-1D": "1-D kinetic, Case 3",
    "E1-2D": "2-D equilibrium, E1", "E2-2D": "2-D equilibrium, E2", "E3-2D": "2-D equilibrium, E3",
    "K1-2D-Da0.1": "2-D kinetic, Case 1, Da = 0.1", "K1-2D-Da1": "2-D kinetic, Case 1, Da = 1",
    "K1-2D-Da10": "2-D kinetic, Case 1, Da = 10", "K2-2D": "2-D kinetic, Case 2", "K3-2D": "2-D kinetic, Case 3",
}
K2D = ["K1-2D-Da0.1", "K1-2D-Da1", "K1-2D-Da10", "K2-2D", "K3-2D"]


# --------------------------------------------------------------------------- data
def load(name):
    d = pd.read_csv(RES / name)
    d["threshold"] = d.threshold.astype(float)
    return d


def scored(d):
    return d[np.isfinite(d.threshold) & d.passed.notna()]


def n_failed(g):
    s = scored(g)
    return int((~s.passed.astype(bool)).sum()), len(s)


def failed_variant(g, variant):
    """Failed checks if the scored field/integral/ratio rows are replaced by the info rows of `variant`."""
    s = scored(g).copy()
    tag = {"inflow": "(all nodes, info)", "t0": "(with t = 0, info)"}[variant]
    fails = int((~s.passed.astype(bool)).sum())
    for r in g[g.check.str.endswith(tag)].itertuples():
        base = r.check.replace(" " + tag, "")
        row = s[(s.check == base) & (s.quantity == r.quantity)]
        if row.empty:
            continue
        thr, sense, was = row.threshold.iloc[0], row.sense.iloc[0], bool(row.passed.iloc[0])
        now = r.value <= thr if sense == "<=" else r.value >= thr
        fails += int(was) - int(now)
    return fails


def val(g, check, q=None):
    r = g[g.check == check] if q is None else g[(g.check == check) & (g.quantity == q)]
    return r.value.to_numpy(float)


def rng(v, pct=True, nd=1):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return "–"
    f = (lambda x: f"{100 * x:.{nd}f}") if pct else (lambda x: f"{x:.2f}")
    lo, hi = f(v.min()), f(v.max())
    return lo if lo == hi else f"{lo}–{hi}"


# --------------------------------------------------------------------------- docx helpers
def set_cell(cell, text, bold=False, size=8, align=None):
    cell.text = ""
    p = cell.paragraphs[0]
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.space_after = Pt(1)
    if align:
        p.alignment = align
    run = p.add_run(text)
    run.bold = bold
    run.font.size = Pt(size)


def borders(table):
    tbl = table._tbl
    pr = tbl.tblPr
    b = OxmlElement("w:tblBorders")
    for edge in ("top", "bottom", "insideH"):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), "single")
        e.set(qn("w:sz"), "4" if edge != "insideH" else "2")
        e.set(qn("w:color"), "000000" if edge != "insideH" else "BFBFBF")
        b.append(e)
    pr.append(b)


def add_table(doc, caption, header, rows, widths, note=None, bold_cells=()):
    p = doc.add_paragraph()
    r = p.add_run(caption)
    r.font.size = Pt(10)
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.keep_with_next = True
    t = doc.add_table(rows=1, cols=len(header))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    borders(t)
    for i, h in enumerate(header):
        set_cell(t.rows[0].cells[i], h, bold=True)
    for ri, row in enumerate(rows):
        cells = t.add_row().cells
        for i, x in enumerate(row):
            set_cell(cells[i], str(x), bold=(ri, i) in bold_cells)
    for row in t.rows:
        for i, w in enumerate(widths):
            row.cells[i].width = Cm(w)
    hdr = t.rows[0]._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader")
    th.set(qn("w:val"), "true")
    hdr.append(th)
    if note:
        p = doc.add_paragraph()
        r = p.add_run(note)
        r.font.size = Pt(8)
    return t


def para(doc, text, size=10, bold=False, align=None):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.size = Pt(size)
    r.bold = bold
    if align:
        p.alignment = align
    return p


# --------------------------------------------------------------------------- tables
def main():
    kin = load("acceptance_kinetic.csv")
    e1 = load("acceptance_equ1d.csv")
    e2 = load("acceptance_equ2d_mineral_centre.csv")
    ref = load("equ2d_exact_reference_centre.csv")
    ctrl = load("acceptance_K1-2D-Da0.1_noreaction.csv")
    groups = {c: g for d in (e1, kin, e2) for c, g in d.groupby("case", sort=False)}
    order = ["E1-1D", "E2-1D", "E3-1D", "K1-1D-Da0.1", "K1-1D-Da1", "K1-1D-Da10", "K2-1D", "K3-1D",
             "E1-2D", "E2-2D", "E3-2D"] + K2D

    doc = docx.Document()
    st = doc.styles["Normal"]
    st.font.name = "Arial"
    st.font.size = Pt(10)
    for s in doc.sections:
        s.left_margin = s.right_margin = Cm(2.0)
    para(doc, "Supplementary material", size=14, bold=True)
    para(doc, TITLE, size=11, bold=True)
    para(doc, "Changbing Yang")
    para(doc, (
        "This supplement lists the scores behind the acceptance checks of Sections 4.3 and 5. All values are computed "
        "against CORE2D with the criteria of Table 3 of the paper. Unless stated otherwise, the mineral field, integral "
        "and sign checks exclude CORE2D's prescribed-concentration inflow nodes, and the field NRMSE and the "
        "kinetic-signal ratio ρ use the snapshots at 5–300 d (Section 4.3). Both rules were adopted after the first "
        "comparisons; Tables S1 and S2 give the results without them. The 2-D kinetic PINNs of the paper use the "
        "exact-transport baseline (Section 3.4). Percentages are relative errors or NRMSE values in percent."))
    para(doc, (
        "Abbreviations and symbols: NRMSE, root mean square error normalized by the range of the CORE2D field; NSE, "
        "Nash–Sutcliffe efficiency; t50, time at which a solute first completes half of its total change at a node; "
        "ΔP, change of the mineral amount (mol per liter of water; positive for precipitation); ∫ΔP, its integral over "
        "the domain at 300 d; ρ, kinetic-signal ratio (Equation 22 of the paper). Tables S1–S5 and S7 compare the PINNs "
        "with CORE2D; Table S6 compares the semi-analytical reference with CORE2D; Table S8 compares the 2-D "
        "equilibrium PINN with the semi-analytical reference. Why the two comparison rules were adopted: CORE2D does "
        "not react at its prescribed-concentration inflow nodes, and it writes its first snapshot with the inflow "
        "water already on these nodes. Both properties follow from the way CORE2D implements prescribed-"
        "concentration boundaries, but they were recognized only after the first comparisons had been inspected and "
        "showed discrepancies confined to the inflow nodes and to the first snapshot."))

    # S1 -------------------------------------------------------------------
    rows = []
    for c in order:
        g = groups[c]
        f, n = n_failed(g)
        rows.append([LABEL[c], n, f, failed_variant(g, "inflow"), failed_variant(g, "t0")])
    f, n = n_failed(ctrl)
    rows.append(["2-D Case 1, Da = 0.1, no reaction (untrained baseline network)", n, f,
                 failed_variant(ctrl, "inflow"), failed_variant(ctrl, "t0")])
    add_table(doc, "Table S1. Number of failed acceptance checks of each PINN under the rules of Section 4.3, with "
                   "CORE2D's inflow nodes included in the mineral checks, and with the t = 0 snapshot included in the "
                   "field NRMSE and the kinetic-signal ratio.",
              ["PINN", "Checks", "Failed (Section 4.3)", "Failed, inflow nodes included",
               "Failed, t = 0 snapshot included"], rows, [7.0, 1.6, 2.4, 2.8, 2.8])

    # S2 -------------------------------------------------------------------
    rows = []
    for c in order:
        g = groups[c]
        sol = [q for q in g.quantity.unique() if q not in MINERALS and q != "C"]
        mins = [q for q in g.quantity.unique() if q in MINERALS]
        fs = np.concatenate([val(g, "field NRMSE", q) for q in sol])
        fs0 = np.concatenate([val(g, "field NRMSE (with t = 0, info)", q) for q in sol])
        fm = np.concatenate([val(g, "field NRMSE", q) for q in mins])
        fma = np.concatenate([val(g, "field NRMSE (all nodes, info)", q) for q in mins])
        im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
        ima = np.concatenate([val(g, "∫ΔM relative error (all nodes, info)", q) for q in mins])
        rho, rho0 = val(g, "PINN RMSE / kinetic signal"), val(g, "PINN RMSE / kinetic signal (with t = 0, info)")
        rows.append([LABEL[c], f"{rng(fs)} ({rng(fs0)})", f"{rng(fm)} ({rng(fma)})", f"{rng(im)} ({rng(ima)})",
                     f"{rng(rho, pct=False)} ({rng(rho0, pct=False)})" if rho.size else "–"])
    add_table(doc, "Table S2. Field-level values with and without the rules of Section 4.3: field NRMSE of the solutes "
                   "(in parentheses: including the t = 0 snapshot), field NRMSE and relative error of the domain "
                   "integral of ΔP for the minerals (in parentheses: including the inflow nodes), and the kinetic-"
                   "signal ratio ρ (in parentheses: including the t = 0 snapshot). Ranges are over the solutes or "
                   "minerals of a case; values in percent except ρ.",
              ["PINN", "Solute field NRMSE (%)", "Mineral field NRMSE (%)", "Error of ∫ΔP (%)", "ρ"],
              rows, [4.4, 3.2, 3.0, 2.6, 3.8],
              note="The inert tracer C of the 2-D equilibrium cases is not scored for the PINN: it is a linear function of "
                   "the mixing ratio, C = C_ambient + (C_plume − C_ambient) a, so its errors would repeat those of a.")

    # S3 -------------------------------------------------------------------
    blocks = [("Table S3a. Node checks of the 1-D equilibrium PINNs.", ["E1-1D", "E2-1D", "E3-1D"]),
              ("Table S3b. Node checks of the 1-D kinetic PINNs.", ["K1-1D-Da0.1", "K1-1D-Da1", "K1-1D-Da10",
                                                                     "K2-1D", "K3-1D"]),
              ("Table S3c. Node checks of the 2-D equilibrium PINN (one network for E1–E3), on the plume centerline.",
               ["E1-2D", "E2-2D", "E3-2D"]),
              ("Table S3d. Node checks of the 2-D kinetic PINNs with the exact-transport baseline, on the plume "
               "centerline.", K2D)]
    for cap, cases in blocks:
        rows, bold = [], []
        for c in cases:
            g = groups[c]
            node = g[g.check.isin(["node NRMSE", "node NSE", "t50 relative error"])]
            for q in node.quantity.unique():
                for w in node[node.quantity == q]["where"].unique():
                    x = re.search(r"x=([\d.]+)", w).group(1)
                    cell = {}
                    for chk, key in (("node NRMSE", 0), ("node NSE", 1), ("t50 relative error", 2)):
                        r = node[(node.quantity == q) & (node["where"] == w) & (node.check == chk)]
                        if r.empty:
                            cell[key] = ("–", False)
                        else:
                            v = float(r.value.iloc[0])
                            txt = f"{v:.3f}" if key == 1 else f"{100 * v:.1f}"
                            cell[key] = (txt, not bool(r.passed.iloc[0]))
                    ri = len(rows)
                    rows.append([LABEL[c].split(", ", 1)[1], QLAB.get(q, q), x] + [cell[k][0] for k in range(3)])
                    bold += [(ri, 3 + k) for k in range(3) if cell[k][1]]
        add_table(doc, cap, ["Case", "Quantity", "x (dm)", "NRMSE (%)", "NSE", "t50 error (%)"], rows,
                  [4.2, 2.4, 1.6, 2.2, 2.0, 2.4], bold_cells=bold,
                  note="Failed checks in bold. NSE is evaluated only where the series spans at least 10 % of the "
                       "field range, and t50 only for solutes that change by at least 10 % (Section 4.3); – marks "
                       "checks that do not apply.")

    # S4 -------------------------------------------------------------------
    rows = []
    equ_variants = [("acceptance_equ2d_inletbc300_centre_s1.csv", "second training run"),
                    ("acceptance_equ2d_hardwalls_centre_s2.csv", "exact wall condition, inlet weight 20"),
                    ("acceptance_equ2d_softwalls_centre_s2.csv", "wall condition in the loss, inlet weight 20"),
                    ("acceptance_equ2d_softwalls_centre_s1.csv",
                     "wall condition in the loss, inlet weight 20, second training run")]
    for fname, lab in equ_variants:
        if not (RES / fname).exists():
            continue
        s1 = load(fname)
        for c, g in s1.groupby("case", sort=False):
            f, n = n_failed(g)
            im = [v for q in g.quantity.unique() if q in MINERALS for v in val(g, "∫ΔM relative error", q)]
            t50 = val(g, "t50 relative error")
            rows.append([f"{LABEL[c]}, {lab}", f"{f} of {n}", rng(t50), rng(im)])
    for c in K2D:
        for tag, lab in (("ebties7", "run 2"), ("ebties13", "run 3")):
            fp = RES / f"acceptance_{c}_{tag}_ctp120k.csv"
            if not fp.exists():
                continue
            g = load(fp.name)
            f, n = n_failed(g)
            mins = [q for q in g.quantity.unique() if q in MINERALS]
            im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
            rows.append([f"{LABEL[c]}, with baseline, {lab}", f"{f} of {n}", rng(val(g, "t50 relative error")),
                         rng(im)])
    for c in K2D:
        for tag, lab in (("lt1r025", "run 1"), ("lt1r025s7", "run 2")):
            g = load(f"acceptance_{c}_{tag}_ctp120k.csv")
            f, n = n_failed(g)
            mins = [q for q in g.quantity.unique() if q in MINERALS]
            im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
            rows.append([f"{LABEL[c]}, without baseline, {lab}", f"{f} of {n}", rng(val(g, "t50 relative error")),
                         rng(im)])
    g = load("acceptance_K1-2D-Da0.1_eb_ctp120k.csv")
    f, n = n_failed(g)
    rows.append(["2-D kinetic, Case 1, Da = 0.1, baseline with separate A and B corrections", f"{f} of {n}",
                 rng(val(g, "t50 relative error")), rng(val(g, "∫ΔM relative error", "AB"))])
    f, n = n_failed(ctrl)
    rows.append(["2-D kinetic, Case 1, Da = 0.1, no reaction (untrained baseline network)", f"{f} of {n}",
                 rng(val(ctrl, "t50 relative error")), rng(val(ctrl, "∫ΔM relative error", "AB"))])
    add_table(doc, "Table S4. Second training runs and variants: failed checks, range of the t50 errors and error of "
                   "the domain integral of ΔP.",
              ["PINN", "Failed checks", "t50 error (%)", "Error of ∫ΔP (%)"], rows, [9.0, 2.2, 2.6, 2.6],
              note="The 2-D equilibrium network serves E1–E3. The network of the paper imposes the zero-gradient "
                   "condition at the lateral walls exactly and weights the inlet and initial conditions by 300 and "
                   "150 (Section 3.5); the other 2-D equilibrium rows are the earlier configurations, with the inlet "
                   "and initial conditions weighted by 20 and 10. A second training run differs from the first only "
                   "in the random initialization and sampling. Run 1 of the 2-D kinetic PINNs without the baseline "
                   "is the one shown in Figure 7.")

    # S5 -------------------------------------------------------------------
    disc = pd.read_csv(RES / "core2d_discretization.csv")
    rows = []
    for _, r in disc.iterrows():
        for q in ["A+", "B-", "B-2", "C+", "AB", "A2B", "CB"]:
            if f"{q} total" in r and pd.notna(r[f"{q} total"]):
                g = lambda k: f"{100 * r[k]:.2f}" if k in r and pd.notna(r[k]) else "–"
                rows.append([LABEL.get(r.case, r.case), QLAB.get(q, q), g(f"{q} t"), g(f"{q} x"), g(f"{q} y"),
                             g(f"{q} total")])
    add_table(doc, "Table S5. CORE2D discretization-error estimate for the kinetic cases (field NRMSE, %): differences from the base run "
                   "for half the time step (Δt) and for a changed mesh in x and y (1-D: half the element size; 2-D: "
                   "twice the element size), and their sum. Thresholds are relaxed to three times the sum where that "
                   "is larger (Section 4.3).",
              ["Case", "Quantity", "Δt", "x", "y", "Sum"], rows, [5.2, 2.2, 1.8, 1.8, 1.8, 1.8],
              note="Differences are Richardson-scaled assuming first-order convergence (factor 2 for Δt/2 and 1 for "
                   "2Δx and 2Δy), which gives a conservative estimate.")

    # S6 -------------------------------------------------------------------
    rows = []
    for c, g in ref.groupby("case", sort=False):
        f, n = n_failed(g)
        name = c.replace(" exact", "")
        sol = [q for q in g.quantity.unique() if q not in MINERALS]
        mins = [q for q in g.quantity.unique() if q in MINERALS]
        rows.append([LABEL[name].replace("2-D equilibrium, ", ""), f"{f} of {n}",
                     rng(np.concatenate([val(g, "field NRMSE", q) for q in sol])),
                     rng(np.concatenate([val(g, "field NRMSE", q) for q in mins])),
                     rng(val(g, "t50 relative error")), f"{val(g, 'node NSE').min():.4f}",
                     rng(np.concatenate([val(g, "∫ΔM relative error", q) for q in mins]))])
    add_table(doc, "Table S6. Semi-analytical reference (exact plume fraction with the mixing-ratio rate) against "
                   "CORE2D for the 2-D equilibrium cases, on the plume centerline.",
              ["Case", "Failed checks", "Solute field NRMSE (%)", "Mineral field NRMSE (%)", "t50 error (%)",
               "Lowest node NSE", "Error of ∫ΔP (%)"], rows, [1.4, 2.0, 2.6, 2.6, 2.0, 2.2, 2.2],
              note="The reference has more checks than the PINN in E1 and E2 because the inert tracer C is also "
                   "scored.")

    # S7 -------------------------------------------------------------------
    import json
    rev = RES / "review"
    kb = json.load(open(rev / "audit_A_kinetic.json", encoding="utf-8"))
    eb = json.load(open(rev / "audit_A_equ2d_B_gradients.json", encoding="utf-8"))["fine"]
    f2 = lambda v: f"{v:.3g}" if abs(v) >= 1e-3 else "0.000"
    rows = []
    for key, lab in (("K1-1D-Da1 PINN n=24", "1-D kinetic, Case 1, Da = 1"),
                     ("K1-2D-Da0.1 PINN n=24", "2-D kinetic, Case 1, Da = 0.1")):
        for comp in ("A", "B"):
            r = kb[key][comp]
            rows.append([lab, comp, f2(r["storage"]), f2(r["mineral"]), f2(r["in_adv"]), f2(r["in_disp"]),
                         f2(r["outflow"]), f2(r["walls"]), f2(r["mineral_implied"]),
                         f"{100 * r['imb_rel_mineral']:.2f}"])
    for sol, comp in (("A+", "A"), ("B-", "B")):
        for which, lab, prate in (("balance_pinn", "2-D equilibrium E1, PINN", eb["P_rate_pinn_300"]),
                                  ("balance_exact", "2-D equilibrium E1, exact plume fraction", eb["P_rate_exact_300"])):
            r = eb[which][sol]
            rows.append([lab, comp, f2(r["storage"]), f2(prate), f2(r["in_adv"]), f2(r["in_disp"]),
                         f2(r["outflow"]), f2(r["walls"]), f2(r["mineral_implied"]),
                         f"{100 * (r['mineral_implied'] - prate) / prate:.2f}"])
    add_table(doc, "Table S7. Mass balance of components A and B over 0–300 d, evaluated from the PINN predictions "
                   "(quadrature in space and time; boundary fluxes by automatic differentiation). Units: mol L⁻¹ dm "
                   "(1-D) or mol L⁻¹ dm² (2-D). The last column is the difference between the mineral change implied "
                   "by the balance and the mineral change of the network (kinetic) or of the integrated rate "
                   "(equilibrium), relative to the latter. Inflows are positive into the domain, outflow and wall flux "
                   "positive out of it; mineral from balance = advective inflow + dispersive inflow − outflow − wall flux "
                   "− storage change. A negative dispersive inflow is a dispersive flux out through the inlet, where "
                   "dissolution raises the concentration downstream.",
              ["PINN", "Comp.", "Storage change", "Mineral change", "Advective inflow", "Dispersive inflow",
               "Outflow", "Wall flux", "Mineral from balance", "Difference (%)"],
              rows, [3.4, 0.9, 1.4, 1.4, 1.4, 1.4, 1.3, 1.1, 1.4, 1.3],
              note="For E1 the whole domain including the first 0.2 dm is integrated, so the totals differ from the "
                   "nodal integrals of Section 5.3. The wall flux of the E1 PINN is zero because the network imposes "
                   "the zero-gradient condition at the lateral walls exactly.")

    # S8 -------------------------------------------------------------------
    gl = json.load(open(rev / "audit_A_equ2d_B_gradients.json", encoding="utf-8"))["B_lines"]
    rows = []
    for r in gl:
        wr = 0.5 * (r["ratio_width_lo"] + r["ratio_width_hi"])
        cr = (r["pinn_f_centre"] - r["pinn_f_wall"]) / (r["exact_f_centre"] - r["exact_f_wall"])
        rows.append([f"{r['t']:g}", f"{r['x']:g}", f"{r['ratio_int_ay2']:.2f}", f"{r['ratio_int_ax2']:.2f}",
                     f"{r['ratio_int_rate']:.2f}", f"{wr:.2f}", f"{cr:.2f}", f"{cr ** 2 / wr:.2f}"])
    add_table(doc, "Table S8. 2-D equilibrium case E1: ratios of PINN to exact (semi-analytical) values of the "
                   "integrals across the domain width of (∂a/∂y)² and (∂a/∂x)², of the mineral rate, of the 10–90 % "
                   "width of the mixing zones and of the plume-fraction contrast across them, at four distances from "
                   "the inlet.",
              ["t (d)", "x (dm)", "∫(∂a/∂y)² dy", "∫(∂a/∂x)² dy", "∫rate dy", "Width", "Contrast",
               "Contrast² / width"], rows, [1.2, 1.2, 2.2, 2.2, 1.8, 1.6, 1.8, 2.4],
              note="For an error-function edge, ∫(∂a/∂y)² dy is proportional to the square of the contrast divided by "
                   "the width; the last column is this prediction from the measured width and contrast.")

    # Figure S1 ---------------------------------------------------------------
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12)
    p.add_run().add_picture(str(rev / "parity_2d.png"), width=Cm(17))
    st = pd.read_csv(rev / "parity_2d_stats.csv")
    para(doc, "Figure S1. PINN against CORE2D for all nodes and snapshots (t > 0; inflow nodes excluded for the "
              "minerals): A⁺ and the mineral change ΔP of the 2-D kinetic PINNs with the exact-transport baseline "
              "and of the 2-D equilibrium PINN (E1). The line is the 1:1 line. R² about the 1:1 line is at least "
              f"{st[~st.model.str.startswith('E1')].R2.min():.3f} for the kinetic cases and "
              f"{st[st.model.str.startswith('E1')].R2.min():.2f}–"
              f"{st[st.model.str.startswith('E1')].R2.max():.2f} for E1. The lower value for the E1 mineral comes "
              "mainly from the nodes at x = 0.2 dm, where CORE2D's mesh smears the mixing zones: there the largest "
              "ΔP is 34 mol L⁻¹ in CORE2D, 51 mol L⁻¹ in the PINN and 63 mol L⁻¹ in the semi-analytical reference "
              "(R² = 0.93 without these nodes).", size=9)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    doc.save(OUT)
    print("written", OUT)


if __name__ == "__main__":
    main()
