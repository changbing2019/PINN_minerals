"""
Supplementary material for the manuscript (2026-12-24): Tables S1-S6 built directly from the acceptance reports in
analysis/results/, so every number matches the scoring files.

  S1  integral of dP and error ratio with and without the two exclusion rules
  S2  domain-wide relative L2 error of every quantity (2026-12-31; metric values replace the pass/fail counts)
  S3  node metrics (NRMSE, NSE, t50 error) of every PINN reported in the paper
  S4  second training runs and variants (2-D equilibrium network, seed 1; 2-D kinetic PINNs without the baseline, two
      runs; untied baseline correction; no-reaction model)
  S5  CORE2D discretization-error estimate
  S6  semi-analytical solution against CORE2D (2-D equilibrium cases)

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
    return d[np.isfinite(d.threshold) & d.passed.notna() & (d.check != "field NRMSE")]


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
    # schema order of tblPr: tblBorders comes before shd, tblLayout, tblCellMar, tblLook, tblCaption
    later = [c for c in pr if c.tag in {qn(f"w:{n}") for n in
                                         ("shd", "tblLayout", "tblCellMar", "tblLook", "tblCaption", "tblDescription")}]
    if later:
        later[0].addprevious(b)
    else:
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
        "This supplement lists the values behind the performance metrics of Sections 4.3 and 5. All values are "
        "computed against CORE2D with the metrics of Table 3 of the paper. Unless stated otherwise, the mineral metrics "
        "exclude CORE2D's prescribed-concentration inflow nodes, and the relative L2 errors and the error ratio ρ use "
        "the outputs at 5–300 d (Section 4.3). Table S1 gives the affected values without these rules. The 2-D kinetic "
        "PINNs of the paper are the correction-based PINNs (Section 3.4). Percentages are relative errors, NRMSE or relative "
        "L2 errors in percent."))
    para(doc, (
        "Abbreviations and symbols: NRMSE, root mean square error normalized by the range of the CORE2D values over the model domain; NSE, "
        "Nash–Sutcliffe efficiency; relative L2 error, Euclidean norm of the PINN-minus-CORE2D differences over all mesh "
        "nodes and output times divided by that of the CORE2D values; t50, time at which the concentration at a node first reaches the midpoint between its initial and final values; "
        "ΔP, change of the mineral amount (mol per liter of water; positive for precipitation); ∫ΔP, its integral over "
        "the domain at 300 d; ρ, error ratio (Equation 22 of the paper). Tables S1–S5 and S7 compare the PINNs "
        "with CORE2D, Table S6 compares the semi-analytical solution with CORE2D, and Table S8 compares the 2-D "
        "equilibrium PINN with the semi-analytical solution. Texts S1–S3 give method details referred to in the paper. Reason for the two exclusion rules: CORE2D does "
        "not react at its prescribed-concentration inflow nodes, and its first output (t = 0) still holds the initial "
        "water on these nodes, whereas the correction-based PINNs and the semi-analytical solution hold the inflow water there from t = 0. Both properties follow from the way CORE2D implements prescribed-"
        "concentration boundaries."))

    # Texts S1-S3: method details moved from the paper (v48) --------------------
    para(doc, "Text S1. Conservative-species solution of the correction-based PINNs: evaluation and accuracy", size=10, bold=True)
    para(doc, (
        "The functions Sₙ of the series solution (Section 3.4 of the paper) are evaluated with the semi-infinite "
        "solution of van Genuchten and Alves (1982) for t ≤ 1 d and with the finite-domain eigenfunction solution "
        "(zero-gradient outflow, 256 modes) for t ≥ 2 d, blended smoothly in between. The two forms differ by at most "
        "3 × 10⁻⁸ in a within the blending interval, so the blending does not affect the solution. The series agrees "
        "with CORE2D's inert tracer to an RMSE of 0.004 (NSE ≥ 0.998 at the observation nodes). At all interior nodes "
        "it agrees with a 1024-mode eigenfunction solution to within 10⁻⁷, for any number of modes from 128 to 1024 "
        "and for blending intervals from 0.5–1 d to 2–4 d. The residual of the transport equation is below 3 × 10⁻⁷ "
        "of its largest term after 2 d and below 5 × 10⁻⁵ before, the gradients at the lateral boundaries and the outflow are "
        "below 10⁻⁵ dm⁻¹, and the only appreciable departure is the series representation of the inlet profile at "
        "its corners (at most 0.008 in a). Because the network corrections follow the reaction stoichiometry, the "
        "conservative components stay exact. In Case 3, for example, u = C_A − C_B + C_C changes by "
        "δ[N_AB − (N_AB + N_CB) + N_CB] = 0. The initial- and boundary-condition terms remain in the loss with the "
        "same weights as in the direct PINNs. Positivity is not enforced, but on a dense grid in space and time the "
        "predicted concentrations of the trained networks never fell more than 0.6% below the lowest concentration "
        "of the two waters."))
    para(doc, "Text S2. Training details", size=10, bold=True)
    para(doc, (
        "One iteration is one optimizer (Adam) step on a minibatch of points, and, except in the 1-D equilibrium networks, the "
        "norm of the gradient is clipped at 1. The 1-D equilibrium networks are trained in a single stage of 40,000 "
        "iterations, with a learning rate of 10⁻³ that decays as a cosine to 10⁻⁵, on 3000 interior, 500 "
        "initial-condition and 500 inlet points drawn uniformly at every iteration. All other networks are trained in two "
        "stages. Stage 1 (80,000 iterations, learning rate 10⁻³ with cosine decay to 10⁻⁵) applies causal weighting to "
        "the PDE residual (Wang et al., 2024). The time interval is divided into 32 slices, and the mean residual Lᵢ "
        "of slice i is weighted by exp(−ε ΣLₖ), with the sum taken over the earlier slices k < i, so that later "
        "times are emphasized only once earlier times are resolved. The causality parameter is ε = 1 for the kinetic networks and ε = 0.02 for the 2-D equilibrium "
        "network, whose larger initial- and boundary-condition weights make its residuals in the first days larger "
        "(Text S3). Stage 2 (40,000 iterations) continues without causal weighting, with a learning rate that rises "
        "linearly from 2 × 10⁻⁶ to 2 × 10⁻⁴ over the first 2000 iterations and then decays as a cosine to 2 × 10⁻⁶. "
        "Refinement with L-BFGS was tested but not adopted, because it degraded the agreement with the CORE2D "
        "solutions."))
    para(doc, (
        "In the two-stage training, each iteration uses 6000 interior points, 2000 initial-condition points and 2000 "
        "inlet points (6000 inlet points for the 2-D equilibrium network), plus 1000 points on the outflow boundary "
        "and 1000 on the lateral boundaries in 2-D. In 1-D, these points are drawn with replacement from fixed pools: "
        "100,000 interior points from a Latin hypercube design, supplemented by 20,000 points distributed uniformly "
        "in time (restricted to t ≤ 50 d in Case 1 at Da = 10) and 10,000 points near the inlet (x ≤ 2 dm), and "
        "30,000 initial-condition and 30,000 inlet points. In 2-D, the points are redrawn at every iteration, and 30–70% "
        "of the interior points are concentrated where the solution changes most: near the edges of the inlet band, "
        "close to the inlet and, in the kinetic cases, at early and late times. The remaining interior points are "
        "drawn uniformly (equilibrium) or by Latin hypercube sampling (kinetic), and one third of the inlet points are "
        "concentrated at the edges of the inlet band. PyTorch and NumPy were seeded (seed 42, or seed 2 "
        "for the 2-D equilibrium network; repeated runs used seeds 7 and 13 for the 2-D kinetic networks and seed 1 for the 2-D equilibrium network). The Latin hypercube samples of the 2-D kinetic networks were not seeded. GPU computations were not made deterministic, so a repeated run with the "
        "same seed is not bit-for-bit identical. The Fourier features of the 1-D network for Case 1 at Da = 10 are "
        "sin and cos of kπx/L, k = 1, …, 16. The inputs are scaled to [0, 1] in 1-D and in the 2-D equilibrium "
        "network, and to [−1, 1] in the 2-D kinetic networks. The networks were implemented with Python 3.9 and CUDA "
        "12.4. The 1-D kinetic networks have 17,027–17,157 trainable parameters, or 87,427 for Case 1 at Da = 10."))
    para(doc, "Text S3. Training experiments with the 2-D equilibrium network", size=10, bold=True)
    para(doc, (
        "In the first configuration of the network, the zero-gradient condition at the lateral boundaries was a term of "
        "the loss, the inlet and initial conditions were weighted by 20 and 10, the causality parameter was 0.1, and 2000 inlet points were drawn at every iteration. That network underestimated the mineral by 25, 34 and 24% in E1, E2 and E3 (30, 39 and 29% in a second "
        "training run). Its breakthrough at x = 4 and 7 dm "
        "came 3–13 d early, and it let plume water leak through the lateral boundaries. Imposing this condition exactly "
        "removed the leak and improved the breakthrough curves, but the deficit grew to "
        "31, 41 and 31%, because the inlet profile was still smooth (Table S4). Short test runs of 10,000 iterations then "
        "varied the treatment of the inlet. A larger inlet weight sharpened the inlet profile, but on its own it "
        "overrode the initial condition near x = 0 at early times, so that plume water reached x = 2 dm too early. "
        "With a weight of 1000 the mineral was overestimated by more than 30%. Increasing the initial-condition "
        "weight together with the inlet weight removed the early arrival. The larger residuals of the first days then "
        "drove the causal weights of the later time slices to zero, which a smaller causality parameter (ε = 0.02) "
        "prevented. Extra collocation points near the inlet, Fourier features of higher frequency, a stretched "
        "coordinate near the inlet and an inflow boundary condition imposed exactly by a blending function did not help. In the "
        "last case the network still had to reproduce the sharp profile, which the blending amplified in the "
        "residual. The final network, trained with inlet and initial-condition weights of 300 and 150, reduced the "
        "deficit to 14–22% but did not remove it, and a second training run gave deficits within 0.3 percentage "
        "points of the first. Because these weights were selected with short test runs evaluated against CORE2D, "
        "the final network is not a blind test."))

    # S2 -------------------------------------------------------------------
    rows = []
    for c in order:
        g = groups[c]
        sol = [q for q in g.quantity.unique() if q not in MINERALS and q != "C"]
        mins = [q for q in g.quantity.unique() if q in MINERALS]
        im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
        ima = np.concatenate([val(g, "∫ΔM relative error (all nodes, info)", q) for q in mins])
        rho, rho0 = val(g, "PINN RMSE / kinetic signal"), val(g, "PINN RMSE / kinetic signal (with t = 0, info)")
        rows.append([LABEL[c], f"{rng(im)} ({rng(ima)})",
                     f"{rng(rho, pct=False)} ({rng(rho0, pct=False)})" if rho.size else "–"])
    add_table(doc, "Table S1. Error of the domain integral of ΔP (in parentheses: including the inflow nodes) and error "
                   "ratio ρ (in parentheses: including the t = 0 output), with and without the rules of Section 4.3. "
                   "Ranges are over the minerals or solutes of a case.",
              ["PINN", "Error of ∫ΔP (%)", "ρ"],
              rows, [7.0, 5.0, 5.0],
              note="The inert tracer C of the 2-D equilibrium cases is not evaluated for the PINN: it is a linear function of "
                   "the mixing ratio, C = C_ambient + (C_plume − C_ambient) a, so its errors would repeat those of a.")

    # S2 (new, 2026-12-31): domain-wide relative L2 error of every quantity -----------------------------------
    dom = pd.read_csv(RES / "pinn_outputs_domain.csv")             # collect_pinn_outputs.py
    rows = []
    for model, lab in (("equilibrium PINN", "equilibrium PINN"), ("kinetic PINN", "kinetic PINN"),
                       ("semi-analytical", "semi-analytical solution"), ("correction PINN", "correction-based PINN"),
                       ("direct PINN", "direct PINN"), ("conservative control", "conservative control")):
        for c in order:
            dm = dom[(dom.model == model) & (dom.case == c)]
            if dm.empty:
                continue
            txt = ", ".join(f"{QLAB.get(q, q).replace('ΔP ', '')} {100 * v:.2f}" if 100 * v < 1 else
                            f"{QLAB.get(q, q).replace('ΔP ', '')} {100 * v:.1f}"
                            for q, v, k in dm[["quantity", "rel_l2", "kind"]].itertuples(index=False) if k == "solute")
            txm = ", ".join(f"{QLAB.get(q, q).replace('ΔP ', '')} {100 * v:.1f}"
                            for q, v, k in dm[["quantity", "rel_l2", "kind"]].itertuples(index=False) if k == "mineral")
            rows.append([f"{LABEL[c]}, {lab}", txt, txm])
    add_table(doc, "Table S2. Relative L2 error over all mesh nodes and output times at 5–300 d (%), for every solute "
                   "and for ΔP of every mineral (inflow nodes excluded).",
              ["Model", "Solutes", "ΔP"], rows, [7.2, 6.0, 3.8],
              note="For ΔP in the 2-D equilibrium cases, the relative L2 error against CORE2D reflects CORE2D's mesh in the "
                   "thin mixing zones at the inlet as much as the error of the compared solution (Section 5.3).")

    # S3 -------------------------------------------------------------------
    blocks = [("Table S3a. Node metrics of the 1-D equilibrium PINNs.", ["E1-1D", "E2-1D", "E3-1D"]),
              ("Table S3b. Node metrics of the 1-D kinetic PINNs.", ["K1-1D-Da0.1", "K1-1D-Da1", "K1-1D-Da10",
                                                                     "K2-1D", "K3-1D"]),
              ("Table S3c. Node metrics of the 2-D equilibrium PINN (one network for E1–E3), on the plume centerline.",
               ["E1-2D", "E2-2D", "E3-2D"]),
              ("Table S3d. Node metrics of the 2-D kinetic correction-based PINNs, on the plume "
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
                            cell[key] = (txt, False)
                    ri = len(rows)
                    rows.append([LABEL[c].split(", ", 1)[1], QLAB.get(q, q), x] + [cell[k][0] for k in range(3)])
                    bold += [(ri, 3 + k) for k in range(3) if cell[k][1]]
        add_table(doc, cap, ["Case", "Quantity", "x (dm)", "NRMSE (%)", "NSE", "t50 error (%)"], rows,
                  [4.2, 2.4, 1.6, 2.2, 2.0, 2.4], bold_cells=bold,
                  note="NSE is evaluated only where the series spans at least 10% of the "
                       "range over the model domain, and t50 only for solutes that change by at least 10% (Section 4.3); – marks "
                       "metrics that do not apply.")

    # S4 -------------------------------------------------------------------
    rows = []
    equ_variants = [("acceptance_equ2d_inletbc300_centre_s1.csv", "second training run"),
                    ("acceptance_equ2d_hardwalls_centre_s2.csv", "exact lateral boundary condition, inflow boundary weight 20"),
                    ("acceptance_equ2d_softwalls_centre_s2.csv", "lateral boundary condition in the loss, inflow boundary weight 20"),
                    ("acceptance_equ2d_softwalls_centre_s1.csv",
                     "lateral boundary condition in the loss, inflow boundary weight 20, second training run")]
    for fname, lab in equ_variants:
        if not (RES / fname).exists():
            continue
        s1 = load(fname)
        for c, g in s1.groupby("case", sort=False):
            im = [v for q in g.quantity.unique() if q in MINERALS for v in val(g, "∫ΔM relative error", q)]
            t50 = val(g, "t50 relative error")
            rows.append([f"{LABEL[c]}, {lab}", f"{val(g, 'node NSE').min():.3f}", rng(t50), rng(im)])
    for c in K2D:
        for tag, lab in (("ebties7", "run 2"), ("ebties13", "run 3")):
            fp = RES / f"acceptance_{c}_{tag}_ctp120k.csv"
            if not fp.exists():
                continue
            g = load(fp.name)
            mins = [q for q in g.quantity.unique() if q in MINERALS]
            im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
            rows.append([f"{LABEL[c]}, correction-based PINN, {lab}", f"{val(g, 'node NSE').min():.3f}", rng(val(g, "t50 relative error")),
                         rng(im)])
    for c in K2D:
        for tag, lab in (("lt1r025", "run 1"), ("lt1r025s7", "run 2")):
            g = load(f"acceptance_{c}_{tag}_ctp120k.csv")
            mins = [q for q in g.quantity.unique() if q in MINERALS]
            im = np.concatenate([val(g, "∫ΔM relative error", q) for q in mins])
            rows.append([f"{LABEL[c]}, direct PINN, {lab}", f"{val(g, 'node NSE').min():.3f}", rng(val(g, "t50 relative error")),
                         rng(im)])
    g = load("acceptance_K1-2D-Da0.1_eb_ctp120k.csv")
    rows.append(["2-D kinetic, Case 1, Da = 0.1, correction-based PINN with separate A and B corrections",
                 f"{val(g, 'node NSE').min():.3f}",
                 rng(val(g, "t50 relative error")), rng(val(g, "∫ΔM relative error", "AB"))])
    rows.append(["2-D kinetic, Case 1, Da = 0.1, conservative control", f"{val(ctrl, 'node NSE').min():.3f}",
                 rng(val(ctrl, "t50 relative error")), rng(val(ctrl, "∫ΔM relative error", "AB"))])
    add_table(doc, "Table S4. Second training runs and variants: lowest node NSE, range of the t50 errors and error of "
                   "the domain integral of ΔP.",
              ["PINN", "Lowest node NSE", "t50 error (%)", "Error of ∫ΔP (%)"], rows, [9.0, 2.2, 2.6, 2.6],
              note="The 2-D equilibrium network serves E1–E3. The network of the paper imposes the zero-gradient "
                   "condition at the lateral boundaries exactly and weights the inflow boundary and initial conditions by 300 and "
                   "150 (Section 3.5); the other 2-D equilibrium rows are the earlier configurations, with the inlet "
                   "and initial conditions weighted by 20 and 10, a causality parameter of 0.1 and 2000 inlet points per iteration. A second training run differs from the first only "
                   "in the random initialization and sampling. Run 1 of the 2-D kinetic direct PINNs "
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
    add_table(doc, "Table S5. CORE2D discretization-error estimate for the kinetic cases (NRMSE over all mesh nodes, %): differences from the base run "
                   "for half the time step (Δt) and for a changed mesh in x and y (1-D: half the element size; 2-D: "
                   "twice the element size), and their sum.",
              ["Case", "Quantity", "Δt", "x", "y", "Sum"], rows, [5.2, 2.2, 1.8, 1.8, 1.8, 1.8],
              note="Differences are Richardson-scaled assuming first-order convergence (factor 2 for Δt/2 and the 1-D Δx/2, and 1 for "
                   "the 2-D 2Δx and 2Δy), which gives a conservative estimate.")

    # S6 -------------------------------------------------------------------
    rows = []
    for c, g in ref.groupby("case", sort=False):
        name = c.replace(" exact", "")
        sol = [q for q in g.quantity.unique() if q not in MINERALS]
        mins = [q for q in g.quantity.unique() if q in MINERALS]
        rows.append([LABEL[name].replace("2-D equilibrium, ", ""),
                     rng(val(g, "t50 relative error")), f"{val(g, 'node NSE').min():.4f}",
                     rng(np.concatenate([val(g, "∫ΔM relative error", q) for q in mins]))])
    add_table(doc, "Table S6. Semi-analytical solution (analytical mixing ratio with the mixing-ratio rate) against "
                   "CORE2D for the 2-D equilibrium cases, on the plume centerline.",
              ["Case", "t50 error (%)", "Lowest node NSE", "Error of ∫ΔP (%)"], rows,
              [3.0, 4.6, 4.6, 4.6],
              note="The inert tracer C is included in E1 and E2.")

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
                                  ("balance_exact", "2-D equilibrium E1, analytical mixing ratio", eb["P_rate_exact_300"])):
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
                   "the zero-gradient condition at the lateral boundaries exactly.")

    # S8 -------------------------------------------------------------------
    gl = json.load(open(rev / "audit_A_equ2d_B_gradients.json", encoding="utf-8"))["B_lines"]
    rows = []
    for r in gl:
        wr = 0.5 * (r["ratio_width_lo"] + r["ratio_width_hi"])
        cr = (r["pinn_f_centre"] - r["pinn_f_wall"]) / (r["exact_f_centre"] - r["exact_f_wall"])
        rows.append([f"{r['t']:g}", f"{r['x']:g}", f"{r['ratio_int_ay2']:.2f}", f"{r['ratio_int_ax2']:.2f}",
                     f"{r['ratio_int_rate']:.2f}", f"{wr:.2f}", f"{cr:.2f}", f"{cr ** 2 / wr:.2f}"])
    add_table(doc, "Table S8. 2-D equilibrium case E1: ratios of PINN to semi-analytical values of the "
                   "integrals across the domain width of (∂a/∂y)² and (∂a/∂x)², of the mineral rate, of the 10–90% "
                   "width of the mixing zones and of the change in mixing ratio across them, at four distances from "
                   "the inlet.",
              ["t (d)", "x (dm)", "∫(∂a/∂y)² dy", "∫(∂a/∂x)² dy", "∫rate dy", "Width", "Contrast",
               "Contrast² / width"], rows, [1.2, 1.2, 2.2, 2.2, 1.8, 1.6, 1.8, 2.4],
              note="For an error-function edge, ∫(∂a/∂y)² dy is proportional to the square of the contrast divided by "
                   "the width; the last column is this prediction from the measured width and contrast.")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    zoom = doc.settings.element.find(qn("w:zoom"))
    if zoom is not None and zoom.get(qn("w:percent")) is None:
        zoom.set(qn("w:percent"), "100")  # required by the schema; python-docx's template omits it
    doc.save(OUT)
    print("written", OUT)


if __name__ == "__main__":
    main()
