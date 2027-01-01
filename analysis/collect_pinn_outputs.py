"""
Collect PINN and CORE2D values for the manuscript's parity figure, domain-wide relative L2 errors and the
time series of the domain integral of dP (2026-12-31).  Uses the same models, CORE2D runs and prediction code
as the official scoring scripts (rescore_kinetic.py, run_acceptance_equ1d.py, equ2d_exact_reference.py --obs
centre), by wrapping acceptance.evaluate; the official scoring files are NOT rewritten.

Outputs (analysis/results/):
  pinn_outputs_nodes.npz    node time series (CORE2D and PINN) per case and quantity, with x and time
  pinn_outputs_domain.csv   relative L2 error over all mesh nodes and output times t > 0 (minerals without CORE2D's
                            inflow nodes), per case, model and quantity
  pinn_outputs_integral.csv domain integral of dP (without inflow nodes) at every output time, CORE2D and PINN

Run with the pytorchgpu Python:  python analysis/collect_pinn_outputs.py [--only kinetic|direct|equ1d|equ2d]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acceptance  # noqa: E402

RES = HERE / "results"
NODES, DOMAIN, INTEG = {}, [], []
K2D_DECK = {"K1-2D-Da0.1": (1, "K1_k1e-3"), "K1-2D-Da1": (1, "K1_k1e-2"), "K1-2D-Da10": (1, "K1_k1e-1"),
            "K2-2D": (2, "K2_k1e-3"), "K3-2D": (3, "K3_k1e-3")}


def make_capture(model_label):
    def capture(case, predict, run_dir, solutes, minerals=(), *, t_end=np.inf, **kw):
        ref = acceptance.Reference.load(run_dir, solutes, minerals, t_end)
        s, f = ref.series, ref.fields
        ps = acceptance._predict_frame(predict, s, ref.quantities)
        pf = acceptance._predict_frame(predict, f, ref.quantities)
        key = f"{case}|{model_label}"
        NODES[f"{key}|x"] = s.x.to_numpy(float)
        NODES[f"{key}|time"] = s.time.to_numpy(float)
        inlet = (f.x <= f.x.min() + 1e-9).to_numpy()
        late = (f.time > acceptance.T0_TOL).to_numpy()
        for q in ref.quantities:
            NODES[f"{key}|{q}|core2d"] = s[q].to_numpy(float)
            NODES[f"{key}|{q}|pinn"] = np.asarray(ps[q], float)
            NODES[f"{key}|{q}|range"] = np.array([ref.field_range(q)])
            m = late & (~inlet if ref.kind(q) == "mineral" else True)
            r, p = f[q].to_numpy(float)[m], np.asarray(pf[q], float)[m]
            DOMAIN.append(dict(case=case, model=model_label, quantity=q, kind=ref.kind(q),
                               rel_l2=float(np.linalg.norm(p - r) / np.linalg.norm(r)), n=int(m.sum())))
        for q in ref.minerals:
            for t in np.sort(f.time.unique()):
                at = (f.time == t).to_numpy() & ~inlet
                snap = f[at]
                INTEG.append(dict(case=case, model=model_label, quantity=q, time=float(t),
                                  core2d=acceptance._domain_integral(snap, q),
                                  pinn=acceptance._domain_integral(snap.assign(**{q: np.asarray(pf[q], float)[at]}),
                                                                   q)))
        print(f"  captured {key}", flush=True)
        return pd.DataFrame({"case": [case], "check": ["captured"], "passed": [np.nan]})
    return capture


def run_kinetic(direct=False):
    import run_acceptance as ra
    src = (HERE / "rescore_kinetic.py").read_text(encoding="utf-8")
    ns = {"K1D": ra.K1D, "K2D": ra.K2D}
    exec(src[src.index("CKPTS = {"):src.index("ap = argparse")], ns)
    ck = ns["CKPTS"]
    if direct:
        ra.evaluate = make_capture("direct PINN")
        for name, (case, deck) in K2D_DECK.items():
            p = ra.K2D / f"Case{case}" / f"models_{deck}_lt1r025_causal_then_plain_120k" / "phase2_model.pth"
            print(name, ra.run_case(name, p)[1], flush=True)
    else:
        for name, p in ck.items():
            ra.evaluate = make_capture("kinetic PINN" if "1D" in name else "correction PINN")
            print(name, ra.run_case(name, p)[1], flush=True)


def run_control():
    """Conservative control: the correction PINN of Case 1, Da = 0.1 with zero output (check_reproduction.py)."""
    import math, tempfile
    import torch
    import run_acceptance as ra
    from pinn_adapters import load_script
    ck = ra.K2D / "Case1" / "models_K1_k1e-3_ebtie_causal_then_plain_120k" / "phase2_model.pth"
    script = ra.K2D / "Case1" / "Case1_pinn2D_mineralKin.py"
    deck = HERE.parent / "2Dcases" / "harmonized" / "K1_k1e-3"
    m_ic = float(load_script(script, deck=deck)["M_ic"])
    sd = torch.load(ck, map_location="cpu", weights_only=True)
    w = [k for k in sd if k.endswith("ste.weight")]
    assert len(w) == 1, w
    b = w[0].replace("weight", "bias")
    sd[w[0]].zero_(); sd[b].zero_(); sd[b][2] = math.log(math.expm1(m_ic))
    ck0 = Path(tempfile.mkdtemp()) / "phase2_model.pth"
    torch.save(sd, ck0)
    ra.evaluate = make_capture("conservative control")
    print(ra.run_case("K1-2D-Da0.1", ck0)[1], flush=True)


def run_equ1d():
    import run_acceptance_equ1d as e1
    import cases_equ1d
    from pinn_loader import load_sequential_mlp
    e1.evaluate = make_capture("equilibrium PINN")
    for case, tag in zip(cases_equ1d.build_registry(), ("E1-1D", "E2-1D", "E3-1D")):
        model = load_sequential_mlp(case.model_path, prefix="net", device="cpu")
        predict, mineral = e1.make_predict(case, model)
        e1.evaluate(tag, predict, case.core2d_dir, list(case.species_map.values()), [mineral], t_end=e1.T_END)


def run_equ2d():
    import equ2d_exact_reference as E
    cap_pn, cap_ex = make_capture("equilibrium PINN"), make_capture("semi-analytical")
    E.evaluate = lambda case, *a, **k: (cap_ex if case.endswith(" exact") else cap_pn)(
        case.replace(" exact", ""), *a, **k)
    for name in ("E1-2D", "E2-2D", "E3-2D"):
        E.run_case(name, obs="centre")


def save(tag):
    np.savez_compressed(RES / f"pinn_outputs_nodes_{tag}.npz", **NODES)
    pd.DataFrame(DOMAIN).to_csv(RES / f"pinn_outputs_domain_{tag}.csv", index=False)
    pd.DataFrame(INTEG).to_csv(RES / f"pinn_outputs_integral_{tag}.csv", index=False)


def merge():
    """Combine the per-group files into pinn_outputs_nodes.npz, _domain.csv and _integral.csv."""
    nodes, dom, integ = {}, [], []
    for tag in ("kinetic", "direct", "control", "equ1d", "equ2d"):
        z = np.load(RES / f"pinn_outputs_nodes_{tag}.npz")
        nodes.update({k: z[k] for k in z.files})
        dom.append(pd.read_csv(RES / f"pinn_outputs_domain_{tag}.csv"))
        integ.append(pd.read_csv(RES / f"pinn_outputs_integral_{tag}.csv"))
    np.savez_compressed(RES / "pinn_outputs_nodes.npz", **nodes)
    pd.concat(dom).to_csv(RES / "pinn_outputs_domain.csv", index=False)
    pd.concat(integ).to_csv(RES / "pinn_outputs_integral.csv", index=False)
    print("merged")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["kinetic", "direct", "control", "equ1d", "equ2d", "merge"], required=True)
    a = ap.parse_args()
    if a.only == "merge":
        merge()
    else:
        {"kinetic": run_kinetic, "direct": lambda: run_kinetic(True), "control": run_control, "equ1d": run_equ1d,
         "equ2d": run_equ2d}[a.only]()
        save(a.only)
        print("done", a.only)
