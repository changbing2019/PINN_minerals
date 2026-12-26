"""
Run the acceptance test (acceptance.py) on every kinetic PINN that has a
checkpoint, and write analysis/results/acceptance.{md,csv}.

    python analysis/run_acceptance.py                       # every registered case
    python analysis/run_acceptance.py --case K1-1D-Da0.1 --ckpt path/to/model_final.pt

Checkpoint convention (what the registry looks for):
    1-D: mineralreaction_kin/models_<run>/model_final.pt        e.g. models_K1_k1e-2
    2-D: 2Dcases/kin/CaseN/models_<run>/phase2_model.pth
Discretization runs <run>_disc_t / _disc_x / _disc_y next to the run (built by
2Dcases/harmonized/discretization_runs.py), if present, set the CORE2D-error
benchmark.  Cases without a checkpoint are listed as
"not trained", never silently skipped.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from acceptance import CRITERIA, DISC_FACTOR, Reference, _common_points, _rmse, evaluate, summarize, write_report  # noqa: E402
from pinn_adapters import kinetic_1d, kinetic_2d  # noqa: E402

K1D, K2D = ROOT / "mineralreaction_kin", ROOT / "2Dcases" / "kin"
H1D, H2D = K1D / "harmonized", ROOT / "2Dcases" / "harmonized"
EQU1D = ROOT / "mineralreactions_equ"

#  name: (dim, case, run dir, solutes, minerals, equilibrium twin)
CASES = {
    "K1-1D-Da0.1": (1, 1, H1D / "K1_k1e-3", ["A+", "B-"], ["AB"], EQU1D / "Case1/core2dv4_mineralEqu_run1"),
    "K1-1D-Da1":   (1, 1, H1D / "K1_k1e-2", ["A+", "B-"], ["AB"], EQU1D / "Case1/core2dv4_mineralEqu_run1"),
    "K1-1D-Da10":  (1, 1, H1D / "K1_k1e-1", ["A+", "B-"], ["AB"], EQU1D / "Case1/core2dv4_mineralEqu_run1"),
    "K2-1D":       (1, 2, H1D / "K2_k1e-3", ["A+", "B-2"], ["A2B"], EQU1D / "Case2/core2dv4_mineralEq_run2"),
    "K3-1D":       (1, 3, H1D / "K3_k1e-3", ["A+", "B-", "C+"], ["AB", "CB"], EQU1D / "Case3/core2dv4_mineralEq_run3"),
    "K1-2D-Da0.1": (2, 1, H2D / "K1_k1e-3", ["A+", "B-"], ["AB"], H2D / "E1_ref"),
    "K1-2D-Da1":   (2, 1, H2D / "K1_k1e-2", ["A+", "B-"], ["AB"], H2D / "E1_ref"),
    "K1-2D-Da10":  (2, 1, H2D / "K1_k1e-1", ["A+", "B-"], ["AB"], H2D / "E1_ref"),
    "K2-2D":       (2, 2, H2D / "K2_k1e-3", ["A+", "B-2"], ["A2B"], H2D / "E2_ref"),
    "K3-2D":       (2, 3, H2D / "K3_k1e-3", ["A+", "B-", "C+"], ["AB", "CB"], H2D / "E3_ref"),
}


def script_and_ckpt(dim, case, run):
    if dim == 1:
        return K1D / f"Case{case}_pinn_mineralKin.py", K1D / f"models_{run.name}" / "model_final.pt"
    return (K2D / f"Case{case}" / f"Case{case}_pinn2D_mineralKin.py",
            K2D / f"Case{case}" / f"models_{run.name}" / "phase2_model.pth")


def run_case(name, ckpt=None):
    dim, case, run, sol, mins, twin = CASES[name]
    script, default_ckpt = script_and_ckpt(dim, case, run)
    ckpt = Path(ckpt) if ckpt else default_ckpt
    if not ckpt.exists():
        return None, f"not trained (no {ckpt.relative_to(ROOT) if ckpt.is_relative_to(ROOT) else ckpt})"
    adapter = kinetic_1d if dim == 1 else kinetic_2d
    predict = adapter(case, script, ckpt, deck=run)
    disc = [d for d in (run.with_name(f"{run.name}_disc_{v}") for v in "txy") if d.exists()]
    res = evaluate(name, predict, run, sol, mins,
                   twin_dir=twin if twin.exists() else None, disc_dirs=disc)
    return res, f"{ckpt.relative_to(ROOT) if ckpt.is_relative_to(ROOT) else ckpt}"


def core2d_error_table(out_dir):
    """CORE2D's own discretization-error estimate for every registered run (no PINN needed)."""
    import json
    rows = []
    for name, (dim, case, run, sol, mins, twin) in CASES.items():
        ref = Reference.load(run, sol, mins)
        disc = sorted(run.parent.glob(f"{run.name}_disc_*"))
        if not disc:
            continue
        row = {"case": name}
        for d in disc:
            f = json.loads((d / "disc.json").read_text())["richardson_factor"]
            pairs, _ = _common_points(ref.fields, Reference.load(d, sol, mins).fields, ref.quantities)
            for q in ref.quantities:
                e = f * _rmse(*pairs[q]) / ref.field_range(q)
                row[f"{q} {d.name.split('_disc_')[1]}"] = e
                row[f"{q} total"] = row.get(f"{q} total", 0.0) + e
        rows.append(row)
    df = pd.DataFrame(rows)
    out = Path(out_dir) / "core2d_discretization"
    df.to_csv(out.with_name(out.name + ".csv"), index=False)
    lines = ["# CORE2D discretization-error estimate (field NRMSE)", "",
             "Sum over directions of the Richardson-scaled difference from the base run "
             "(Δt/2; 1-D Δx/2; 2-D 2Δx, 2Δy; first order assumed, i.e. conservative). "
             f"Acceptance thresholds are relaxed to {DISC_FACTOR:g}× this where it is larger than "
             f"the fixed thresholds (solute {CRITERIA['field_nrmse']['solute']:.0%}, "
             f"mineral {CRITERIA['field_nrmse']['mineral']:.0%}).", "",
             "| case | quantity | Δt | x | y | total | 3 × total |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        for q in [c[:-6] for c in r if c.endswith(" total")]:
            g = lambda v: f"{r[f'{q} {v}']:.2%}" if f"{q} {v}" in r else "–"
            lines.append(f"| {r['case']} | {q} | {g('t')} | {g('x')} | {g('y')} | **{r[f'{q} total']:.2%}** | "
                         f"{DISC_FACTOR * r[f'{q} total']:.1%} |")
    out.with_name(out.name + ".md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", choices=list(CASES), action="append")
    ap.add_argument("--ckpt", help="checkpoint to score (with a single --case)")
    ap.add_argument("--out", default=str(HERE / "results" / "acceptance"))
    ap.add_argument("--core2d-error", action="store_true",
                    help="only tabulate CORE2D's own discretization error (no PINN)")
    args = ap.parse_args()
    if args.core2d_error:
        core2d_error_table(HERE / "results")
        return
    if args.ckpt and (not args.case or len(args.case) != 1):
        ap.error("--ckpt needs exactly one --case")

    frames, status = [], []
    for name in args.case or CASES:
        res, msg = run_case(name, args.ckpt)
        status.append((name, msg))
        print(f"{name:13s} {msg}")
        if res is not None:
            frames.append(res)
    if not frames:
        print("no trained models to score")
        return
    results = pd.concat(frames, ignore_index=True)
    path = write_report(results, args.out)
    with path.open("a", encoding="utf-8") as f:
        f.write("\n## Models scored\n\n| case | checkpoint / status |\n|---|---|\n")
        f.writelines(f"| {n} | {m} |\n" for n, m in status)
    print(summarize(results).to_string(index=False))
    print(f"report: {path}")


if __name__ == "__main__":
    main()
