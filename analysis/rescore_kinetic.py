"""
Score the current kinetic PINNs (causal -> plain, 120k) against CORE2D and write
one combined report, analysis/results/acceptance_kinetic.{md,csv}.

    python analysis/rescore_kinetic.py            # current rule (inflow nodes excluded from mineral checks)
    python analysis/rescore_kinetic.py --all-nodes --out results/acceptance_kinetic_allnodes
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acceptance  # noqa: E402
import run_acceptance as ra  # noqa: E402

K1D, K2D = ra.K1D, ra.K2D
CKPTS = {   # case -> checkpoint of the model reported in the paper
    # 2-D: networks with the tied exact-transport baseline (ebtie, seed 42), the method of the paper; the networks
    # without the baseline (lt1r025, lt1r025s7) are scored separately in results/acceptance_<case>_<tag>_ctp120k.*
    "K1-1D-Da0.1": K1D / "models_K1_k1e-3_causal_then_plain_120k/model_final.pt",
    "K1-1D-Da1":   K1D / "models_K1_k1e-2_causal_then_plain_120k/model_final.pt",
    "K1-1D-Da10":  K1D / "models_K1_k1e-1_w128f16_causal_then_plain_120k/model_final.pt",   # 5x128 + Fourier 16
    "K2-1D":       K1D / "models_K2_k1e-3_causal_then_plain_120k/model_final.pt",
    "K3-1D":       K1D / "models_K3_k1e-3_causal_then_plain_120k/model_final.pt",
    "K1-2D-Da0.1": K2D / "Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K1-2D-Da1":   K2D / "Case1/models_K1_k1e-2_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K1-2D-Da10":  K2D / "Case1/models_K1_k1e-1_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K2-2D":       K2D / "Case2/models_K2_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline (decision 0, 2026-12-24)
    "K3-2D":       K2D / "Case3/models_K3_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",   # tied exact-transport baseline, 2026-12-24
}

ap = argparse.ArgumentParser()
ap.add_argument("--all-nodes", action="store_true", help="old rule: mineral checks include the inflow nodes")
ap.add_argument("--out", default=str(HERE / "results" / "acceptance_kinetic"))
ap.add_argument("--case", action="append", choices=list(CKPTS))
args = ap.parse_args()
if args.all_nodes:
    acceptance.MINERAL_EXCLUDE_INLET = False
    ev = acceptance.evaluate
    ra.evaluate = lambda *a, **k: ev(*a, exclude_inlet=False, **k)

frames, status = [], []
for name in args.case or CKPTS:
    res, msg = ra.run_case(name, CKPTS[name])
    print(f"{name:13s} {msg}", flush=True)
    status.append((name, msg))
    if res is not None:
        frames.append(res)
results = pd.concat(frames, ignore_index=True)
path = acceptance.write_report(results, args.out, title="Kinetic PINNs (causal -> plain, 120k) against CORE2D")
with path.open("a", encoding="utf-8") as f:
    f.write("\n## Models scored\n\n| case | checkpoint |\n|---|---|\n")
    f.writelines(f"| {n} | {m} |\n" for n, m in status)
print(acceptance.summarize(results).to_string(index=False))
print("report:", path)
