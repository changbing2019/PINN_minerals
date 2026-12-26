"""
Acceptance test for the 2-D equilibrium PINNs (2Dcases/Equ/case{1,2,3}).

These networks predict only the mixing ratio a(x, y, t) (De Simoni et al.); the
solutes follow from the analytic speciation compute_species(a) in each script.
So only the solute checks of acceptance.py apply (node NRMSE, NSE, t50, field
NRMSE), with the same thresholds as the kinetic cases.  The mineral checks need
the reaction rate, which the equilibrium PINN gives only through derivatives of
a, and the kinetic-signal check has no meaning here; both are left out.

    python analysis/run_acceptance_equ2d.py                       # all three
    python analysis/run_acceptance_equ2d.py --case E1-2D --ckpt path/to/model.pth --out results/x
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from acceptance import evaluate, summarize, write_report  # noqa: E402
from pinn_adapters import load_script  # noqa: E402

EQ2D = ROOT / "2Dcases" / "Equ"
#  name: (script, default checkpoint, CORE2D run, solute names in compute_species order)
CASES = {
    "E1-2D": (EQ2D / "case1/pinn_2D_DeSimoni_V4.py", EQ2D / "case1/model/pinn_desimoni_v4_final.pth",
              EQ2D / "case1/CORE2D", ["A+", "B-"]),
    "E2-2D": (EQ2D / "case2/pinn_2D_DeSimoni_V5_case2.py", EQ2D / "case2/model/pinn_case2_final.pth",
              EQ2D / "case2/CORE2D", ["A+", "B-2"]),
    "E3-2D": (EQ2D / "case3/pinn_2D_DeSimoni_V6_case3.py", EQ2D / "case3/model/pinn_case3_final.pth",
              EQ2D / "case3/core2d", ["A+", "B-", "C+"]),
}


def equilibrium_2d(script, ckpt, names, batch=20000):
    g = load_script(script)
    model = g["PINN"](hidden=256, n_layers=5, n_fourier=64)
    sd = torch.load(ckpt, map_location="cpu", weights_only=True)
    model.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in sd.items()}, strict=True)
    model.eval()
    Tmax = float(g["Tmax"])

    def predict(x, y, t):
        cols = [np.asarray(a, np.float32).reshape(-1, 1) for a in (x, y, np.asarray(t) / Tmax)]
        with torch.no_grad():
            a = np.concatenate([model(*(torch.tensor(c[i:i + batch]) for c in cols)).numpy()
                                for i in range(0, len(cols[0]), batch)])
        sp = g["compute_species"](a.astype(np.float64))
        return {n: np.asarray(c).ravel() for n, c in zip(names, sp)}

    predict.t_end = Tmax
    return predict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", choices=list(CASES), action="append")
    ap.add_argument("--ckpt", help="checkpoint (only with a single --case)")
    ap.add_argument("--out", default=str(HERE / "results" / "acceptance_equ2d"), help="report path without suffix")
    args = ap.parse_args()
    names = args.case or list(CASES)
    if args.ckpt and len(names) != 1:
        ap.error("--ckpt needs exactly one --case")
    frames = []
    for name in names:
        script, ckpt, run, solutes = CASES[name]
        ckpt = Path(args.ckpt) if args.ckpt else ckpt
        pred = equilibrium_2d(script, ckpt, solutes)
        res = evaluate(name, pred, run, solutes, (), t_end=pred.t_end)
        res["ckpt"] = str(ckpt)
        frames.append(res)
    import pandas as pd
    results = pd.concat(frames, ignore_index=True)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(out.with_name(out.name + ".csv"), index=False)
    write_report(results, out.with_name(out.name + ".md"), title="2-D equilibrium PINN acceptance against CORE2D (solutes)")
    print(summarize(results).to_string(index=False))


if __name__ == "__main__":
    main()
