"""
Acceptance test (acceptance.py, same frozen criteria) for the three 1-D *equilibrium* PINNs over 0-300 d
(2026-12-24).  Until now these were only scored with plain metrics (run_metrics.py, PROJECT_STATUS §5).

The networks predict the conservative component u; species follow from mass action and the mineral
from the time integral of the De Simoni rate (cases_equ1d.py).  E3's single rate gives only the TOTAL
of AB(s) + CB(s), so E3 is scored against CORE2D's sum "AB+CB".

No discretization runs or equilibrium twin exist for these cases, so thresholds are not relaxed and the
kinetic-signal check does not apply.

    python analysis/run_acceptance_equ1d.py      ->  analysis/results/acceptance_equ1d.{md,csv}
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acceptance  # noqa: E402
import cases_equ1d  # noqa: E402
from acceptance import evaluate, summarize, write_report  # noqa: E402
from pinn_loader import load_sequential_mlp  # noqa: E402

T_END = 300.0
_load = acceptance.Reference.load.__func__


def _load_with_sum(cls, run_dir, solutes, minerals, t_end=np.inf):
    """Reference.load that understands the pseudo-mineral 'AB+CB'."""
    if "AB+CB" not in minerals:
        return _load(cls, run_dir, solutes, minerals, t_end)
    ref = _load(cls, run_dir, solutes, ["AB", "CB"], t_end)
    for df in (ref.series, ref.fields):
        df["AB+CB"] = df["AB"] + df["CB"]
        df.drop(columns=["AB", "CB"], inplace=True)
    ref.minerals = ["AB+CB"]
    return ref


acceptance.Reference.load = classmethod(_load_with_sum)


def make_predict(case, model):
    mineral = "AB+CB" if len(list(case.mineral_map.values())[0]) > 1 else list(case.mineral_map.values())[0][0]
    t_grid = np.linspace(0.0, T_END, 1201)

    def predict(x, y, t):
        x, t = np.asarray(x, float), np.asarray(t, float)
        u, _ = cases_equ1d.predict_u(model, x, t, case.x_max, case.t_max)
        sp, _ = case.speciation(u)
        out = {case.species_map[k]: v for k, v in sp.items() if k in case.species_map}
        ux = np.unique(x)
        P = cases_equ1d.mineral_profile(model, case, ux, t_grid, n_steps=len(t_grid))
        idx = np.searchsorted(ux, x)
        out[mineral] = np.array([np.interp(ti, t_grid, P[i]) for i, ti in zip(idx, t)])
        return out

    return predict, mineral


def main():
    frames, status = [], []
    for case, tag in zip(cases_equ1d.build_registry(), ("E1-1D", "E2-1D", "E3-1D")):
        model = load_sequential_mlp(case.model_path, prefix="net", device="cpu")
        predict, mineral = make_predict(case, model)
        solutes = list(case.species_map.values())
        res = evaluate(tag, predict, case.core2d_dir, solutes, [mineral], t_end=T_END)
        frames.append(res)
        status.append((tag, str(case.model_path.relative_to(HERE.parent))))
        print(tag, int((res.passed == False).sum()), "failed of", int(res.passed.notna().sum()), flush=True)  # noqa: E712
    results = pd.concat(frames, ignore_index=True)
    path = write_report(results, HERE / "results" / "acceptance_equ1d",
                        title="PINN acceptance against CORE2D: 1-D equilibrium cases (0-300 d)")
    with path.open("a", encoding="utf-8") as f:
        f.write("\n## Models scored\n\n| case | checkpoint |\n|---|---|\n")
        f.writelines(f"| {n} | {m} |\n" for n, m in status)
        f.write("\nE3: the De Simoni rate gives total precipitation only; scored against CORE2D AB + CB.\n")
    print(summarize(results).to_string(index=False))
    print("report:", path)


if __name__ == "__main__":
    main()
