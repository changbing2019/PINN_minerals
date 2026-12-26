"""Task 6: break-even number of forward runs, N* = T_train / (t_CORE2D - t_inference).

Applies only to a HYPOTHETICAL parametric network of the same training cost: the paper's PINNs are
trained for one parameter set and replace no other simulation.  Inference = all 61 snapshots
(timing.csv); for the equilibrium networks the mineral time integration is added.
Training times: analysis/results/review/timing_sources.csv (log timestamps; GPU shared by up to four jobs).
CORE2D times: 'Elapsed CPU time' in each deck's console.log.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]          # analysis/results/review
tm = pd.read_csv(REV / "timing.csv")

CASES = {  # name: (training h, CORE2D s, timing rows to add)
    "K1-2D-Da0.1": ((205.8 + 83.9) / 60, 6.71, ["all 61 snapshots"]),
    "K1-2D-Da1": ((333.6 + 172.6) / 60, 7.03, ["all 61 snapshots"]),
    "K1-2D-Da10": ((333.8 + 172.5) / 60, 7.00, ["all 61 snapshots"]),
    "K2-2D": ((337.3 + 171.3) / 60, 6.87, ["all 61 snapshots"]),
    "K3-2D": ((448.3 + 120.6) / 60, 7.27, ["all 61 snapshots"]),
    "K1-1D-Da0.1": (1.40, 1.69, ["all 61 snapshots"]),
    "K1-1D-Da10": (1.27, 1.69, ["all 61 snapshots"]),
    "K3-1D": (1.23, 1.76, ["all 61 snapshots"]),
    "E1-2D": (3.82, 8.86, ["all 61 snapshots (aqueous)", "mineral 0-300 d"]),
    "E1-1D": (4.2 / 60, 2.72, ["all 61 snapshots (aqueous)", "mineral, all snapshots"]),
    "E2-1D": (4.5 / 60, 2.70, ["all 61 snapshots (aqueous)", "mineral, all snapshots"]),
}
rows = []
for name, (th, tc, tasks) in CASES.items():
    for dev, thr in (("cuda", "-"), ("cpu", "8"), ("cpu", "1")):
        sel = tm[(tm.model == name) & (tm.device == dev) & (tm.threads.astype(str) == thr)]
        ti = sum(float(sel[sel.task.str.startswith(t)].median_s.iloc[0]) for t in tasks)
        n = th * 3600 / (tc - ti) if tc > ti else float("inf")
        rows.append(dict(model=name, train_h=round(th, 2), core2d_s=tc, device=f"{dev}/{thr}",
                         inference_s=round(ti, 3), breakeven_runs=n if n == float("inf") else int(round(n))))
df = pd.DataFrame(rows)
df.to_csv(REV / "breakeven.csv", index=False)
print(df.to_string(index=False))
