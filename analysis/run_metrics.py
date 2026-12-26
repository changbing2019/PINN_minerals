"""
Compute PINN vs. CORE2D error metrics and write them to CSV.

Usage (from the project root, with the `pytorchgpu` env):

    python analysis/run_metrics.py
    python analysis/run_metrics.py --out analysis/results --device cuda

Output
------
    analysis/results/metrics_long.csv    one row per (case, quantity)
    analysis/results/metrics_table.csv   wide RMSE table, manuscript-ready

Comparison is made at the three CORE2D observation nodes (x = 2, 4, 7 dm) over
the time window the network was actually trained on.  Where the CORE2D run
extends past that window the extra time is EXCLUDED and reported in the
`t_end` / `ref_t_end` columns, so a truncated comparison can never be mistaken
for a complete one.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from core2d_io import find_core2d_pair, read_core2d          # noqa: E402
from metrics import compute_metrics                           # noqa: E402
from pinn_loader import load_sequential_mlp                   # noqa: E402
import cases_equ1d                                            # noqa: E402


def evaluate_equ1d_case(case, device="cpu"):
    """Return a list of metric rows for one 1-D equilibrium case."""
    rows = []
    spt_path, mit_path = find_core2d_pair(case.core2d_dir)
    spt = read_core2d(spt_path)
    mit = read_core2d(mit_path)

    model = load_sequential_mlp(case.model_path, prefix="net", device=device)

    node_x = spt.node_positions()
    ref_t_end = spt.t_max

    # ---------------- aqueous species ----------------
    for pinn_sp, core_sp in case.species_map.items():
        preds, refs, times_used = [], [], []
        for node in spt.nodes:
            t, ref = spt.series(node, core_sp)
            keep = t <= case.t_max + 1e-9
            t, ref = t[keep], ref[keep]
            if t.size == 0:
                continue
            x = np.full_like(t, node_x[node])
            u, _ = cases_equ1d.predict_u(
                model, x, t, case.x_max, case.t_max, device=device
            )
            species, _ = case.speciation(u)
            preds.append(species[pinn_sp])
            refs.append(ref)
            times_used.append(t)

        if not preds:
            continue
        m = compute_metrics(np.concatenate(preds), np.concatenate(refs))
        rows.append(dict(
            case=case.name, kind="aqueous", quantity=core_sp,
            pinn_var=pinn_sp, t_end=case.t_max, ref_t_end=ref_t_end, **m,
        ))

    # ---------------- mineral ----------------
    for label, cols in case.mineral_map.items():
        missing = [c for c in cols if c not in mit.species]
        if missing:
            rows.append(dict(
                case=case.name, kind="mineral", quantity=label,
                pinn_var="P", t_end=case.t_max, ref_t_end=mit.t_max,
                n=0, rmse=np.nan, mae=np.nan, nrmse=np.nan, r2=np.nan,
                ref_min=np.nan, ref_max=np.nan, n_dropped=0,
                note=f"CORE2D columns missing: {missing}",
            ))
            continue

        # common time vector across nodes, truncated to the training window
        t_all, _ = mit.series(mit.nodes[0], cols[0])
        t_all = t_all[t_all <= case.t_max + 1e-9]
        if t_all.size == 0:
            continue

        xs = [node_x[n] for n in mit.nodes]
        P = cases_equ1d.mineral_profile(model, case, xs, t_all, device=device)

        preds, refs = [], []
        for i, node in enumerate(mit.nodes):
            ref = np.zeros_like(t_all)
            for c in cols:
                tt, vv = mit.series(node, c)
                ref = ref + np.interp(t_all, tt, vv)
            preds.append(P[i])
            refs.append(ref)

        m = compute_metrics(np.concatenate(preds), np.concatenate(refs))
        rows.append(dict(
            case=case.name, kind="mineral", quantity=label,
            pinn_var="P", t_end=case.t_max, ref_t_end=mit.t_max, **m,
        ))

    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="analysis/results")
    ap.add_argument("--device", default="cpu")
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    all_rows, skipped = [], []

    for case in cases_equ1d.build_registry():
        if not case.exists():
            skipped.append((case.name, "missing model or CORE2D directory"))
            continue
        try:
            rows = evaluate_equ1d_case(case, device=args.device)
            all_rows.extend(rows)
            print(f"[ok]   {case.name}: {len(rows)} quantities")
            for n in case.notes:
                print(f"         note: {n}")
        except Exception as exc:                      # noqa: BLE001
            skipped.append((case.name, f"{type(exc).__name__}: {exc}"))
            print(f"[FAIL] {case.name}: {type(exc).__name__}: {exc}")

    if not all_rows:
        print("\nNo metrics produced.")
        for name, why in skipped:
            print(f"  - {name}: {why}")
        return 1

    df = pd.DataFrame(all_rows)
    lead = ["case", "kind", "quantity", "pinn_var", "n",
            "rmse", "mae", "nrmse", "r2", "ref_min", "ref_max",
            "t_end", "ref_t_end"]
    df = df[[c for c in lead if c in df.columns]
            + [c for c in df.columns if c not in lead]]

    long_path = out_dir / "metrics_long.csv"
    df.to_csv(long_path, index=False)

    wide = df.pivot_table(index="case", columns="quantity",
                          values="rmse", aggfunc="first")
    wide_path = out_dir / "metrics_table.csv"
    wide.to_csv(wide_path)

    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", 50)
    print("\n================ RMSE / MAE summary ================")
    print(df[["case", "kind", "quantity", "n", "rmse", "mae",
              "nrmse", "r2"]].to_string(index=False))
    print(f"\nwrote {long_path}")
    print(f"wrote {wide_path}")

    if skipped:
        print("\nSkipped:")
        for name, why in skipped:
            print(f"  - {name}: {why}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
