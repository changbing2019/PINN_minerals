"""
Verify the harmonized 2-D kinetic CORE2D runs.

Checks:
  0. E*_ref reproduce the original equilibrium runs (only output control was
     changed, so the OUTspx / OUTmix fields must be identical)
  1. Omega(t=0) == 1 everywhere, and Omega of both inflow waters
  2. k_eff, fitted over the whole field from consecutive OUTspx/OUTmix
     snapshots:  [dM(t2) - dM(t1)] / (t2 - t1)  vs  k * mean(Omega - 1)
  3. mineral behaviour (range, domain integral of dM at t = 300 d)
  4. distance from the equilibrium twin: aqueous RMSE over the whole field,
     centreline time series, and the domain-integrated mineral change

Usage:  python 2Dcases/harmonized/check_runs.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EQU = HERE.parent / "Equ"
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from metrics import compute_metrics  # noqa: E402

AB = (0.1, {"A+": 1, "B-": 1})
RUNS = {
    #  name       {mineral: target k}            {mineral: (K, {ion: nu})}                   twin
    "K1_k1e-3": ({"AB": 1e-3},               {"AB": AB},                                  "E1_ref"),
    "K1_k1e-2": ({"AB": 1e-2},               {"AB": AB},                                  "E1_ref"),
    "K1_k1e-1": ({"AB": 1e-1},               {"AB": AB},                                  "E1_ref"),
    "K2_k1e-3": ({"A2B": 1e-3},              {"A2B": (0.005, {"A+": 2, "B-2": 1})},       "E2_ref"),
    "K3_k1e-3": ({"AB": 1e-3, "CB": 2e-3},   {"AB": AB, "CB": (0.01, {"C+": 1, "B-": 1})}, "E3_ref"),
}
ORIGINAL = {"E1_ref": EQU / "case1/CORE2D", "E2_ref": EQU / "case2/CORE2D",
            "E3_ref": EQU / "case3/core2d"}
OMEGA_MIN_DEV = 0.02
DX = DY = 0.2   # uniform 51 x 21 grid


def read_snapshots(path: Path) -> dict[float, pd.DataFrame]:
    """OUTspx / OUTmix: blocks headed '# Time ==> t', columns from '# Node ...'."""
    blocks, t, cols, rows = {}, None, None, []

    def flush():
        if t is not None and rows:
            blocks[t] = pd.DataFrame(rows, columns=cols)

    for line in path.read_text(encoding="latin-1").splitlines():
        m = re.match(r"#\s*Time ==>\s*(\S+)", line)
        if m:
            flush()
            t, rows = float(m.group(1)), []
            continue
        if line.startswith("# Node"):
            cols = line[1:].split()
            continue
        if line.startswith("#") or not line.strip() or t is None:
            continue
        vals = [float(v) for v in line.split()]
        if len(vals) != len(cols):
            raise ValueError(f"{path}: {len(vals)} values for {len(cols)} columns at t={t}")
        rows.append(vals)
    flush()
    return blocks


def read_series(path: Path) -> pd.DataFrame:
    """OUTspt / OUTmit: one row per (node, time)."""
    cols, rows = None, []
    for line in path.read_text(encoding="latin-1").splitlines():
        if line.startswith("# Node"):
            cols = line[1:].split()
            continue
        if line.startswith("#") or not line.strip() or cols is None:
            continue
        rows.append([float(v) for v in line.split()])
    return pd.DataFrame(rows, columns=cols)


def omega(df: pd.DataFrame, K: float, ions: dict) -> np.ndarray:
    om = np.ones(len(df))
    for ion, nu in ions.items():
        om = om * df[ion].to_numpy() ** nu
    return om / K


def domain_integral(df: pd.DataFrame, col: str) -> float:
    g = df.pivot_table(index="Y(dm)", columns="X(dm)", values=col).to_numpy()
    return float(np.trapz(np.trapz(g, dx=DX, axis=1), dx=DY))


def load(run: str):
    d = HERE / run
    return (read_snapshots(d / "OUTspx.out"), read_snapshots(d / "OUTmix.out"),
            read_series(d / "OUTspt.out"), read_series(d / "OUTmit.out"))


def main():
    pd.set_option("display.width", 220)
    pd.set_option("display.float_format", lambda v: f"{v:.4g}")

    # ---- 0. reference re-runs reproduce the originals
    rows0 = []
    for ref, orig in ORIGINAL.items():
        for fname in ("OUTspx.out", "OUTmix.out"):
            a, b = read_snapshots(HERE / ref / fname), read_snapshots(orig / fname)
            common = [c for c in b[min(b)].columns if c in a[min(a)].columns]
            diff = max(np.abs(a[t][common].to_numpy() - b[t][common].to_numpy()).max()
                       for t in b)
            rows0.append(dict(ref=ref, file=fname, snapshots=f"{len(a)}/{len(b)}",
                              columns_compared=" ".join(common[3:]), max_abs_diff=diff))
    print("=== 0. Equilibrium re-runs vs original 2Dcases/Equ outputs ===")
    print(pd.DataFrame(rows0).to_string(index=False))

    rows_k, rows_conv = [], []
    cache = {}
    for name, (k_target, minerals, twin) in RUNS.items():
        spx, mix, spt, mit = load(name)
        if twin not in cache:
            cache[twin] = load(twin)
        espx, emix, espt, emit = cache[twin]
        times = sorted(spx)
        t_end = times[-1]

        for mname, (K, ions) in minerals.items():
            om0 = omega(spx[times[0]], K, ions)
            last = spx[t_end]
            inlet = last[last["X(dm)"] == 0.0]
            om_in = omega(inlet, K, ions)

            ks = []
            for t1, t2 in zip(times[:-1], times[1:]):
                a, b = spx[t1], spx[t2]
                interior = (a["X(dm)"] > 0).to_numpy()
                om_mid = 0.5 * (omega(a, K, ions) + omega(b, K, ions))
                dmdt = (mix[t2][mname].to_numpy() - mix[t1][mname].to_numpy()) / (t2 - t1)
                sel = interior & (np.abs(om_mid - 1) > OMEGA_MIN_DEV)
                ks.append(dmdt[sel] / (om_mid[sel] - 1))
            ks = np.concatenate(ks)

            dm_end = mix[t_end][mname]
            rows_k.append(dict(
                run=name, mineral=mname,
                omega0_min=om0.min(), omega0_max=om0.max(),
                omega_inflow_min=om_in.min(), omega_inflow_max=om_in.max(),
                omega_field_min=min(omega(spx[t], K, ions).min() for t in times),
                omega_field_max=max(omega(spx[t], K, ions).max() for t in times),
                k_target=k_target[mname],
                k_fit_median=np.median(ks) if ks.size else np.nan,
                k_fit_p25=np.percentile(ks, 25) if ks.size else np.nan,
                k_fit_p75=np.percentile(ks, 75) if ks.size else np.nan,
                n_fit=ks.size,
                dM_min=dm_end.min(), dM_max=dm_end.max(),
                dM_centreline_max=mit[mname].abs().max(),
                dM_integral=domain_integral(mix[t_end], mname),
                dM_integral_equ=(domain_integral(emix[max(emix)], mname)
                                 if mname in emix[max(emix)] else np.nan),
            ))

        # ---- 4. distance to the equilibrium twin
        for sp in [c for c in spx[times[0]].columns[4:] if c != "C"]:
            field = compute_metrics(np.concatenate([spx[t][sp].to_numpy() for t in times]),
                                    np.concatenate([espx[t][sp].to_numpy() for t in times]))
            cl = compute_metrics(spt[sp].to_numpy(), espt[sp].to_numpy())
            rows_conv.append(dict(run=name, quantity=sp,
                                  rmse_field=field["rmse"], nrmse_field=field["nrmse"],
                                  rmse_centreline=cl["rmse"], nrmse_centreline=cl["nrmse"]))
        for mname in minerals:
            if mname not in emix[max(emix)]:
                continue
            field = compute_metrics(np.concatenate([mix[t][mname].to_numpy() for t in times]),
                                    np.concatenate([emix[t][mname].to_numpy() for t in times]))
            cl = compute_metrics(mit[mname].to_numpy(), emit[mname].to_numpy())
            rows_conv.append(dict(run=name, quantity=mname,
                                  rmse_field=field["rmse"], nrmse_field=field["nrmse"],
                                  rmse_centreline=cl["rmse"], nrmse_centreline=cl["nrmse"]))

    kdf, cdf = pd.DataFrame(rows_k), pd.DataFrame(rows_conv)
    print("\n=== 1-3. Saturation, fitted rate, mineral change (mol/L, + = precipitation) ===")
    print(kdf.T.to_string(header=False))
    print("\n=== 4. Distance from the equilibrium twin (same waters, same nodes) ===")
    print(cdf.to_string(index=False))

    pd.DataFrame(rows0).to_csv(HERE / "reference_reproduction.csv", index=False)
    kdf.to_csv(HERE / "check_results.csv", index=False)
    cdf.to_csv(HERE / "convergence_vs_equilibrium.csv", index=False)
    print(f"\nwrote reference_reproduction.csv, check_results.csv, "
          f"convergence_vs_equilibrium.csv in {HERE}")


if __name__ == "__main__":
    main()
