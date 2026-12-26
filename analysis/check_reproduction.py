"""
Reproduction check: rescore every PINN reported in the paper from the published checkpoints and CORE2D outputs, and
compare each value with the saved report in analysis/results/.

    python analysis/check_reproduction.py            # everything (about 1-2 h on one GPU)
    python analysis/check_reproduction.py --quick    # one case per group (about 10 min)
    python analysis/check_reproduction.py --only kinetic equ2d

Steps
  consistency  analysis/check_consistency.py: every training script's inputs against its CORE2D deck (0 mismatches)
  kinetic      1-D and 2-D kinetic PINNs of the paper (rescore_kinetic.py -> acceptance_kinetic.csv)
  equ1d        1-D equilibrium PINNs (run_acceptance_equ1d.py -> acceptance_equ1d.csv)
  equ2d        2-D equilibrium PINN and semi-analytical reference on the centerline
               (equ2d_exact_reference.py --obs centre -> acceptance_equ2d_mineral_centre.csv, equ2d_*_centre.csv)
  equ2d_runs   second training run and earlier configurations of the 2-D equilibrium network (Table S4)
  kin2d_runs   2-D kinetic PINNs with the baseline (three runs), without it (two runs), untied correction,
               and the untrained baseline (no reaction)
  core2d       CORE2D discretization-error estimate (run_acceptance.py --core2d-error -> core2d_discretization.csv)

Every report is written to a temporary folder or, where a script has a fixed output, the saved file is restored
afterwards, so analysis/results/ is left exactly as published. Values are compared row by row (case, check,
quantity, location); a difference larger than the tolerance or a changed pass/fail verdict is reported.
GPU arithmetic is not bit-for-bit deterministic, so the default relative tolerance is 1e-4.
Report: analysis/results/check_reproduction.md
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RES = HERE / "results"
PY = sys.executable
KEY = ["case", "check", "quantity", "where"]

KIN2D = {"K1-2D-Da0.1": (1, "K1_k1e-3"), "K1-2D-Da1": (1, "K1_k1e-2"), "K1-2D-Da10": (1, "K1_k1e-1"),
         "K2-2D": (2, "K2_k1e-3"), "K3-2D": (3, "K3_k1e-3")}
KIN2D_TAGS = ["ebtie", "ebties7", "ebties13", "lt1r025", "lt1r025s7"]
EQU = ROOT / "2Dcases" / "Equ" / "case1"
EQU_RUNS = {"acceptance_equ2d_inletbc300_centre_s1.csv": "model_inletbc300_s1_120k",
            "acceptance_equ2d_hardwalls_centre_s2.csv": "model_hardwalls_s2_120k",
            "acceptance_equ2d_softwalls_centre_s2.csv": "model_recipe_s2_120k",
            "acceptance_equ2d_softwalls_centre_s1.csv": "model_recipe_s1_120k"}


def csv(stem):
    return Path(str(stem) + ".csv")


def run(args, log):
    t0 = time.time()
    p = subprocess.run([PY, *map(str, args)], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                       errors="replace")
    log.write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
    if p.returncode:
        raise RuntimeError(f"{' '.join(map(str, args))} exited with {p.returncode}; see {log}")
    return p.stdout, time.time() - t0


def compare(saved, new, rtol, atol=1e-9):
    """Rows of `saved` vs `new` (acceptance CSVs); returns (n compared, list of problems)."""
    a, b = pd.read_csv(saved), pd.read_csv(new)
    key = [k for k in KEY if k in a.columns]
    if not key:  # wide tables (core2d_discretization, equ2d_three_way)
        key = [c for c in a.columns if a[c].dtype == object][:3]
    a = a.drop(columns=[c for c in ("ckpt", "note") if c in a]).set_index(key)
    b = b.drop(columns=[c for c in ("ckpt", "note") if c in b]).set_index(key)
    probs = []
    missing = a.index.difference(b.index)
    extra = b.index.difference(a.index)
    if len(missing):
        probs.append(f"{len(missing)} saved rows not reproduced, e.g. {list(missing[:2])}")
    if len(extra):
        probs.append(f"{len(extra)} new rows not in the saved report, e.g. {list(extra[:2])}")
    common = a.index.intersection(b.index)
    a, b = a.loc[common], b.loc[common]
    n = 0
    for col in a.columns:
        if col not in b:
            probs.append(f"column {col} missing")
            continue
        x, y = a[col], b[col]
        if col == "passed":
            diff = x.astype(str) != y.astype(str)
            for idx in x.index[diff.to_numpy()]:
                probs.append(f"verdict changed {idx}: {x[idx]} -> {y[idx]}")
            n += len(x)
            continue
        xf, yf = pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")
        num = xf.notna() & yf.notna()
        bad = num & ~np.isclose(xf, yf, rtol=rtol, atol=atol)
        nan_mismatch = xf.isna() != yf.isna()
        for idx in x.index[(bad | nan_mismatch).to_numpy()]:
            probs.append(f"{col} {idx}: saved {x[idx]}, reproduced {y[idx]}")
        n += int(num.sum())
    return n, probs


class Step:
    def __init__(self, name, outdir, rtol):
        self.name, self.out, self.rtol = name, outdir, rtol
        self.rows = []

    def check(self, saved_name, new_path):
        saved = RES / saved_name
        if not saved.exists():
            self.rows.append((saved_name, 0, [f"saved report {saved_name} does not exist"]))
            return
        n, probs = compare(saved, new_path, self.rtol)
        self.rows.append((saved_name, n, probs))
        print(f"  {saved_name}: {n} values, {'OK' if not probs else f'{len(probs)} PROBLEM(S)'}", flush=True)


def with_restore(names, fn):
    """Run fn() for scripts that write fixed files into results/; restore the saved files afterwards."""
    bak = Path(tempfile.mkdtemp(prefix="saved_"))
    kept = [n for n in names if (RES / n).exists()]
    for n in kept:
        shutil.copy2(RES / n, bak / n)
    try:
        return fn()
    finally:
        new = Path(tempfile.mkdtemp(prefix="new_"))
        for n in names:
            if (RES / n).exists():
                shutil.copy2(RES / n, new / n)
        for n in kept:
            shutil.copy2(bak / n, RES / n)
        with_restore.last_new = new


def step_consistency(st, quick):
    names = ["consistency_report.md"]
    with_restore(names, lambda: run([HERE / "check_consistency.py"], st.out / "consistency.log"))
    rep = (with_restore.last_new / "consistency_report.md").read_text(encoding="utf-8")
    summ = [l for l in rep.splitlines() if l.startswith("**Summary")]
    ok = bool(summ) and summ[-1].startswith("**Summary: 0 mismatch")
    st.rows.append(("check_consistency.py (scripts vs decks)", 1, [] if ok else [summ[-1] if summ else "no summary"]))
    print("  consistency:", summ[-1] if summ else "(no summary line)")


def step_kinetic(st, quick):
    out = st.out / "acceptance_kinetic"
    args = [HERE / "rescore_kinetic.py", "--out", out]
    if quick:
        args += ["--case", "K1-1D-Da0.1", "--case", "K1-2D-Da0.1"]
    run(args, st.out / "kinetic.log")
    if quick:
        a = pd.read_csv(RES / "acceptance_kinetic.csv")
        a[a.case.isin(["K1-1D-Da0.1", "K1-2D-Da0.1"])].to_csv(st.out / "saved_kinetic_quick.csv", index=False)
        n, probs = compare(st.out / "saved_kinetic_quick.csv", csv(out), st.rtol)
        st.rows.append(("acceptance_kinetic.csv (2 cases)", n, probs))
    else:
        st.check("acceptance_kinetic.csv", csv(out))


def step_equ1d(st, quick):
    names = ["acceptance_equ1d.csv", "acceptance_equ1d.md"]
    with_restore(names, lambda: run([HERE / "run_acceptance_equ1d.py"], st.out / "equ1d.log"))
    st.check("acceptance_equ1d.csv", with_restore.last_new / "acceptance_equ1d.csv")


def step_equ2d(st, quick):
    args = [HERE / "equ2d_exact_reference.py", "--obs", "centre", "--out", st.out]
    if quick:
        args += ["--case", "E1-2D"]
    run(args, st.out / "equ2d.log")
    for f in ["acceptance_equ2d_mineral_centre.csv", "equ2d_exact_reference_centre.csv"]:
        if quick:
            a = pd.read_csv(RES / f)
            a[a.case.str.startswith("E1-2D")].to_csv(st.out / f"saved_{f}", index=False)
            n, probs = compare(st.out / f"saved_{f}", st.out / f, st.rtol)
            st.rows.append((f + " (E1)", n, probs))
        else:
            st.check(f, st.out / f)


def step_equ2d_runs(st, quick):
    code = (
        "import sys, pandas as pd; from pathlib import Path\n"
        f"sys.path.insert(0, r'{HERE}')\n"
        "import equ2d_exact_reference as R\n"
        "ck, out, cases = Path(sys.argv[1]), sys.argv[2], sys.argv[3].split(',')\n"
        "res = []\n"
        "for name in cases:\n"
        "    s, _, run, sol = R.PINN_CASES[name]; R.PINN_CASES[name] = (s, ck, run, sol)\n"
        "    res.append(R.run_case(name, obs='centre')[1])\n"
        "pd.concat(res).to_csv(out, index=False)\n")
    items = list(EQU_RUNS.items())[:1] if quick else list(EQU_RUNS.items())
    cases = ["E1-2D"] if quick else ["E1-2D", "E2-2D", "E3-2D"]
    for fname, mdir in items:
        out = st.out / fname
        run(["-c", code, EQU / mdir / "pinn_desimoni_v4_final.pth", out, ",".join(cases)], st.out / f"{fname}.log")
        if quick:
            a = pd.read_csv(RES / fname)
            a[a.case.str.split().str[0].isin(cases)].to_csv(st.out / f"saved_{fname}", index=False)
            n, probs = compare(st.out / f"saved_{fname}", out, st.rtol)
            st.rows.append((fname + " (E1)", n, probs))
        else:
            st.check(fname, out)


def step_kin2d_runs(st, quick):
    jobs = []
    for case, (n, deck) in KIN2D.items():
        for tag in KIN2D_TAGS:
            jobs.append((case, f"models_{deck}_{tag}_causal_then_plain_120k", f"acceptance_{case}_{tag}_ctp120k"))
    jobs.append(("K1-2D-Da0.1", "models_K1_k1e-3_eb_causal_then_plain_120k", "acceptance_K1-2D-Da0.1_eb_ctp120k"))
    if quick:
        jobs = [j for j in jobs if j[0] == "K1-2D-Da0.1" and ("ebties7" in j[1] or "lt1r025_" in j[1])]
    for case, mdir, stem in jobs:
        n = KIN2D[case][0]
        ck = ROOT / "2Dcases" / "kin" / f"Case{n}" / mdir / "phase2_model.pth"
        out = st.out / stem
        run([HERE / "run_acceptance.py", "--case", case, "--ckpt", ck, "--out", out], st.out / f"{stem}.log")
        st.check(f"{stem}.csv", csv(out))
    # untrained baseline: the network as initialized by the training script (output layer zero, mineral output
    # softplus^-1(M_ic)), i.e. the exact transport solution with no reaction; the hidden layers are irrelevant
    code = (
        "import sys, math, torch; from pathlib import Path\n"
        f"sys.path.insert(0, r'{HERE}')\n"
        "from pinn_adapters import load_script\n"
        "g = load_script(sys.argv[3], deck=sys.argv[4]); m_ic = float(g['M_ic'])\n"
        "sd = torch.load(sys.argv[1], map_location='cpu', weights_only=True)\n"
        "w = [k for k in sd if k.endswith('ste.weight')]; assert len(w) == 1, w\n"
        "b = w[0].replace('weight', 'bias')\n"
        "sd[w[0]].zero_(); sd[b].zero_(); sd[b][2] = math.log(math.expm1(m_ic))\n"
        "torch.save(sd, sys.argv[2])\n")
    ck = ROOT / "2Dcases/kin/Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth"
    ck0 = st.out / "noreaction_phase2_model.pth"
    run(["-c", code, ck, ck0, ROOT / "2Dcases/kin/Case1/Case1_pinn2D_mineralKin.py",
         ROOT / "2Dcases/harmonized/K1_k1e-3"], st.out / "noreaction_make.log")
    out = st.out / "acceptance_K1-2D-Da0.1_noreaction"
    run([HERE / "run_acceptance.py", "--case", "K1-2D-Da0.1", "--ckpt", ck0, "--out", out], st.out / "noreaction.log")
    st.check("acceptance_K1-2D-Da0.1_noreaction.csv", csv(out))


def step_core2d(st, quick):
    names = ["core2d_discretization.csv", "core2d_discretization.md"]
    with_restore(names, lambda: run([HERE / "run_acceptance.py", "--core2d-error"], st.out / "core2d.log"))
    st.check("core2d_discretization.csv", with_restore.last_new / "core2d_discretization.csv")


STEPS = {"consistency": step_consistency, "kinetic": step_kinetic, "equ1d": step_equ1d, "equ2d": step_equ2d,
         "equ2d_runs": step_equ2d_runs, "kin2d_runs": step_kin2d_runs, "core2d": step_core2d}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="+", choices=list(STEPS))
    ap.add_argument("--quick", action="store_true", help="one case per step")
    ap.add_argument("--rtol", type=float, default=1e-4)
    ap.add_argument("--report", default=str(RES / "check_reproduction.md"))
    args = ap.parse_args()
    work = Path(tempfile.mkdtemp(prefix="repro_"))
    lines = ["# Reproduction check", "", f"Relative tolerance {args.rtol:g}; run {time.strftime('%Y-%m-%d')}; reports rescored into a temporary folder.", "",
             "| step | report | values compared | problems |", "|---|---|---|---|"]
    details, failed = [], 0
    for name in args.only or list(STEPS):
        print(f"[{name}]", flush=True)
        st = Step(name, work / name, args.rtol)
        st.out.mkdir(parents=True)
        t0 = time.time()
        try:
            STEPS[name](st, args.quick)
        except Exception as e:  # report and go on with the next step
            st.rows.append(("(step failed)", 0, [str(e)]))
            print("  FAILED:", e, flush=True)
        for rep, n, probs in st.rows:
            lines.append(f"| {name} | {rep} | {n} | {len(probs) or 'none'} |")
            failed += bool(probs)
            details += [f"- {name} / {rep}: {p}" for p in probs[:20]]
        print(f"  {time.time() - t0:.0f} s", flush=True)
    lines += ["", "## Problems", ""] + (details or ["None: every saved value was reproduced within the tolerance "
                                                    "and no verdict changed."])
    Path(args.report).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\n{'ALL REPRODUCED' if not failed else f'{failed} report(s) with problems'}; see {args.report}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
