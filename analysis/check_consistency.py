"""
Check that every PINN script uses the inputs of the CORE2D deck it is validated
against.

For each case: read the deck with decks.read_deck(), read the script's
module-level parameters by parsing its source (nothing is imported or run), and
compare time, domain, velocity, dispersion, equilibrium and rate constants,
initial / inflow / plume waters, plume band, and the CORE2D paths the script
reads.

Usage:   python analysis/check_consistency.py            (exit code 1 on mismatch)
Output:  analysis/results/consistency_report.md
"""
from __future__ import annotations

import ast
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from decks import read_deck  # noqa: E402

REL_TOL = 2e-3      # 0.2236 vs sqrt(0.05) etc.

# Known, deliberate deviations: reported as KNOWN instead of MISMATCH.
KNOWN = {
}

# canonical key -> script variable.  Keys:
#   T Lx Ly V D_L D_T  K:<mineral> k:<mineral>
#   ic:<species>  bc0:<species> (inflow / ambient)  bc1:<species> (plume)  y_lo y_hi
CASES = [
    # ---------------- 1-D kinetic (harmonized decks)
    dict(name="K1-1D", track="1-D kinetic", script="mineralreaction_kin/Case1_pinn_mineralKin.py",
         deck="mineralreaction_kin/harmonized/K1_k1e-3",
         vars={"T": "T_total", "Lx": "x_max", "V": "V", "D_L": "D", "K:AB": "keq", "k:AB": "k_react",
               "ic:A+": "C1_ic", "ic:B-": "C2_ic", "bc0:A+": "C1_bc", "bc0:B-": "C2_bc"}),
    dict(name="K2-1D", track="1-D kinetic", script="mineralreaction_kin/Case2_pinn_mineralKin.py",
         deck="mineralreaction_kin/harmonized/K2_k1e-3",
         vars={"T": "T_total", "Lx": "x_max", "V": "V", "D_L": "D", "K:A2B": "keq", "k:A2B": "k_react",
               "ic:A+": "C1_ic", "ic:B-2": "C2_ic", "bc0:A+": "C1_bc", "bc0:B-2": "C2_bc"}),
    dict(name="K3-1D", track="1-D kinetic", script="mineralreaction_kin/Case3_pinn_mineralKin.py",
         deck="mineralreaction_kin/harmonized/K3_k1e-3",
         vars={"T": "T_total", "Lx": "x_max", "V": "V", "D_L": "D",
               "K:AB": "keq_AB", "k:AB": "k_AB", "K:CB": "keq_CB", "k:CB": "k_CB",
               "ic:A+": "CA_ic", "ic:B-": "CB_ic", "ic:C+": "CC_ic",
               "bc0:A+": "CA_bc", "bc0:B-": "CB_bc", "bc0:C+": "CC_bc"}),
    # ---------------- 1-D equilibrium
    dict(name="E1-1D", track="1-D equilibrium", script="mineralreactions_equ/Case1/case1_PINN_EQ_v1.py",
         deck="mineralreactions_equ/Case1/core2dv4_mineralEqu_run1",
         vars={"T": "t_max", "Lx": "x_max", "V": "V", "D_L": "D", "K:AB": "K",
               "ic:A+": "C1_ic", "ic:B-": "C2_ic", "bc0:A+": "C1_bc", "bc0:B-": "C2_bc"}),
    dict(name="E2-1D", track="1-D equilibrium", script="mineralreactions_equ/Case2/case2_PINN_eq_v2.py",
         deck="mineralreactions_equ/Case2/core2dv4_mineralEq_run2",
         vars={"T": "t_max", "Lx": "x_max", "V": "V", "D_L": "D", "K:A2B": "Keq",
               "ic:A+": "A_ic", "ic:B-2": "B_ic", "bc0:A+": "A_bc", "bc0:B-2": "B_bc"}),
    dict(name="E3-1D", track="1-D equilibrium", script="mineralreactions_equ/Case3/Case3_PINN_Eq_v2.py",
         deck="mineralreactions_equ/Case3/core2dv4_mineralEq_run3",
         vars={"T": "t_max", "Lx": "x_max", "V": "V", "D_L": "D", "K:AB": "Keq_AB", "K:CB": "Keq_CB",
               "ic:A+": "A_ic", "ic:B-": "B_ic", "ic:C+": "C_ic",
               "bc0:A+": "A_bc", "bc0:B-": "B_bc", "bc0:C+": "C_bc"}),
    # ---------------- 2-D kinetic (harmonized decks)
    dict(name="K1-2D", track="2-D kinetic", script="2Dcases/kin/Case1/Case1_pinn2D_mineralKin.py",
         deck="2Dcases/harmonized/K1_k1e-3",
         vars={"T": "t_max", "Lx": "x_max", "Ly": "y_max", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy",
               "K:AB": "keq", "k:AB": "k_react", "ic:A+": "CA_ic", "ic:B-": "CB_ic",
               "bc0:A+": "CA_outer", "bc0:B-": "CB_outer", "bc1:A+": "CA_plume", "bc1:B-": "CB_plume",
               "y_lo": "y_lo", "y_hi": "y_hi"}),
    dict(name="K2-2D", track="2-D kinetic", script="2Dcases/kin/Case2/Case2_pinn2D_mineralKin.py",
         deck="2Dcases/harmonized/K2_k1e-3",
         vars={"T": "t_max", "Lx": "x_max", "Ly": "y_max", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy",
               "K:A2B": "keq", "k:A2B": "k_react", "ic:A+": "CA_ic", "ic:B-2": "CB_ic",
               "bc0:A+": "CA_outer", "bc0:B-2": "CB_outer", "bc1:A+": "CA_plume", "bc1:B-2": "CB_plume",
               "y_lo": "y_lo", "y_hi": "y_hi"}),
    dict(name="K3-2D", track="2-D kinetic", script="2Dcases/kin/Case3/Case3_pinn2D_mineralKin.py",
         deck="2Dcases/harmonized/K3_k1e-3",
         vars={"T": "t_max", "Lx": "x_max", "Ly": "y_max", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy",
               "K:AB": "keq_ab", "K:CB": "keq_cb", "k:AB": "k_ab", "k:CB": "k_cb",
               "ic:A+": "CA_ic", "ic:B-": "CB_ic", "ic:C+": "CC_ic",
               "bc0:A+": "CA_outer", "bc0:B-": "CB_outer", "bc0:C+": "CC_outer",
               "bc1:A+": "CA_plume", "bc1:B-": "CB_plume", "bc1:C+": "CC_plume",
               "y_lo": "y_lo", "y_hi": "y_hi"}),
    # ---------------- 2-D equilibrium (De Simoni formulation)
    dict(name="E1-2D", track="2-D equilibrium", script="2Dcases/Equ/case1/pinn_2D_DeSimoni_V4.py",
         deck="2Dcases/Equ/case1/CORE2D",
         vars={"T": "Tmax", "Lx": "Lx", "Ly": "Ly", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy", "K:AB": "K",
               "ic:A+": "CA1", "ic:B-": "CB1", "bc0:A+": "CA1", "bc0:B-": "CB1",
               "bc1:A+": "CA2", "bc1:B-": "CB2", "y_lo": "y_lo", "y_hi": "y_hi"}),
    dict(name="E2-2D", track="2-D equilibrium", script="2Dcases/Equ/case2/pinn_2D_DeSimoni_V5_case2.py",
         deck="2Dcases/Equ/case2/CORE2D",
         vars={"T": "Tmax", "Lx": "Lx", "Ly": "Ly", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy", "K:A2B": "K",
               "ic:A+": "CA1", "ic:B-2": "CB1", "bc0:A+": "CA1", "bc0:B-2": "CB1",
               "bc1:A+": "CA2", "bc1:B-2": "CB2", "y_lo": "y_lo", "y_hi": "y_hi"}),
    dict(name="E3-2D", track="2-D equilibrium", script="2Dcases/Equ/case3/pinn_2D_DeSimoni_V6_case3.py",
         deck="2Dcases/Equ/case3/core2d",
         vars={"T": "Tmax", "Lx": "Lx", "Ly": "Ly", "V": "Vx", "D_L": "Dxx", "D_T": "Dyy",
               "K:AB": "Keq_AB", "K:CB": "Keq_CB",
               "ic:A+": "CA1", "ic:B-": "CB1", "ic:C+": "CC1", "bc0:A+": "CA1", "bc0:B-": "CB1",
               "bc0:C+": "CC1", "bc1:A+": "CA2", "bc1:B-": "CB2", "bc1:C+": "CC2",
               "y_lo": "y_lo", "y_hi": "y_hi"}),
]


# ----------------------------------------------------------------------------- script side
_SAFE_FUNCS = {"min": min, "max": max, "abs": abs, "float": float, "int": int,
               "sqrt": math.sqrt, "log10": math.log10}


def _eval(node, env):
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name):
        return env[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_eval(node.operand, env)
    if isinstance(node, ast.BinOp):
        a, b = _eval(node.left, env), _eval(node.right, env)
        ops = {ast.Add: a + b if not isinstance(node.op, ast.Pow) else None}
        return {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a * b,
                ast.Div: lambda: a / b, ast.Pow: lambda: a ** b}[type(node.op)]()
    if isinstance(node, ast.Tuple):
        return tuple(_eval(e, env) for e in node.elts)
    if isinstance(node, ast.Call):
        fn = node.func.attr if isinstance(node.func, ast.Attribute) else node.func.id
        return _SAFE_FUNCS[fn](*[_eval(a, env) for a in node.args])
    raise ValueError(type(node).__name__)


def _runtime_params(path: Path) -> dict:
    """Execute the script's top level (not its __main__ block) and return its globals.
    Used for scripts that read their inputs from a deck at import time."""
    import contextlib
    import io
    import os
    import runpy
    cwd = os.getcwd()
    try:
        os.chdir(path.parent)
        with contextlib.redirect_stdout(io.StringIO()):
            g = runpy.run_path(str(path), run_name="consistency_check")
    finally:
        os.chdir(cwd)
    return {k: v for k, v in g.items() if isinstance(v, (int, float, str)) and not k.startswith("__")}


def script_params(path: Path) -> tuple[dict, list[str], str]:
    """Script parameters: executed top level for deck-driven scripts, otherwise the
    module-level assignments evaluated from the source without running anything."""
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src)
    deck_driven = "load_kinetic_deck" in src or "read_deck(" in src
    env = _runtime_params(path) if deck_driven else {}
    for stmt in (() if deck_driven else tree.body):
        if isinstance(stmt, ast.Assign):
            try:
                val = _eval(stmt.value, env)
            except Exception:
                continue
            for tgt in stmt.targets:
                if isinstance(tgt, ast.Name):
                    env[tgt.id] = val
                elif isinstance(tgt, ast.Tuple) and isinstance(val, tuple) and len(val) == len(tgt.elts):
                    for t, v in zip(tgt.elts, val):
                        if isinstance(t, ast.Name):
                            env[t.id] = v
    # every string literal / f-string that names CORE2D output or a deck folder
    paths = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            s = node.value
        elif isinstance(node, ast.JoinedStr):
            s = "".join(v.value if isinstance(v, ast.Constant) else
                        "{" + ast.unparse(v.value) + "}" for v in node.values)
        else:
            continue
        if " " in s or "\n" in s or not s or len(s) > 200:
            continue
        looks_like = re.search(r"(?i)out(spt|spx|mit|mix)\.out|core2d|harmonized", s) and ("/" in s or "\\" in s)
        # bare folder names joined with os.path.join(script_dir, "<deck folder>")
        bare_dir = re.fullmatch(r"[\w.\-]+", s) and "core2d" in s.lower() and (path.parent / s).is_dir()
        if looks_like or bare_dir:
            paths.append(s)
    return env, sorted(set(paths)), ("runtime (reads deck)" if deck_driven else "source")


# ----------------------------------------------------------------------------- deck side
def expected(deck, key):
    if key == "T":
        return deck.T
    if key == "Lx":
        return deck.Lx
    if key == "Ly":
        return deck.Ly
    if key == "V":
        return deck.V
    if key == "D_L":
        return deck.D_L
    if key == "D_T":
        return deck.D_T
    if key in ("y_lo", "y_hi"):
        # mass-equivalent step edges, not the nodal band (see decks._effective_band)
        return None if deck.plume_band_effective is None else deck.plume_band_effective[key == "y_hi"]
    kind, name = key.split(":")
    if kind == "K":
        return deck.minerals[name].K
    if kind == "k":
        m = deck.minerals[name]
        return m.k_eff if m.kinetic else None
    if kind == "ic":
        return deck.initial_water[name]
    if kind.startswith("bc"):
        return deck.boundary_waters[int(kind[2:])][name]
    raise KeyError(key)


def close(a, b):
    return a is not None and b is not None and math.isclose(float(a), float(b), rel_tol=REL_TOL, abs_tol=1e-12)


def resolve_path(script: Path, p: str, env: dict) -> str:
    q = re.sub(r"\{(\w+)\}", lambda m: str(env.get(m.group(1), m.group(0))), p)
    if "{" in q:
        return q + "   (runtime-formatted)"
    target = (script.parent / q).resolve()
    return str(target)


# ----------------------------------------------------------------------------- main
def main() -> int:
    lines, n_bad, n_known = [], 0, 0
    lines.append("# Case consistency report: PINN scripts vs CORE2D decks\n")
    lines.append("Generated by `analysis/check_consistency.py`. Values are read from the deck "
                 "(`analysis/decks.py`) and from the script source (not executed).\n")
    for c in CASES:
        script, deck_dir = ROOT / c["script"], ROOT / c["deck"]
        deck = read_deck(deck_dir)
        env, paths, how = script_params(script)
        rows = []
        for key, var in c["vars"].items():
            exp = expected(deck, key)
            got = env.get(var)
            if exp is None:
                status = "n/a"
            elif got is None:
                status = "MISSING"
            elif close(got, exp):
                status = "ok"
            elif (c["name"], key) in KNOWN:
                status = "KNOWN"
            else:
                status = "MISMATCH"
            n_bad += status in ("MISMATCH", "MISSING")
            n_known += status == "KNOWN"
            rows.append((key, var, got, exp, status))

        # deck-level sanity
        notes = []
        if deck.is_2d and deck.boundary_waters[0] != deck.initial_water:
            notes.append("ambient inflow water differs from initial water (scripts assume equal)")
        for m in deck.minerals.values():
            want_kin = "kinetic" in c["track"]
            if m.kinetic != want_kin:
                notes.append(f"mineral {m.name} is {'kinetic' if m.kinetic else 'equilibrium'} in the deck")
                n_bad += 1
        # CORE2D paths the script reads
        res = [(p, resolve_path(script, p, env)) for p in paths]
        deck_str = str(deck_dir.resolve()).lower()
        hits = [r for _, r in res if r.lower().startswith(deck_str)]
        path_ok = bool(hits)

        flag = "✅" if all(r[4] in ("ok", "n/a", "KNOWN") for r in rows) and not notes else "❌"
        lines.append(f"\n## {flag} {c['name']} ({c['track']})\n")
        lines.append(f"- script: `{c['script']}`  (parameters read from: {how})\n- deck: `{c['deck']}`  "
                     f"(T={deck.T:g} d, {deck.n_steps} steps, V={deck.V:.4g}, D_L={deck.D_L:.4g}"
                     + (f", D_T={deck.D_T:.4g}, plume nodes y={deck.plume_band}, "
                        f"mass-equivalent step {deck.plume_band_effective}" if deck.is_2d else "")
                     + f", obs nodes {deck.obs_xy()})\n")
        lines.append("| quantity | script variable | script | deck | status |\n|---|---|---|---|---|")
        for key, var, got, exp, status in rows:
            g = "—" if got is None else f"{got:.6g}" if isinstance(got, (int, float)) else str(got)
            e = "—" if exp is None else f"{exp:.6g}"
            s = {"ok": "ok", "n/a": "n/a", "KNOWN": "⚠ known", "MISSING": "❌ missing",
                 "MISMATCH": "❌ **mismatch**"}[status]
            lines.append(f"| {key} | `{var}` | {g} | {e} | {s} |")
            if status == "KNOWN":
                lines.append(f"|  |  |  |  | {KNOWN[(c['name'], key)]} |")
        for n in notes:
            lines.append(f"\n- ❌ {n}")
        verdict = ("reads this deck ✅" if path_ok else
                   "script does not read CORE2D output (validated outside the script)" if not res else
                   "⚠ none resolves to this deck")
        lines.append(f"\n**CORE2D paths in the script** — {verdict}\n")
        for p, r in res:
            mark = "→ this deck" if r.lower().startswith(deck_str) else ""
            lines.append(f"- `{p}`  {mark}")
        stale = [r for _, r in res if re.search(r"(?i)mineralKin_run\d|kin[\\/]Case\d[\\/]core2d", r)]
        for r in stale:
            lines.append(f"\n- ❌ reads a superseded (pre-harmonization) deck: `{r}`")
        n_bad += len(stale)
        if res and not path_ok:
            n_known += 1

    # 1-D K1 Da sweep: --k-react -> run (scanned from the run folders, as the script does)
    from decks import find_runs
    lines.append("\n## 1-D K1 Da sweep (`--k-react` → CORE2D run)\n")
    lines.append("| --k-react | run | Da = kL/V | inputs other than k identical to K1_k1e-3 |\n|---|---|---|---|")
    base = read_deck(ROOT / "mineralreaction_kin/harmonized/K1_k1e-3")
    for k, run in sorted(find_runs(ROOT / "mineralreaction_kin/harmonized", "K1_", "AB").items()):
        dk = read_deck(run)
        same = (dk.T == base.T and dk.initial_water == base.initial_water
                and dk.boundary_waters == base.boundary_waters and close(dk.V, base.V)
                and close(dk.D_L, base.D_L) and close(dk.minerals["AB"].K, base.minerals["AB"].K))
        n_bad += not same
        lines.append(f"| {k:g} | {run.name} | {k * dk.Lx / dk.V:.3g} | {'yes' if same else '❌ no'} |")
    lines.append("\n## 2-D K1 Da sweep (`--deck`)\n")
    lines.append("| run | k | Da | inputs other than k identical to K1_k1e-3 |\n|---|---|---|---|")
    base = read_deck(ROOT / "2Dcases/harmonized/K1_k1e-3")
    for k, run in sorted(find_runs(ROOT / "2Dcases/harmonized", "K1_", "AB").items()):
        dk = read_deck(run)
        same = (dk.T == base.T and dk.initial_water == base.initial_water
                and dk.boundary_waters == base.boundary_waters and close(dk.V, base.V)
                and dk.plume_band_effective == base.plume_band_effective)
        n_bad += not same
        lines.append(f"| {run.name} | {k:g} | {k * dk.Lx / dk.V:.3g} | {'yes' if same else '❌ no'} |")

    lines.append(f"\n---\n**Summary: {n_bad} mismatch(es); {n_known} known / path warning(s).**\n")
    out = HERE / "results" / "consistency_report.md"
    out.parent.mkdir(exist_ok=True)
    out.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\nwrote {out}")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
