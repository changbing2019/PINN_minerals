"""E1 at 300 d: how the domain integral of the precipitated mineral depends on the first 0.2 dm (2026-12-26).

The acceptance test integrates dP over CORE2D's nodes from x = 0.2 dm (the inflow nodes at x = 0 never react in
CORE2D). Near the inlet the reference rate rises steeply (the inlet switches instantly at t = 0), so the y-integrated
dP grows toward x = 0; on a uniform grid that includes the x = 0 node the trapezoid rule overestimates the total.
Here dP is evaluated on a grid graded toward the inlet (geometric from 1e-5 dm) for the exact reference and the
paper's PINN, and integrated from several lower limits. Output: ../../near_inlet_integral.txt

    python near_inlet_integral.py
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "analysis")); sys.path.insert(0, str(ROOT / "2Dcases/kin"))
import equ2d_exact_reference as ex  # noqa: E402

script, ck, run, sol = ex.PINN_CASES["E1-2D"]
g, model = ex.load_pinn(script, ck)
chem = ex.Chemistry(g["compute_species"], sol, ex.CHEM["E1-2D"][1])
et = ex.build_exact(g)
ys = np.linspace(0, 4, 801)
lines = []
for tgrid in [(300., 300, 600), (300., 600, 1200)]:
    tg = ex.time_grid(*tgrid)
    xs = np.concatenate([[0.0], np.geomspace(1e-5, 0.2, 40), np.linspace(0.2, 10, 50)[1:]])
    De = np.trapz(ex.exact_mineral(et, chem, xs, ys, tg, 0.5, 0.2)[-1], ys, axis=1)
    Dp = np.trapz(ex.pinn_mineral(model, 300., chem, xs, ys, tg, 0.5, 0.2)[-1], ys, axis=1)
    lines.append(f"time grid {tgrid} ({len(tg)} times)")
    lines.append(f"  y-integrated dP at x = 0 (node): exact {De[0]:.1f}, PINN {Dp[0]:.1f} mol/L dm")
    for lo in [1e-5, 1e-3, 0.01, 0.1, 0.2]:
        s = xs >= lo - 1e-15
        e, p = np.trapz(De[s], xs[s]), np.trapz(Dp[s], xs[s])
        lines.append(f"  integral over x >= {lo:g} dm: exact {e:7.2f}, PINN {p:7.2f} mol/L dm2, PINN/exact {p / e:.3f}")
    u = np.linspace(0, 10, 1001)        # uniform 0.01 dm grid including the x = 0 node, for comparison
    lines.append(f"  uniform 0.01-dm trapezoid incl. x = 0 overweights the node by {0.005 * De[0]:.1f} mol/L dm2")
txt = "\n".join(lines)
print(txt)
(Path(__file__).resolve().parents[2] / "near_inlet_integral.txt").write_text(txt + "\n", encoding="utf-8")
