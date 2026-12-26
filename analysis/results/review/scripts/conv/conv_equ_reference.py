"""
Item 5: convergence of the 2-D equilibrium semi-analytical mineral reference
(analysis/equ2d_exact_reference.py), re-implemented by importing its functions; nothing is
written to the project.  The PINN is not loaded (only the chemistry tables of each training script).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))
import equ2d_exact_reference as R  # noqa: E402
import exact_transport as ET  # noqa: E402
from pinn_adapters import load_script  # noqa: E402
from run_acceptance_equ2d import CASES  # noqa: E402

TRAP = getattr(np, "trapezoid", None) or np.trapz
OUT = Path(__file__).resolve().parent
log = open(OUT / "conv_equ_reference.log", "w", encoding="utf-8")


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True); log.write(s + "\n"); log.flush()


def at_times(M, tg, ts):
    k = np.clip(np.searchsorted(tg, ts) - 1, 0, len(tg) - 2)
    w = ((ts - tg[k]) / (tg[k + 1] - tg[k]))[:, None, None]
    return (1 - w) * M[k] + w * M[k + 1]


def main():
    t0 = time.time()
    rows = []
    TS = np.r_[0.5, 1.0, 2.0, 3.0, np.arange(5.0, 300.01, 5.0)]
    for name in ("E1-2D", "E2-2D", "E3-2D"):
        script, ckpt, run, solutes = CASES[name]
        mineral, ridx, tracer = R.CHEM[name]
        g = load_script(script)
        chem = R.Chemistry(g["compute_species"], solutes, ridx)
        DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
        xs, ys = np.linspace(0, float(g["Lx"]), 51), np.linspace(0, float(g["Ly"]), 21)
        inner = ~np.isclose(xs, xs.min())

        def run_(n_modes=256, n_early=600, n_late=1500, dx=1e-4, blend=(1.0, 2.0), n_fin=24, n_eig=120):
            R.DX_FD = dx
            ET.T_SEMI, ET.T_FIN = blend
            et = ET.ExactTransport(g["Vx"], DL, DT, g["Lx"], g["Ly"], g["PLUME_RAMP"], n_modes=n_modes,
                                   n_fin=n_fin, n_eig=n_eig).double().eval()
            tg = R.time_grid(Tmax, n_early, n_late)
            M = R.exact_mineral(et, chem, xs, ys, tg, DL, DT)
            M[:, ~inner, :] = 0.0
            R.DX_FD = 1e-4; ET.T_SEMI, ET.T_FIN = 1.0, 2.0
            return at_times(M, tg, TS), len(tg)

        base, nt = run_()
        integ = lambda M: TRAP(TRAP(M[:, inner], ys, axis=2), xs[inner], axis=1)
        I0 = integ(base)
        say(f"\n{name} (mineral {mineral}): base 256 modes, {nt} time points, DX_FD 1e-4, blend 1-2 d; "
            f"dM max {base.max():.3f}, int dM(t_end) {I0[-1]:.4f}  ({time.time() - t0:.0f} s)")
        variants = {
            "2x time points (1200/3000)": dict(n_early=1200, n_late=3000),
            "4x time points (2400/6000)": dict(n_early=2400, n_late=6000),
            "time points 300/750 (0.5x)": dict(n_early=300, n_late=750),
            "128 modes": dict(n_modes=128),
            "512 modes": dict(n_modes=512),
            "DX_FD 1e-3": dict(dx=1e-3),
            "DX_FD 1e-5": dict(dx=1e-5),
            "blend 0.5-1 d": dict(blend=(0.5, 1.0)),
            "blend 2-4 d": dict(blend=(2.0, 4.0)),
            "n_fin 48, n_eig 240": dict(n_fin=48, n_eig=240),
        }
        for lab, kw in variants.items():
            M, nt = run_(**kw)
            d = np.abs(M - base)[:, inner]
            I = integ(M)
            ok = I0 > 0
            r = dict(case=name, variant=lab, n_times=nt,
                     max_dM_change_tend=d[-1].max(), rel_to_dMmax=d[-1].max() / base.max(),
                     max_dM_change_all_t=d.max(),
                     int_rel_change_tend=abs(I[-1] - I0[-1]) / I0[-1],
                     int_rel_change_max_t=(np.abs(I - I0)[ok] / I0[ok]).max())
            rows.append(r)
            say(f"  {lab:28s} max|ddM| t_end {r['max_dM_change_tend']:.2e} ({r['rel_to_dMmax']:.1e} of dM max), "
                f"all t {r['max_dM_change_all_t']:.2e}; int dM rel change t_end {r['int_rel_change_tend']:.1e}, "
                f"max over t {r['int_rel_change_max_t']:.1e}  ({time.time() - t0:.0f} s)")
    pd.DataFrame(rows).to_csv(OUT / "item5_equ_reference.csv", index=False)
    say(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
