"""Second comparator for the kinetic-signal ratio: distance of the CORE2D kinetic solution from the NON-REACTIVE
solution (exact transport, obtained by zeroing the aqueous correction rows of each trained baseline network).
rho_nr = RMSE(PINN - CORE2D) / RMSE(CORE2D - non-reactive), t > 0 snapshots, per solute. Also rho_nr of the
non-reactive solution itself (= 1 by construction) and the usual rho for reference."""
import sys, tempfile, torch, numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "analysis"))
from acceptance import Reference, _rmse, _predict_frame, _match_fields
from pinn_adapters import kinetic_2d
H = ROOT / "2Dcases/harmonized"; K = ROOT / "2Dcases/kin"
runs = [(1, "K1_k1e-3", ["A+", "B-"], "E1_ref", [0, 1]), (1, "K1_k1e-2", ["A+", "B-"], "E1_ref", [0, 1]),
        (1, "K1_k1e-1", ["A+", "B-"], "E1_ref", [0, 1]), (2, "K2_k1e-3", ["A+", "B-2"], "E2_ref", [0, 1]),
        (3, "K3_k1e-3", ["A+", "B-", "C+"], "E3_ref", [0, 1, 2])]
tmp = Path(tempfile.mkdtemp())
for case, deck, sol, twin, rows in runs:
    script = K / f"Case{case}" / f"Case{case}_pinn2D_mineralKin.py"
    ck = K / f"Case{case}" / f"models_{deck}_ebtie_causal_then_plain_120k/phase2_model.pth"
    sd = torch.load(ck, map_location="cpu", weights_only=True)
    key = [k for k in sd if k.endswith("ste.weight")][0]; bkey = key.replace("weight", "bias")
    sd0 = {k: v.clone() for k, v in sd.items()}
    sd0[key][rows] = 0.0; sd0[bkey][rows] = 0.0
    ck0 = tmp / f"{deck}_nr.pth"; torch.save(sd0, ck0)
    ref = Reference.load(H / deck, sol, []); f = ref.fields
    late = (f.time > 1e-9).to_numpy()
    p = _predict_frame(kinetic_2d(case, script, ck, deck=H / deck), f, sol)
    nr = _predict_frame(kinetic_2d(case, script, ck0, deck=H / deck), f, sol)
    eq = _match_fields(f, Reference.load(H / twin, sol, []).fields, sol)
    for q in sol:
        r = f[q].to_numpy(float)
        e = _rmse(p[q][late], r[late]); snr = _rmse(r[late], nr[q][late]); seq = _rmse(r[late], eq[q][late])
        print(f"{deck} {q}: PINN RMSE {e:.3g} | kinetic-vs-nonreactive {snr:.3g} -> rho_nr {e/snr:.3f} | "
              f"kinetic-vs-equilibrium {seq:.3g} -> rho {e/seq:.3f} | nonreactive model rho_nr {_rmse(nr[q][late], r[late])/snr:.2f}")
