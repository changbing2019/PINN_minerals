"""Shared loaders for the review reproductions (read-only use of the project code).

Each loader returns a Net object with
    .model     torch.nn.Module (eval mode, float32)
    .forward(x, y, t, device) -> np.ndarray (n, n_out)   network outputs at physical (x, y, t)
    .names, .offsets   CORE2D column names of the outputs and the M_ic offsets of the minerals
    .run       CORE2D run directory used as reference
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))

from pinn_adapters import LAYOUT_1D, LAYOUT_2D, load_script, _state_dict  # noqa: E402
from pinn_loader import load_sequential_mlp  # noqa: E402

K1D, K2D = ROOT / "mineralreaction_kin", ROOT / "2Dcases" / "kin"
H1D, H2D = K1D / "harmonized", ROOT / "2Dcases" / "harmonized"
EQU1D = ROOT / "mineralreactions_equ"

KIN = {  # name: (dim, case, deck run dir, ckpt)  -- from analysis/rescore_kinetic.py CKPTS
    "K1-1D-Da0.1": (1, 1, H1D / "K1_k1e-3", K1D / "models_K1_k1e-3_causal_then_plain_120k/model_final.pt"),
    "K1-1D-Da1":   (1, 1, H1D / "K1_k1e-2", K1D / "models_K1_k1e-2_causal_then_plain_120k/model_final.pt"),
    "K1-1D-Da10":  (1, 1, H1D / "K1_k1e-1", K1D / "models_K1_k1e-1_w128f16_causal_then_plain_120k/model_final.pt"),
    "K2-1D":       (1, 2, H1D / "K2_k1e-3", K1D / "models_K2_k1e-3_causal_then_plain_120k/model_final.pt"),
    "K3-1D":       (1, 3, H1D / "K3_k1e-3", K1D / "models_K3_k1e-3_causal_then_plain_120k/model_final.pt"),
    "K1-2D-Da0.1": (2, 1, H2D / "K1_k1e-3", K2D / "Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth"),
    "K1-2D-Da1":   (2, 1, H2D / "K1_k1e-2", K2D / "Case1/models_K1_k1e-2_ebtie_causal_then_plain_120k/phase2_model.pth"),
    "K1-2D-Da10":  (2, 1, H2D / "K1_k1e-1", K2D / "Case1/models_K1_k1e-1_ebtie_causal_then_plain_120k/phase2_model.pth"),
    "K2-2D":       (2, 2, H2D / "K2_k1e-3", K2D / "Case2/models_K2_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth"),
    "K3-2D":       (2, 3, H2D / "K3_k1e-3", K2D / "Case3/models_K3_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth"),
}
EQU1 = {  # name: (ckpt, CORE2D run)
    "E1-1D": (EQU1D / "Case1/model/pinn_model.pt", EQU1D / "Case1/core2dv4_mineralEqu_run1"),
    "E2-1D": (EQU1D / "Case2/model/pinn_model.pt", EQU1D / "Case2/core2dv4_mineralEq_run2"),
    "E3-1D": (EQU1D / "Case3/model/pinn_model.pt", EQU1D / "Case3/core2dv4_mineralEq_run3"),
}


def script_for(dim, case):
    if dim == 1:
        return K1D / f"Case{case}_pinn_mineralKin.py"
    return K2D / f"Case{case}" / f"Case{case}_pinn2D_mineralKin.py"


class Net:
    pass


def load_kinetic(name):
    torch.set_default_dtype(torch.float32)
    dim, case, run, ckpt = KIN[name]
    g = load_script(script_for(dim, case), deck=run)
    sd = _state_dict(ckpt)
    n = Net()
    n.name, n.dim, n.case, n.run, n.ckpt = name, dim, case, run, ckpt
    if dim == 1:
        names, offsets = LAYOUT_1D[case]
        width = sd["inp.weight"].shape[0]
        n_hidden = len({k.split(".")[1] for k in sd if k.startswith("res.")})
        n_fourier = (sd["inp.weight"].shape[1] - 2) // 2
        model = (g["PINNModel"](n_hidden=n_hidden, width=width, n_fourier=n_fourier) if n_fourier
                 else g["PINNModel"](n_hidden=n_hidden, width=width))
        x_max, t_total = float(g["x_max"]), float(g["T_total"])

        def fwd(x, y, t, device="cpu"):
            xt = torch.as_tensor(np.asarray(x, np.float32).reshape(-1, 1) / x_max, device=device)
            tt = torch.as_tensor(np.asarray(t, np.float32).reshape(-1, 1) / t_total, device=device)
            with torch.no_grad():
                return n.model(xt, tt)
    else:
        names, offsets = LAYOUT_2D[case]
        width = sd["sts.0.weight"].shape[0]
        n_hidden = 1 + len({k.split(".")[1] for k in sd if k.startswith("stc.")})
        n_extra = sd["sts.0.weight"].shape[1] - 3
        if hasattr(g["PINN2D"], "from_state_dict"):
            model = g["PINN2D"].from_state_dict(sd)
        else:
            model = (g["PINN2D"](n_hidden=n_hidden, width=width, n_fourier=n_extra) if n_extra
                     else g["PINN2D"](n_hidden=n_hidden, width=width))

        def fwd(x, y, t, device="cpu"):
            c = [torch.as_tensor(np.asarray(a, np.float32).reshape(-1, 1), device=device) for a in (x, y, t)]
            with torch.no_grad():
                return n.model(*c)
    model.load_state_dict(sd, strict=True)
    model.eval()
    n.model, n.forward, n.names = model, fwd, names
    n.offsets = {m: float(g[v]) for m, v in offsets.items()}
    n.g = g
    return n


def predict_kinetic(n, x, y, t, device="cpu"):
    out = n.forward(x, y, t, device).cpu().numpy()
    res = {k: out[:, i] for i, k in enumerate(n.names)}
    for m, v in n.offsets.items():
        res[m] = res[m] - v
    return res


def load_equ1d(name):
    torch.set_default_dtype(torch.float32)
    ckpt, run = EQU1[name]
    n = Net()
    n.name, n.dim, n.run, n.ckpt = name, 1, run, ckpt
    n.model = load_sequential_mlp(ckpt)
    return n
