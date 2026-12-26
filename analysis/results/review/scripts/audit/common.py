"""Shared helpers for the conservation audit and the gradient analysis (review response, 2026-12-24).

Loads the paper's PINNs in float64 on the CPU (no project file is modified) and provides
composite Gauss-Legendre quadrature on panels.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))

import pinn_adapters as pa  # noqa: E402
import run_acceptance as ra  # noqa: E402
# copied from analysis/rescore_kinetic.py (that module parses argv on import)
CKPTS = {
    "K1-1D-Da1": ra.K1D / "models_K1_k1e-2_causal_then_plain_120k/model_final.pt",
    "K1-2D-Da0.1": ra.K2D / "Case1/models_K1_k1e-3_ebtie_causal_then_plain_120k/phase2_model.pth",
}

torch.set_num_threads(8)
DEV = torch.device("cpu")


def gl_panels(breaks, n):
    """Nodes and weights of composite Gauss-Legendre quadrature with n nodes per panel."""
    xg, wg = np.polynomial.legendre.leggauss(n)
    X, W = [], []
    for a, b in zip(breaks[:-1], breaks[1:]):
        X.append(0.5 * (b - a) * xg + 0.5 * (b + a))
        W.append(0.5 * (b - a) * wg)
    return np.concatenate(X), np.concatenate(W)


def col(v):
    return torch.tensor(np.asarray(v, float).reshape(-1, 1), dtype=torch.float64, device=DEV)


# ---------------------------------------------------------------------------
# kinetic models
# ---------------------------------------------------------------------------
def kinetic_1d_model(name):
    dim, case, run, *_ = ra.CASES[name]
    script, _ = ra.script_and_ckpt(dim, case, run)
    g = pa.load_script(script, deck=run)
    sd = pa._state_dict(CKPTS[name])
    width = sd["inp.weight"].shape[0]
    n_hidden = len({k.split(".")[1] for k in sd if k.startswith("res.")})
    n_fourier = (sd["inp.weight"].shape[1] - 2) // 2
    model = (g["PINNModel"](n_hidden=n_hidden, width=width, n_fourier=n_fourier) if n_fourier
             else g["PINNModel"](n_hidden=n_hidden, width=width))
    model.load_state_dict(sd, strict=True)
    model = model.double().eval()
    return g, model, run


def kinetic_2d_model(name):
    dim, case, run, *_ = ra.CASES[name]
    script, _ = ra.script_and_ckpt(dim, case, run)
    g = pa.load_script(script, deck=run)
    sd = pa._state_dict(CKPTS[name])
    model = g["PINN2D"].from_state_dict(sd)
    model.load_state_dict(sd, strict=True)
    model = model.double().eval()
    return g, model, run


# ---------------------------------------------------------------------------
# CORE2D's own solute mass balance (OUTmasol.out)
# ---------------------------------------------------------------------------
def read_masol(path):
    """{time: {'solute': [...], 'entering': [...], 'leaving': [...]}} in CORE2D's units."""
    out, t = {}, None
    num = r"([-+0-9.Ee]+)"
    for line in Path(path).read_text(errors="replace").splitlines():
        m = re.match(r"\s*([0-9.]+)\s+total solute in system=>\s+(.*)", line)
        if m:
            t = float(m.group(1))
            out[t] = {"solute": [float(v) for v in m.group(2).split()]}
            continue
        m = re.match(r"\s*total entering mass ==>\s+(.*)", line)
        if m and t is not None:
            out[t]["entering"] = [float(v) for v in m.group(1).split()]
        m = re.match(r"\s*total leaving  mass ==>\s+(.*)", line)
        if m and t is not None:
            out[t]["leaving"] = [float(v) for v in m.group(1).split()]
    return out
