"""
Registry and evaluator for the three 1-D *equilibrium* cases.

These follow the De Simoni formulation: the network predicts only the
conservative component ``u``; aqueous species are recovered analytically from
the equilibrium condition, and the mineral amount is obtained by integrating
the reaction rate in time::

    r(x,t) = d2(B)/du2 * D * (du/dx)^2          [De Simoni et al., 2005/2007]
    P(x,t) = \\int_0^t r(x,t') dt'               [moles precipitated]

Case definitions (verified against the CORE2D input decks, not against
CLAUDE.md, which carries a different and incorrect Case-1 initial condition):

    Case 1   AB(s)      <-> A+ + B-        K     = 0.1     IC A=0.5 B=0.2
    Case 2   A2B(s)     <-> 2A+ + B2-      Keq   = 0.005   IC A=0.1 B=0.5
    Case 3   AB + CB    <-> A+,C+ + B-     K_AB  = 0.1,
                                           K_CB  = 0.01    IC A=0.2 B=0.5 C=0.02

Note on d2B/du2 for Case 2
--------------------------
``case2_PINN_eq_v2.py`` computes this with a central difference divided by
``eps**2`` with ``eps = 1e-5``.  In float32 that is catastrophic cancellation
(the numerator loses ~10 significant digits before being divided by 1e-10).
The analytic derivative is used here instead:

    A' = A / (3A - 2u)
    d2B/du2 = (A - u*A') / (3A - 2u)^2

which is exact and stable.  This affects only the *mineral* comparison;
aqueous species are unaffected.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import torch

PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Shared transport parameters (identical across the three 1-D cases)
X_MAX = 10.0      # dm
T_MAX_PINN = 300.0  # days -- the window the networks were TRAINED on (150 for the pre-2026-12-14 models, kept as model/pinn_model_t150.pt)
V = 0.1           # dm/day
D = 0.1           # dm2/day


# --------------------------------------------------------------------------
# Speciation + curvature (d2/du2 of the ion shared with the mineral)
# --------------------------------------------------------------------------

def _spec_case1(u, K=0.1):
    s = np.sqrt(u**2 + 4 * K)
    C2 = (-u + s) / 2.0          # B-
    C1 = u + C2                  # A+
    d2 = 2 * K / (u**2 + 4 * K) ** 1.5
    return {"A": C1, "B": C2}, d2


def _spec_case2(u, Keq=0.005):
    u = np.asarray(u, dtype=float)
    A = np.empty_like(u)
    for i, ui in enumerate(u.ravel()):
        # A^3 - u A^2 - 2K = 0, take the positive real root
        roots = np.roots([1.0, -ui, 0.0, -2 * Keq])
        real = roots[np.abs(roots.imag) < 1e-9].real
        pos = real[real > 0]
        A.ravel()[i] = pos[0] if pos.size else np.nan
    B = (A - u) / 2.0
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = 3 * A - 2 * u
        Ap = A / denom
        d2 = (A - u * Ap) / denom**2
    return {"A": A, "B": B}, d2


def _spec_case3(u, K_AB=0.1, K_CB=0.01):
    Ktot = K_AB + K_CB
    s = np.sqrt(u**2 + 4 * Ktot)
    B = (-u + s) / 2.0
    A = K_AB / B
    C = K_CB / B
    d2 = 2 * Ktot / (u**2 + 4 * Ktot) ** 1.5
    return {"A": A, "B": B, "C": C}, d2


# --------------------------------------------------------------------------
# Case registry
# --------------------------------------------------------------------------

@dataclass
class Equ1DCase:
    name: str
    model_path: Path
    core2d_dir: Path
    speciation: Callable
    # PINN species name -> CORE2D column name
    species_map: dict
    # label -> list of CORE2D mineral columns summed for comparison
    mineral_map: dict
    x_max: float = X_MAX
    t_max: float = T_MAX_PINN
    notes: list = field(default_factory=list)

    def exists(self):
        return self.model_path.exists() and self.core2d_dir.is_dir()


def build_registry():
    base = PROJECT_ROOT / "mineralreactions_equ"
    return [
        Equ1DCase(
            name="equ1d_case1",
            model_path=base / "Case1" / "model" / "pinn_model.pt",
            core2d_dir=base / "Case1" / "core2dv4_mineralEqu_run1",
            speciation=_spec_case1,
            species_map={"A": "A+", "B": "B-"},
            mineral_map={"AB": ["AB"]},
            notes=["CORE2D 'C' is an inert tracer not represented by the PINN."],
        ),
        Equ1DCase(
            name="equ1d_case2",
            model_path=base / "Case2" / "model" / "pinn_model.pt",
            core2d_dir=base / "Case2" / "core2dv4_mineralEq_run2",
            speciation=_spec_case2,
            species_map={"A": "A+", "B": "B-2"},
            mineral_map={"A2B": ["A2B"]},
            notes=[
                "CORE2D 'C' is an inert tracer not represented by the PINN.",
                "d2B/du2 computed analytically (script's eps=1e-5 version is unstable).",
            ],
        ),
        Equ1DCase(
            name="equ1d_case3",
            model_path=base / "Case3" / "model" / "pinn_model.pt",
            core2d_dir=base / "Case3" / "core2dv4_mineralEq_run3",
            speciation=_spec_case3,
            species_map={"A": "A+", "B": "B-", "C": "C+"},
            # The De Simoni single-rate formulation yields TOTAL precipitation;
            # it does not partition between the two minerals, so compare to the sum.
            mineral_map={"AB+CB (total)": ["AB", "CB"]},
            notes=[
                "Single De Simoni rate -> total mineral only; compared against "
                "CORE2D AB+CB sum, not resolved per mineral.",
            ],
        ),
    ]


# --------------------------------------------------------------------------
# Forward evaluation
# --------------------------------------------------------------------------

def predict_u(model, x_phys, t_phys, x_max, t_max, device="cpu", need_grad=False):
    """
    Evaluate u at physical (x, t).  Returns (u, du/dx) with du/dx in
    physical units; du/dx is None when *need_grad* is False.

    The networks were trained on normalised inputs x/x_max, t/t_max in [0,1],
    so the chain rule puts the 1/x_max factor back on the gradient.
    """
    x = np.asarray(x_phys, dtype=np.float32).reshape(-1, 1)
    t = np.asarray(t_phys, dtype=np.float32).reshape(-1, 1)

    xn = torch.tensor(x / x_max, device=device, requires_grad=need_grad)
    tn = torch.tensor(t / t_max, device=device)

    u = model(torch.cat([xn, tn], dim=1))

    if not need_grad:
        return u.detach().cpu().numpy().ravel().astype(float), None

    (du_dxn,) = torch.autograd.grad(u, xn, torch.ones_like(u))
    du_dx = (du_dxn / x_max).detach().cpu().numpy().ravel().astype(float)
    return u.detach().cpu().numpy().ravel().astype(float), du_dx


def mineral_profile(model, case, x_points, t_targets, device="cpu", n_steps=400):
    """
    Cumulative precipitated mineral P(x, t) by trapezoidal integration of the
    De Simoni rate from t=0, evaluated on a uniform grid then interpolated to
    *t_targets*.

    Returns an array shaped (len(x_points), len(t_targets)).
    """
    x_points = np.asarray(x_points, dtype=float)
    t_targets = np.asarray(t_targets, dtype=float)

    t_grid = np.linspace(0.0, float(max(t_targets.max(), 1e-12)), n_steps)

    # rate on the (x, t) grid
    XX, TT = np.meshgrid(x_points, t_grid, indexing="ij")
    u, du_dx = predict_u(
        model, XX.ravel(), TT.ravel(), case.x_max, case.t_max,
        device=device, need_grad=True,
    )
    _, d2 = case.speciation(u)
    rate = (d2 * D * du_dx**2).reshape(XX.shape)

    # cumulative trapezoid along time
    dt = np.diff(t_grid)
    incr = 0.5 * (rate[:, 1:] + rate[:, :-1]) * dt
    P_grid = np.concatenate(
        [np.zeros((rate.shape[0], 1)), np.cumsum(incr, axis=1)], axis=1
    )

    out = np.empty((len(x_points), len(t_targets)))
    for i in range(len(x_points)):
        out[i] = np.interp(t_targets, t_grid, P_grid[i])
    return out
