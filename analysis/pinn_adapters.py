"""
Turn a trained kinetic PINN checkpoint into the ``predict(x, y, t)`` callable
that ``acceptance.evaluate`` expects.

The adapters do not re-implement the networks: they execute the training
script's top level (``run_name`` is not ``__main__``, so nothing trains) and use
its own model class, input scaling and M_ic.  The script reads its inputs from
the CORE2D deck at import time, so the M_ic offset and the domain always match
the deck the model was trained on.  For a Da-sweep run, pass that run's deck.

Outputs are keyed by CORE2D column names; minerals are returned as
ΔM = M - M_ic, which is what OUTmit / OUTmix report.
"""

from __future__ import annotations

import contextlib
import io
import os
import runpy
from pathlib import Path

import numpy as np
import torch

__all__ = ["load_script", "kinetic_1d", "kinetic_2d"]

# output order of each script's network -> CORE2D names; minerals get their M_ic variable
LAYOUT_1D = {
    1: (["A+", "B-", "AB"], {"AB": "M_ic"}),
    2: (["A+", "B-2", "A2B"], {"A2B": "M_ic"}),
    3: (["A+", "B-", "C+", "AB", "CB"], {"AB": "MAB_ic", "CB": "MCB_ic"}),
}
LAYOUT_2D = {
    1: (["A+", "B-", "AB"], {"AB": "M_ic"}),
    2: (["A+", "B-2", "A2B"], {"A2B": "M_ic"}),
    3: (["A+", "B-", "C+", "AB", "CB"], {"AB": "MAB_ic", "CB": "MCB_ic"}),
}


def load_script(path, deck=None) -> dict:
    """Execute a training script's top level and return its namespace.
    ``deck`` re-binds the inputs through the script's ``load_inputs`` (Da sweep)."""
    path = Path(path).resolve()
    cwd = os.getcwd()
    try:
        os.chdir(path.parent)
        with contextlib.redirect_stdout(io.StringIO()):
            g = runpy.run_path(str(path), run_name="pinn_adapter")
            if deck is not None:
                if "load_inputs" in g:
                    g["load_inputs"](Path(deck))
                    # load_inputs() rebinds the script's LIVE module globals; run_path returned a
                    # copy taken before that, which still holds the default deck's values (e.g.
                    # M_ic = 2.0 instead of 2.63 at Da 1, which shifted every 1-D Da-1 dM by
                    # +0.63).  Use the live namespace.  Fixed 2026-12-18.
                    g = g["load_inputs"].__globals__
                elif not ("DECK_DIR" in g and Path(g["DECK_DIR"]).resolve() == Path(deck).resolve()):
                    # scripts without load_inputs() are fixed to one deck (2-D Cases 2, 3)
                    raise ValueError(f"{path.name} has no load_inputs(); it cannot switch decks")
    finally:
        os.chdir(cwd)
    return g


def _state_dict(ckpt):
    sd = torch.load(ckpt, map_location="cpu", weights_only=True)
    if isinstance(sd, dict) and "model_state_dict" in sd:
        sd = sd["model_state_dict"]
    return {k.replace("_orig_mod.", ""): v for k, v in sd.items()}


def kinetic_1d(case: int, script, ckpt, deck=None):
    g = load_script(script, deck)
    names, offsets = LAYOUT_1D[case]
    sd = _state_dict(ckpt)
    width = sd["inp.weight"].shape[0]
    n_hidden = len({k.split(".")[1] for k in sd if k.startswith("res.")})
    n_fourier = (sd["inp.weight"].shape[1] - 2) // 2      # Fourier features in x (1-D Case 1)
    model = (g["PINNModel"](n_hidden=n_hidden, width=width, n_fourier=n_fourier) if n_fourier
             else g["PINNModel"](n_hidden=n_hidden, width=width))
    model.load_state_dict(sd, strict=True)
    model.eval()
    x_max, t_total = g["x_max"], g["T_total"]
    m0 = {m: float(g[v]) for m, v in offsets.items()}

    def predict(x, y, t):
        with torch.no_grad():
            xt = torch.tensor(np.asarray(x, np.float32).reshape(-1, 1) / x_max)
            tt = torch.tensor(np.asarray(t, np.float32).reshape(-1, 1) / t_total)
            out = model(xt, tt).numpy()
        res = {n: out[:, i] for i, n in enumerate(names)}
        for m, v in m0.items():
            res[m] = res[m] - v
        return res

    predict.info = dict(script=str(script), ckpt=str(ckpt), deck=str(g.get("DECK_DIR")),
                        M_ic=m0, width=width, n_hidden=n_hidden)
    return predict


def kinetic_2d(case: int, script, ckpt, deck=None, batch=20000):
    g = load_script(script, deck)
    names, offsets = LAYOUT_2D[case]
    sd = _state_dict(ckpt)
    width = sd["sts.0.weight"].shape[0]
    n_hidden = 1 + len({k.split(".")[1] for k in sd if k.startswith("stc.")})
    n_extra = sd["sts.0.weight"].shape[1] - 3          # Fourier-feature inputs, if any
    if hasattr(g["PINN2D"], "from_state_dict"):         # Case 1 since 2026-12-21 (x / log-time features)
        model = g["PINN2D"].from_state_dict(sd)
    else:
        model = (g["PINN2D"](n_hidden=n_hidden, width=width, n_fourier=n_extra) if n_extra
                 else g["PINN2D"](n_hidden=n_hidden, width=width))
    model.load_state_dict(sd, strict=True)   # refuses checkpoints without input scaling
    model.eval()
    m0 = {m: float(g[v]) for m, v in offsets.items()}

    def predict(x, y, t):
        cols = [np.asarray(a, np.float32).reshape(-1, 1) for a in (x, y, t)]
        outs = []
        with torch.no_grad():
            for i in range(0, len(cols[0]), batch):
                outs.append(model(*(torch.tensor(c[i:i + batch]) for c in cols)).numpy())
        out = np.concatenate(outs)
        res = {n: out[:, i] for i, n in enumerate(names)}
        for m, v in m0.items():
            res[m] = res[m] - v
        return res

    predict.info = dict(script=str(script), ckpt=str(ckpt), deck=str(g.get("CORE2D_DIR")),
                        M_ic=m0, width=width, n_hidden=n_hidden)
    return predict
