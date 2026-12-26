"""
Rebuild a trained PINN from a bare ``state_dict`` checkpoint.

All three 1-D equilibrium cases save a plain checkpoint with no architecture
metadata::

    net.0.weight (64, 2)    net.0.bias (64,)
    net.2.weight (64, 64)   net.2.bias (64,)
    net.4.weight (64, 64)   net.4.bias (64,)
    net.6.weight (1, 64)    net.6.bias (1,)

The gaps in the indices are the activations in the original
``nn.Sequential(Linear, Tanh, Linear, Tanh, Linear, Tanh, Linear)``.  Rather
than hard-coding "2-64-64-64-1", the shapes are read back out of the
checkpoint and the module is reconstructed to match, so a checkpoint trained
at a different width or depth still loads.

``strict=True`` is used on load: if the rebuilt module does not match the
checkpoint exactly, that is a bug worth surfacing, not something to paper over.
"""

from __future__ import annotations

import re
from pathlib import Path

import torch
import torch.nn as nn

__all__ = ["load_sequential_mlp", "describe_checkpoint"]


def _extract_state_dict(obj):
    """Accept a raw state_dict or a common wrapper dict."""
    if isinstance(obj, dict):
        if obj and all(torch.is_tensor(v) for v in obj.values()):
            return obj
        for key in ("model_state_dict", "state_dict", "model", "net"):
            inner = obj.get(key)
            if isinstance(inner, dict) and all(
                torch.is_tensor(v) for v in inner.values()
            ):
                return inner
    raise ValueError(
        "checkpoint is not a state_dict and has no recognised state_dict key "
        f"(top-level keys: {list(obj)[:10] if isinstance(obj, dict) else type(obj)})"
    )


def describe_checkpoint(path):
    """{param_name: shape} -- for diagnostics."""
    obj = torch.load(Path(path), map_location="cpu", weights_only=False)
    sd = _extract_state_dict(obj)
    return {k: tuple(v.shape) for k, v in sd.items()}


def load_sequential_mlp(path, prefix="net", activation=nn.Tanh, device="cpu"):
    """
    Reconstruct ``nn.Sequential`` with *activation* between Linear layers.

    Returns the module in ``eval()`` mode on *device*.
    """
    obj = torch.load(Path(path), map_location="cpu", weights_only=False)
    sd = _extract_state_dict(obj)

    pat = re.compile(rf"^{re.escape(prefix)}\.(\d+)\.weight$")
    idx = sorted(int(m.group(1)) for k in sd if (m := pat.match(k)))
    if not idx:
        raise ValueError(
            f"no '{prefix}.<i>.weight' entries in checkpoint; keys: {list(sd)[:10]}"
        )

    layers = []
    for pos, i in enumerate(idx):
        w = sd[f"{prefix}.{i}.weight"]
        out_f, in_f = w.shape
        layers.append(nn.Linear(in_f, out_f))
        if pos < len(idx) - 1:          # no activation after the output layer
            layers.append(activation())

    model = nn.Sequential(*layers)

    # Remap the checkpoint's sparse indices onto our dense 0,1,2,... ordering.
    remap = {}
    for pos, i in enumerate(idx):
        dense = pos * 2               # Linear at even positions
        remap[f"{dense}.weight"] = sd[f"{prefix}.{i}.weight"]
        remap[f"{dense}.bias"] = sd[f"{prefix}.{i}.bias"]

    model.load_state_dict(remap, strict=True)
    return model.to(device).eval()
