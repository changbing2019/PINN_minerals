"""E1 (2-D equilibrium): the PINN's mixing ratio a(x, y, t) and the exact series solution, both in
float64 with autograd gradients, plus the De Simoni chemistry of equ2d_exact_reference.py."""
from __future__ import annotations

import numpy as np
import torch

from common import ROOT, col  # noqa: F401  (sets sys.path)
import equ2d_exact_reference as ex  # noqa: E402

torch.set_num_threads(8)


class E1:
    def __init__(self, name="E1-2D"):
        script, ckpt, run, solutes = ex.PINN_CASES[name]
        mineral, ridx, tracer = ex.CHEM[name]
        g, model = ex.load_pinn(script, ckpt)
        self.g, self.model = g, model.double().eval()
        self.ckpt, self.run, self.solutes, self.mineral = ckpt, run, solutes, mineral
        self.chem = ex.Chemistry(g["compute_species"], solutes, ridx)
        self.d1 = [s.derivative(1) for s in self.chem.splines]
        self.DL, self.DT, self.T = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
        self.V, self.L, self.Ly = float(g["Vx"]), float(g["Lx"]), float(g["Ly"])
        self.et = ex.build_exact(g)          # float64 ExactTransport (256 modes)
        self.hard = [float(v) for v in model.hard]

    # a and its gradients ------------------------------------------------------
    def _eval(self, which, x, y, t, need_x=True, need_y=True, bs=40000):
        outs = {k: [] for k in ("a", "ax", "ay")}
        for i in range(0, len(x), bs):
            xx = col(x[i:i + bs]).requires_grad_(need_x)
            yy = col(y[i:i + bs]).requires_grad_(need_y)
            tt = col(t[i:i + bs])
            if which == "pinn":
                a = self.model(xx, yy, tt / self.T)
            else:
                a = 1.0 - self.et(xx, yy, tt)
            vs = [v for v, n in ((xx, need_x), (yy, need_y)) if n]
            gr = torch.autograd.grad(a.sum(), vs) if vs else []
            gr = list(gr)
            outs["a"].append(a.detach().numpy().ravel())
            outs["ax"].append(gr.pop(0).numpy().ravel() if need_x else np.zeros(len(xx)))
            outs["ay"].append(gr.pop(0).numpy().ravel() if need_y else np.zeros(len(xx)))
        return {k: np.concatenate(v) for k, v in outs.items()}

    def pinn(self, x, y, t, **kw):
        return self._eval("pinn", np.asarray(x, float), np.asarray(y, float), np.asarray(t, float), **kw)

    def exact(self, x, y, t, **kw):
        return self._eval("exact", np.asarray(x, float), np.asarray(y, float), np.asarray(t, float), **kw)

    # chemistry ----------------------------------------------------------------
    def conc(self, a, k):
        return self.chem.splines[k](np.clip(a, 0, 1))

    def dconc(self, a, k):
        return self.d1[k](np.clip(a, 0, 1))

    def rate(self, e):
        return self.chem.curvature(e["a"]) * (self.DL * e["ax"] ** 2 + self.DT * e["ay"] ** 2)
