"""
Review checks of the 2-D exact-transport baseline (2Dcases/kin/exact_transport.py), items 1-4.
Read-only use of the project; outputs go next to this script.

Independent reference ("REF"): pure finite-domain eigenfunction series for EVERY cosine mode
(no semi-infinite branch, no blending, no erfc approximation), with analytic cosine
coefficients c_n and analytic eigen coefficients B_nm, 1024 modes, 600 eigenfunctions,
float64.  For t >= 0.1 d the eigen series is converged to machine precision
(exp(-D_L beta_600^2 t) ~ e^-1700).
"""
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[5]  # repository root
sys.path.insert(0, str(ROOT / "2Dcases" / "kin"))
import exact_transport as ET  # noqa: E402

OUT = Path(__file__).resolve().parent
torch.set_num_threads(8)
V, DL, DT, L, LY = 0.10, 0.50, 0.20, 10.0, 4.0
RAMP = (1.2, 1.4, 2.6, 2.8)
log = open(OUT / "conv_transport.log", "w", encoding="utf-8")


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    log.write(s + "\n"); log.flush()


def f_inlet(y):
    a0, p0, p1, a1 = RAMP
    return np.clip((y - a0) / (p0 - a0), 0, 1) * np.clip((a1 - y) / (a1 - p1), 0, 1)


# ----------------------------------------------------------------------------- reference
class Reference:
    def __init__(self, n_modes=1024, n_eig=600):
        a0, p0, p1, a1 = RAMP
        n = np.arange(n_modes + 1)
        k = n * np.pi / LY
        c = np.zeros(n_modes + 1)
        c[0] = (0.5 * (p0 - a0) + (p1 - p0) + 0.5 * (a1 - p1)) / LY
        kk = k[1:]
        segs = [(a0, p0, -a0 / (p0 - a0), 1 / (p0 - a0)), (p0, p1, 1.0, 0.0), (p1, a1, a1 / (a1 - p1), -1 / (a1 - p1))]
        F = lambda y, al, be: (al + be * y) * np.sin(kk * y) / kk + be * np.cos(kk * y) / kk ** 2
        c[1:] = (2 / LY) * sum(F(y2, al, be) - F(y1, al, be) for y1, y2, al, be in segs)
        lam = DT * k ** 2
        U = np.sqrt(V * V + 4 * lam * DL)
        h = V / (2 * DL)
        r1, r2 = (V + U) / (2 * DL), (V - U) / (2 * DL)
        P = np.zeros(n_modes + 1); Q = np.zeros(n_modes + 1)
        for i in range(n_modes + 1):
            P[i], Q[i] = np.linalg.solve([[np.exp(-r1[i] * L), 1.0], [r1[i], r2[i] * np.exp(r2[i] * L)]], [1.0, 0.0])
        beta = np.array([brentq(lambda b: b * np.cos(b * L) + h * np.sin(b * L),
                                (m - 0.5) * np.pi / L + 1e-12, m * np.pi / L - 1e-12, xtol=1e-14)
                         for m in range(1, n_eig + 1)])
        norm = L / 2 - np.sin(2 * beta * L) / (4 * beta)
        sb, cb = np.sin(beta * L), np.cos(beta * L)
        A1 = (r1 - h)[:, None]; A2 = (r2 - h)[:, None]; b = beta[None]
        # int_0^L P e^{r1(x-L)} e^{-hx} sin(bx) dx, written without overflow
        I1 = P[:, None] * (np.exp(-h * L) * (A1 * sb - b * cb) + np.exp(-r1 * L)[:, None] * b) / (A1 ** 2 + b ** 2)
        I2 = Q[:, None] * (np.exp(A2 * L) * (A2 * sb - b * cb) + b) / (A2 ** 2 + b ** 2)
        B = -(I1 + I2) / norm                                    # (N+1, n_eig)
        self.c, self.k, self.P, self.Q, self.r1, self.r2 = c, k, P, Q, r1, r2
        self.kappa, self.beta, self.B, self.h = h * h * DL + lam, beta, B, h
        T = lambda a: torch.tensor(a, dtype=torch.float64)
        self.t = {n: T(v) for n, v in dict(c=c, k=k, P=P, Q=Q, r1=r1, r2=r2, kappa=self.kappa, beta=beta, BT=B.T.copy()).items()}

    def __call__(self, x, y, t, batch=4000):
        d = self.t
        out = []
        for i in range(0, len(x), batch):
            X, Y, Tt = (torch.tensor(np.asarray(v[i:i + batch], float)).reshape(-1, 1) for v in (x, y, t))
            cs = d["P"] * torch.exp(d["r1"] * (X - L)) + d["Q"] * torch.exp(d["r2"] * X)
            E = torch.sin(d["beta"] * X) * torch.exp(-DL * d["beta"] ** 2 * Tt)
            S = cs + torch.exp(self.h * X - d["kappa"] * Tt) * (E @ d["BT"])
            out.append((S * d["c"] * torch.cos(d["k"] * Y)).sum(1).numpy())
        return np.concatenate(out)


# ----------------------------------------------------------------------------- baseline
def build(n_modes=256, n_fin=24, n_eig=120):
    return ET.ExactTransport(V, DL, DT, L, LY, RAMP, n_modes=n_modes, n_fin=n_fin, n_eig=n_eig).double().eval()


def set_blend(t0, t1):
    ET.T_SEMI, ET.T_FIN = t0, t1


def ev(et, x, y, t, dtype=torch.float64, batch=10000):
    out = []
    with torch.no_grad():
        for i in range(0, len(x), batch):
            c = [torch.tensor(np.asarray(v[i:i + batch], float), dtype=dtype).reshape(-1, 1) for v in (x, y, t)]
            out.append(et(*c).double().numpy().ravel())
    return np.concatenate(out)


xs, ys = np.linspace(0, L, 51), np.linspace(0, LY, 21)
TS = np.r_[[0.1, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0], np.arange(5.0, 300.01, 5.0)]
Tg, Xg, Yg = (v.ravel() for v in np.meshgrid(TS, xs, ys, indexing="ij"))


def main():
    t0 = time.time()
    ref = Reference()
    say(f"reference built ({time.time() - t0:.0f} s); c_0 = {ref.c[0]:.6f}")
    # sanity: reference at t -> large equals steady state; inlet a(0,y) equals series of f
    a_ref = ref(Xg, Yg, Tg)
    say(f"reference on {len(TS)} snapshots x 51 x 21 nodes ({time.time() - t0:.0f} s)")
    # 1024-mode reference vs analytic f at inlet nodes
    inl = Xg == 0
    say(f"REF inlet nodes |a - f(y)| max {np.abs(a_ref[inl] - f_inlet(Yg[inl])).max():.2e}")
    np.save(OUT / "a_ref_nodes.npy", a_ref)

    # ------------------------------------------------------------------ item 1
    say("\n== Item 1: convergence vs REF (1024 modes, pure eigen series) on 51 x 21 nodes ==")
    say(f"snapshots: {list(TS[:8])} + every 5 d to 300 d ({len(TS)} total)")
    early, late, nx0 = Tg <= 4.0, Tg >= 5.0, Xg > 0
    rows = []

    def stats(lab, a):
        d = np.abs(a - a_ref)
        r = dict(lab=lab, max_all=d.max(), rms_all=np.sqrt((d ** 2).mean()),
                 max_early=d[early].max(), max_late=d[late].max(),
                 max_nox0=d[nx0].max(), rms_nox0=np.sqrt((d[nx0] ** 2).mean()))
        # worst location
        j = d.argmax(); r["where"] = f"x={Xg[j]:.1f} y={Yg[j]:.1f} t={Tg[j]:g}"
        rows.append(r)
        say(f"{lab:34s} max {r['max_all']:.2e} rms {r['rms_all']:.2e} | t<=4 max {r['max_early']:.2e} "
            f"t>=5 max {r['max_late']:.2e} | x>0: max {r['max_nox0']:.2e} rms {r['rms_nox0']:.2e} | worst {r['where']}")

    set_blend(1.0, 2.0)
    for nm in (64, 128, 256, 512, 1024):
        stats(f"modes {nm} (n_fin 24, n_eig 120)", ev(build(nm), Xg, Yg, Tg))
    for nf in (12, 48):
        stats(f"256 modes, n_fin {nf}", ev(build(256, n_fin=nf), Xg, Yg, Tg))
    for ne in (60, 240):
        stats(f"256 modes, n_eig {ne}", ev(build(256, n_eig=ne), Xg, Yg, Tg))
    et = build(256)
    for bw in ((0.5, 1.0), (1.0, 2.0), (2.0, 4.0)):
        set_blend(*bw)
        stats(f"256 modes, blend {bw[0]}-{bw[1]} d", ev(et, Xg, Yg, Tg))
    set_blend(1.0, 2.0)
    et32 = ET.ExactTransport(V, DL, DT, L, LY, RAMP).eval()
    stats("256 modes, float32 (as in training)", ev(et32, Xg, Yg, Tg, dtype=torch.float32))
    import pandas as pd
    pd.DataFrame(rows).to_csv(OUT / "item1_convergence.csv", index=False)

    # ------------------------------------------------------------------ item 2
    say("\n== Item 2: branch mismatch inside the blend window (256 modes, modes 0-24 blended) ==")
    et = build(256)
    for bw in ((0.5, 1.0), (1.0, 2.0), (2.0, 4.0)):
        tt = np.linspace(bw[0], bw[1], 21)
        xf, yf = np.linspace(0, L, 201), np.linspace(0, LY, 41)
        T3, X3, Y3 = (v.ravel() for v in np.meshgrid(tt, xf, yf, indexing="ij"))
        res = {}
        for lab, blend in (("semi", (1e8, 1e8 + 1)), ("fin", (-2.0, -1.0))):
            set_blend(*blend)
            vals, dts = [], []
            for i in range(0, len(X3), 10000):
                x = torch.tensor(X3[i:i + 10000]).reshape(-1, 1)
                y = torch.tensor(Y3[i:i + 10000]).reshape(-1, 1)
                t = torch.tensor(T3[i:i + 10000]).reshape(-1, 1).requires_grad_(True)
                a = et(x, y, t)
                (at,) = torch.autograd.grad(a.sum(), t)
                vals.append(a.detach().numpy().ravel()); dts.append(at.numpy().ravel())
            res[lab] = (np.concatenate(vals), np.concatenate(dts))
        da = np.abs(res["semi"][0] - res["fin"][0]); dat = np.abs(res["semi"][1] - res["fin"][1])
        scale_t = np.abs(res["fin"][1]).max()
        width = bw[1] - bw[0]
        say(f"blend {bw[0]}-{bw[1]} d: max |a_semi - a_fin| {da.max():.2e}; max |d_t a_semi - d_t a_fin| {dat.max():.2e} "
            f"(max |a_t| {scale_t:.3f} 1/d); extra term w'(t)(a_fin - a_semi) <= {1.5 / width * da.max():.2e} 1/d; "
            f"jump of a_tt at window ends <= {6 / width ** 2 * da.max():.2e} 1/d^2; worst |da| at x={X3[da.argmax()]:.2f} y={Y3[da.argmax()]:.2f} t={T3[da.argmax()]:.2f}")
    set_blend(1.0, 2.0)

    # ------------------------------------------------------------------ item 3
    say("\n== Item 3: PDE residual (autograd, float64, 256 modes, blend 1-2 d) ==")
    rng = np.random.default_rng(0)
    windows = {"t < 2 d": (0.01, 2.0, "log"), "2-10 d": (2.0, 10.0, "lin"), "> 10 d": (10.0, 300.0, "lin")}
    for wname, (ta, tb, kind) in windows.items():
        n = 120000
        t_s = np.exp(rng.uniform(np.log(ta), np.log(tb), n)) if kind == "log" else rng.uniform(ta, tb, n)
        x_s = np.where(rng.random(n) < 0.5, rng.uniform(0, L, n), rng.uniform(0, 1.0, n))  # half within 1 dm of inlet
        y_s = rng.uniform(0, LY, n)
        R, Tm, At, Xs = [], [], [], []
        for i in range(0, n, 5000):
            x = torch.tensor(x_s[i:i + 5000]).reshape(-1, 1).requires_grad_(True)
            y = torch.tensor(y_s[i:i + 5000]).reshape(-1, 1).requires_grad_(True)
            t = torch.tensor(t_s[i:i + 5000]).reshape(-1, 1).requires_grad_(True)
            a = et(x, y, t)
            ax, ay, at = torch.autograd.grad(a.sum(), (x, y, t), create_graph=True)
            (axx,) = torch.autograd.grad(ax.sum(), x, retain_graph=True)
            (ayy,) = torch.autograd.grad(ay.sum(), y)
            terms = torch.cat([at, V * ax, -DL * axx, -DT * ayy], 1).detach().numpy()
            R.append(terms.sum(1)); Tm.append(np.abs(terms).max(1))
        R, Tm = np.concatenate(R), np.concatenate(Tm)
        for delta in (0.0, 0.01, 0.05):
            m = x_s >= delta
            sc = np.sqrt((Tm[m] ** 2).mean())
            r = np.abs(R[m])
            big = Tm[m] > 1e-3 * Tm[m].max()
            pw = r[big] / Tm[m][big]
            say(f"{wname:8s} x>={delta:<5}: n={m.sum()} scale RMS(max term) {sc:.3e} 1/d | RMS|res|/scale {np.sqrt((r ** 2).mean()) / sc:.2e} "
                f"p99 {np.percentile(r, 99) / sc:.2e} max {r.max() / sc:.2e} | pointwise |res|/max term (where term > 1e-3 max): p99 {np.percentile(pw, 99):.2e} max {pw.max():.2e}")
        j = np.abs(R).argmax()
        say(f"   worst point x={x_s[j]:.4f} y={y_s[j]:.3f} t={t_s[j]:.4f} |res| {abs(R[j]):.2e} max term {Tm[j]:.2e}")

    say("\n-- boundary conditions (float64, 256 modes) --")
    yf = np.linspace(0, LY, 4001)
    tb = np.array([1e-6, 0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 10.0, 100.0, 300.0])
    Tb, Yb = (v.ravel() for v in np.meshgrid(tb, yf, indexing="ij"))
    ain = ev(et, np.zeros_like(Yb), Yb, Tb)
    e = np.abs(ain - f_inlet(Yb))
    on_nodes = np.isin(np.round(Yb, 6), np.round(ys, 6))
    say(f"inlet a(0,y,t) - f(y): max {e.max():.2e} (at y={Yb[e.argmax()]:.3f}), RMS {np.sqrt((e ** 2).mean()):.2e}; "
        f"at the 21 inlet nodes max {e[on_nodes].max():.2e}")
    for nm in (64, 128, 512, 1024):
        e2 = np.abs(ev(build(nm), np.zeros_like(Yb), Yb, Tb) - f_inlet(Yb))
        say(f"   {nm} modes: inlet max {e2.max():.2e} RMS {np.sqrt((e2 ** 2).mean()):.2e}, nodes max {e2[on_nodes].max():.2e}")
    # walls and outlet by autograd
    xf = np.linspace(0, L, 401)
    tw = np.array([0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 10.0, 100.0, 300.0])

    def grads(x_, y_, t_):
        x = torch.tensor(x_).reshape(-1, 1).requires_grad_(True)
        y = torch.tensor(y_).reshape(-1, 1).requires_grad_(True)
        t = torch.tensor(t_).reshape(-1, 1)
        a = et(x, y, t)
        gx, gy = torch.autograd.grad(a.sum(), (x, y))
        return gx.numpy().ravel(), gy.numpy().ravel()

    Tw, Xw = (v.ravel() for v in np.meshgrid(tw, xf, indexing="ij"))
    _, gy0 = grads(Xw, np.zeros_like(Xw), Tw)
    _, gyL = grads(Xw, np.full_like(Xw, LY), Tw)
    # interior gradient scale
    Ti, Xi, Yi = (v.ravel() for v in np.meshgrid(tw, xf[::4], np.linspace(0, LY, 81), indexing="ij"))
    gxi, gyi = grads(Xi, Yi, Ti)
    say(f"walls: max |a_y(y=0)| {np.abs(gy0).max():.2e}, max |a_y(y=4)| {np.abs(gyL).max():.2e} 1/dm "
        f"(interior max |a_y| {np.abs(gyi).max():.2f} 1/dm)")
    yo = np.linspace(0, LY, 81)
    to = np.r_[0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, np.arange(5, 301, 5.0)]
    To, Yo = (v.ravel() for v in np.meshgrid(to, yo, indexing="ij"))
    gxo, _ = grads(np.full_like(Yo, L), Yo, To)
    for lab, m in (("t<=2", To <= 2), ("t>2", To > 2)):
        say(f"outlet {lab}: max |a_x(x=10)| {np.abs(gxo[m]).max():.2e} 1/dm (interior max |a_x| {np.abs(gxi).max():.2f} 1/dm)")
    # outlet in the semi-infinite branch alone, to show its size at the end of its window
    set_blend(1e8, 1e8 + 1)
    gxs, _ = grads(np.full_like(Yo, L), Yo, np.clip(To, 0, 4.0))
    say(f"   semi-infinite branch alone up to t = 4 d: max |a_x(x=10)| {np.abs(gxs).max():.2e} 1/dm")
    set_blend(1.0, 2.0)

    # ------------------------------------------------------------------ item 4
    say("\n== Item 4: t = 0 ==")
    for xv in (0.0, 1e-4, 1e-3, 0.01, 0.2, 1.0, 5.0):
        for tv in (0.0, 1e-6, 1e-3):
            v = ev(et, np.full(4001, xv), yf, np.full(4001, tv))
            say(f"x={xv:<7g} t={tv:<6g}: max a {v.max():.3e}  max|a - f(y)| {np.abs(v - f_inlet(yf)).max():.3e}")
    say(f"\ntotal {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
