"""Task 1 (trainable parameters) and Task 3 (inference timing) for the paper networks.

    python params_timing.py            -> params.csv, timing.csv in this folder
CPU timings use torch.set_num_threads(1) and (8); GPU timings are on an RTX 4000 Ada that was
running other training jobs at the same time (shared, so GPU numbers are upper bounds).
"""
import json
import statistics
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402
from acceptance import Reference  # noqa: E402

REPEATS = int(sys.argv[1]) if len(sys.argv) > 1 else 15
THREADS = (1, 8)
GPU = torch.cuda.is_available()


def trainable(model):
    named = [(k, p.numel()) for k, p in model.named_parameters() if p.requires_grad]
    frozen = [(k, p.numel()) for k, p in model.named_parameters() if not p.requires_grad]
    return sum(v for _, v in named), named, frozen


def timeit(fn, repeats=REPEATS, warm=2, sync=False):
    for _ in range(warm):
        fn()
    if sync:
        torch.cuda.synchronize()
    ts = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        if sync:
            torch.cuda.synchronize()
        ts.append(time.perf_counter() - t0)
    return statistics.median(ts), min(ts), max(ts)


def grid(run, minerals=()):
    ref = Reference.load(run, ["A+"], list(minerals))
    f = ref.fields
    times = np.sort(f.time.unique())
    nodes = f[f.time == times[0]][["x", "y"]].to_numpy(float)
    return nodes, times


def snap_inputs(nodes, times, one=True):
    if one:
        t = np.full(len(nodes), 150.0)
        return nodes[:, 0], nodes[:, 1], t
    X = np.tile(nodes[:, 0], len(times)); Y = np.tile(nodes[:, 1], len(times)); T = np.repeat(times, len(nodes))
    return X, Y, T


rows_p, rows_t = [], []


def record(name, task, device, threads, med, lo, hi, npts):
    rows_t.append(dict(model=name, task=task, device=device, threads=threads, median_s=med, min_s=lo, max_s=hi,
                       points=npts))
    print(f"  {name:12s} {task:34s} {device:4s} thr={threads!s:4s} median {med*1e3:9.2f} ms  ({npts} pts)", flush=True)


def time_devices(name, task, fn_dev, npts, repeats=REPEATS):
    """fn_dev(device) -> callable"""
    for th in THREADS:
        torch.set_num_threads(th)
        med, lo, hi = timeit(fn_dev("cpu"), repeats)
        record(name, task, "cpu", th, med, lo, hi, npts)
    if GPU:
        torch.set_num_threads(8)
        med, lo, hi = timeit(fn_dev("cuda"), repeats, sync=True)
        record(name, task, "cuda", "-", med, lo, hi, npts)


# ------------------------------------------------------------------ kinetic
for name in C.KIN:
    n = C.load_kinetic(name)
    tot, named, frozen = trainable(n.model)
    rows_p.append(dict(model=name, trainable=tot, frozen_params=sum(v for _, v in frozen),
                       non_linear_trainables=";".join(f"{k}:{v}" for k, v in named if not (k.endswith(".weight") or k.endswith(".bias"))),
                       ckpt=str(n.ckpt)))
    print(f"{name}: trainable {tot}", flush=True)
    nodes, times = grid(n.run)
    for one in (True, False):
        x, y, t = snap_inputs(nodes, times, one)
        task = "one snapshot" if one else f"all {len(times)} snapshots"

        def fn_dev(dev, x=x, y=y, t=t, n=n):
            n.model.to(dev)
            return lambda: C.predict_kinetic(n, x, y, t, dev)
        time_devices(name, task, fn_dev, len(x))
    n.model.to("cpu")

# ------------------------------------------------------------------ 1-D equilibrium
from cases_equ1d import build_registry, mineral_profile, predict_u  # noqa: E402

reg = {c.name: c for c in build_registry()}
for name, key in (("E1-1D", "equ1d_case1"), ("E2-1D", "equ1d_case2"), ("E3-1D", "equ1d_case3")):
    n = C.load_equ1d(name)
    case = reg[key]
    tot, named, frozen = trainable(n.model)
    rows_p.append(dict(model=name, trainable=tot, frozen_params=sum(v for _, v in frozen), non_linear_trainables="",
                       ckpt=str(n.ckpt)))
    print(f"{name}: trainable {tot}", flush=True)
    mins = list(case.mineral_map.values())[0]
    nodes, times = grid(n.run)
    xs = np.sort(np.unique(nodes[:, 0]))
    for one in (True, False):
        x, y, t = snap_inputs(nodes, times, one)
        task = ("one snapshot" if one else f"all {len(times)} snapshots") + " (aqueous)"

        def fn_dev(dev, x=x, t=t, n=n, case=case):
            n.model.to(dev)
            return lambda: case.speciation(predict_u(n.model, x, t, case.x_max, case.t_max, device=dev)[0])
        time_devices(name, task, fn_dev, len(x))

    # mineral: De Simoni rate integrated in time (400 steps), at all 61 snapshot times, on the 51 x-nodes
    def fn_dev(dev, n=n, case=case):
        n.model.to(dev)
        return lambda: mineral_profile(n.model, case, xs, times, device=dev, n_steps=400)
    time_devices(name, f"mineral, all snapshots (400 t-steps x {len(xs)} x)", fn_dev, len(xs) * 400,
                 repeats=max(5, REPEATS // 3))
    n.model.to("cpu")

# ------------------------------------------------------------------ 2-D equilibrium (E1 network)
import equ2d_exact_reference as E  # noqa: E402  (sets default dtype float64 and 4 threads at import)

script, ckpt, run, solutes = E.PINN_CASES["E1-2D"]
g, model = E.load_pinn(script, ckpt)
torch.set_default_dtype(torch.float32)
tot, named, frozen = trainable(model)
rows_p.append(dict(model="E1-2D", trainable=tot, frozen_params=sum(v for _, v in frozen),
                   non_linear_trainables="", ckpt=str(ckpt)))
print(f"E1-2D: trainable {tot}, frozen {[k for k, _ in frozen]}", flush=True)
chem = E.Chemistry(g["compute_species"], solutes, E.CHEM["E1-2D"][1])
DL, DT, Tmax = float(g["Dxx"]), float(g["Dyy"]), float(g["Tmax"])
nodes, times = grid(run)
xs, ys = np.sort(np.unique(nodes[:, 0])), np.sort(np.unique(nodes[:, 1]))
tg = E.time_grid(Tmax)


def a_dev(x, y, t, dev):
    c = [torch.as_tensor(np.asarray(v, np.float32).reshape(-1, 1), device=dev) for v in (x, y, np.asarray(t) / Tmax)]
    with torch.no_grad():
        return model(*c).cpu().numpy().ravel().astype(float)


def mineral_dev(dev, batch=50000):
    """equ2d_exact_reference.pinn_mineral with a device argument (same arithmetic)."""
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    rate = np.empty((len(tg), len(xs), len(ys)))
    xg = torch.tensor(X.ravel(), dtype=torch.float32, device=dev).reshape(-1, 1)
    yg = torch.tensor(Y.ravel(), dtype=torch.float32, device=dev).reshape(-1, 1)
    per = max(1, batch // xg.shape[0])
    for i in range(0, len(tg), per):
        t = tg[i:i + per]
        x = xg.repeat(len(t), 1).requires_grad_(True)
        y = yg.repeat(len(t), 1).requires_grad_(True)
        tt = torch.tensor(np.repeat(t / Tmax, xg.shape[0]), dtype=torch.float32, device=dev).reshape(-1, 1)
        a = model(x, y, tt)
        ax, ay = torch.autograd.grad(a.sum(), (x, y))
        a, ax, ay = (v.detach().double().cpu().numpy().reshape(len(t), len(xs), len(ys)) for v in (a, ax, ay))
        rate[i:i + per] = chem.curvature(a) * (DL * ax ** 2 + DT * ay ** 2)
    return E.cumulative(rate, tg)


# sanity: device-aware copy equals the project's function on CPU
torch.set_num_threads(8)
ref_M = E.pinn_mineral(model, Tmax, chem, xs, ys, tg, DL, DT)
assert np.allclose(ref_M, mineral_dev("cpu")), "mineral_dev differs from pinn_mineral"
for one in (True, False):
    x, y, t = snap_inputs(nodes, times, one)
    task = ("one snapshot" if one else f"all {len(times)} snapshots") + " (aqueous)"

    def fn_dev(dev, x=x, y=y, t=t):
        model.to(dev)
        return lambda: chem.species(a_dev(x, y, t, dev))
    time_devices("E1-2D", task, fn_dev, len(x))


def fn_dev(dev):
    model.to(dev)
    return lambda: mineral_dev(dev)
time_devices("E1-2D", f"mineral 0-300 d ({len(tg)} t x {len(xs)}x{len(ys)}), autograd", fn_dev,
             len(tg) * len(xs) * len(ys), repeats=5)
model.to("cpu")

pd.DataFrame(rows_p).to_csv(HERE / "params.csv", index=False)
pd.DataFrame(rows_t).to_csv(HERE / "timing.csv", index=False)
env = dict(torch=torch.__version__, cuda=torch.version.cuda, cudnn=torch.backends.cudnn.version(),
           numpy=np.__version__, gpu=torch.cuda.get_device_name(0) if GPU else None,
           gpu_note="shared with concurrent training jobs (~99 % utilization)")
(HERE / "timing_env.json").write_text(json.dumps(env, indent=1))
print(pd.DataFrame(rows_p).to_string(index=False))
