"""
CORE2D discretization-error runs: the same problem at another resolution.

    python analysis/discretization_runs.py <run_dir> [<run_dir> ...]
    python analysis/discretization_runs.py --all          # every harmonized kinetic run

For a run folder ``X`` this writes and runs, next to it:

    1-D (51 x 2 strip):  X_disc_t   Δt/2
                         X_disc_x   Δx/2
    2-D (51 x 21 grid):  X_disc_t   Δt/2
                         X_disc_x   2Δx   (coarser: see below)
                         X_disc_y   2Δy   (coarser: see below)

``analysis/acceptance.py`` compares each with the base run and turns the
difference into an error estimate (Richardson, assuming first order, which is
conservative):  refined run  e_h ≈ 2 |u_h/2 - u_h|;  coarsened run
e_h ≈ |u_2h - u_h|.  The factor is stored in each folder's ``disc.json``.  The
per-direction estimates are summed.

Why the 2-D mesh is coarsened, not refined
------------------------------------------
core2dv4.exe has a hard element limit (MAXE) just above the 2-D mesh's 2000
elements: 4000 and 8000 are refused ("greater than the maximum allowed by
MAXE").  The 1-D strip (100 elements) can be refined.

Inlet on the 2Δy mesh
---------------------
The base inlet is 0 at the ambient nodes (y = 1.2, 2.8), 1 at the plume nodes
(1.4..2.6), linear between: an effective plume width of 1.40 dm.  Sampling it on
the 0.4-dm mesh would give 1.20 dm (14 % less plume mass), so the nodes just
outside the plume get boundary water 3 = (1-f)·water 1 + f·water 2 with f chosen
to keep 1.40 dm (f = 0.25).  The remaining change in the profile's shape is part
of the space discretization error being measured.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
COPY = ["MASTER25.DAT", "Masterte.DAT", "caso_CHE.inp", "caso_het.inp", "core2dv4.exe", "kinetics.dat"]
# name: (x spacing multiplier, y spacing multiplier, time-step divisor, Richardson factor)
VARIANTS_1D = {"disc_t": (1, 1, 2, 2.0), "disc_x": (0.5, 1, 1, 2.0)}
VARIANTS_2D = {"disc_t": (1, 1, 2, 2.0), "disc_x": (2, 1, 1, 1.0), "disc_y": (1, 2, 1, 1.0)}


def _idx(lines, prefix, start=0):
    for i in range(start, len(lines)):
        if lines[i].startswith(prefix):
            return i
    raise ValueError(f"'{prefix}' not found")


def _elements(nx, ny, order):
    """Structured triangulation, column-major numbering; `order` is the base deck's triangle order."""
    out, e = [], 0
    for i in range(nx - 1):
        for j in range(ny - 1):
            n = i * ny + j + 1
            tris = ([(n, n + ny + 1, n + 1), (n, n + ny, n + ny + 1)] if order == "A"
                    else [(n, n + ny, n + ny + 1), (n, n + ny + 1, n + 1)])
            for a, b, c in tris:
                e += 1
                out.append(f"{e:5d}{a:5d}{b:5d}{c:5d}")
    return out


def _water(card):            # boundary water zone = last integer on an inlet node card
    return int(card.split()[-1])


def _set_water(card, w):
    return re.sub(r"(\d)(\s*)$", rf"{w}\g<2>", card)


def remesh(src: Path, dst: Path, mx: float, my: float, rt: int):
    raw = src.read_bytes().decode("latin-1")
    nl = "\r\n" if "\r\n" in raw else "\n"
    L = raw.split(nl)

    i_dim = _idx(L, "dimension variables:") + 1
    nnod, nele = map(int, L[i_dim].split()[:2])
    i_el0 = _idx(L, "data to elements:") + 1
    i_el1 = _idx(L, "default values for data to nodes:")
    i_nd0 = _idx(L, "data to nodes:") + 1
    i_nd1 = _idx(L, "data to nodes:", i_nd0)

    # ---- base grid, with checks that the assumptions hold ----------------
    nodes = {}
    for ln in L[i_nd0:i_nd1]:
        f = ln.split()
        nodes[int(f[0])] = (round(float(f[1]), 6), round(float(f[2]), 6), ln.rstrip())
    if len(nodes) != nnod:
        raise ValueError(f"{len(nodes)} node cards for NNOD = {nnod}")
    xs = sorted({v[0] for v in nodes.values()})
    ys = sorted({v[1] for v in nodes.values()})
    nx, ny = len(xs), len(ys)
    if nx * ny != nnod:
        raise ValueError("mesh is not a structured grid")
    for nid, (x, y, _) in nodes.items():
        if nid != xs.index(x) * ny + ys.index(y) + 1:
            raise ValueError(f"node {nid} is not column-major")
    base_el = [" ".join(ln.split()) for ln in L[i_el0:i_el1]]
    order = next((o for o in "AB" if base_el == [" ".join(s.split()) for s in _elements(nx, ny, o)]), None)
    if order is None or len(base_el) != nele:
        raise ValueError("element cards differ from both assumed triangulations")
    card = {(x, y): c for x, y, c in nodes.values()}
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]

    # ---- new grid ---------------------------------------------------------
    def axis(v, m):
        n = round((v[-1] - v[0]) / ((v[1] - v[0]) * m))
        if abs(n * (v[1] - v[0]) * m - (v[-1] - v[0])) > 1e-9:
            raise ValueError("spacing multiplier does not divide the domain")
        return [round(v[0] + k * (v[-1] - v[0]) / n, 6) for k in range(n + 1)]

    gx, gy = axis(xs, mx), (axis(ys, my) if ny > 2 else ys)
    NX, NY = len(gx), len(gy)
    if not set(gx) >= set(xs) and not set(xs) >= set(gx):
        raise ValueError("new x nodes must nest with the base ones")

    def template(x, y):
        """Card to copy: the boundary card on the inlet/outlet columns, otherwise the
        nearest INTERIOR base node (a new node at x = 0.1 must not inherit the
        inlet's fixed head)."""
        if x in (xs[0], xs[-1]):
            bx = x
        else:
            bx = min(xs[1:-1], key=lambda v: abs(v - x))
        by = min(ys, key=lambda v: abs(v - y))
        return card[(bx, by)]

    inlet_w = {y: _water(template(xs[0], y)) for y in gy}
    mix_f = None
    if my > 1:
        w_base = sum(dy for y in ys if _water(card[(xs[0], y)]) == 2)    # trapezoid of the 0/1 profile
        dY = gy[1] - gy[0]
        w_new = sum(dY for y in gy if inlet_w[y] == 2)
        mix_f = (w_base - w_new) / (2 * dY)
        if not 0 < mix_f < 1:
            raise ValueError(f"mass-preserving fraction {mix_f} out of range")
        plume = [y for y in gy if inlet_w[y] == 2]
        for y in (gy[gy.index(plume[0]) - 1], gy[gy.index(plume[-1]) + 1]):
            inlet_w[y] = 3

    node_cards = []
    for i, x in enumerate(gx):
        for j, y in enumerate(gy):
            c = template(x, y)
            if i == 0 and my > 1:
                c = _set_water(c, inlet_w[y])
            node_cards.append(f"{i * NY + j + 1:5d}{x:10.3f}{y:10.3f}" + c[25:])

    obs_line = _idx(L, "pointer of nodes for writing in time") + 1
    obs = []
    for nid in map(int, L[obs_line].split()):
        x, y, _ = nodes[nid]
        i = min(range(NX), key=lambda k: abs(gx[k] - x))
        j = min(range(NY), key=lambda k: abs(gy[k] - y))
        obs.append(i * NY + j + 1)

    elements = _elements(NX, NY, order)
    out = L[:]
    out[i_dim] = re.sub(r"^\s*\d+\s+\d+", f"{NX * NY:5d}{len(elements):5d}", L[i_dim])
    i_ts = _idx(L, "data to time steps:") + 1
    out[i_ts] = re.sub(r"(\S+\s+\S+\s+)(\d+)", lambda m: m.group(1) + str(rt * int(m.group(2))), L[i_ts], count=1)
    i_wr = _idx(L, "writing control varibles:") + 1
    f = L[i_wr]
    nwxy, nwdim, nwti = (int(v) for v in f.split()[:3])
    out[i_wr] = f"{rt * nwxy:5d}{nwdim:5d}{rt * nwti:5d}" + f[15:]
    out[obs_line] = "".join(f"{o:5d}" for o in obs) + "   "
    out = out[:i_el0] + elements + out[i_el1:i_nd0] + node_cards + out[i_nd1:]
    dst.write_bytes(nl.join(out).encode("latin-1"))
    return dict(base=(nx, ny), new=(NX, NY), elements=len(elements), obs=obs, mix_f=mix_f)


def add_mixed_water(src: Path, dst: Path, f: float):
    """Append boundary water 3 = (1 - f) * water 1 + f * water 2 (total concentrations)."""
    raw = src.read_bytes().decode("latin-1")
    nl = "\r\n" if "\r\n" in raw else "\n"
    L = raw.split(nl)
    i_w = next(i for i, ln in enumerate(L) if "nbwtype" in ln)
    ni, nb = (int(v) for v in L[i_w].split()[:2])
    if nb != 2:
        raise ValueError(f"expected 2 boundary waters, found {nb}")
    L[i_w] = re.sub(r"^(\s*\d+\s+)2", r"\g<1>3", L[i_w], count=1)
    heads = [i for i in range(i_w + 1, len(L)) if re.match(r"^\d+\s+[\d.]+\s+\d+\s+!", L[i])][: ni + nb]
    blocks = [(h, next(k for k in range(h, len(L)) if L[k].startswith("'*'"))) for h in heads]
    (h1, e1), (h2, e2) = blocks[ni], blocks[ni + 1]

    def ctot(h, e):
        return {L[k].split()[0]: float(L[k].split()[3]) for k in range(h + 2, e)}

    w1, w2 = ctot(h1, e1), ctot(h2, e2)
    mix = {sp: (1 - f) * w1[sp] + f * w2[sp] for sp in w1}
    new = [re.sub(r"^\d+", "3", L[h2]), L[h2 + 1]]
    for k in range(h2 + 2, e2):
        v = mix[L[k].split()[0]]
        new.append(re.sub(r"(\S+\s+\S+\s+)(\S+)(\s+)(\S+)",
                          lambda m: f"{m.group(1)}{v:.4e}{m.group(3)}{v:.4e}", L[k], count=1))
    new.append(L[e2])
    L = L[: e2 + 1] + new + L[e2 + 1:]
    dst.write_bytes(nl.join(L).encode("latin-1"))
    return mix


def _deck_file(d: Path) -> Path:
    for p in sorted(d.glob("test*.inp")):
        if "dimension variables:" in p.read_text(encoding="latin-1"):
            return p
    raise FileNotFoundError(f"no transport deck in {d}")


def build(run: Path, variant: str, spec):
    mx, my, rt, factor = spec
    deck = _deck_file(run)
    dst = run.with_name(f"{run.name}_{variant}")
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir()
    for f in COPY:
        shutil.copy2(run / f, dst / f)
    info = remesh(deck, dst / deck.name, mx, my, rt)
    mix = add_mixed_water(run / "caso_CHE.inp", dst / "caso_CHE.inp", info["mix_f"]) if info["mix_f"] else None
    (dst / "disc.json").write_text(json.dumps(dict(
        base=run.name, variant=variant, dx_multiplier=mx, dy_multiplier=my, dt_divisor=rt,
        richardson_factor=factor, mesh=info["new"], elements=info["elements"], inlet_mix_fraction=info["mix_f"]),
        indent=1))
    r = subprocess.run([str(dst / "core2dv4.exe")], input=f"{deck.name}\n{deck.stem}.out\n", text=True,
                       cwd=dst, capture_output=True, timeout=3600)
    msg = (dst / "Message.run").read_text(encoding="latin-1") if (dst / "Message.run").exists() else ""
    spx = dst / "OUTspx.out"
    n_snap = spx.read_text(encoding="latin-1").count("Time ==>") if spx.exists() else 0
    ok = r.returncode == 0 and n_snap > 1 and "Error" not in msg
    print(f"{dst.relative_to(ROOT)}: mesh {info['base']} -> {info['new']} ({info['elements']} el.), dt/{rt}"
          + (f", inlet mix f = {info['mix_f']:.3f}" if mix else "") + f"  -> {n_snap} snapshots, {'OK' if ok else 'FAILED'}")
    if not ok:
        print(msg[-1500:])
        raise SystemExit(1)


def build_all(run: Path):
    run = Path(run).resolve()
    is_2d = _deck_file(run).name == "test2d.inp"
    for v, spec in (VARIANTS_2D if is_2d else VARIANTS_1D).items():
        build(run, v, spec)


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--all"]:
        args = [str(p) for base in (ROOT / "mineralreaction_kin/harmonized", ROOT / "2Dcases/harmonized")
                for p in sorted(base.glob("K*_k1e-*")) if p.is_dir() and "_disc_" not in p.name]
    for a in args:
        build_all(Path(a))
