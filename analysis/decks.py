"""
Read a CORE2D input deck into the physical parameters a PINN needs.

This is meant to be the single source of truth for case inputs: PINN scripts
should take their parameters from here (or be checked against it by
check_consistency.py) instead of hard-coding values copied from the deck.

    deck = read_deck("mineralreaction_kin/harmonized/K1_k1e-3")
    deck.V, deck.D_L, deck.T, deck.minerals["AB"].K, deck.minerals["AB"].k_eff
    deck.initial_water, deck.boundary_waters[0], deck.plume_band

Derived quantities and their verification:
  V    = Kx * (h_in - h_out) / Lx / porosity
  D_L  = alpha_L * V,  D_T = alpha_T * V      (no molecular diffusion: a fit of
         the 1-D tracer breakthrough to Ogata-Banks gives V = 0.1002, D = 0.0992)
  k_eff [1/day] = kinetics.dat value / 1.15741e-5 * 1e-3   (fitted from CORE2D
         output, linear; re-verified on every harmonized run)
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

K_EFF_PER_KINETICS_UNIT = 1e-3 / 1.15741e-5


@dataclass
class Mineral:
    name: str
    kinetic: bool
    K: float | None = None              # equilibrium constant (10**logK)
    stoich: dict = field(default_factory=dict)
    rate_raw: float | None = None       # kinetics.dat, mol m-2 s-1
    vol_fraction: float | None = None   # INITIAL MINERAL ZONES (a volume fraction)

    @property
    def k_eff(self) -> float | None:
        return None if self.rate_raw is None else self.rate_raw * K_EFF_PER_KINETICS_UNIT


@dataclass
class Deck:
    path: Path
    transport_file: str
    T: float
    n_steps: int
    Kx: float
    porosity: float
    alpha_L: float
    alpha_T: float
    Lx: float
    Ly: float
    h_in: float
    h_out: float
    obs_nodes: list
    node_xy: dict
    n_minerals_written: int
    initial_water: dict
    boundary_waters: list
    minerals: dict
    plume_band: tuple | None            # (y_lo, y_hi) of inlet NODES fed by boundary water 2
    plume_band_effective: tuple | None  # mass-equivalent step edges (see _effective_band)
    plume_ramp: tuple | None = None     # (y_ambient_lo, y_plume_lo, y_plume_hi, y_ambient_hi):
                                        # CORE2D's inlet profile is 0 / 1 at these nodes, linear between

    @property
    def V(self) -> float:
        return self.Kx * (self.h_in - self.h_out) / self.Lx / self.porosity

    @property
    def D_L(self) -> float:
        return self.alpha_L * self.V

    @property
    def D_T(self) -> float:
        return self.alpha_T * self.V

    @property
    def is_2d(self) -> bool:
        return self.Ly > 0.5

    def obs_xy(self):
        return [(n, *self.node_xy[n]) for n in self.obs_nodes]


def _lines(p: Path) -> list[str]:
    return p.read_text(encoding="latin-1").replace("\r", "").split("\n")


def _transport_file(d: Path) -> Path:
    cands = [p for p in d.glob("*.inp") if not p.name.lower().startswith("caso_")]
    if len(cands) != 1:
        raise ValueError(f"{d}: expected one transport .inp, found {[c.name for c in cands]}")
    return cands[0]


def _parse_transport(p: Path) -> dict:
    L = _lines(p)
    out = {}
    for i, line in enumerate(L):
        s = line.strip()
        if s.startswith("data to time steps"):
            f = L[i + 1].split()
            out["T"], out["n_steps"] = float(f[1]), int(f[2])
        elif s.startswith("data") and "Kx" in s and "porosi" in s:
            f = L[i + 1].split()
            out.update(Kx=float(f[1]), porosity=float(f[5]), alpha_L=float(f[6]), alpha_T=float(f[7]))
        elif s.startswith("pointer of nodes for writing in time"):
            out["obs_nodes"] = [int(v) for v in L[i + 1].split()]
        elif "NWXY" in s and "NWMIN" in s:
            out["n_minerals_written"] = int(s.split()[5])
    # node lines: interior "id x y [mat]"; boundary "id x y flowBC head ... a b water"
    xy, bnd = {}, {}
    for line in L:
        f = line.split()
        if len(f) >= 3 and re.fullmatch(r"\d+", f[0]) and re.fullmatch(r"-?\d+\.\d+", f[1]) \
                and re.fullmatch(r"-?\d+\.\d+", f[2]):
            xy[int(f[0])] = (float(f[1]), float(f[2]))
            if len(f) >= 8 and re.fullmatch(r"\d", f[-1]):
                bnd[int(f[0])] = (float(f[1]), float(f[2]), float(f[4]), int(f[-1]))
    xs = [v[0] for v in xy.values()]
    ys = [v[1] for v in xy.values()]
    x0, x1 = min(xs), max(xs)
    inlet = [v for v in bnd.values() if v[0] == x0]
    outlet = [v for v in bnd.values() if v[0] == x1]
    plume = [v[1] for v in inlet if v[3] == 2]
    out["plume_band_effective"] = _effective_band(inlet)
    out["plume_ramp"] = _plume_ramp(inlet)
    out.update(
        Lx=x1 - x0, Ly=max(ys) - min(ys),
        h_in=max(v[2] for v in inlet), h_out=max(v[2] for v in outlet),
        node_xy=xy,
        plume_band=(min(plume), max(plume)) if plume else None,
    )
    return out


def _effective_band(inlet):
    """Step edges that carry the same plume mass as CORE2D's nodal inlet BC.

    CORE2D prescribes the boundary water at the inlet NODES, and the linear
    finite elements ramp the concentration between the last ambient node and
    the first plume node.  A sharp step placed half-way between them carries
    exactly the same plume mass flux.  (Verified on the 2-D runs: the tracer's
    effective plume width is 1.400 dm at every x, i.e. edges 1.3 / 2.7 dm, not
    the nodal 1.4 / 2.6 dm.)
    """
    ys = sorted((v[1], v[3]) for v in inlet)
    idx = [i for i, (_, w) in enumerate(ys) if w == 2]
    if not idx:
        return None
    i0, i1 = idx[0], idx[-1]
    lo = ys[i0][0] if i0 == 0 else 0.5 * (ys[i0 - 1][0] + ys[i0][0])
    hi = ys[i1][0] if i1 == len(ys) - 1 else 0.5 * (ys[i1][0] + ys[i1 + 1][0])
    return (round(lo, 10), round(hi, 10))


def _plume_ramp(inlet):
    """Nodes bracketing the two plume edges of the inlet: (amb_lo, plume_lo, plume_hi, amb_hi).
    CORE2D's linear elements make the inlet concentration ramp linearly between
    them, so this is the exact boundary profile the reference solution sees."""
    ys = sorted((v[1], v[3]) for v in inlet)
    idx = [i for i, (_, w) in enumerate(ys) if w == 2]
    if not idx:
        return None
    i0, i1 = idx[0], idx[-1]
    if idx != list(range(i0, i1 + 1)):
        raise ValueError("plume inlet nodes are not contiguous")
    amb_lo = ys[i0 - 1][0] if i0 > 0 else ys[i0][0]
    amb_hi = ys[i1 + 1][0] if i1 + 1 < len(ys) else ys[i1][0]
    return (amb_lo, ys[i0][0], ys[i1][0], amb_hi)


def _parse_chem(p: Path):
    L = _lines(p)
    minerals, waters, vols = {}, [], {}
    i = next(k for k, s in enumerate(L) if s.strip().strip("'").startswith("MINERALS"))
    for s in L[i + 1:]:
        f = s.split()
        if not f or f[0].startswith("'*'"):
            break
        minerals[f[0].strip("'")] = Mineral(f[0].strip("'"), kinetic=(int(f[1]) == 1))
    i = next(k for k, s in enumerate(L) if "INITIAL AND BOUDARY WATER TYPES" in s)
    n_ini, n_bnd = (int(v) for v in L[i + 1].split()[:2])
    k = i + 2
    for _ in range(n_ini + n_bnd):
        k += 2                                   # "<id> temp 0" + column header
        w = {}
        while not L[k].split()[0].startswith("'*'"):
            f = L[k].split()
            w[f[0].strip("'")] = float(f[3])     # ctot
            k += 1
        waters.append(w)
        k += 1
    i = next(k for k, s in enumerate(L) if "INITIAL MINERAL ZONES" in s)
    for s in L[i + 1:]:
        f = s.split()
        if f and f[0].startswith("'") and f[0].strip("'") in minerals:
            vols[f[0].strip("'")] = float(f[1])
        if f and f[0].startswith("'*'"):
            break
    for name, v in vols.items():
        minerals[name].vol_fraction = v
    return minerals, waters[:n_ini], waters[n_ini:]


def _parse_master(p: Path, minerals: dict):
    for s in _lines(p):
        f = s.split()
        if f and f[0].strip("'") in minerals and len(f) >= 5:
            try:
                n = int(f[2])
                stoich = {f[4 + 2 * j].strip("'"): float(f[3 + 2 * j]) for j in range(n)}
                minerals[f[0].strip("'")].K = 10 ** float(f[3 + 2 * n])
                minerals[f[0].strip("'")].stoich = stoich
            except (ValueError, IndexError):
                pass


def _parse_kinetics(p: Path, minerals: dict):
    L = _lines(p)
    for i, s in enumerate(L):
        f = s.split()
        if f and f[0].strip("'") in minerals:
            minerals[f[0].strip("'")].rate_raw = float(L[i + 1].split()[0].replace("d", "e"))


def read_deck(d) -> Deck:
    d = Path(d)
    tp = _transport_file(d)
    t = _parse_transport(tp)
    minerals, ini, bnd = _parse_chem(d / "caso_CHE.inp")
    _parse_master(d / "MASTER25.DAT", minerals)
    _parse_kinetics(d / "kinetics.dat", minerals)
    if len(ini) != 1:
        raise ValueError(f"{d}: {len(ini)} initial waters; expected 1")
    return Deck(path=d, transport_file=tp.name, initial_water=ini[0], boundary_waters=bnd,
                minerals=minerals, **t)


def load_kinetic_deck(d, minerals, verbose=True) -> Deck:
    """read_deck() for a kinetic PINN: every listed mineral must be kinetic in the deck."""
    deck = read_deck(d)
    for name in minerals:
        if name not in deck.minerals:
            raise ValueError(f"{d}: mineral {name!r} not in deck ({list(deck.minerals)})")
        if not deck.minerals[name].kinetic:
            raise ValueError(f"{d}: mineral {name!r} is EQUILIBRIUM in this deck, "
                             f"but the script models it kinetically")
    if verbose:
        ks = ", ".join(f"{n}: K={deck.minerals[n].K:.4g} k={deck.minerals[n].k_eff:.4g}/d"
                       for n in minerals)
        print(f"[deck] {Path(d).name}: T={deck.T:g} d  V={deck.V:.4g}  D_L={deck.D_L:.4g}"
              + (f"  D_T={deck.D_T:.4g}  plume nodes y={deck.plume_band}"
                 f" (mass-equivalent step {deck.plume_band_effective})" if deck.is_2d else "")
              + f"  {ks}")
        print(f"[deck]   initial {deck.initial_water}  inflow {deck.boundary_waters}")
    return deck


def find_runs(base, prefix: str, mineral: str) -> dict:
    """{k_eff: run_dir} for the run folders base/<prefix>* (used for the Da sweep).
    Discretization-error runs (<run>_disc_*) are excluded; two runs with the same
    k are an error rather than a silent overwrite."""
    out = {}
    for p in sorted(Path(base).glob(prefix + "*")):
        if p.is_dir() and "_disc_" not in p.name and (p / "caso_CHE.inp").exists():
            k = read_deck(p).minerals[mineral].k_eff
            if k in out:
                raise ValueError(f"two runs with k = {k:g}: {out[k].name}, {p.name}")
            out[k] = p
    return out


def pick_run(runs: dict, k: float):
    """Run whose deck rate equals k (relative 1e-6), else raise with the choices."""
    for kk, p in runs.items():
        if abs(kk - k) <= 1e-6 * abs(k):
            return p
    raise SystemExit(f"No CORE2D run with k={k:g}; available: "
                     + ", ".join(f"{kk:g} ({p.name})" for kk, p in sorted(runs.items())))


if __name__ == "__main__":
    import sys
    for a in sys.argv[1:]:
        dk = read_deck(a)
        print(f"{a}: T={dk.T} steps={dk.n_steps} V={dk.V:.4g} D_L={dk.D_L:.4g} D_T={dk.D_T:.4g} "
              f"L={dk.Lx}x{dk.Ly} plume={dk.plume_band} obs={dk.obs_xy()}")
        print(f"   initial {dk.initial_water}  boundary {dk.boundary_waters}")
        for m in dk.minerals.values():
            print(f"   {m.name}: kinetic={m.kinetic} K={m.K:.4g} stoich={m.stoich} "
                  f"k_eff={m.k_eff} vol={m.vol_fraction}")
