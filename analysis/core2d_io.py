"""
Robust reader for CORE2D v4 observation-point output files.

Handles the two file types used throughout this project:

  OUTspt.out  - total component (aqueous species) concentrations vs. time
  OUTmit.out  - moles of mineral precipitated vs. time   [NEGATIVE = dissolution]

Both share the same layout::

    #      OUTspt.out. Generated on  ... by CORE2D V.4.0b
    <blank>
     #----------------------------------------#
     # Total component concentration vs. time #
     #----------------------------------------#
    <blank>
    # Species / Minerals =======>     3
    # Total number of nodes ====>     3
    # Results given for nodes ==>    21    42    71
    <blank>
    # Node    X(dm)   Y(dm)   T(C)   Time    A+      B-      C
    #-----------------------------------------------
        21 0.2000E+01 0.0000E+00 25.00 0.0000E+00 0.1000E+00 ...

The first five data columns are always ``node, x, y, temp_c, time``; every
column after ``Time`` is a species / mineral whose name is taken from the
header line.

Why this module exists
----------------------
Earlier code in this project hard-coded ``skiprows=12`` and guessed the column
names, which silently mislabels files whose species count differs (Case 3 has
two minerals, not one).  Here the header is parsed, so the reader adapts and
*fails loudly* rather than returning a wrongly-shaped frame.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["Core2DOutput", "read_core2d", "find_core2d_pair", "read_snapshots"]

_FIXED_COLS = ["node", "x", "y", "temp_c", "time"]


class Core2DOutput:
    """Parsed CORE2D observation-point file."""

    def __init__(self, path, df, species, nodes, title):
        self.path = Path(path)
        self.df = df
        self.species = list(species)
        self.nodes = list(nodes)
        self.title = title

    # -- convenience ----------------------------------------------------
    @property
    def times(self):
        return np.sort(self.df["time"].unique())

    @property
    def t_max(self):
        return float(self.df["time"].max())

    def node_positions(self):
        """{node_id: x} taken from the data itself."""
        g = self.df.groupby("node")["x"].first()
        return {int(k): float(v) for k, v in g.items()}

    def series(self, node, species):
        """(time, value) for one species at one observation node, time-sorted."""
        if species not in self.species:
            raise KeyError(
                f"{species!r} not in {self.path.name}; available: {self.species}"
            )
        sub = self.df[self.df["node"] == node].sort_values("time")
        if sub.empty:
            raise KeyError(f"node {node} not in {self.path.name}; have {self.nodes}")
        return sub["time"].to_numpy(), sub[species].to_numpy()

    def __repr__(self):
        return (
            f"<Core2DOutput {self.path.name} species={self.species} "
            f"nodes={self.nodes} t=[0,{self.t_max:g}] nrows={len(self.df)}>"
        )


def _parse_header(lines):
    """Return (n_species, nodes, species_names, data_start_idx, title)."""
    n_species = None
    nodes = []
    species = None
    data_start = None
    title = ""

    for i, raw in enumerate(lines):
        s = raw.strip()

        if not s.startswith("#"):
            # first non-comment, non-blank line is data
            if s and data_start is None:
                data_start = i
                break
            continue

        body = s.lstrip("#").strip()

        m = re.search(r"Species\s*/\s*Minerals\s*=+>\s*(\d+)", body)
        if m:
            n_species = int(m.group(1))
            continue

        m = re.search(r"Results given for nodes\s*=+>\s*(.*)", body)
        if m:
            nodes = [int(v) for v in m.group(1).split()]
            continue

        # the column-name line, e.g. "# Node   X(dm)  Y(dm)  T(C)  Time  A+  B-  C"
        if re.match(r"Node\b", body, re.IGNORECASE) and "Time" in body:
            after = body.split("Time", 1)[1]
            species = after.split()
            continue

        if (
            not title
            and body
            and "vs. time" in body.lower()
        ):
            title = body

    if data_start is None:
        raise ValueError("no data rows found")
    if species is None:
        raise ValueError("could not locate the '# Node ... Time ...' header line")
    if n_species is not None and len(species) != n_species:
        raise ValueError(
            f"header declares {n_species} species but the column line names "
            f"{len(species)}: {species}"
        )
    return n_species, nodes, species, data_start, title


def read_core2d(path) -> Core2DOutput:
    """Parse a CORE2D OUTspt/OUTmit style file into a tidy DataFrame."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)

    # CORE2D writes a stray latin-1 byte in the banner ("CORE2D\xae")
    text = path.read_text(encoding="latin-1")
    lines = text.splitlines()

    n_species, nodes, species, data_start, title = _parse_header(lines)

    rows = []
    for ln in lines[data_start:]:
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        parts = ln.split()
        if len(parts) != len(_FIXED_COLS) + len(species):
            raise ValueError(
                f"{path.name}: expected {len(_FIXED_COLS) + len(species)} columns "
                f"({_FIXED_COLS} + {species}) but got {len(parts)}: {ln[:90]!r}"
            )
        rows.append(parts)

    if not rows:
        raise ValueError(f"{path.name}: header parsed but no data rows")

    df = pd.DataFrame(rows, columns=_FIXED_COLS + species)
    df["node"] = df["node"].astype(int)
    for c in df.columns[1:]:
        df[c] = df[c].astype(float)

    if not nodes:
        nodes = sorted(df["node"].unique().tolist())

    return Core2DOutput(path, df, species, nodes, title)


def find_core2d_pair(directory):
    """
    Locate (OUTspt, OUTmit) inside *directory*, case-insensitively.

    CORE2D writes upper-case names on Windows but older notebooks in this
    project reference lower-case ones; match either.
    """
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(f"not a directory: {directory}")

    found = {}
    for p in directory.iterdir():
        low = p.name.lower()
        if low == "outspt.out":
            found["spt"] = p
        elif low == "outmit.out":
            found["mit"] = p

    missing = {"spt", "mit"} - found.keys()
    if missing:
        raise FileNotFoundError(
            f"{directory}: missing {sorted(missing)} "
            f"(found: {sorted(p.name for p in directory.iterdir())[:12]})"
        )
    return found["spt"], found["mit"]


# ---------------------------------------------------------------------------
# Snapshot files: OUTspx.out (solutes) and OUTmix.out (minerals)
# ---------------------------------------------------------------------------
_SNAP_FIXED = {"node": "node", "distance(dm)": "x", "x(dm)": "x", "y(dm)": "y",
               "i": "ionic_strength", "t(c)": "temp_c"}


def read_snapshots(path) -> pd.DataFrame:
    """Parse an OUTspx / OUTmix file into one long frame.

    Columns: ``time, node, x, [y], [ionic_strength], [temp_c], <species...>``.
    The fixed columns differ between 1-D (``Distance(dm)  I  T(C)``) and 2-D
    (``X(dm)  Y(dm)  [I | T(C)]``) runs, so they are mapped by name from the
    ``# Node`` header line of each block; every other column is a species or
    mineral.  1-D runs gain ``y = 0``.
    """
    path = Path(path)
    rows, cols, t = [], None, None
    for ln in path.read_text(encoding="latin-1").splitlines():
        m = re.match(r"#\s*Time ==>\s*(\S+)", ln)
        if m:
            t = float(m.group(1))
            continue
        if ln.startswith("# Node"):
            cols = [_SNAP_FIXED.get(c.lower(), c) for c in ln[1:].split()]
            continue
        if not ln.strip() or ln.lstrip().startswith("#") or t is None:
            continue
        parts = ln.split()
        if len(parts) != len(cols):
            raise ValueError(f"{path.name}: {len(parts)} values for columns {cols} at t={t}")
        rows.append([t] + [float(v) for v in parts])
    if not rows:
        raise ValueError(f"{path.name}: no snapshot data")
    df = pd.DataFrame(rows, columns=["time"] + cols)
    df["node"] = df["node"].astype(int)
    if "y" not in df:
        df["y"] = 0.0
    return df


def snapshot_species(df) -> list:
    """Species / mineral columns of a read_snapshots() frame."""
    fixed = {"time", "node", "x", "y", "ionic_strength", "temp_c"}
    return [c for c in df.columns if c not in fixed]
