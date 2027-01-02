"""Ocean tide loading coefficients in BLQ format (as provided by the
Onsala Space Observatory loading service).

References
----------
* Bos and Scherneck, loading provider, https://barre.oso.chalmers.se/loading/

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, Sequence

import numpy as np

from .common import FormatError, PathLike, names_its_file, read_lines

#: order of the constituents in a BLQ record
CONSTITUENTS = ("M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "MF", "MM", "SSA")


def parse_blq(lines: Sequence[str]) -> Dict[str, Dict[str, np.ndarray]]:
    """Parse BLQ text.

    Returns a dictionary station id (upper case, first four characters) ->
    ``{"amplitude": (3, 11) [m], "phase": (3, 11) [deg]}`` with the rows in
    the BLQ order radial, west, south.
    """
    out: Dict[str, Dict[str, np.ndarray]] = {}
    name = None
    rows = []
    for line in lines:
        if line.startswith("$$") or not line.strip():
            continue
        parts = line.split()
        numeric = True
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            numeric = False
            vals = []
        if not numeric or len(vals) != 11:
            name = parts[0].upper()[:4]
            rows = []
            continue
        if name is None:
            continue
        rows.append(vals)
        if len(rows) == 6:
            a = np.array(rows)
            out[name] = {"amplitude": a[:3], "phase": a[3:]}
            name = None
            rows = []
    if not out:
        raise FormatError("no BLQ records found")
    return out


@names_its_file
def read_blq(path: PathLike) -> Dict[str, Dict[str, np.ndarray]]:
    """Read a BLQ ocean loading file."""
    return parse_blq(read_lines(path))
