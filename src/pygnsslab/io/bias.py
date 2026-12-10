"""Code and phase biases: SINEX-BIAS (``.BIA`` / ``.BSX``) files and the
legacy CODE monthly DCB files.

Biases are returned in metres (code) or cycles (phase, as stored).  The sign
convention is the one of the SINEX-BIAS format: an *observable-specific*
bias (OSB) is **subtracted** from the observation to correct it.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from ..constants import C
from .common import FormatError, PathLike, read_lines

_NS = C * 1e-9


def _snx_epoch(text: str) -> Optional[np.datetime64]:
    """Parse ``YYYY:DDD:SSSSS`` or ``YY:DDD:SSSSS``; all-zero means open."""
    p = text.strip().split(":")
    if len(p) != 3:
        return None
    try:
        y, d, s = int(p[0]), int(p[1]), int(p[2])
    except ValueError:
        return None
    if y == 0 and d == 0:
        return None
    if y < 100:
        y += 1900 if y > 50 else 2000
    return gtime.from_year_doy(y, d, s)


class BiasData:
    """Satellite and station biases.

    The tables map a key to a list of ``(start, end, value, unit)`` entries,
    where ``start`` / ``end`` are epochs or ``None`` for an open interval.

    * ``osb[(sat, obs)]``                       observable-specific bias
    * ``dsb[(sat, obs1, obs2)]``                differential bias obs1 - obs2
    * ``station_osb[(station, system, obs)]``
    * ``station_dsb[(station, system, obs1, obs2)]``
    """

    def __init__(self, path=None):
        self.osb: Dict[tuple, List[tuple]] = {}
        self.dsb: Dict[tuple, List[tuple]] = {}
        self.station_osb: Dict[tuple, List[tuple]] = {}
        self.station_dsb: Dict[tuple, List[tuple]] = {}
        self.agency = ""
        self.path = path

    @staticmethod
    def _pick(entries, t) -> Optional[tuple]:
        if not entries:
            return None
        if t is None:
            return entries[0]
        t = gtime.to_datetime64(t)
        for e in entries:
            if (e[0] is None or t >= e[0]) and (e[1] is None or t < e[1]):
                return e
        # nearest interval if the epoch falls outside all of them
        def dist(e):
            a = abs((t - e[0]).astype(np.int64)) if e[0] is not None else 0
            b = abs((t - e[1]).astype(np.int64)) if e[1] is not None else 0
            return min(a, b)

        e = min(entries, key=dist)
        return e if dist(e) <= 86_400_000_000_000 else None

    @staticmethod
    def _metres(e) -> float:
        return e[2] * _NS if e[3] == "ns" else e[2]

    def code_osb(self, sat: str, obs: str, t=None) -> Optional[float]:
        """Code OSB of a satellite in metres (None if not available)."""
        e = self._pick(self.osb.get((sat, obs)), t)
        if e is None or e[3] != "ns":
            return None
        return e[2] * _NS

    def phase_osb(self, sat: str, obs: str, t=None) -> Optional[float]:
        """Phase OSB of a satellite in metres (None if not available).

        Phase biases given in cycles are returned as is and flagged by the
        unit; analysis centres publish them in nanoseconds in practice.
        """
        e = self._pick(self.osb.get((sat, obs)), t)
        if e is None:
            return None
        return self._metres(e)

    def code_dsb(self, sat: str, obs1: str, obs2: str, t=None) -> Optional[float]:
        """Differential code bias obs1 - obs2 of a satellite in metres.

        The value is looked up directly, with reversed sign, or derived from
        two OSBs, whichever is available.
        """
        e = self._pick(self.dsb.get((sat, obs1, obs2)), t)
        if e is not None:
            return self._metres(e)
        e = self._pick(self.dsb.get((sat, obs2, obs1)), t)
        if e is not None:
            return -self._metres(e)
        a, b = self.code_osb(sat, obs1, t), self.code_osb(sat, obs2, t)
        if a is not None and b is not None:
            return a - b
        return None

    def has_osb(self) -> bool:
        return bool(self.osb)

    def satellites(self) -> List[str]:
        return sorted({k[0] for k in self.osb} | {k[0] for k in self.dsb})

    def merge(self, other: "BiasData") -> "BiasData":
        for name in ("osb", "dsb", "station_osb", "station_dsb"):
            dst = getattr(self, name)
            for k, v in getattr(other, name).items():
                dst.setdefault(k, []).extend(v)
        return self

    def __repr__(self) -> str:
        return (
            f"<BiasData {self.agency} satellite OSB {len(self.osb)}, DSB {len(self.dsb)}, "
            f"station OSB {len(self.station_osb)}, DSB {len(self.station_dsb)}>"
        )


def parse_sinex_bias(lines: Sequence[str], path=None) -> BiasData:
    if not lines or not lines[0].startswith("%=BIA"):
        raise FormatError("not a SINEX-BIAS file")
    out = BiasData(path)
    out.agency = lines[0][11:14].strip()
    inside = False
    for line in lines:
        if line.startswith("+BIAS/SOLUTION"):
            inside = True
            continue
        if line.startswith("-BIAS/SOLUTION"):
            break
        if not inside or line.startswith("*") or len(line) < 91:
            continue
        kind = line[1:4]
        prn = line[11:14].strip()
        station = line[15:24].strip()
        obs1 = line[25:29].strip()
        obs2 = line[30:34].strip()
        unit = line[65:69].strip()
        try:
            value = float(line[70:91])
        except ValueError:
            continue
        entry = (_snx_epoch(line[35:49]), _snx_epoch(line[50:64]), value, unit)
        if kind == "OSB":
            if station:
                out.station_osb.setdefault((station, prn[:1] or line[6:7], obs1), []).append(entry)
            else:
                out.osb.setdefault((prn, obs1), []).append(entry)
        elif kind in ("DSB", "ISB"):
            if station:
                out.station_dsb.setdefault((station, prn[:1] or line[6:7], obs1, obs2), []).append(entry)
            else:
                out.dsb.setdefault((prn, obs1, obs2), []).append(entry)
    return out


def parse_code_dcb(lines: Sequence[str], path=None) -> BiasData:
    """Legacy CODE monthly DCB file (``P1C1yymm.DCB``, ``P1P2yymm.DCB``...).

    The pair of observables is taken from the title line; values are in ns.
    """
    out = BiasData(path)
    out.agency = "COD"
    title = " ".join(lines[:3]).upper()
    pairs = {"P1-C1": ("C1W", "C1C"), "P1-P2": ("C1W", "C2W"), "P2-C2": ("C2W", "C2C")}
    pair = None
    for key, val in pairs.items():
        if key in title:
            pair = val
            break
    if pair is None:
        raise FormatError("cannot identify the DCB type of the file")
    for line in lines:
        if len(line) < 30 or not line[0].isalpha() or not line[1:3].isdigit():
            continue
        try:
            value = float(line[26:35])
        except ValueError:
            continue
        sat = line[:3]
        station = line[6:22].strip()
        entry = (None, None, value, "ns")
        if station:
            out.station_dsb.setdefault((station[:4], sat[0], pair[0], pair[1]), []).append(entry)
        else:
            o1, o2 = pair
            if sat[0] == "R":
                o1, o2 = o1.replace("W", "P"), o2.replace("W", "P")
            out.dsb.setdefault((sat, o1, o2), []).append(entry)
    return out


def read_bias(*paths: PathLike) -> BiasData:
    """Read SINEX-BIAS or CODE DCB files (optionally compressed) and merge them."""
    out: Optional[BiasData] = None
    for p in paths:
        lines = read_lines(p)
        if lines and lines[0].startswith("%=BIA"):
            b = parse_sinex_bias(lines, str(p))
        else:
            b = parse_code_dcb(lines, str(p))
        out = b if out is None else out.merge(b)
    if out is None:
        raise ValueError("no file given")
    return out
