"""RINEX clock files (versions 2.x, 3.00 - 3.04).

References
----------
* Ray et al. (2017), https://files.igs.org/pub/data/format/rinex_clock304.txt

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, file_errors, fortran_float, read_lines, to_int

_LABELS = (
    "RINEX VERSION / TYPE", "PGM / RUN BY / DATE", "COMMENT", "SYS / # / OBS TYPES",
    "TIME SYSTEM ID", "LEAP SECONDS", "SYS / DCBS APPLIED", "SYS / PCVS APPLIED",
    "# / TYPES OF DATA", "STATION NAME / NUM", "STATION CLK REF", "ANALYSIS CENTER",
    "# OF CLK REF", "ANALYSIS CLK REF", "# OF SOLN STA / TRF", "SOLN STA NAME / NUM",
    "# OF SOLN SATS", "PRN LIST", "END OF HEADER",
)


@dataclass
class ClockHeader:
    version: float = 0.0
    time_system: str = "GPS"
    analysis_center: str = ""
    leap_seconds: Optional[int] = None
    frame: str = ""
    #: station name -> ECEF coordinates [m] from the SOLN STA NAME / NUM records
    stations: Dict[str, np.ndarray] = field(default_factory=dict)
    comments: List[str] = field(default_factory=list)


class ClockData:
    """Satellite (and optionally station) clock offsets.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n_epochs,) in GPS time
    sats : satellite ids (n_sats,)
    bias : (n_epochs, n_sats) clock offsets [s]; NaN = missing
    station_names, station_bias : station clocks if read with ``stations=True``
    """

    def __init__(self, header, epochs, sats, bias, station_names=None, station_bias=None, path=None):
        self.header: ClockHeader = header
        self.epochs: np.ndarray = epochs
        self.sats: np.ndarray = sats
        self.bias: np.ndarray = bias
        self.station_names = station_names
        self.station_bias = station_bias
        self.path = path

    @property
    def interval(self) -> float:
        if self.epochs.size > 1:
            return float(np.median(np.diff(self.epochs).astype(np.int64)) / 1e9)
        return 0.0

    def has(self, sat: str) -> bool:
        k = int(np.searchsorted(self.sats, sat))
        return k < self.sats.size and self.sats[k] == sat

    def merge(self, other: "ClockData") -> "ClockData":
        sats = np.union1d(self.sats, other.sats)
        epochs = np.union1d(self.epochs, other.epochs)
        bias = np.full((epochs.size, sats.size), np.nan)
        for src in (other, self):
            ix = np.ix_(np.searchsorted(epochs, src.epochs), np.searchsorted(sats, src.sats))
            b = bias[ix]
            m = np.isfinite(src.bias)
            b[m] = src.bias[m]
            bias[ix] = b
        return ClockData(self.header, epochs, sats, bias, path=self.path)

    def __repr__(self) -> str:
        return (
            f"<ClockData {self.header.analysis_center} {self.epochs.size} epochs, "
            f"{self.sats.size} satellites, {self.interval:g} s>"
        )


def _label(line: str):
    """Split a header line into content and label (label column differs
    between version 3.04 and earlier versions)."""
    for col in (60, 65):
        lab = line[col:].strip()
        if lab in _LABELS:
            return line[:col], lab
    return line[:60], line[60:].strip()


def parse_rinex_clk(lines: Sequence[str], stations: bool = False, path=None) -> ClockData:
    if not lines or "RINEX VERSION / TYPE" not in lines[0]:
        raise FormatError("not a RINEX clock file")
    h = ClockHeader()
    end = -1
    for i, line in enumerate(lines):
        content, label = _label(line)
        if label == "RINEX VERSION / TYPE":
            h.version = fortran_float(content.split()[0] if content.split() else "", 0.0)
            if "C" not in content[10:45]:
                raise FormatError("not a RINEX clock file")
        elif label == "TIME SYSTEM ID":
            h.time_system = content.strip()[:3] or "GPS"
        elif label == "LEAP SECONDS":
            h.leap_seconds = to_int(content[:6])
        elif label == "ANALYSIS CENTER":
            h.analysis_center = content[:3].strip()
        elif label == "# OF SOLN STA / TRF":
            h.frame = content[10:].strip()
        elif label == "SOLN STA NAME / NUM":
            parts = content.split()
            if len(parts) >= 4:
                try:
                    xyz = np.array([float(p) for p in parts[-3:]]) * 1e-3
                    h.stations[parts[0][:4].upper()] = xyz
                except ValueError:
                    # coordinates run together: fixed 11-character fields at the end
                    c = content.rstrip()
                    try:
                        xyz = np.array([float(c[-33:-22]), float(c[-22:-11]), float(c[-11:])]) * 1e-3
                        h.stations[parts[0][:4].upper()] = xyz
                    except ValueError:
                        pass
        elif label == "COMMENT":
            h.comments.append(content.rstrip())
        elif label == "END OF HEADER":
            end = i
            break
    if end < 0:
        raise FormatError("END OF HEADER not found")

    epoch_index: Dict[str, int] = {}
    epoch_keys: List[str] = []
    s_name: List[str] = []
    s_ep: List[int] = []
    s_val: List[float] = []
    r_name: List[str] = []
    r_ep: List[int] = []
    r_val: List[float] = []
    for line in lines[end + 1 :]:
        kind = line[:3]
        if kind == "AS ":
            names, eps, vals = s_name, s_ep, s_val
        elif kind == "AR " and stations:
            names, eps, vals = r_name, r_ep, r_val
        else:
            continue
        p = line.split()
        if len(p) < 10:
            continue
        key = " ".join(p[2:8])
        k = epoch_index.get(key)
        if k is None:
            k = epoch_index[key] = len(epoch_keys)
            epoch_keys.append(key)
        names.append(p[1])
        eps.append(k)
        vals.append(p[9])
    if not epoch_keys:
        raise FormatError("clock file contains no data records")
    cal = np.array([k.split() for k in epoch_keys], dtype=float)
    epochs = gtime.from_calendar(
        cal[:, 0].astype(int), cal[:, 1].astype(int), cal[:, 2].astype(int),
        cal[:, 3].astype(int), cal[:, 4].astype(int), cal[:, 5],
    )
    ts = h.time_system.upper()
    if ts in ("UTC", "GLO"):
        epochs = gtime.convert(epochs, "UTC", "GPS")
    order = np.argsort(epochs, kind="stable")
    rank = np.empty_like(order)
    rank[order] = np.arange(order.size)
    epochs = epochs[order]

    def grid(names, eps, vals):
        nm = np.array([_norm(x) for x in names], dtype="U9")
        u, inv = np.unique(nm, return_inverse=True)
        out = np.full((epochs.size, u.size), np.nan)
        try:
            v = np.array(vals, dtype=float)
        except ValueError:
            v = np.array([fortran_float(x) for x in vals])
        out[rank[np.asarray(eps, dtype=np.int64)], inv] = v
        return u, out

    if s_name:
        sats, bias = grid(s_name, s_ep, s_val)
        sats = sats.astype("U3")
    else:
        sats, bias = np.empty(0, dtype="U3"), np.full((epochs.size, 0), np.nan)
    st_names = st_bias = None
    if stations and r_name:
        st_names, st_bias = grid(r_name, r_ep, r_val)
    return ClockData(h, epochs, sats, bias, st_names, st_bias, path)


def _norm(name: str) -> str:
    if len(name) == 3 and name[0].isalpha() and name[1:].strip().isdigit():
        return f"{name[0].upper()}{int(name[1:]):02d}"
    return name.upper()


def read_rinex_clk(*paths: PathLike, stations: bool = False) -> ClockData:
    """Read one or more RINEX clock files (optionally compressed).

    Parameters
    ----------
    stations : also load the receiver clock records (``AR``); they are large
        and not needed for positioning, so they are skipped by default.
    """
    if not paths:
        raise ValueError("no file given")
    out: Optional[ClockData] = None
    for p in paths:
        with file_errors(p):
            c = parse_rinex_clk(read_lines(p), stations=stations, path=str(p))
        out = c if out is None else out.merge(c)
    return out
