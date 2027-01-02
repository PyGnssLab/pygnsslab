"""SP3 precise orbit files (versions a, b, c and d).

References
----------
* Hilla (2016), https://files.igs.org/pub/data/format/sp3d.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, file_errors, fixed_width_floats, read_lines


@dataclass
class SP3Header:
    version: str = ""
    #: ``"P"`` position only, ``"V"`` position and velocity
    pos_vel: str = "P"
    data_used: str = ""
    coord_system: str = ""
    orbit_type: str = ""
    agency: str = ""
    interval: float = 0.0
    n_epochs_declared: int = 0
    time_system: str = "GPS"
    file_system: str = "G"
    base_pos: float = 1.25
    base_clk: float = 1.025
    #: accuracy exponent of each satellite as given in the header
    accuracy: Dict[str, int] = field(default_factory=dict)
    comments: List[str] = field(default_factory=list)


class SP3:
    """Contents of one or several SP3 files.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n_epochs,) in GPS time
    sats : satellite ids (n_sats,)
    pos : (n_epochs, n_sats, 3) ECEF positions of the centre of mass [m]; NaN = missing
    clk : (n_epochs, n_sats) satellite clock offsets [s]; NaN = missing
    vel : (n_epochs, n_sats, 3) velocities [m/s] or None
    clk_rate : (n_epochs, n_sats) clock rates [s/s] or None
    clk_event, clk_pred, maneuver, orb_pred : boolean flag arrays (n_epochs, n_sats)
    """

    def __init__(self, header, epochs, sats, pos, clk, vel=None, clk_rate=None, flags=None, path=None):
        self.header: SP3Header = header
        self.epochs: np.ndarray = epochs
        self.sats: np.ndarray = sats
        self.pos: np.ndarray = pos
        self.clk: np.ndarray = clk
        self.vel: Optional[np.ndarray] = vel
        self.clk_rate: Optional[np.ndarray] = clk_rate
        flags = flags or {}
        shape = clk.shape
        self.clk_event = flags.get("clk_event", np.zeros(shape, dtype=bool))
        self.clk_pred = flags.get("clk_pred", np.zeros(shape, dtype=bool))
        self.maneuver = flags.get("maneuver", np.zeros(shape, dtype=bool))
        self.orb_pred = flags.get("orb_pred", np.zeros(shape, dtype=bool))
        self.path = path

    @property
    def n_epochs(self) -> int:
        return int(self.epochs.size)

    @property
    def interval(self) -> float:
        if self.epochs.size > 1:
            return float(np.median(np.diff(self.epochs).astype(np.int64)) / 1e9)
        return float(self.header.interval)

    def sat_index(self, sat: str) -> int:
        k = int(np.searchsorted(self.sats, sat))
        if k >= self.sats.size or self.sats[k] != sat:
            raise KeyError(sat)
        return k

    def has(self, sat: str) -> bool:
        k = int(np.searchsorted(self.sats, sat))
        return k < self.sats.size and self.sats[k] == sat

    def merge(self, other: "SP3") -> "SP3":
        """Concatenate with another SP3 data set (union of epochs and satellites).

        Where both contain the same epoch the values of ``self`` win, unless
        they are missing.
        """
        sats = np.union1d(self.sats, other.sats)
        epochs = np.union1d(self.epochs, other.epochs)
        pos = np.full((epochs.size, sats.size, 3), np.nan)
        clk = np.full((epochs.size, sats.size), np.nan)
        need_vel = self.vel is not None or other.vel is not None
        vel = np.full_like(pos, np.nan) if need_vel else None
        rate = np.full_like(clk, np.nan) if need_vel else None
        flags = {k: np.zeros(clk.shape, dtype=bool) for k in ("clk_event", "clk_pred", "maneuver", "orb_pred")}
        for src in (other, self):
            ei = np.searchsorted(epochs, src.epochs)
            si = np.searchsorted(sats, src.sats)
            ix = np.ix_(ei, si)
            p = pos[ix]
            m = np.isfinite(src.pos)
            p[m] = src.pos[m]
            pos[ix] = p
            c = clk[ix]
            m = np.isfinite(src.clk)
            c[m] = src.clk[m]
            clk[ix] = c
            if need_vel and src.vel is not None:
                v = vel[ix]
                m = np.isfinite(src.vel)
                v[m] = src.vel[m]
                vel[ix] = v
                r = rate[ix]
                m = np.isfinite(src.clk_rate)
                r[m] = src.clk_rate[m]
                rate[ix] = r
            for k in flags:
                flags[k][ix] = getattr(src, k)
        return SP3(self.header, epochs, sats, pos, clk, vel, rate, flags, self.path)

    def to_dataframe(self):
        import pandas as pd

        ne, ns = self.clk.shape
        idx = pd.MultiIndex.from_product([self.epochs, self.sats], names=["epoch", "sat"])
        df = pd.DataFrame(
            {
                "x": self.pos[:, :, 0].ravel(),
                "y": self.pos[:, :, 1].ravel(),
                "z": self.pos[:, :, 2].ravel(),
                "clk": self.clk.ravel(),
            },
            index=idx,
        )
        return df.dropna(subset=["x"])

    def __repr__(self) -> str:
        return (
            f"<SP3 {self.header.agency} {self.header.coord_system} {self.n_epochs} epochs, "
            f"{self.sats.size} satellites, {self.interval:g} s>"
        )


def parse_sp3(lines: Sequence[str], path=None) -> SP3:
    if not lines or not lines[0].startswith("#"):
        raise FormatError("not an SP3 file")
    h = SP3Header()
    l0 = lines[0]
    h.version = l0[1:2]
    if h.version not in "abcd":
        raise FormatError(f"unsupported SP3 version {h.version!r}")
    h.pos_vel = l0[2:3]
    try:
        h.n_epochs_declared = int(l0[32:39])
    except ValueError:
        h.n_epochs_declared = 0
    h.data_used = l0[40:45].strip()
    h.coord_system = l0[46:51].strip()
    h.orbit_type = l0[52:55].strip()
    h.agency = l0[56:60].strip()
    if len(lines) > 1 and lines[1].startswith("##"):
        try:
            h.interval = float(lines[1][24:38])
        except ValueError:
            h.interval = 0.0

    header_sats: List[str] = []
    acc: List[int] = []
    n_c = 0
    n_f = 0
    i = 1
    n = len(lines)
    while i < n:
        line = lines[i]
        if line.startswith("* "):
            break
        if line.startswith("+ "):
            for k in range(17):
                s = line[9 + 3 * k : 12 + 3 * k]
                if s.strip() and s.strip() != "0":
                    header_sats.append(_sat_id(s))
        elif line.startswith("++"):
            for k in range(17):
                s = line[9 + 3 * k : 12 + 3 * k].strip()
                if s:
                    try:
                        acc.append(int(s))
                    except ValueError:
                        acc.append(0)
        elif line.startswith("%c"):
            if n_c == 0:
                h.file_system = line[3:5].strip() or "G"
                ts = line[9:12].strip()
                if ts and ts != "ccc":
                    h.time_system = ts
            n_c += 1
        elif line.startswith("%f"):
            if n_f == 0:
                try:
                    h.base_pos = float(line[3:13])
                    h.base_clk = float(line[14:26])
                except ValueError:
                    pass
            n_f += 1
        elif line.startswith("/*"):
            h.comments.append(line[3:].rstrip())
        i += 1
    h.accuracy = {s: a for s, a in zip(header_sats, acc)}

    # ---- records -----------------------------------------------------------
    cal: List[tuple] = []
    p_lines: List[str] = []
    p_epoch: List[int] = []
    v_lines: List[str] = []
    v_epoch: List[int] = []
    k = -1
    for line in lines[i:]:
        c = line[:1]
        if c == "P":
            p_lines.append(line)
            p_epoch.append(k)
        elif c == "*":
            try:
                cal.append(
                    (int(line[3:7]), int(line[8:10]), int(line[11:13]), int(line[14:16]), int(line[17:19]), float(line[20:31]))
                )
            except ValueError:
                raise FormatError(f"bad SP3 epoch line: {line!r}") from None
            k += 1
        elif c == "V":
            v_lines.append(line)
            v_epoch.append(k)
        elif line.startswith("EOF"):
            break
    if not cal:
        raise FormatError("SP3 file contains no epochs")
    c = np.array(cal, dtype=float)
    epochs = gtime.from_calendar(
        c[:, 0].astype(int), c[:, 1].astype(int), c[:, 2].astype(int),
        c[:, 3].astype(int), c[:, 4].astype(int), c[:, 5],
    )
    ts = h.time_system.upper()
    if ts in ("UTC", "GLO"):
        epochs = gtime.convert(epochs, "UTC", "GPS")
    elif ts == "TAI":
        epochs = gtime.convert(epochs, "TAI", "GPS")
    elif ts in ("BDT", "BDS"):
        epochs = gtime.convert(epochs, "BDT", "GPS")

    def to_array(recs: List[str]):
        width = 80
        joined = "".join([r.ljust(width)[:width] for r in recs]).encode("ascii", "replace")
        arr = np.frombuffer(joined, dtype=np.uint8).reshape(len(recs), width)
        ids = arr[:, 1:4].copy()
        ids[ids[:, 0] == 32, 0] = ord("G")  # SP3-a: blank system = GPS
        ids[ids[:, 1] == 32, 1] = 48
        names = ids.view("S3").ravel().astype("U3")
        vals = fixed_width_floats(arr, [4, 18, 32, 46], 14)
        return arr, names, vals

    arr, names, vals = to_array(p_lines) if p_lines else (np.zeros((0, 80), np.uint8), np.empty(0, "U3"), np.zeros((0, 4)))
    sats = np.unique(names)
    ne, ns = epochs.size, sats.size
    pos = np.full((ne, ns, 3), np.nan)
    clk = np.full((ne, ns), np.nan)
    flags = {key: np.zeros((ne, ns), dtype=bool) for key in ("clk_event", "clk_pred", "maneuver", "orb_pred")}
    if names.size:
        ei = np.asarray(p_epoch)
        si = np.searchsorted(sats, names)
        xyz = vals[:, :3] * 1e3
        bad = np.all(vals[:, :3] == 0.0, axis=1) | ~np.all(np.isfinite(vals[:, :3]), axis=1)
        xyz[bad] = np.nan
        pos[ei, si] = xyz
        c = vals[:, 3] * 1e-6
        c[~np.isfinite(vals[:, 3]) | (np.abs(vals[:, 3]) >= 999999.0)] = np.nan
        clk[ei, si] = c
        flags["clk_event"][ei, si] = arr[:, 74] == ord("E")
        flags["clk_pred"][ei, si] = arr[:, 75] == ord("P")
        flags["maneuver"][ei, si] = arr[:, 78] == ord("M")
        flags["orb_pred"][ei, si] = arr[:, 79] == ord("P")
    vel = rate = None
    if v_lines:
        _, vnames, vvals = to_array(v_lines)
        vel = np.full((ne, ns, 3), np.nan)
        rate = np.full((ne, ns), np.nan)
        ok = np.isin(vnames, sats)
        ei = np.asarray(v_epoch)[ok]
        si = np.searchsorted(sats, vnames[ok])
        v = vvals[ok, :3] * 0.1  # dm/s -> m/s
        v[np.all(vvals[ok, :3] == 0.0, axis=1)] = np.nan
        vel[ei, si] = v
        r = vvals[ok, 3] * 1e-10  # 1e-4 microsec/s -> s/s
        r[np.abs(vvals[ok, 3]) >= 999999.0] = np.nan
        rate[ei, si] = r
    return SP3(h, epochs, sats, pos, clk, vel, rate, flags, path)


def _sat_id(text: str) -> str:
    t = text.strip()
    if not t:
        return ""
    if t[0].isdigit():
        return f"G{int(t):02d}"
    return f"{t[0]}{int(t[1:]):02d}"


def _unique_epochs(s: SP3) -> SP3:
    """Remove repeated epochs (some files of consecutive days both contain
    the day boundary); the first occurrence wins unless its value is missing."""
    uniq, first = np.unique(s.epochs, return_index=True)
    if uniq.size == s.epochs.size:
        if np.array_equal(first, np.arange(first.size)):
            return s
        rest = np.zeros(0, dtype=int)
    else:
        mask = np.ones(s.epochs.size, dtype=bool)
        mask[first] = False
        rest = np.where(mask)[0]

    def take(idx: np.ndarray) -> SP3:
        flags = {k: getattr(s, k)[idx] for k in ("clk_event", "clk_pred", "maneuver", "orb_pred")}
        return SP3(
            s.header, s.epochs[idx], s.sats, s.pos[idx], s.clk[idx],
            None if s.vel is None else s.vel[idx], None if s.clk_rate is None else s.clk_rate[idx], flags, s.path,
        )

    out = take(first)
    return out.merge(_unique_epochs(take(rest))) if rest.size else out


def read_sp3(*paths: PathLike) -> SP3:
    """Read one or more SP3 files (optionally compressed) and merge them.

    Passing the files of the previous and next day as well gives the orbit
    interpolation enough support at the day boundaries.
    """
    if not paths:
        raise ValueError("no file given")
    out: Optional[SP3] = None
    for p in paths:
        with file_errors(p):
            s = _unique_epochs(parse_sp3(read_lines(p), path=str(p)))
        out = s if out is None else out.merge(s)
    return out
