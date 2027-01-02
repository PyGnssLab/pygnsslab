"""RINEX navigation files (broadcast ephemerides), versions 2, 3 and 4.

:func:`read_rinex_nav` returns a :class:`NavData` object holding one
:class:`EphemerisTable` per constellation.  All reference epochs are
converted to GPS time when reading (BeiDou BDT and GLONASS UTC time tags
included), so that the rest of the library works in a single time scale.

References
----------
* Gurtner and Estey (2007), https://files.igs.org/pub/data/format/rinex211.txt
* Romero (2020), https://files.igs.org/pub/data/format/rinex305.pdf
* Gini and Hauschild (2024), https://files.igs.org/pub/data/format/rinex_4.02.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, file_errors, fortran_float, read_lines, to_int

#: Offset between the BeiDou and GPS week numbers
BDT_WEEK_OFFSET = 1356

_KEPLER_FIELDS = [
    "af0", "af1", "af2",
    "iode", "crs", "dn", "m0",
    "cuc", "e", "cus", "sqrta",
    "toe", "cic", "omega0", "cis",
    "i0", "crc", "omega", "omegadot",
    "idot", "source", "week", "flag",
    "sva", "health", "tgd", "tgd2",
    "ttm", "fit", "adot", "dndot",
    # inter-signal corrections [s] of the modernised messages.  GPS, QZSS: L1 C/A, L2C, L5 I, L5 Q;
    # BeiDou: B1C data component, -, B2a data component, -
    "isc1", "isc2", "isc3", "isc4",
]
_STATE_FIELDS = [
    "af0", "af1", "tk",
    "x", "vx", "ax", "health",
    "y", "vy", "ay", "freq",
    "z", "vz", "az", "age",
]


class EphemerisTable:
    """Broadcast ephemerides of one constellation as column arrays.

    Columns are available as attributes (``table.sqrta``) and through
    ``table[name]``.  Common columns: ``sat``, ``msg`` (navigation message
    type), ``toc`` (clock reference epoch, GPST, ``datetime64[ns]``) and
    ``toe_time`` (ephemeris reference epoch, GPST).

    Keplerian systems (G, E, C, J, I) carry the usual orbital elements;
    GLONASS and SBAS carry state vectors in metres (``x, vx, ax, ...``).
    """

    def __init__(self, system: str, kind: str, columns: Dict[str, np.ndarray]):
        self.system = system
        self.kind = kind  # "kepler" or "state"
        self.columns = columns
        self._index: Dict[str, np.ndarray] = {}
        sats = columns["sat"]
        order = np.argsort(sats, kind="stable")
        usats, first = np.unique(sats[order], return_index=True)
        bounds = list(first) + [sats.size]
        for k, s in enumerate(usats):
            rows = order[bounds[k] : bounds[k + 1]]
            # sort by reference time
            rows = rows[np.argsort(columns["toe_time"][rows], kind="stable")]
            self._index[str(s)] = rows

    def __getattr__(self, name: str):
        cols = self.__dict__.get("columns")
        if cols is not None and name in cols:
            return cols[name]
        raise AttributeError(name)

    def __getitem__(self, name: str) -> np.ndarray:
        return self.columns[name]

    def __len__(self) -> int:
        return int(self.columns["sat"].size)

    @property
    def satellites(self) -> List[str]:
        return sorted(self._index)

    def rows(self, sat: str) -> np.ndarray:
        """Row indices of one satellite sorted by reference epoch."""
        return self._index.get(sat, np.empty(0, dtype=np.int64))

    def record(self, row: int) -> Dict[str, object]:
        """One ephemeris as a plain dictionary."""
        return {k: v[row] for k, v in self.columns.items()}

    def select(
        self,
        sat: str,
        t,
        max_age: Optional[float] = None,
        healthy_only: bool = False,
        msg: Optional[Sequence[str]] = None,
    ) -> Optional[int]:
        """Row of the ephemeris of ``sat`` closest in time to epoch ``t`` (GPST).

        Parameters
        ----------
        max_age : maximum allowed ``|t - toe|`` in seconds.  Defaults to the
            validity usual for the system (2 h for GPS/QZSS/NavIC, 2 h for
            Galileo/BeiDou, 15 min for GLONASS, 3 min for SBAS; a 1 h margin
            is added so that daily files remain usable at their edges).
        healthy_only : skip ephemerides flagged unhealthy.
        msg : restrict to these navigation message types.
        """
        rows = self._index.get(sat)
        if rows is None or rows.size == 0:
            return None
        if msg is not None:
            rows = rows[np.isin(self.columns["msg"][rows], list(msg))]
        if healthy_only:
            rows = rows[self.columns["health"][rows] == 0]
        if rows.size == 0:
            return None
        toe = self.columns["toe_time"][rows]
        t = gtime.to_datetime64(t)
        k = int(np.searchsorted(toe, t))
        cand = [c for c in (k - 1, k) if 0 <= c < rows.size]
        best = min(cand, key=lambda c: abs((toe[c] - t).astype(np.int64)))
        age = abs(float((toe[best] - t).astype(np.int64)) / 1e9)
        if max_age is None:
            max_age = {"R": 1800.0 + 900.0, "S": 600.0}.get(self.system, 7200.0 + 3600.0)
        if age > max_age:
            return None
        return int(rows[best])

    def to_dataframe(self):
        import pandas as pd

        return pd.DataFrame(self.columns)

    def __repr__(self) -> str:
        return f"<EphemerisTable {self.system} {len(self)} records, {len(self._index)} satellites>"


@dataclass
class NavHeader:
    version: float = 0.0
    file_type: str = "N"
    system: str = "G"
    program: str = ""
    run_by: str = ""
    date: str = ""
    #: ionosphere model parameters, e.g. ``{"GPSA": [...], "GPSB": [...], "GAL": [...]}``
    iono: Dict[str, List[float]] = field(default_factory=dict)
    #: time system corrections, e.g. ``{"GPUT": (a0, a1, T, W)}``
    time_corr: Dict[str, tuple] = field(default_factory=dict)
    leap_seconds: Optional[int] = None
    comments: List[str] = field(default_factory=list)


class NavData:
    """Contents of one or several RINEX navigation files."""

    def __init__(self, header: NavHeader, tables: Dict[str, EphemerisTable], extra=None, path=None):
        self.header = header
        self.tables = tables
        #: RINEX 4 system-time-offset / EOP / ionosphere records as dictionaries
        self.extra: List[dict] = extra or []
        self.path = path

    def __getitem__(self, system: str) -> EphemerisTable:
        return self.tables[system]

    def __contains__(self, system: str) -> bool:
        return system in self.tables

    @property
    def systems(self) -> List[str]:
        return list(self.tables)

    @property
    def satellites(self) -> List[str]:
        out: List[str] = []
        for t in self.tables.values():
            out.extend(t.satellites)
        return out

    def klobuchar(self, system: str = "G"):
        """Klobuchar alpha and beta coefficients ``(alpha[4], beta[4])`` or None."""
        key = {"G": "GPS", "C": "BDS", "J": "QZS", "I": "IRN"}.get(system, "GPS")
        a, b = self.header.iono.get(key + "A"), self.header.iono.get(key + "B")
        if a is None or b is None:
            return None
        return np.asarray(a[:4], dtype=float), np.asarray(b[:4], dtype=float)

    def glonass_channels(self) -> Dict[str, int]:
        """GLONASS frequency channel number per satellite."""
        out: Dict[str, int] = {}
        t = self.tables.get("R")
        if t is not None:
            for s in t.satellites:
                rows = t.rows(s)
                out[s] = int(round(float(np.median(t["freq"][rows]))))
        return out

    def merge(self, other: "NavData") -> "NavData":
        """Combine with another navigation data set (duplicates are removed)."""
        tables: Dict[str, EphemerisTable] = {}
        for system in list(dict.fromkeys(list(self.tables) + list(other.tables))):
            a, b = self.tables.get(system), other.tables.get(system)
            if a is None or b is None:
                tables[system] = a or b
                continue
            cols = {k: np.concatenate([a.columns[k], b.columns[k]]) for k in a.columns}
            tables[system] = EphemerisTable(system, a.kind, _dedupe(cols))
        header = self.header
        for k, v in other.header.iono.items():
            header.iono.setdefault(k, v)
        return NavData(header, tables, self.extra + other.extra, self.path)

    def summary(self) -> str:
        lines = [f"RINEX {self.header.version:.2f} navigation data"]
        for system, t in self.tables.items():
            if len(t):
                lines.append(
                    f"  {system}: {len(t):5d} records, {len(t.satellites):2d} satellites, "
                    f"{gtime.format_epoch(t.toc.min(), 0)} .. {gtime.format_epoch(t.toc.max(), 0)}"
                )
        if self.header.iono:
            lines.append("  ionosphere parameters: " + ", ".join(sorted(self.header.iono)))
        return "\n".join(lines)

    def __repr__(self) -> str:
        n = sum(len(t) for t in self.tables.values())
        return f"<NavData v{self.header.version:.2f} systems {''.join(self.tables)} {n} records>"


def _dedupe(cols: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    key = np.rec.fromarrays([cols["sat"], cols["msg"], cols["toc"], cols["toe_time"]])
    _, idx = np.unique(key, return_index=True)
    idx.sort()
    return {k: v[idx] for k, v in cols.items()}


# ---------------------------------------------------------------------------
# parsing
# ---------------------------------------------------------------------------

_V3_START = re.compile(r"^[A-Z][ \d]\d \d{4} [ \d]\d [ \d]\d [ \d]\d [ \d]\d [ \d]\d")


def _floats(line: str, start: int, count: int = 4) -> List[float]:
    out = []
    for k in range(count):
        out.append(fortran_float(line[start + 19 * k : start + 19 * (k + 1)]))
    return out


def _parse_header(lines: Sequence[str]):
    h = NavHeader()
    if not lines or "RINEX VERSION / TYPE" not in lines[0][60:]:
        raise FormatError("not a RINEX file")
    end = -1
    for i, line in enumerate(lines):
        label = line[60:80].strip()
        if label == "RINEX VERSION / TYPE":
            h.version = fortran_float(line[:9], 0.0)
            h.file_type = (line[20:21] or "N").upper()
            h.system = (line[40:41].strip() or "G").upper()
            if h.version < 3.0:
                h.system = {"N": "G", "G": "R", "H": "S", "L": "E", "E": "E"}.get(h.file_type, "G")
        elif label == "PGM / RUN BY / DATE":
            h.program, h.run_by, h.date = line[:20].strip(), line[20:40].strip(), line[40:60].strip()
        elif label == "IONOSPHERIC CORR":
            key = line[:4].strip()
            h.iono[key] = [fortran_float(line[5 + 12 * k : 17 + 12 * k], 0.0) for k in range(4)]
        elif label == "ION ALPHA":
            h.iono["GPSA"] = [fortran_float(line[2 + 12 * k : 14 + 12 * k], 0.0) for k in range(4)]
        elif label == "ION BETA":
            h.iono["GPSB"] = [fortran_float(line[2 + 12 * k : 14 + 12 * k], 0.0) for k in range(4)]
        elif label == "TIME SYSTEM CORR":
            key = line[:4].strip()
            h.time_corr[key] = (
                fortran_float(line[5:22], 0.0), fortran_float(line[22:38], 0.0),
                to_int(line[38:45]), to_int(line[45:50]),
            )
        elif label.startswith("DELTA-UTC"):
            h.time_corr["GPUT"] = (
                fortran_float(line[3:22], 0.0), fortran_float(line[22:41], 0.0),
                to_int(line[41:50]), to_int(line[50:59]),
            )
        elif label == "LEAP SECONDS":
            if line[:6].strip():
                h.leap_seconds = to_int(line[:6])
        elif label == "COMMENT":
            h.comments.append(line[:60].rstrip())
        elif label == "END OF HEADER":
            end = i
            break
    if end < 0:
        raise FormatError("END OF HEADER not found")
    if h.file_type == "O" or h.file_type == "M" or h.file_type == "C":
        raise FormatError(f"not a navigation file (type {h.file_type!r})")
    return h, end + 1


class _Builder:
    def __init__(self):
        self.kepler: Dict[str, List[tuple]] = {}
        self.state: Dict[str, List[tuple]] = {}

    def add(self, sat: str, msg: str, epoch, clock: List[float], b: List[float], version: float) -> None:
        system = sat[0]
        nan = float("nan")
        b = list(b) + [nan] * (40 - len(b))
        if system in "RS":
            toc = epoch
            if system == "R":
                toc = gtime.utc_to_gpst(epoch)
            vals = (
                clock[0], clock[1], clock[2],
                b[0] * 1e3, b[1] * 1e3, b[2] * 1e3, b[3],
                b[4] * 1e3, b[5] * 1e3, b[6] * 1e3, b[7],
                b[8] * 1e3, b[9] * 1e3, b[10] * 1e3, b[11],
            )
            self.state.setdefault(system, []).append((sat, msg, toc, toc) + vals)
            return
        adot = dndot = 0.0
        isc = [nan] * 4
        if msg in ("CNAV", "CNV2", "CNV1", "CNV3") and system in "GJC":
            # modernised messages: A-dot instead of IODE, delta-n-dot on line 5
            adot = b[0]
            dndot = b[17]
            iode = nan
            if system == "C":
                toe = b[8]
                week = nan
                if msg == "CNV3":
                    sva, health, tgd, tgd2 = nan, b[25], b[27], nan
                else:
                    sva, health, tgd, tgd2 = nan, b[29], b[26], b[27]
                    if msg == "CNV1":
                        isc[0] = b[24]
                    else:
                        isc[2] = b[25]
            else:
                toe = nan  # equals toc for GPS/QZSS CNAV
                week = nan
                sva, health, tgd, tgd2 = b[20], b[21], b[22], nan
                if msg == "CNAV":
                    isc = b[24:28]
            source, flag, ttm, fit = nan, nan, nan, nan
        else:
            iode = b[0]
            toe = b[8]
            source, week, flag = b[17], b[18], b[19]
            sva, health, tgd, tgd2 = b[20], b[21], b[22], b[23]
            ttm, fit = b[24], b[25]
        # Reference epochs in GPST.  ``epoch`` is in the system's own time
        # scale; BDT lags GPST by 14 s and counts weeks from 2006-01-01.
        off = np.timedelta64(14, "s") if system == "C" else np.timedelta64(0, "s")
        woff = BDT_WEEK_OFFSET if system == "C" else 0
        toc = epoch + off
        if np.isnan(toe):
            w, s = gtime.gps_week_sow(epoch)
            toe, week = float(s), float(int(w) - woff)
            toe_time = toc
        elif np.isnan(week):
            w, s = gtime.gps_week_sow(epoch)
            w = int(w)
            if toe - s > 302400.0:
                w -= 1
            elif toe - s < -302400.0:
                w += 1
            week = float(w - woff)
            toe_time = gtime.from_gps_week(w, toe) + off
        else:
            toe_time = gtime.from_gps_week(int(week) + woff, toe) + off
            # repair week numbers inconsistent with the clock epoch
            d = float((toe_time - toc).astype(np.int64)) / 1e9
            if d > 302400.0:
                toe_time = toe_time - np.timedelta64(7, "D")
            elif d < -302400.0:
                toe_time = toe_time + np.timedelta64(7, "D")
        vals = (
            clock[0], clock[1], clock[2],
            iode, b[1], b[2], b[3],
            b[4], b[5], b[6], b[7],
            toe, b[9], b[10], b[11],
            b[12], b[13], b[14], b[15],
            b[16], source, week, flag,
            sva, health, tgd, tgd2,
            ttm, fit, adot, dndot, *isc,
        )
        self.kepler.setdefault(system, []).append((sat, msg, toc, toe_time) + vals)

    def tables(self) -> Dict[str, EphemerisTable]:
        out: Dict[str, EphemerisTable] = {}
        for kind, store, names in (("kepler", self.kepler, _KEPLER_FIELDS), ("state", self.state, _STATE_FIELDS)):
            for system, rows in store.items():
                cols: Dict[str, np.ndarray] = {
                    "sat": np.array([r[0] for r in rows], dtype="U3"),
                    "msg": np.array([r[1] for r in rows], dtype="U4"),
                    "toc": np.array([r[2] for r in rows], dtype="datetime64[ns]"),
                    "toe_time": np.array([r[3] for r in rows], dtype="datetime64[ns]"),
                }
                data = np.array([r[4:] for r in rows], dtype=float)
                for j, name in enumerate(names):
                    cols[name] = data[:, j]
                if kind == "kepler":
                    # NaN orbit elements make a record useless
                    ok = np.isfinite(cols["sqrta"]) & np.isfinite(cols["e"]) & np.isfinite(cols["m0"])
                    cols = {k: v[ok] for k, v in cols.items()}
                    cols["health"] = np.nan_to_num(cols["health"])
                else:
                    ok = np.isfinite(cols["x"]) & np.isfinite(cols["y"]) & np.isfinite(cols["z"])
                    cols = {k: v[ok] for k, v in cols.items()}
                    cols["health"] = np.nan_to_num(cols["health"])
                    cols["freq"] = np.nan_to_num(cols["freq"])
                out[system] = EphemerisTable(system, kind, _dedupe(cols))
        order = "GRECJIS"
        return {k: out[k] for k in sorted(out, key=lambda s: order.find(s) if s in order else 99)}


_DEFAULT_MSG = {"G": "LNAV", "R": "FDMA", "E": "INAV", "C": "D1D2", "J": "LNAV", "I": "LNAV", "S": "SBAS"}


def _epoch_v3(line: str):
    return gtime.from_calendar(
        int(line[4:8]), int(line[9:11]), int(line[12:14]), int(line[15:17]), int(line[18:20]), float(line[21:23])
    )


def _read_v3(lines: Sequence[str], start: int, header: NavHeader, builder: _Builder, extra: List[dict]) -> None:
    n = len(lines)
    i = start
    v4 = header.version >= 4.0
    rec_type, msg = "EPH", ""
    while i < n:
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith(">"):
            parts = line[1:].split()
            rec_type = parts[0] if parts else "EPH"
            msg = parts[2] if len(parts) > 2 else ""
            i += 1
            if rec_type != "EPH":
                # STO / EOP / ION records: epoch line without satellite id
                j = i
                while j < n and not lines[j].startswith(">"):
                    j += 1
                block = [b for b in lines[i:j] if b.strip()]
                i = j
                if not block:
                    continue
                first = block[0]
                try:
                    epoch = _epoch_v3(first)
                except ValueError:
                    continue
                label = first[24:42].strip() if rec_type == "STO" else ""
                values = [] if rec_type == "STO" else _floats(first, 23, 3)
                for bl in block[1:]:
                    values.extend(_floats(bl, 4, 4))
                extra.append({
                    "type": rec_type, "sat": parts[1] if len(parts) > 1 else "", "msg": msg,
                    "epoch": epoch, "label": label,
                    "values": [v for v in values if v == v],
                })
            continue
        if not _V3_START.match(line):
            i += 1
            continue
        # gather continuation lines
        j = i + 1
        while j < n and not lines[j].startswith(">") and not _V3_START.match(lines[j]) and lines[j].strip():
            j += 1
        block = lines[i:j]
        i = j
        sat = f"{line[0]}{line[1:3].replace(' ', '0')}"
        try:
            epoch = _epoch_v3(line)
        except ValueError:
            continue
        clock = _floats(line, 23, 3)
        body: List[float] = []
        for bl in block[1:]:
            body.extend(_floats(bl, 4, 4))
        m = msg if v4 and msg else _DEFAULT_MSG.get(sat[0], "")
        if sat[0] == "E" and not (v4 and msg):
            # distinguish I/NAV and F/NAV from the data source bits
            src = body[17] if len(body) > 17 and body[17] == body[17] else 0.0
            m = "FNAV" if (int(src) & 0b10) and not (int(src) & 0b101) else "INAV"
        if sat[0] == "C" and v4 and msg in ("D1", "D2"):
            m = msg
        try:
            builder.add(sat, m, epoch, clock, body, header.version)
        except (ValueError, OverflowError):
            continue


def _read_v2(lines: Sequence[str], start: int, header: NavHeader, builder: _Builder) -> None:
    system = header.system
    n = len(lines)
    i = start
    while i < n:
        line = lines[i]
        if not line[:2].strip() or not line[:2].strip().isdigit():
            i += 1
            continue
        j = i + 1
        while j < n and lines[j].strip() and not lines[j][:2].strip():
            j += 1
        block = lines[i:j]
        i = j
        try:
            prn = int(line[:2])
            yy = int(line[3:5])
            epoch = gtime.from_calendar(
                yy + (1900 if yy >= 80 else 2000), int(line[6:8]), int(line[9:11]),
                int(line[12:14]), int(line[15:17]), float(line[17:22]),
            )
        except ValueError:
            continue
        sat = f"{system}{prn:02d}"
        if system == "S" and prn < 100:
            sat = f"S{prn:02d}"
        clock = _floats(line, 22, 3)
        body: List[float] = []
        for bl in block[1:]:
            body.extend(_floats(bl, 3, 4))
        try:
            builder.add(sat, _DEFAULT_MSG.get(system, ""), epoch, clock, body, header.version)
        except (ValueError, OverflowError):
            continue


def parse_rinex_nav(lines: List[str], path=None) -> NavData:
    """Parse the text lines of a RINEX navigation file."""
    header, start = _parse_header(lines)
    builder = _Builder()
    extra: List[dict] = []
    if header.version >= 3.0:
        _read_v3(lines, start, header, builder, extra)
    else:
        _read_v2(lines, start, header, builder)
    # RINEX 4 carries the ionosphere parameters as data records
    for rec in extra:
        if rec["type"] != "ION":
            continue
        v = rec["values"]
        s = rec["sat"][0]
        key = {"G": "GPS", "C": "BDS", "J": "QZS", "I": "IRN", "E": "GAL"}.get(s, "GPS")
        if s == "E":
            header.iono.setdefault("GAL", [x for x in v[:3]])
        elif s == "C" and rec["msg"] in ("CNVX", "CNV1", "CNV2", "CNV3"):
            header.iono.setdefault("BDGIM", [x for x in v[:9]])
        elif len(v) >= 8:
            header.iono.setdefault(key + "A", v[0:4])
            header.iono.setdefault(key + "B", v[4:8])
    return NavData(header, builder.tables(), extra, path)


def read_rinex_nav(*paths: PathLike) -> NavData:
    """Read one or more RINEX navigation files (any version, optionally
    compressed) and merge them into a single :class:`NavData`."""
    if not paths:
        raise ValueError("no file given")
    data: Optional[NavData] = None
    for p in paths:
        with file_errors(p):
            d = parse_rinex_nav(read_lines(p), path=str(p))
        data = d if data is None else data.merge(d)
    return data
