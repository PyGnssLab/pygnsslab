"""RINEX observation files (versions 2, 3 and 4, plain or Hatanaka compressed).

:func:`read_rinex_obs` returns an :class:`ObsData` object.  Observations are
stored per constellation as compact record arrays (one row per epoch and
satellite, one column per observation code) and can be pivoted on demand to
``(epoch, satellite)`` grids, which is the layout the processing engines use.

RINEX 2 observation types are translated to RINEX 3 codes when reading, so
the rest of the library only deals with one naming convention.

References
----------
* Gurtner and Estey (2007), https://files.igs.org/pub/data/format/rinex211.txt
* Romero (2020), https://files.igs.org/pub/data/format/rinex305.pdf
* Gini and Hauschild (2024), https://files.igs.org/pub/data/format/rinex_4.02.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from ..gnss import SYSTEMS, rinex2_to_rinex3_code
from .common import FormatError, PathLike, file_errors, fixed_width_floats, fortran_float, read_lines, to_int
from .hatanaka import crx_to_rnx_lines, is_crinex


# ---------------------------------------------------------------------------
# containers
# ---------------------------------------------------------------------------


def decimation_mask(epochs: np.ndarray, interval: float) -> np.ndarray:
    """Epochs at multiples of ``interval`` [s] of the day.

    Exact multiples are taken if there are any.  Otherwise (receiver clock
    not steered to full seconds) the epoch nearest to each multiple is taken
    if it lies within half the sampling interval of it.
    """
    n = epochs.size
    if n == 0:
        return np.zeros(0, dtype=bool)
    ns = (epochs - epochs.astype("datetime64[D]")).astype("timedelta64[ns]").astype(np.int64)
    step = int(round(interval * 1e9))
    if step <= 0:
        return np.ones(n, dtype=bool)
    rem = ns % step
    exact = rem == 0
    if exact.any():
        return exact
    dist = np.minimum(rem, step - rem)
    sampling = int(np.median(np.diff(ns))) if n > 1 else step
    near = dist <= max(sampling // 2, 1)
    # one epoch per multiple: the nearest
    target = np.rint(ns / step).astype(np.int64)
    keep = np.zeros(n, dtype=bool)
    idx = np.where(near)[0]
    if idx.size:
        order = idx[np.lexsort((dist[idx], target[idx]))]
        first = np.r_[True, np.diff(target[order]) != 0]
        keep[order[first]] = True
    return keep


@dataclass
class ObsHeader:
    """Header of a RINEX observation file."""

    version: float = 0.0
    file_type: str = "O"
    system: str = "M"
    program: str = ""
    run_by: str = ""
    date: str = ""
    marker_name: str = ""
    marker_number: str = ""
    marker_type: str = ""
    observer: str = ""
    agency: str = ""
    receiver_number: str = ""
    receiver_type: str = ""
    receiver_version: str = ""
    antenna_number: str = ""
    #: antenna type including the radome code (columns 21-40 of the header)
    antenna_type: str = ""
    approx_position: np.ndarray = field(default_factory=lambda: np.zeros(3))
    #: antenna reference point offset from the marker: height, east, north [m]
    antenna_delta: np.ndarray = field(default_factory=lambda: np.zeros(3))
    #: observation codes per constellation (RINEX 3 naming)
    obs_types: Dict[str, List[str]] = field(default_factory=dict)
    #: original RINEX 2 observation types (empty for RINEX 3/4 files)
    obs_types_rinex2: List[str] = field(default_factory=list)
    interval: Optional[float] = None
    time_first: Optional[np.datetime64] = None
    time_last: Optional[np.datetime64] = None
    time_system: str = "GPS"
    leap_seconds: Optional[int] = None
    glonass_slots: Dict[str, int] = field(default_factory=dict)
    glonass_code_phase_bias: Dict[str, float] = field(default_factory=dict)
    #: (constellation, observation code) -> correction of the phase [cycles]; None: the field is blank,
    #: which is not the same as zero (reference signal; with an empty code: alignment unknown)
    phase_shifts: Dict[Tuple[str, str], Optional[float]] = field(default_factory=dict)
    scale_factors: Dict[Tuple[str, str], float] = field(default_factory=dict)
    signal_strength_unit: str = ""
    clock_offset_applied: bool = False
    comments: List[str] = field(default_factory=list)
    lines: List[str] = field(default_factory=list)

    @property
    def antenna_name(self) -> str:
        """Antenna type without the radome."""
        return self.antenna_type[:16].strip()

    @property
    def radome(self) -> str:
        r = self.antenna_type[16:20].strip()
        return r or "NONE"

    @property
    def station(self) -> str:
        """Four-character station id derived from the marker name."""
        return self.marker_name.strip()[:4].upper()


@dataclass
class SystemObs:
    """Observations of one constellation."""

    system: str
    codes: List[str]
    sats: np.ndarray       # unique satellite ids, sorted
    epoch_idx: np.ndarray  # (n_rec,) index into ObsData.epochs
    sat_idx: np.ndarray    # (n_rec,) index into ``sats``
    values: np.ndarray     # (n_rec, n_codes) float, NaN = missing
    lli: np.ndarray        # (n_rec, n_codes) loss-of-lock indicator, 0 = blank
    ssi: np.ndarray        # (n_rec, n_codes) signal strength indicator, 0 = blank

    def column(self, code: str) -> int:
        try:
            return self.codes.index(code)
        except ValueError:
            raise KeyError(f"observation code {code!r} not available for system {self.system}") from None

    def __len__(self) -> int:
        return int(self.epoch_idx.size)


@dataclass
class ObsEvent:
    """A RINEX event record (epoch flag 2-6)."""

    epoch_index: int
    flag: int
    lines: List[str]


class ObsData:
    """Observations of one RINEX file.

    Attributes
    ----------
    header : :class:`ObsHeader`
    epochs : ``datetime64[ns]`` array of epoch time tags (GPS time)
    epoch_flags : RINEX epoch flag of each epoch (0 = OK, 1 = power failure)
    clock_offsets : receiver clock offsets given in the epoch lines [s] (NaN if absent)
    systems : dict constellation letter -> :class:`SystemObs`
    events : list of :class:`ObsEvent`
    """

    def __init__(self, header, epochs, epoch_flags, clock_offsets, systems, events=None, path=None):
        self.header: ObsHeader = header
        self.epochs: np.ndarray = epochs
        self.epoch_flags: np.ndarray = epoch_flags
        self.clock_offsets: np.ndarray = clock_offsets
        self.systems: Dict[str, SystemObs] = systems
        self.events: List[ObsEvent] = events or []
        self.path = path

    @classmethod
    def from_records(cls, epochs, satellites, values: Dict[str, object], lli: Optional[Dict[str, object]] = None, **header) -> "ObsData":
        """Observations from arrays, one element per epoch and satellite; for
        data that come from another source than a RINEX file.

        Parameters
        ----------
        epochs : time of each record (GPS time)
        satellites : e.g. ``"G05"``
        values : RINEX 3 observation code -> values, e.g. ``"C1C"`` [m],
            ``"L1C"`` [cycles], ``"D1C"`` [Hz], ``"S1C"`` [dBHz]; NaN: missing
        lli : loss-of-lock indicators (1: cycle slip) for some of the codes
        header : fields of :class:`ObsHeader`, e.g. ``marker_name``,
            ``approx_position``, ``antenna_type``, ``antenna_delta``

        A table with one row per epoch and satellite is converted with
        ``from_records(t.epoch, t.sat, {c: t[c] for c in codes})``.
        """
        time = np.atleast_1d(gtime.to_datetime64(np.asarray(epochs))).astype("datetime64[ns]")
        sats = np.asarray(satellites).astype(str)
        if sats.shape != time.shape:
            raise ValueError("epochs and satellites must have the same length")
        table = {str(c): np.asarray(v, dtype=float) for c, v in values.items()}
        wrong = [c for c, v in table.items() if len(c) != 3 or v.shape != time.shape]
        if wrong:
            raise ValueError(f"{wrong[0]!r}: a RINEX 3 code with one value per record is expected")
        unique, row = np.unique(time, return_inverse=True)
        fields = dict(header)
        for name in ("approx_position", "antenna_delta"):
            if name in fields:
                fields[name] = np.asarray(fields[name], dtype=float)
        head = ObsHeader(version=3.05, time_first=unique[0] if unique.size else None, time_last=unique[-1] if unique.size else None, **fields)
        systems = {}
        for letter in dict.fromkeys(s[0] for s in sats):
            m = np.where(np.char.startswith(sats, letter))[0]
            codes = [c for c, v in table.items() if np.isfinite(v[m]).any()]
            if not codes:
                continue
            ids, column = np.unique(sats[m], return_inverse=True)
            if np.unique(row[m].astype(np.int64) * ids.size + column).size < m.size:
                raise ValueError("a satellite has two records at the same epoch")
            order = np.lexsort((column, row[m]))
            m = m[order]
            flags = np.zeros((m.size, len(codes)), dtype=np.int8)
            for j, c in enumerate(codes):
                if lli and c in lli:
                    flags[:, j] = np.asarray(lli[c])[m]
            head.obs_types[letter] = codes
            systems[letter] = SystemObs(letter, codes, ids, row[m].astype(np.int32), column[order].astype(np.int16),
                                        np.column_stack([table[c][m] for c in codes]), flags, np.zeros_like(flags))
        return cls(head, unique, np.zeros(unique.size, dtype=int), np.full(unique.size, np.nan), systems)

    # -- basic properties ---------------------------------------------------
    @property
    def n_epochs(self) -> int:
        return int(self.epochs.size)

    @property
    def satellites(self) -> List[str]:
        out: List[str] = []
        for s in self.systems.values():
            out.extend(s.sats.tolist())
        return out

    @property
    def interval(self) -> float:
        """Sampling interval in seconds (median epoch spacing)."""
        if self.epochs.size < 2:
            return float(self.header.interval or 0.0)
        d = np.diff(self.epochs).astype(np.int64) / 1e9
        return float(np.median(d))

    def codes(self, system: str) -> List[str]:
        return list(self.systems[system].codes) if system in self.systems else []

    # -- access ---------------------------------------------------------------
    def grid(self, system: str, code: str, what: str = "values") -> np.ndarray:
        """Pivot one observation code to an ``(n_epochs, n_sats)`` array.

        ``what`` is ``"values"`` (float, NaN = missing), ``"lli"`` or ``"ssi"``.
        Columns follow ``self.systems[system].sats``.
        """
        s = self.systems[system]
        j = s.column(code)
        if what == "values":
            out = np.full((self.n_epochs, s.sats.size), np.nan)
            out[s.epoch_idx, s.sat_idx] = s.values[:, j]
        elif what in ("lli", "ssi"):
            out = np.zeros((self.n_epochs, s.sats.size), dtype=np.int8)
            out[s.epoch_idx, s.sat_idx] = getattr(s, what)[:, j]
        else:
            raise ValueError("what must be 'values', 'lli' or 'ssi'")
        return out

    def series(self, sat: str, code: str) -> np.ndarray:
        """Time series (n_epochs,) of one observation code of one satellite."""
        s = self.systems[sat[0]]
        j = s.column(code)
        out = np.full(self.n_epochs, np.nan)
        k = np.searchsorted(s.sats, sat)
        if k >= s.sats.size or s.sats[k] != sat:
            return out
        m = s.sat_idx == k
        out[s.epoch_idx[m]] = s.values[m, j]
        return out

    def with_epochs(self, epochs) -> "ObsData":
        """The same observations with additional epochs at which nothing was observed."""
        extra = np.atleast_1d(gtime.to_datetime64(epochs)).astype("datetime64[ns]")
        extra = extra[~np.isin(extra, self.epochs)]
        if not extra.size:
            return self
        merged = np.concatenate([self.epochs, extra])
        order = np.argsort(merged, kind="stable")
        place = np.empty(merged.size, dtype=np.int64)
        place[order] = np.arange(merged.size)
        parts = {k: SystemObs(s.system, s.codes, s.sats, place[s.epoch_idx].astype(s.epoch_idx.dtype), s.sat_idx, s.values, s.lli, s.ssi)
                 for k, s in self.systems.items()}
        flags = np.concatenate([self.epoch_flags, np.zeros(extra.size, dtype=self.epoch_flags.dtype)])[order]
        offsets = np.concatenate([self.clock_offsets, np.full(extra.size, np.nan)])[order]
        events = [ObsEvent(int(place[e.epoch_index]) if e.epoch_index < self.n_epochs else merged.size, e.flag, e.lines) for e in self.events]
        return ObsData(self.header, merged[order], flags, offsets, parts, events, self.path)

    def select(
        self,
        systems: Optional[Iterable[str]] = None,
        start=None,
        end=None,
        interval: Optional[float] = None,
        satellites: Optional[Iterable[str]] = None,
    ) -> "ObsData":
        """Return a subset: constellations, time window, decimation, satellites.

        ``interval`` keeps the epochs whose seconds of day are a multiple of
        the given value (the usual meaning of RINEX decimation).  Receivers
        whose clock is not steered to full seconds (e.g. u-blox modules)
        tag the epochs a few milliseconds off; then, for each multiple, the
        nearest epoch within half the sampling interval is kept.
        """
        keep = np.ones(self.n_epochs, dtype=bool)
        if start is not None:
            keep &= self.epochs >= gtime.to_datetime64(start)
        if end is not None:
            keep &= self.epochs <= gtime.to_datetime64(end)
        if interval:
            keep &= decimation_mask(self.epochs, interval)
        new_index = np.cumsum(keep) - 1
        sat_set = set(satellites) if satellites is not None else None
        systems = set(systems) if systems is not None else None
        out: Dict[str, SystemObs] = {}
        for key, s in self.systems.items():
            if systems is not None and key not in systems:
                continue
            m = keep[s.epoch_idx]
            if sat_set is not None:
                m &= np.isin(s.sats[s.sat_idx], list(sat_set))
            if not m.any():
                continue
            sats, inv = np.unique(s.sats[s.sat_idx[m]], return_inverse=True)
            out[key] = SystemObs(
                key, list(s.codes), sats,
                new_index[s.epoch_idx[m]].astype(np.int32), inv.astype(np.int16),
                s.values[m], s.lli[m], s.ssi[m],
            )
        return ObsData(
            self.header, self.epochs[keep], self.epoch_flags[keep], self.clock_offsets[keep],
            out, [], self.path,
        )

    def align_epochs(
        self,
        step: Optional[float] = None,
        max_shift: float = 0.05,
        glonass_channels: Optional[Dict[str, int]] = None,
    ) -> "ObsData":
        """Move the epochs to multiples of ``step`` seconds.

        Receivers whose clock is not steered (e.g. u-blox modules) give times
        like 10:00:00.996, which have no counterpart in the file of a base
        station.  The time tag of an epoch and the clock offset in its code and
        phase observations belong together: if the tag is moved by ``dt``, the
        code changes by ``c dt`` and the phase by ``f dt`` cycles.  Nothing is
        interpolated and no information is lost (``-TADJ`` in RTKLIB).

        Parameters
        ----------
        step : default: the sampling interval, at most one second
        max_shift : epochs farther than this from a multiple [s] are not
            changed.  A receiver that measured at other times is not
            corrected by a new time tag: a moving antenna was elsewhere
        glonass_channels : frequency channel numbers (default: those of the
            header); the phases of satellites without one are removed where the
            epoch is moved
        """
        from ..constants import C
        from ..gnss import frequency

        ns = self.epochs.astype("datetime64[ns]").astype(np.int64)
        if step is None:
            sampling = float(np.median(np.diff(ns))) / 1e9 if ns.size > 1 else 1.0
            step = min(max(round(sampling, 2), 0.01), 1.0)
        unit = int(round(step * 1e9))
        if unit <= 0:
            raise ValueError("step must be positive")
        target = (ns + unit // 2) // unit * unit
        shift = ns - target
        shift[np.abs(shift) > max_shift * 1e9] = 0
        # two epochs at the same multiple: only the nearest one is moved
        order = np.lexsort((np.abs(ns - target), target))
        repeated = np.zeros(ns.size, dtype=bool)
        repeated[order[1:]] = np.diff(target[order]) == 0
        shift[repeated] = 0
        dt = shift / 1e9
        channels = glonass_channels if glonass_channels is not None else self.header.glonass_slots
        out: Dict[str, SystemObs] = {}
        for key, s in self.systems.items():
            values = s.values.copy()
            by_row = dt[s.epoch_idx]
            for c, code in enumerate(s.codes):
                if code[0] == "C":
                    values[:, c] -= C * by_row
                elif code[0] == "L":
                    f = np.array([frequency(key, code[1], channels.get(str(sat)) if key == "R" else None) for sat in s.sats])
                    moved = by_row != 0.0
                    values[moved, c] -= f[s.sat_idx[moved]] * by_row[moved]
            out[key] = SystemObs(key, list(s.codes), s.sats, s.epoch_idx, s.sat_idx, values, s.lli, s.ssi)
        epochs = (ns - shift).astype("datetime64[ns]")
        return ObsData(self.header, epochs, self.epoch_flags, self.clock_offsets - dt, out, list(self.events or []), self.path)

    def to_dataframe(self, system: Optional[str] = None):
        """Observations as a pandas DataFrame indexed by (epoch, sat).

        One column per observation code; with ``system=None`` all
        constellations are concatenated (columns are the union of the codes).
        """
        import pandas as pd

        frames = []
        for key, s in self.systems.items():
            if system is not None and key != system:
                continue
            idx = pd.MultiIndex.from_arrays(
                [self.epochs[s.epoch_idx], s.sats[s.sat_idx]], names=["epoch", "sat"]
            )
            frames.append(pd.DataFrame(s.values, index=idx, columns=s.codes))
        if not frames:
            return pd.DataFrame()
        return pd.concat(frames, axis=0, sort=False).sort_index()

    def summary(self) -> str:
        """Human readable overview of the file contents."""
        h = self.header
        lines = [
            f"RINEX {h.version:.2f} observation file  marker {h.marker_name!r}",
            f"  receiver : {h.receiver_type}  {h.receiver_version}",
            f"  antenna  : {h.antenna_type}  dH/E/N = {h.antenna_delta[0]:.4f} {h.antenna_delta[1]:.4f} {h.antenna_delta[2]:.4f} m",
            f"  approx   : {h.approx_position[0]:.3f} {h.approx_position[1]:.3f} {h.approx_position[2]:.3f}",
        ]
        if self.n_epochs:
            lines.append(
                f"  epochs   : {self.n_epochs}  {gtime.format_epoch(self.epochs[0], 1)} .. "
                f"{gtime.format_epoch(self.epochs[-1], 1)}  interval {self.interval:g} s"
            )
        for key, s in self.systems.items():
            counts = np.sum(np.isfinite(s.values), axis=0)
            codes = " ".join(f"{c}({n})" for c, n in zip(s.codes, counts) if n)
            lines.append(f"  {SYSTEMS.get(key, key):8s}: {s.sats.size:2d} sats, {len(s)} records: {codes}")
        return "\n".join(lines)

    def __repr__(self) -> str:
        return (
            f"<ObsData {self.header.marker_name!r} v{self.header.version:.2f} "
            f"{self.n_epochs} epochs, systems {''.join(self.systems)}>"
        )


# ---------------------------------------------------------------------------
# header
# ---------------------------------------------------------------------------

def _parse_header(lines: Sequence[str]) -> Tuple[ObsHeader, int]:
    """Parse header lines; return the header and the index of the first data line."""
    h = ObsHeader()
    if not lines or "RINEX VERSION / TYPE" not in lines[0][60:]:
        raise FormatError("not a RINEX file (first line has no 'RINEX VERSION / TYPE')")
    cur_sys = ""
    r2_types: List[str] = []
    end = -1
    for i, line in enumerate(lines):
        label = line[60:80].strip()
        _header_line(h, line, label, r2_types, cur_sys_box := [cur_sys])
        cur_sys = cur_sys_box[0]
        if label == "END OF HEADER":
            end = i
            break
    if end < 0:
        raise FormatError("END OF HEADER not found")
    h.lines = list(lines[: end + 1])
    if h.file_type != "O":
        raise FormatError(f"not an observation file (type {h.file_type!r})")
    if h.version < 3.0:
        h.obs_types_rinex2 = r2_types
    return h, end + 1


def _header_line(h: ObsHeader, line: str, label: str, r2_types: List[str], cur_sys: List[str]) -> None:
    if label == "RINEX VERSION / TYPE":
        h.version = fortran_float(line[:9], 0.0)
        h.file_type = (line[20:21] or "O").upper()
        h.system = (line[40:41].strip() or "G").upper()
    elif label == "PGM / RUN BY / DATE":
        h.program, h.run_by, h.date = line[:20].strip(), line[20:40].strip(), line[40:60].strip()
    elif label == "MARKER NAME":
        h.marker_name = line[:60].strip()
    elif label == "MARKER NUMBER":
        h.marker_number = line[:20].strip()
    elif label == "MARKER TYPE":
        h.marker_type = line[:20].strip()
    elif label == "OBSERVER / AGENCY":
        h.observer, h.agency = line[:20].strip(), line[20:60].strip()
    elif label == "REC # / TYPE / VERS":
        h.receiver_number = line[:20].strip()
        h.receiver_type = line[20:40].strip()
        h.receiver_version = line[40:60].strip()
    elif label == "ANT # / TYPE":
        h.antenna_number = line[:20].strip()
        h.antenna_type = line[20:40].rstrip()
    elif label == "APPROX POSITION XYZ":
        h.approx_position = np.array([fortran_float(line[k : k + 14], 0.0) for k in (0, 14, 28)])
    elif label == "ANTENNA: DELTA H/E/N":
        h.antenna_delta = np.array([fortran_float(line[k : k + 14], 0.0) for k in (0, 14, 28)])
    elif label == "# / TYPES OF OBSERV":
        for k in range(9):
            t = line[6 + 6 * k : 12 + 6 * k].strip()
            if t:
                r2_types.append(t)
    elif label == "SYS / # / OBS TYPES":
        if line[0] != " ":
            cur_sys[0] = line[0]
            h.obs_types[cur_sys[0]] = []
        if cur_sys[0]:
            for k in range(13):
                t = line[7 + 4 * k : 10 + 4 * k].strip()
                if t:
                    h.obs_types[cur_sys[0]].append(t)
    elif label == "INTERVAL":
        v = fortran_float(line[:10])
        h.interval = None if np.isnan(v) else v
    elif label in ("TIME OF FIRST OBS", "TIME OF LAST OBS"):
        try:
            t = gtime.from_calendar(
                int(line[0:6]), int(line[6:12]), int(line[12:18]),
                int(line[18:24]), int(line[24:30]), float(line[30:43]),
            )
        except ValueError:
            t = None
        if label == "TIME OF FIRST OBS":
            h.time_first = t
            ts = line[48:51].strip()
            if ts:
                h.time_system = ts
            elif h.system == "R":
                h.time_system = "GLO"
            elif h.system == "E":
                h.time_system = "GAL"
            elif h.system == "C":
                h.time_system = "BDT"
        else:
            h.time_last = t
    elif label == "LEAP SECONDS":
        if line[:6].strip():
            h.leap_seconds = to_int(line[:6])
    elif label == "GLONASS SLOT / FRQ #":
        for k in range(8):
            s = line[4 + 7 * k : 7 + 7 * k].strip()
            f = line[8 + 7 * k : 10 + 7 * k].strip()
            if s and f:
                try:
                    h.glonass_slots[f"R{int(s[1:]):02d}"] = int(f)
                except ValueError:
                    pass
    elif label == "GLONASS COD/PHS/BIS":
        for k in range(4):
            c = line[1 + 13 * k : 4 + 13 * k].strip()
            v = line[5 + 13 * k : 13 + 13 * k].strip()
            if c and v:
                h.glonass_code_phase_bias[c] = fortran_float(v, 0.0)
    elif label == "SYS / PHASE SHIFT":
        s, c = line[0:1], line[2:5].strip()
        if s.strip():
            h.phase_shifts[(s, c)] = fortran_float(line[6:14], 0.0) if line[6:14].strip() else None
    elif label == "SYS / SCALE FACTOR":
        s = line[0:1]
        factor = to_int(line[2:6], 1)
        n = to_int(line[8:10], 0)
        codes = line[10:58].split()
        if s.strip() and factor not in (0, 1):
            if n == 0 or not codes:
                h.scale_factors[(s, "*")] = float(factor)
            for c in codes:
                h.scale_factors[(s, c)] = float(factor)
    elif label == "SIGNAL STRENGTH UNIT":
        h.signal_strength_unit = line[:20].strip()
    elif label == "RCV CLOCK OFFS APPL":
        h.clock_offset_applied = to_int(line[:6]) == 1
    elif label == "COMMENT":
        h.comments.append(line[:60].rstrip())


# ---------------------------------------------------------------------------
# data records
# ---------------------------------------------------------------------------

class _Chunk:
    """Accumulates the raw records of one constellation with one code list."""

    __slots__ = ("system", "codes", "records", "epoch_idx")

    def __init__(self, system: str, codes: List[str]):
        self.system = system
        self.codes = codes
        self.records: List[str] = []
        self.epoch_idx: List[int] = []

    def parse(self):
        n = len(self.records)
        ncode = len(self.codes)
        width = 3 + 16 * ncode
        if n == 0 or ncode == 0:
            return None
        joined = "".join([r.ljust(width)[:width] for r in self.records])
        buf = np.frombuffer(joined.encode("ascii", "replace"), dtype=np.uint8)
        if buf.size != n * width:  # non-ASCII characters changed the length
            buf = np.frombuffer(
                b"".join(r.encode("ascii", "replace").ljust(width)[:width] for r in self.records),
                dtype=np.uint8,
            )
        arr = buf.reshape(n, width)
        starts = 3 + 16 * np.arange(ncode)
        values = fixed_width_floats(arr, starts, 14)
        lli = arr[:, starts + 14].astype(np.int16) - 48
        ssi = arr[:, starts + 15].astype(np.int16) - 48
        lli[(lli < 0) | (lli > 9)] = 0
        ssi[(ssi < 0) | (ssi > 9)] = 0
        sat = arr[:, :3].copy()
        sat[sat[:, 1] == 32, 1] = 48  # "G 5" -> "G05"
        sats = sat.view("S3").ravel().astype("U3")
        return sats, np.asarray(self.epoch_idx, dtype=np.int32), values, lli.astype(np.int8), ssi.astype(np.int8)


def _merge_chunks(chunks: List[_Chunk], header: ObsHeader) -> Dict[str, SystemObs]:
    by_sys: Dict[str, List[Tuple[_Chunk, tuple]]] = {}
    for ch in chunks:
        parsed = ch.parse()
        if parsed is None:
            continue
        by_sys.setdefault(ch.system, []).append((ch, parsed))
    out: Dict[str, SystemObs] = {}
    for system in sorted(by_sys, key=lambda s: "GRECJIS".find(s) if s in "GRECJIS" else 99):
        parts = by_sys[system]
        codes: List[str] = []
        for ch, _ in parts:
            for c in ch.codes:
                if c not in codes:
                    codes.append(c)
        n = sum(p[1][0].size for p in parts)
        values = np.full((n, len(codes)), np.nan)
        lli = np.zeros((n, len(codes)), dtype=np.int8)
        ssi = np.zeros((n, len(codes)), dtype=np.int8)
        sat_names = np.empty(n, dtype="U3")
        epoch_idx = np.empty(n, dtype=np.int32)
        pos = 0
        for ch, (sats, eidx, v, l, s) in parts:
            m = sats.size
            cols = [codes.index(c) for c in ch.codes]
            values[pos : pos + m, cols] = v
            lli[pos : pos + m, cols] = l
            ssi[pos : pos + m, cols] = s
            sat_names[pos : pos + m] = sats
            epoch_idx[pos : pos + m] = eidx
            pos += m
        if len(parts) > 1:
            order = np.argsort(epoch_idx, kind="stable")
            values, lli, ssi = values[order], lli[order], ssi[order]
            sat_names, epoch_idx = sat_names[order], epoch_idx[order]
        # scale factors
        for (s, c), fac in header.scale_factors.items():
            if s != system:
                continue
            for j, code in enumerate(codes):
                if c == "*" or c == code:
                    values[:, j] /= fac
        usats, inv = np.unique(sat_names, return_inverse=True)
        out[system] = SystemObs(system, codes, usats, epoch_idx, inv.astype(np.int16), values, lli, ssi)
    return out


def _r2_code_lists(header: ObsHeader, r2_types: List[str]) -> Dict[str, List[str]]:
    """RINEX 3 code lists per system for a RINEX 2 type list (unique names)."""
    out: Dict[str, List[str]] = {}
    for system in "GRESCJ":
        codes: List[str] = []
        for t in r2_types:
            c = rinex2_to_rinex3_code(system, t)
            if c in codes:
                c = f"{c}[{t}]"
            codes.append(c)
        out[system] = codes
    return out


def _read_v3(lines: List[str], start: int, header: ObsHeader):
    chunks: Dict[str, _Chunk] = {}
    all_chunks: List[_Chunk] = []
    cal: List[Tuple[int, int, int, int, int, float]] = []
    flags: List[int] = []
    clocks: List[float] = []
    events: List[ObsEvent] = []
    n = len(lines)
    i = start
    k = 0
    cur_sys = [""]
    while i < n:
        line = lines[i]
        if not line.startswith(">"):
            i += 1
            continue
        try:
            flag = int(line[31:32] or "0")
            nsat = int(line[32:35])
        except ValueError:
            i += 1
            continue
        if flag >= 2:
            ev = lines[i + 1 : i + 1 + nsat]
            events.append(ObsEvent(k, flag, ev))
            # header information may change inside the file
            changed = False
            for el in ev:
                lab = el[60:80].strip()
                if lab == "SYS / # / OBS TYPES":
                    changed = True
                _header_line(header, el, lab, [], cur_sys)
            if changed:
                chunks = {}
            i += 1 + nsat
            continue
        try:
            cal.append(
                (int(line[2:6]), int(line[7:9]), int(line[10:12]), int(line[13:15]), int(line[16:18]), float(line[18:29]))
            )
        except ValueError:
            i += 1
            continue
        flags.append(flag)
        clocks.append(fortran_float(line[41:56]) if len(line) > 41 else np.nan)
        for rec in lines[i + 1 : i + 1 + nsat]:
            s = rec[:1]
            ch = chunks.get(s)
            if ch is None:
                codes = header.obs_types.get(s)
                if codes is None:
                    continue
                ch = chunks[s] = _Chunk(s, list(codes))
                all_chunks.append(ch)
            ch.records.append(rec)
            ch.epoch_idx.append(k)
        k += 1
        i += 1 + nsat
    return cal, flags, clocks, all_chunks, events


def _read_v2(lines: List[str], start: int, header: ObsHeader):
    r2_types = header.obs_types_rinex2
    ntypes = len(r2_types)
    if ntypes == 0:
        raise FormatError("RINEX 2 file without observation types")
    nl = (ntypes + 4) // 5
    code_lists = _r2_code_lists(header, r2_types)
    default_sys = header.system if header.system in "GRESCJ" else "G"
    chunks: Dict[str, _Chunk] = {}
    all_chunks: List[_Chunk] = []
    cal, flags, clocks = [], [], []
    events: List[ObsEvent] = []
    n = len(lines)
    i = start
    k = 0
    while i < n:
        line = lines[i]
        if len(line) < 32:
            i += 1
            continue
        try:
            flag = int(line[28:29] or "0")
            nsat = int(line[29:32])
        except ValueError:
            i += 1
            continue
        if 2 <= flag <= 5:
            ev = lines[i + 1 : i + 1 + nsat]
            events.append(ObsEvent(k, flag, ev))
            for el in ev:
                lab = el[60:80].strip()
                if lab == "# / TYPES OF OBSERV":
                    raise FormatError("change of observation types inside a RINEX 2 file is not supported")
                _header_line(header, el, lab, [], [""])
            i += 1 + nsat
            continue
        try:
            yy = int(line[1:3])
            epoch = (
                yy + (1900 if yy >= 80 else 2000), int(line[4:6]), int(line[7:9]),
                int(line[10:12]), int(line[13:15]), float(line[15:26]),
            )
        except ValueError:
            i += 1
            continue
        # satellite list, 12 per line
        sat_txt = line[32:68]
        nextra = (nsat - 1) // 12 if nsat > 0 else 0
        for j in range(nextra):
            sat_txt = sat_txt.ljust(36 * (j + 1)) + lines[i + 1 + j][32:68] if i + 1 + j < n else sat_txt
        i += 1 + nextra
        if flag == 6:
            # cycle slip records: same layout as observations, skipped
            i += nsat * nl
            continue
        cal.append(epoch)
        flags.append(flag)
        clocks.append(fortran_float(line[68:80]) if len(line) > 68 else np.nan)
        for j in range(nsat):
            sid = sat_txt[3 * j : 3 * j + 3]
            block = lines[i : i + nl]
            i += nl
            if not sid.strip():
                continue
            s = sid[0] if sid[0] != " " else default_sys
            s = s.upper()
            sid = f"{s}{sid[1:3].replace(' ', '0')}"
            ch = chunks.get(s)
            if ch is None:
                codes = code_lists.get(s)
                if codes is None:
                    codes = [rinex2_to_rinex3_code(s, t) for t in r2_types]
                ch = chunks[s] = _Chunk(s, codes)
                all_chunks.append(ch)
            if nl == 1:
                ch.records.append(sid + (block[0] if block else ""))
            else:
                ch.records.append(sid + "".join([b.ljust(80)[:80] for b in block]))
            ch.epoch_idx.append(k)
        k += 1
    return cal, flags, clocks, all_chunks, events


def parse_rinex_obs(lines: List[str], path=None) -> ObsData:
    """Parse RINEX (or Compact RINEX) observation text lines."""
    if is_crinex(lines):
        lines = crx_to_rnx_lines(lines)
    header, start = _parse_header(lines)
    if header.version >= 3.0:
        cal, flags, clocks, chunks, events = _read_v3(lines, start, header)
    else:
        cal, flags, clocks, chunks, events = _read_v2(lines, start, header)
        header.obs_types = {}
    if cal:
        c = np.array(cal, dtype=float)
        epochs = gtime.from_calendar(
            c[:, 0].astype(int), c[:, 1].astype(int), c[:, 2].astype(int),
            c[:, 3].astype(int), c[:, 4].astype(int), c[:, 5],
        )
    else:
        epochs = np.empty(0, dtype="datetime64[ns]")
    ts = header.time_system.upper()
    if ts in ("GLO", "UTC", "BDT", "BDS"):
        epochs = gtime.convert(epochs, ts, "GPS")
    systems = _merge_chunks(chunks, header)
    if header.version < 3.0:
        header.obs_types = {k: list(v.codes) for k, v in systems.items()}
    return ObsData(
        header, epochs, np.asarray(flags, dtype=np.int8), np.asarray(clocks, dtype=float),
        systems, events, path,
    )


def merge_obs(parts: Sequence[ObsData]) -> ObsData:
    """Combine several observation data sets of one receiver into one
    (e.g. hourly or 15-minute files of a day).

    Epochs are sorted and made unique; the observation codes of each
    constellation are the union of those of the parts.  Where two parts
    contain the same epoch and satellite the first one is kept.  The header
    is taken from the first part.
    """
    parts = [p for p in parts if p is not None]
    if not parts:
        raise ValueError("nothing to merge")
    if len(parts) == 1:
        return parts[0]
    epochs = np.unique(np.concatenate([p.epochs for p in parts]))
    flags = np.zeros(epochs.size, dtype=np.int8)
    clocks = np.full(epochs.size, np.nan)
    for p in reversed(parts):
        pos = np.searchsorted(epochs, p.epochs)
        flags[pos] = p.epoch_flags
        clocks[pos] = p.clock_offsets
    systems: Dict[str, SystemObs] = {}
    order = "GRECJIS"
    keys = sorted({k for p in parts for k in p.systems}, key=lambda c: order.find(c) if c in order else 99)
    for key in keys:
        codes: List[str] = []
        for p in parts:
            for c in p.codes(key):
                if c not in codes:
                    codes.append(c)
        chunks = []
        for p in parts:
            so = p.systems.get(key)
            if so is None or len(so) == 0:
                continue
            cols = [codes.index(c) for c in so.codes]
            n = len(so)
            v = np.full((n, len(codes)), np.nan)
            l = np.zeros((n, len(codes)), dtype=np.int8)
            q = np.zeros((n, len(codes)), dtype=np.int8)
            v[:, cols], l[:, cols], q[:, cols] = so.values, so.lli, so.ssi
            chunks.append((np.searchsorted(epochs, p.epochs[so.epoch_idx]), so.sats[so.sat_idx], v, l, q))
        if not chunks:
            continue
        eidx = np.concatenate([c[0] for c in chunks])
        names = np.concatenate([c[1] for c in chunks])
        values = np.concatenate([c[2] for c in chunks])
        lli = np.concatenate([c[3] for c in chunks])
        ssi = np.concatenate([c[4] for c in chunks])
        # stable sort by epoch and satellite, then drop repeated records
        srt = np.lexsort((names, eidx))
        eidx, names, values, lli, ssi = eidx[srt], names[srt], values[srt], lli[srt], ssi[srt]
        first = np.ones(eidx.size, dtype=bool)
        first[1:] = (eidx[1:] != eidx[:-1]) | (names[1:] != names[:-1])
        sats, inv = np.unique(names[first], return_inverse=True)
        systems[key] = SystemObs(
            key, codes, sats, eidx[first].astype(np.int32), inv.astype(np.int16), values[first], lli[first], ssi[first]
        )
    header = parts[0].header
    events = [e for p in parts for e in p.events]
    return ObsData(header, epochs, flags, clocks, systems, events, parts[0].path)


def read_rinex_obs(path: PathLike, *more: PathLike) -> ObsData:
    """Read a RINEX observation file.

    Handles RINEX 2.x, 3.x and 4.x, Hatanaka compression (``.crx``, ``.??d``)
    and gzip / compress / bzip2 / zip wrapping, detected from the content.
    Several files of the same receiver (e.g. hourly files) can be given and
    are merged in time.
    """
    parts = []
    for p in (path,) + more:
        with file_errors(p):
            parts.append(parse_rinex_obs(read_lines(p), path=str(p)))
    return merge_obs(parts) if more else parts[0]
