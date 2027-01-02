"""Code and phase biases: SINEX-BIAS (``.BIA`` / ``.BSX``) files and the
legacy CODE monthly DCB files.

Biases are returned in metres.  Phase biases that a file gives in cycles are
converted with the wavelength (not for GLONASS on G1 and G2, whose wavelength
depends on the channel: these are ignored).  The sign
convention is the one of the SINEX-BIAS format: an *observable-specific*
bias (OSB) is **subtracted** from the observation to correct it.

Signal matching
---------------
An OSB is published for one RINEX observation code, e.g. ``L1C`` or
``C5Q``.  Analysis centres do not publish every tracking mode a receiver
may report: some give GPS biases for ``L1W``/``L2W`` only, others for
``L1C``/``L5Q`` only, some give Galileo ``C1C`` but not ``C1X``.  With an
exact match a satellite whose tracked signal is missing from the product
gets no bias, and therefore no ambiguity resolution.

The lookups accept a ``matching`` argument:

``"strict"``
    exact observation code only (the behaviour of version 0.3).
``"lenient"``
    exact code first; otherwise

    * **phase**: any other tracking mode of the same frequency band.  By
      convention (RINEX 3 phase alignment, IGS PPP-AR conventions) the
      carrier phases of all tracking modes of one band are aligned, and the
      analysis centres publish identical phase OSBs for them;
    * **code**: only another component of the *same signal*: data, pilot
      and combined channels (``B``/``C``/``X`` of Galileo E1, ``I``/``Q``/``X``
      of GPS L5, ``P``/``W``/``Y`` of the GPS P(Y) code ...), see
      :data:`CODE_EQUIVALENTS`.  Code biases of different signals on the
      same band (GPS ``C1C`` and ``C1W``) differ by up to a few nanoseconds
      and are never substituted for each other.

:meth:`BiasData.find_code_osb` and :meth:`BiasData.find_phase_osb` also
return the observation code whose value was used, so that the
substitutions can be reported.

References
----------
* Schaer (2018), https://files.igs.org/pub/data/format/sinex_bias_100.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from ..constants import C
from ..gnss import ATTRIBUTE_PRIORITY, frequency
from .common import FormatError, PathLike, file_errors, read_lines

_NS = C * 1e-9

#: Signal-matching modes of the OSB lookups.
MATCHING_MODES = ("strict", "lenient")

#: Groups of tracking-mode attributes that denote components of the *same*
#: signal (data, pilot and combined channels; encrypted-code variants).
#: Within a group the code OSBs are interchangeable for the lenient lookup.
#: The first attribute of a group is the preferred substitute.
CODE_EQUIVALENTS: Dict[str, Dict[str, Tuple[str, ...]]] = {
    # GPS: C/A; L1C (D, P, D+P); P(Y) (P, semi-codeless Z/W, Y); L2C (M, L,
    # M+L); L5 (I, Q, I+Q)
    "G": {"1": ("C", "SLX", "WPY"), "2": ("C", "SLX", "WPY"), "5": ("QIX",)},
    # GLONASS FDMA C/A and P; CDMA L3OC, L1OC, L2OC
    "R": {"1": ("C", "P"), "2": ("C", "P"), "3": ("QIX",), "4": ("ABX",), "6": ("ABX",)},
    # Galileo E1 B/C, E5a/E5b/E5 I/Q, E6 B/C; the PRS (A) is separate
    "E": {"1": ("CBX", "A"), "5": ("QIX",), "7": ("QIX",), "8": ("QIX",), "6": ("CBX", "A")},
    # BeiDou B1I (2), B1C (1), B2a (5), B2I/B2b (7), B2a+b (8), B3I (6)
    "C": {"2": ("IQX",), "1": ("PDX",), "5": ("PDX",), "7": ("IQX", "PDZ"), "8": ("PDX",), "6": ("IQX", "PDZ")},
    # QZSS: as GPS, plus L6 D/P/E
    "J": {"1": ("C", "SLX", "Z", "BE"), "2": ("SLX",), "5": ("QIX", "PDZ"), "6": ("SLX", "EZ")},
    "I": {"5": ("ABCX",), "9": ("ABCX",), "1": ("PDX",)},
    "S": {"1": ("C",), "5": ("QIX",)},
}


def _check_matching(matching: str) -> None:
    if matching not in MATCHING_MODES:
        raise ValueError(f"matching must be one of {MATCHING_MODES}, not {matching!r}")


def code_substitutes(system: str, obs: str) -> List[str]:
    """Observation codes whose code OSB may stand in for ``obs`` under
    lenient matching (``obs`` itself excluded), in order of preference.

    >>> code_substitutes("E", "C1X")
    ['C1C', 'C1B']
    >>> code_substitutes("G", "C1C")
    []
    """
    if len(obs) != 3:
        return []
    band, attr = obs[1], obs[2]
    for group in CODE_EQUIVALENTS.get(system, {}).get(band, ()):
        if attr in group:
            return [f"{obs[:2]}{a}" for a in group if a != attr]
    return []


def phase_substitutes(system: str, obs: str) -> List[str]:
    """Observation codes whose phase OSB may stand in for ``obs`` under
    lenient matching (``obs`` itself excluded), in order of preference:
    first the other components of the same signal, then every other
    tracking mode of the band (in the attribute priority order of
    :data:`pygnsslab.gnss.ATTRIBUTE_PRIORITY`, then alphabetically).

    >>> phase_substitutes("G", "L1C")[:3]
    ['L1W', 'L1P', 'L1Y']
    """
    from ..gnss import ATTRIBUTE_PRIORITY

    if len(obs) != 3:
        return []
    band = obs[1]
    out = [f"L{band}{c[2]}" for c in code_substitutes(system, "C" + obs[1:])]
    order = ATTRIBUTE_PRIORITY.get(system, {}).get(band, "") + "ABCDEILMNPQSWXYZ"
    for a in order:
        name = f"L{band}{a}"
        if name != obs and name not in out:
            out.append(name)
    return out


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
    def _metres(e, sat: str, obs: str) -> Optional[float]:
        """Value of an entry in metres; ``None`` if it cannot be converted."""
        if e[3] == "ns":
            return e[2] * _NS
        if e[3] == "cyc":
            wavelength = C / frequency(sat[0], obs[1])
            return e[2] * wavelength if np.isfinite(wavelength) else None
        return None

    def _code_exact(self, sat: str, obs: str, t) -> Optional[float]:
        e = self._pick(self.osb.get((sat, obs)), t)
        if e is None or e[3] != "ns":
            return None
        return e[2] * _NS

    def _phase_exact(self, sat: str, obs: str, t) -> Optional[float]:
        e = self._pick(self.osb.get((sat, obs)), t)
        if e is None:
            return None
        return self._metres(e, sat, obs)

    def find_code_osb(
        self, sat: str, obs: str, t=None, matching: str = "strict"
    ) -> Tuple[Optional[float], Optional[str]]:
        """Code OSB of a satellite in metres together with the observation
        code it was published for.

        With ``matching="lenient"`` the OSB of another component of the same
        signal (see :func:`code_substitutes`) is returned when ``obs`` itself
        is missing.  ``(None, None)`` if nothing matches.
        """
        _check_matching(matching)
        v = self._code_exact(sat, obs, t)
        if v is not None:
            return v, obs
        if matching == "lenient":
            for alt in code_substitutes(sat[:1], obs):
                v = self._code_exact(sat, alt, t)
                if v is not None:
                    return v, alt
        return None, None

    def find_phase_osb(
        self, sat: str, obs: str, t=None, matching: str = "strict"
    ) -> Tuple[Optional[float], Optional[str]]:
        """Phase OSB of a satellite in metres together with the observation
        code it was published for.

        With ``matching="lenient"`` the OSB of another tracking mode of the
        same band (see :func:`phase_substitutes`) is returned when ``obs``
        itself is missing.  ``(None, None)`` if nothing matches.
        """
        _check_matching(matching)
        v = self._phase_exact(sat, obs, t)
        if v is not None:
            return v, obs
        if matching == "lenient":
            for alt in phase_substitutes(sat[:1], obs):
                v = self._phase_exact(sat, alt, t)
                if v is not None:
                    return v, alt
        return None, None

    def phase_osb_series(self, sat: str, obs: str, epochs) -> Optional[np.ndarray]:
        """Phase OSB [m] of ``obs`` (exact name) at each of ``epochs``, for
        biases that change during the day (published in several time
        windows, such as the GLONASS biases of
        :mod:`pygnsslab.positioning.glonass_bias`).

        Returns None if the bias has at most one window.  An epoch outside
        all windows gets the value of the nearest one.
        """
        entries = self.osb.get((sat, obs))
        if not entries or len(entries) < 2:
            return None
        entries = [v for v in entries if self._metres(v, sat, obs) is not None]
        if len(entries) < 2:
            return None
        e = sorted(entries, key=lambda v: (v[0] is not None, v[0] if v[0] is not None else 0))
        t = gtime.to_datetime64(epochs).astype("datetime64[ns]").astype(np.int64)
        lo = np.array([v[0].astype("datetime64[ns]").astype(np.int64) if v[0] is not None else np.iinfo(np.int64).min
                       for v in e])
        hi = np.array([v[1].astype("datetime64[ns]").astype(np.int64) if v[1] is not None else np.iinfo(np.int64).max
                       for v in e])
        val = np.array([self._metres(v, sat, obs) for v in e])
        i = np.clip(np.searchsorted(lo, t, side="right") - 1, 0, len(e) - 1)
        out = val[i]
        # epochs in a gap or outside: nearest window
        gap = (t < lo[i]) | (t >= hi[i])
        if gap.any():
            mid = 0.5 * (np.maximum(lo, t.min()).astype(float) + np.minimum(hi, t.max()).astype(float))
            j = np.argmin(np.abs(t[gap][:, None].astype(float) - mid[None, :]), axis=1)
            out[gap] = val[j]
        return out

    def code_osb(self, sat: str, obs: str, t=None, matching: str = "strict") -> Optional[float]:
        """Code OSB of a satellite in metres (None if not available).

        ``matching`` as for :meth:`find_code_osb`.
        """
        return self.find_code_osb(sat, obs, t, matching)[0]

    def phase_osb(self, sat: str, obs: str, t=None, matching: str = "strict") -> Optional[float]:
        """Phase OSB of a satellite in metres (None if not available).

        Phase biases given in cycles are converted; analysis centres
        publish them in nanoseconds in practice.
        ``matching`` as for :meth:`find_phase_osb`.
        """
        return self.find_phase_osb(sat, obs, t, matching)[0]

    def code_attributes(self, system: str, band: str) -> str:
        """Tracking-mode attributes on one band for which the product holds
        satellite code OSBs (e.g. ``"CW"`` for GPS band 1 of a CODE file),
        sorted alphabetically."""
        return "".join(sorted({
            k[1][2] for k in self.osb
            if k[0][:1] == system and len(k[1]) == 3 and k[1][0] == "C" and k[1][1] == band
        }))

    def signal_priority(self, system: str, bands, matching: str = "lenient") -> Dict[str, str]:
        """Tracking-mode priority per band that puts first the attributes
        the product can correct: the exact ones, then (lenient matching)
        those whose code OSB can be substituted.  Intended as the
        ``priority`` argument of
        :func:`pygnsslab.positioning.observables.select_signals`; the order
        within each tier is the default attribute priority.  Bands without
        any code OSB are left out (default priority)."""
        _check_matching(matching)
        out: Dict[str, str] = {}
        for b in bands:
            have = self.code_attributes(system, str(b))
            if not have:
                continue
            ok = set(have)
            if matching == "lenient":
                for a in have:
                    ok |= {c[2] for c in code_substitutes(system, f"C{b}{a}")}
            default = ATTRIBUTE_PRIORITY.get(system, {}).get(str(b), "")
            order = [a for a in default if a in ok] + sorted(ok - set(default))
            out[str(b)] = "".join(order)
        return out

    def code_dsb(self, sat: str, obs1: str, obs2: str, t=None) -> Optional[float]:
        """Differential code bias obs1 - obs2 of a satellite in metres.

        The value is looked up directly, with reversed sign, or derived from
        two OSBs, whichever is available.
        """
        e = self._pick(self.dsb.get((sat, obs1, obs2)), t)
        if e is not None:
            return self._metres(e, sat, obs1)
        e = self._pick(self.dsb.get((sat, obs2, obs1)), t)
        if e is not None:
            value = self._metres(e, sat, obs1)
            return None if value is None else -value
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
        with file_errors(p):
            lines = read_lines(p)
            if lines and lines[0].startswith("%=BIA"):
                b = parse_sinex_bias(lines, str(p))
            else:
                b = parse_code_dcb(lines, str(p))
        out = b if out is None else out.merge(b)
    if out is None:
        raise ValueError("no file given")
    return out
