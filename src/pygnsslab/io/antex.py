"""ANTEX antenna phase-centre files (version 1.4).

The file is indexed when opened; individual antenna blocks are parsed on
demand, so that opening the 25 MB IGS file stays fast.

References
----------
* Rothacher and Schmid (2010), https://files.igs.org/pub/data/format/antex14.txt

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import difflib
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, names_its_file, read_lines

#: Frequencies to fall back on when a calibration lacks the requested one
#: (nearest carrier frequency first).
_FREQ_FALLBACK: Dict[str, List[str]] = {
    "G01": [], "G02": [], "G05": ["E05", "G02"],
    "R01": ["G01"], "R02": ["G02"], "R03": ["E07", "G02"], "R04": ["G01"], "R06": ["G02"],
    "E01": ["G01"], "E05": ["G05", "G02"], "E07": ["G02", "E05", "G05"],
    "E08": ["E05", "E07", "G05", "G02"], "E06": ["G02"],
    "C01": ["E01", "G01"], "C02": ["C01", "E01", "G01"], "C05": ["E05", "G05", "G02"],
    "C06": ["E06", "G02"], "C07": ["E07", "G02"], "C08": ["E08", "E05", "G05", "G02"],
    "J01": ["G01"], "J02": ["G02"], "J05": ["G05", "E05", "G02"], "J06": ["E06", "G02"],
    "I05": ["G05", "E05", "G02"], "I09": ["G01"], "I01": ["G01"],
    "S01": ["G01"], "S05": ["G05", "E05", "G02"],
}


@dataclass
class AntennaFrequency:
    """Calibration of one frequency."""

    #: phase centre offset [m]: north, east, up (receivers) or x, y, z (satellites)
    pco: np.ndarray
    #: azimuth-independent phase centre variations [m] on the zenith grid
    noazi: np.ndarray
    #: azimuth-dependent variations [m], shape (n_azimuth, n_zenith), or None
    azi: Optional[np.ndarray] = None


@dataclass
class Antenna:
    """One antenna calibration block."""

    type: str
    serial: str = ""
    svn: str = ""
    cospar: str = ""
    dazi: float = 0.0
    zen1: float = 0.0
    zen2: float = 90.0
    dzen: float = 5.0
    valid_from: Optional[np.datetime64] = None
    valid_until: Optional[np.datetime64] = None
    sinex_code: str = ""
    freqs: Dict[str, AntennaFrequency] = field(default_factory=dict)

    @property
    def is_satellite(self) -> bool:
        s = self.serial.strip()
        return len(s) == 3 and s[0].isalpha() and s[1:].isdigit()

    def resolve(self, freq: str) -> Optional[str]:
        """Frequency code actually used for ``freq`` (itself or a fallback)."""
        if freq in self.freqs:
            return freq
        for alt in _FREQ_FALLBACK.get(freq, []):
            if alt in self.freqs:
                return alt
        # same band number of any system, then anything
        for key in self.freqs:
            if key[1:] == freq[1:]:
                return key
        return next(iter(self.freqs), None)

    def pco(self, freq: str) -> np.ndarray:
        """Phase centre offset [m] for a frequency code such as ``"G01"``."""
        key = self.resolve(freq)
        if key is None:
            return np.zeros(3)
        return self.freqs[key].pco

    def pcv(self, freq: str, zenith, azimuth=None) -> np.ndarray:
        """Phase centre variation [m].

        Parameters
        ----------
        freq : frequency code (``"G01"`` ...)
        zenith : zenith angle [rad] for receivers, nadir angle [rad] for satellites
        azimuth : azimuth [rad]; used when the calibration is azimuth dependent
        """
        key = self.resolve(freq)
        zen = np.degrees(np.asarray(zenith, dtype=float))
        if key is None:
            return np.zeros_like(zen)
        bad = ~np.isfinite(zen)
        if azimuth is not None:
            bad = bad | ~np.isfinite(np.asarray(azimuth, dtype=float))
        if np.any(bad):
            # undefined direction (e.g. satellite without orbit): no value
            out = np.full(np.shape(bad), np.nan)
            ok = ~bad
            if np.any(ok):
                az = None if azimuth is None else np.asarray(azimuth, dtype=float)[ok]
                out[ok] = self.pcv(freq, np.asarray(zenith, dtype=float)[ok], az)
            return out
        f = self.freqs[key]
        x = np.clip((zen - self.zen1) / self.dzen, 0.0, f.noazi.size - 1.0)
        i0 = np.minimum(np.floor(x).astype(int), f.noazi.size - 2) if f.noazi.size > 1 else np.zeros_like(x, dtype=int)
        w = x - i0
        if azimuth is None or f.azi is None or self.dazi <= 0:
            if f.noazi.size == 1:
                return np.full_like(zen, f.noazi[0])
            return f.noazi[i0] * (1.0 - w) + f.noazi[i0 + 1] * w
        az = np.mod(np.degrees(np.asarray(azimuth, dtype=float)), 360.0)
        y = az / self.dazi
        naz = f.azi.shape[0]
        j0 = np.minimum(np.floor(y).astype(int), naz - 2)
        v = y - j0
        g = f.azi
        return (
            g[j0, i0] * (1 - v) * (1 - w)
            + g[j0, i0 + 1] * (1 - v) * w
            + g[j0 + 1, i0] * v * (1 - w)
            + g[j0 + 1, i0 + 1] * v * w
        )


class Antex:
    """An ANTEX file with lazy access to the antenna blocks."""

    def __init__(self, lines: List[str], path=None):
        self._lines = lines
        self.path = path
        self.version = 0.0
        self.pcv_type = "A"
        self._blocks: List[Tuple[int, int, str, str]] = []  # start, end, type, serial
        self._cache: Dict[int, Antenna] = {}
        self._rcv: Dict[str, List[int]] = {}
        self._sat: Dict[str, List[int]] = {}
        self._index()

    def _index(self) -> None:
        lines = self._lines
        if not lines or "ANTEX VERSION / SYST" not in lines[0]:
            raise FormatError("not an ANTEX file")
        try:
            self.version = float(lines[0][:8])
        except ValueError:
            pass
        start = -1
        typ = ser = ""
        for i, line in enumerate(lines):
            label = line[60:80]
            if label.startswith("START OF ANTENNA"):
                start = i
            elif label.startswith("TYPE / SERIAL NO"):
                typ, ser = line[:20], line[20:40].strip()
            elif label.startswith("PCV TYPE / REFANT"):
                self.pcv_type = line[:1]
            elif label.startswith("END OF ANTENNA") and start >= 0:
                k = len(self._blocks)
                self._blocks.append((start, i, typ, ser))
                if len(ser) == 3 and ser[0].isalpha() and ser[1:].isdigit():
                    self._sat.setdefault(ser, []).append(k)
                else:
                    self._rcv.setdefault(_norm_type(typ), []).append(k)
                start = -1

    # ------------------------------------------------------------------
    def _parse(self, k: int) -> Antenna:
        ant = self._cache.get(k)
        if ant is not None:
            return ant
        start, end, _, _ = self._blocks[k]
        ant = Antenna(type="")
        cur: Optional[str] = None
        pco = np.zeros(3)
        noazi = None
        rows: List[np.ndarray] = []
        for line in self._lines[start + 1 : end]:
            label = line[60:80].strip()
            if cur is not None and label not in ("NORTH / EAST / UP", "END OF FREQUENCY"):
                # pattern rows may be longer than 60 characters
                if line[3:8] == "NOAZI":
                    noazi = np.array(line[8:].split(), dtype=float) * 1e-3
                else:
                    vals = np.array(line.split(), dtype=float)
                    rows.append(vals[1:] * 1e-3)
                continue
            if label == "TYPE / SERIAL NO":
                ant.type = line[:20].rstrip()
                ant.serial = line[20:40].strip()
                ant.svn = line[40:50].strip()
                ant.cospar = line[50:60].strip()
            elif label == "DAZI":
                ant.dazi = float(line[2:8])
            elif label == "ZEN1 / ZEN2 / DZEN":
                ant.zen1, ant.zen2, ant.dzen = float(line[2:8]), float(line[8:14]), float(line[14:20])
            elif label in ("VALID FROM", "VALID UNTIL"):
                p = line[:43].split()
                t = gtime.from_calendar(int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]), float(p[5]))
                if label == "VALID FROM":
                    ant.valid_from = t
                else:
                    ant.valid_until = t
            elif label == "SINEX CODE":
                ant.sinex_code = line[:10].strip()
            elif label == "START OF FREQUENCY":
                cur = line[3:6].strip()
                pco = np.zeros(3)
                noazi = None
                rows = []
            elif label == "NORTH / EAST / UP":
                pco = np.array([float(line[0:10]), float(line[10:20]), float(line[20:30])]) * 1e-3
            elif label == "END OF FREQUENCY":
                if cur is not None and noazi is not None:
                    azi = np.vstack(rows) if rows else None
                    ant.freqs[cur] = AntennaFrequency(pco, noazi, azi)
                cur = None
        self._cache[k] = ant
        return ant

    # ------------------------------------------------------------------
    @property
    def satellites(self) -> List[str]:
        return sorted(self._sat)

    @property
    def receiver_types(self) -> List[str]:
        return sorted(self._rcv)

    def satellite(self, sat: str, epoch) -> Optional[Antenna]:
        """Antenna of satellite ``sat`` valid at ``epoch`` (or None)."""
        t = gtime.to_datetime64(epoch)
        best = None
        for k in self._sat.get(sat, []):
            ant = self._parse(k)
            if ant.valid_from is not None and t < ant.valid_from:
                continue
            if ant.valid_until is not None and t > ant.valid_until:
                continue
            best = ant
        return best

    def receiver(self, antenna_type: str, radome: Optional[str] = None) -> Optional[Antenna]:
        """Receiver antenna calibration.

        ``antenna_type`` may be the 20-character RINEX string including the
        radome, or the bare type with ``radome`` given separately.  If the
        antenna/radome pair is not calibrated the ``NONE`` radome entry is
        returned (the usual IGS convention); ``None`` if the type is unknown.
        """
        if radome is None:
            name = antenna_type[:16].strip()
            radome = antenna_type[16:20].strip() or "NONE"
        else:
            name = antenna_type.strip()
        for dome in (radome.upper(), "NONE"):
            ks = self._rcv.get(f"{name.upper():16s}{dome:4s}")
            if ks:
                return self._parse(ks[0])
        return None

    def __repr__(self) -> str:
        return f"<Antex {len(self._sat)} satellites, {len(self._rcv)} receiver antennas>"


def _norm_type(text: str) -> str:
    name = text[:16].strip().upper()
    dome = text[16:20].strip().upper() or "NONE"
    return f"{name:16s}{dome:4s}"


class CombinedAntex:
    """Receiver antennas from one ANTEX file, satellite antennas from another.

    Satellite phase centre offsets are revised from time to time; they have
    to be those the orbit, clock and bias products were computed with (the
    file version of that GPS week), whereas the newest file knows the most
    receiver antennas.
    """

    def __init__(self, receivers: Antex, satellites: Antex):
        self.receivers = receivers
        self._satellites = satellites
        self.path = receivers.path
        self.satellite_path = satellites.path

    @property
    def satellites(self) -> List[str]:
        return self._satellites.satellites

    @property
    def receiver_types(self) -> List[str]:
        return self.receivers.receiver_types

    def satellite(self, sat: str, epoch) -> Optional[Antenna]:
        ant = self._satellites.satellite(sat, epoch)
        return ant if ant is not None else self.receivers.satellite(sat, epoch)

    def receiver(self, antenna_type: str, radome: Optional[str] = None) -> Optional[Antenna]:
        ant = self.receivers.receiver(antenna_type, radome)
        return ant if ant is not None else self._satellites.receiver(antenna_type, radome)


def receiver_calibration(antex, header) -> Optional[Antenna]:
    """Calibration of the antenna that the header of an observation file names; a warning if there is none."""
    antenna = antex.receiver(header.antenna_type)
    if antenna is None:
        name, station = " ".join(header.antenna_type.split()), header.station or "the receiver"
        source = f" in {Path(antex.path).name}" if getattr(antex, "path", None) else ""
        if name:
            similar = difflib.get_close_matches(header.antenna_type[:16].strip().upper(), sorted({t[:16].strip() for t in antex.receiver_types}), 3, 0.75)
            what = f"no calibration for the antenna {name!r} of {station}{source}" + (f" (similar names: {', '.join(similar)})" if similar else "")
        else:
            what = f"the observation file of {station} does not name its antenna"
        warnings.warn(f"{what}: its phase centre is not corrected, and the height can be wrong by 10 cm and more", stacklevel=3)
    return antenna


def warn_uncalibrated(satellites) -> None:
    """Warn that the offsets of these satellites are taken as zero."""
    if satellites:
        warnings.warn(f"no antenna calibration for {', '.join(satellites)}: the offsets of these satellites (0.6 to 5 m) are not corrected", stacklevel=3)


@names_its_file
def read_antex(path: PathLike) -> Antex:
    """Open an ANTEX file (optionally compressed)."""
    return Antex(read_lines(path), path=str(path))
