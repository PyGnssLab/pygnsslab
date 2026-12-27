"""GNSS constellations, satellite identifiers, carrier frequencies and signals.

Satellites are identified everywhere by their three-character RINEX id
(``"G01"``, ``"E11"``, ``"R07"``, ...).  Observation types follow the RINEX 3
three-character convention (``"C1C"``, ``"L2W"``, ...): type, band, attribute.
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Tuple

from .constants import C

#: Constellation letters and names
SYSTEMS: Dict[str, str] = {
    "G": "GPS",
    "R": "GLONASS",
    "E": "Galileo",
    "C": "BeiDou",
    "J": "QZSS",
    "I": "NavIC",
    "S": "SBAS",
}

#: Carrier frequency [Hz] by system and RINEX band digit (GLONASS FDMA bands
#: 1 and 2 depend on the channel number and are handled in :func:`frequency`).
FREQUENCIES: Dict[str, Dict[str, float]] = {
    "G": {"1": 1575.42e6, "2": 1227.60e6, "5": 1176.45e6},
    "R": {"3": 1202.025e6, "4": 1600.995e6, "6": 1248.06e6},
    "E": {"1": 1575.42e6, "5": 1176.45e6, "7": 1207.14e6, "8": 1191.795e6, "6": 1278.75e6},
    "C": {
        "2": 1561.098e6,
        "1": 1575.42e6,
        "5": 1176.45e6,
        "7": 1207.14e6,
        "8": 1191.795e6,
        "6": 1268.52e6,
    },
    "J": {"1": 1575.42e6, "2": 1227.60e6, "5": 1176.45e6, "6": 1278.75e6},
    "I": {"5": 1176.45e6, "9": 2492.028e6, "1": 1575.42e6},
    "S": {"1": 1575.42e6, "5": 1176.45e6},
}

GLO_G1_BASE = 1602.0e6
GLO_G1_STEP = 562.5e3
GLO_G2_BASE = 1246.0e6
GLO_G2_STEP = 437.5e3

#: Human-readable band names
BAND_NAMES: Dict[str, Dict[str, str]] = {
    "G": {"1": "L1", "2": "L2", "5": "L5"},
    "R": {"1": "G1", "2": "G2", "3": "G3", "4": "G1a", "6": "G2a"},
    "E": {"1": "E1", "5": "E5a", "7": "E5b", "8": "E5", "6": "E6"},
    "C": {"2": "B1I", "1": "B1C", "5": "B2a", "7": "B2b", "8": "B2", "6": "B3"},
    "J": {"1": "L1", "2": "L2", "5": "L5", "6": "L6"},
    "I": {"5": "L5", "9": "S", "1": "L1"},
    "S": {"1": "L1", "5": "L5"},
}


def frequency(system: str, band: str, glo_channel: Optional[int] = None) -> float:
    """Carrier frequency in Hz.

    Parameters
    ----------
    system : one-letter constellation id
    band : RINEX band digit (``"1"``, ``"2"``, ...)
    glo_channel : GLONASS frequency channel number (-7..+6); required for the
        FDMA bands 1 and 2.

    Returns ``nan`` when the frequency cannot be determined.
    """
    band = str(band)
    if system == "R" and band in ("1", "2"):
        if glo_channel is None:
            return float("nan")
        if band == "1":
            return GLO_G1_BASE + glo_channel * GLO_G1_STEP
        return GLO_G2_BASE + glo_channel * GLO_G2_STEP
    try:
        return FREQUENCIES[system][band]
    except KeyError:
        return float("nan")


def wavelength(system: str, band: str, glo_channel: Optional[int] = None) -> float:
    """Carrier wavelength in metres."""
    return C / frequency(system, band, glo_channel)


def sat_system(sat: str) -> str:
    """Constellation letter of a satellite id."""
    return sat[0]


def sat_prn(sat: str) -> int:
    """PRN / slot number of a satellite id."""
    return int(sat[1:3])


def make_sat(system: str, prn: int) -> str:
    """Build a satellite id, e.g. ``make_sat("G", 5) -> "G05"``."""
    return f"{system}{int(prn):02d}"


def normalize_sat(text: str, default_system: str = "G") -> str:
    """Normalise a satellite id read from a file.

    Handles blank system characters (RINEX 2 GPS-only files), space padded
    PRNs (``"G 5"``) and lower case.  Returns ``""`` for blank input.
    """
    text = text.strip()
    if not text:
        return ""
    if text[0].isdigit():
        return f"{default_system}{int(text):02d}"
    system = text[0].upper()
    num = text[1:].strip()
    if not num:
        return ""
    return f"{system}{int(num):02d}"


# ---------------------------------------------------------------------------
# Signal selection
# ---------------------------------------------------------------------------

#: Tracking-attribute preference per system and band, best first.  Used when
#: several signals exist on one frequency.
ATTRIBUTE_PRIORITY: Dict[str, Dict[str, str]] = {
    "G": {"1": "WCPYLXSMN", "2": "WCPYLXSDMN", "5": "QXI"},
    "R": {"1": "PC", "2": "PC", "3": "QXI", "4": "ABX", "6": "ABX"},
    "E": {"1": "CXBAZ", "5": "QXI", "7": "QXI", "8": "QXI", "6": "CXBAZ"},
    "C": {"2": "IXQ", "1": "PXDSLZA", "5": "PXD", "7": "IQXDPZ", "8": "PXD", "6": "IXQDPZ"},
    "J": {"1": "CXSLZEB", "2": "XLS", "5": "QXIDPZ", "6": "XLSEZ"},
    "I": {"5": "ABCX", "9": "ABCX", "1": "DPX"},
    "S": {"1": "C", "5": "QXI"},
}

#: Default dual-frequency band pairs for ionosphere-free processing, in order
#: of preference.  The first pair matches the signals the IGS clock products
#: refer to.
DEFAULT_BAND_PAIRS: Dict[str, List[Tuple[str, str]]] = {
    "G": [("1", "2"), ("1", "5")],
    "R": [("1", "2")],
    "E": [("1", "5"), ("1", "7")],
    "C": [("2", "6"), ("2", "7"), ("1", "5")],
    "J": [("1", "2"), ("1", "5")],
    "I": [("5", "9")],
    "S": [("1", "5")],
}


def pick_signal(
    available: Iterable[str], obs_type: str, band: str, system: str, priority: Optional[str] = None
) -> Optional[str]:
    """Pick the preferred observation code of one type on one band.

    Parameters
    ----------
    available : observation codes present, e.g. ``["C1C", "L1C", "C2W"]``
    obs_type : ``"C"``, ``"L"``, ``"D"`` or ``"S"``
    band : RINEX band digit
    system : constellation letter (selects the default priority)
    priority : optional attribute priority string overriding the default
    """
    avail = set(available)
    order = priority or ATTRIBUTE_PRIORITY.get(system, {}).get(band, "")
    for attr in order:
        code = f"{obs_type}{band}{attr}"
        if code in avail:
            return code
    # anything on that band
    for code in sorted(avail):
        if len(code) == 3 and code[0] == obs_type and code[1] == band:
            return code
    return None


def add_system(letter: str, name: str) -> None:
    """Make a new constellation known by its RINEX letter."""
    if len(letter) != 1 or not letter.isalpha():
        raise ValueError("a constellation is identified by one letter")
    SYSTEMS[letter] = name
    for table in (FREQUENCIES, BAND_NAMES, ATTRIBUTE_PRIORITY):
        table.setdefault(letter, {})
    DEFAULT_BAND_PAIRS.setdefault(letter, [])


def add_band(system: str, band: str, frequency_hz: float, name: str = "", attributes: str = "", pair_with: str = "") -> None:
    """Make a new signal frequency known, or change one.

    Parameters
    ----------
    system : letter of the constellation, see :func:`add_system`
    band : RINEX band digit
    frequency_hz : carrier frequency
    name : e.g. ``"L5"``
    attributes : tracking modes (third character of the observation codes),
        best first
    pair_with : band that is combined with this one if the settings do not
        say otherwise
    """
    if system not in FREQUENCIES:
        raise ValueError(f"unknown constellation {system!r}: add_system() makes it known")
    if not frequency_hz > 0.0:
        raise ValueError("the frequency must be positive")
    FREQUENCIES[system][str(band)] = float(frequency_hz)
    BAND_NAMES[system][str(band)] = name or f"band {band}"
    ATTRIBUTE_PRIORITY[system][str(band)] = attributes or ATTRIBUTE_PRIORITY[system].get(str(band), "")
    if pair_with and (pair_with, str(band)) not in DEFAULT_BAND_PAIRS[system]:
        DEFAULT_BAND_PAIRS[system].append((pair_with, str(band)))


# ---------------------------------------------------------------------------
# RINEX 2 -> RINEX 3 observation code mapping
# ---------------------------------------------------------------------------

_R2_ATTR: Dict[str, Dict[str, str]] = {
    # system: {two-char RINEX 2 code: RINEX 3 code}
    "G": {
        "C1": "C1C", "P1": "C1W", "L1": "L1C", "D1": "D1C", "S1": "S1C",
        "C2": "C2X", "P2": "C2W", "L2": "L2W", "D2": "D2W", "S2": "S2W",
        "C5": "C5X", "L5": "L5X", "D5": "D5X", "S5": "S5X",
        "LA": "L1C", "SA": "S1C", "CA": "C1C",
        "LC": "L2X", "SC": "S2X", "CC": "C2X",
    },
    "R": {
        "C1": "C1C", "P1": "C1P", "L1": "L1C", "D1": "D1C", "S1": "S1C",
        "C2": "C2C", "P2": "C2P", "L2": "L2P", "D2": "D2P", "S2": "S2P",
    },
    "E": {
        "C1": "C1X", "L1": "L1X", "D1": "D1X", "S1": "S1X",
        "C5": "C5X", "L5": "L5X", "D5": "D5X", "S5": "S5X",
        "C7": "C7X", "L7": "L7X", "D7": "D7X", "S7": "S7X",
        "C8": "C8X", "L8": "L8X", "D8": "D8X", "S8": "S8X",
        "C6": "C6X", "L6": "L6X", "D6": "D6X", "S6": "S6X",
    },
    "C": {
        "C1": "C2I", "L1": "L2I", "D1": "D2I", "S1": "S2I",
        "C2": "C2I", "L2": "L2I", "D2": "D2I", "S2": "S2I",
        "C7": "C7I", "L7": "L7I", "D7": "D7I", "S7": "S7I",
        "C6": "C6I", "L6": "L6I", "D6": "D6I", "S6": "S6I",
    },
    "S": {
        "C1": "C1C", "L1": "L1C", "D1": "D1C", "S1": "S1C",
        "C5": "C5X", "L5": "L5X", "D5": "D5X", "S5": "S5X",
    },
    "J": {
        "C1": "C1C", "L1": "L1C", "D1": "D1C", "S1": "S1C",
        "C2": "C2X", "L2": "L2X", "D2": "D2X", "S2": "S2X",
        "C5": "C5X", "L5": "L5X", "D5": "D5X", "S5": "S5X",
    },
}


def rinex2_to_rinex3_code(system: str, code: str) -> str:
    """Map a RINEX 2 observation type to the closest RINEX 3 code.

    RINEX 2 does not record the tracking mode, so the attribute is the most
    common one for the signal (``P2`` -> ``C2W``, ``L1`` -> ``L1C`` ...).
    Unknown codes are returned as ``<code>?`` so that no information is lost.
    """
    table = _R2_ATTR.get(system, _R2_ATTR["G"])
    return table.get(code, f"{code}?")


# ---------------------------------------------------------------------------
# Linear combinations
# ---------------------------------------------------------------------------

def iono_free_coefficients(f1: float, f2: float) -> Tuple[float, float]:
    """Coefficients (a, b) of the ionosphere-free combination a*x1 + b*x2."""
    g = f1 * f1 - f2 * f2
    return f1 * f1 / g, -f2 * f2 / g


def geometry_free(l1_m: float, l2_m: float) -> float:
    """Geometry-free combination of two phases (or codes) in metres."""
    return l1_m - l2_m


def wide_lane_wavelength(f1: float, f2: float) -> float:
    return C / (f1 - f2)


def narrow_lane_wavelength(f1: float, f2: float) -> float:
    return C / (f1 + f2)
