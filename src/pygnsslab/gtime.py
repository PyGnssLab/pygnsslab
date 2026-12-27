"""GNSS time handling.

Epochs are represented as ``numpy.datetime64[ns]`` values (scalars or arrays)
that carry *no* time-scale information: the scale (GPST, UTC, ...) is given
by context, GPS time being the default everywhere in the library.  Integer
nanoseconds keep RINEX time tags exact; differences are converted to float
seconds only when needed.

The functions here convert between calendar dates, GPS week / seconds of
week, day of year, (Modified) Julian Date and the various time scales.

References
----------
* Aoki et al. (1982), https://ui.adsabs.harvard.edu/abs/1982A&A...105..359A/abstract

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import datetime as _dt
from typing import Tuple, Union

import numpy as np

TimeLike = Union[np.datetime64, str, _dt.datetime, _dt.date, np.ndarray]

GPS_EPOCH = np.datetime64("1980-01-06T00:00:00", "ns")
GAL_EPOCH = np.datetime64("1999-08-22T00:00:00", "ns")  # GST week 0 (GPST scale)
BDS_EPOCH = np.datetime64("2006-01-01T00:00:00", "ns")  # BDT week 0 (BDT scale)
MJD_EPOCH = np.datetime64("1858-11-17T00:00:00", "ns")
J2000 = np.datetime64("2000-01-01T12:00:00", "ns")

_NS = np.timedelta64(1, "ns")
_SEC = np.timedelta64(1, "s")
_DAY_NS = 86_400_000_000_000
_WEEK_NS = 7 * _DAY_NS

#: TT - GPST [s]
TT_MINUS_GPST = 51.184
#: TAI - GPST [s]
TAI_MINUS_GPST = 19.0
#: GPST - BDT [s]
GPST_MINUS_BDT = 14.0

# (UTC date from which the value applies, TAI-UTC in seconds)
_LEAP_TABLE = [
    ("1972-01-01", 10), ("1972-07-01", 11), ("1973-01-01", 12), ("1974-01-01", 13),
    ("1975-01-01", 14), ("1976-01-01", 15), ("1977-01-01", 16), ("1978-01-01", 17),
    ("1979-01-01", 18), ("1980-01-01", 19), ("1981-07-01", 20), ("1982-07-01", 21),
    ("1983-07-01", 22), ("1985-07-01", 23), ("1988-01-01", 24), ("1990-01-01", 25),
    ("1991-01-01", 26), ("1992-07-01", 27), ("1993-07-01", 28), ("1994-07-01", 29),
    ("1996-01-01", 30), ("1997-07-01", 31), ("1999-01-01", 32), ("2006-01-01", 33),
    ("2009-01-01", 34), ("2012-07-01", 35), ("2015-07-01", 36), ("2017-01-01", 37),
]
_LEAP_UTC = np.array([np.datetime64(d, "ns") for d, _ in _LEAP_TABLE])
_LEAP_VAL = np.array([v for _, v in _LEAP_TABLE], dtype=np.int64)
# the same instants expressed in GPST: UTC + (TAI-UTC) - 19
_LEAP_GPST = _LEAP_UTC + (_LEAP_VAL - 19) * _SEC


def set_leap_seconds(table) -> None:
    """Replace the built-in leap second table.

    ``table`` is an iterable of ``(utc_date, tai_minus_utc)`` pairs, e.g. as
    read from an IERS ``Leap_Second.dat`` file with
    :func:`pygnsslab.io.erp.read_leap_seconds`.
    """
    global _LEAP_UTC, _LEAP_VAL, _LEAP_GPST
    rows = sorted((np.datetime64(d, "ns"), int(v)) for d, v in table)
    _LEAP_UTC = np.array([r[0] for r in rows])
    _LEAP_VAL = np.array([r[1] for r in rows], dtype=np.int64)
    _LEAP_GPST = _LEAP_UTC + (_LEAP_VAL - 19) * _SEC


# ---------------------------------------------------------------------------
# construction
# ---------------------------------------------------------------------------

def to_datetime64(t: TimeLike) -> np.ndarray:
    """Convert to ``datetime64[ns]`` (scalar or array)."""
    if isinstance(t, np.ndarray):
        return t.astype("datetime64[ns]")
    if isinstance(t, np.datetime64):
        return t.astype("datetime64[ns]")
    if isinstance(t, _dt.datetime):
        if t.tzinfo is not None:
            t = t.astimezone(_dt.timezone.utc).replace(tzinfo=None)
        return np.datetime64(t, "ns")
    if isinstance(t, _dt.date):
        return np.datetime64(t, "ns")
    if isinstance(t, str):
        s = t.strip().replace("/", "-")
        # accept "YYYY DDD" / "YYYY-DDD" day-of-year notation
        parts = s.replace("-", " ").split()
        if len(parts) == 2 and len(parts[0]) == 4 and len(parts[1]) <= 3 and parts[1].isdigit():
            return from_year_doy(int(parts[0]), int(parts[1]))
        return np.datetime64(s, "ns")
    return np.asarray(t).astype("datetime64[ns]")


def from_calendar(year, month, day, hour=0, minute=0, second=0.0) -> np.ndarray:
    """Build epochs from calendar components (arrays are broadcast).

    Seconds may be fractional; they are rounded to the nearest nanosecond.
    """
    year = np.asarray(year, dtype=np.int64)
    month = np.asarray(month, dtype=np.int64)
    day = np.asarray(day, dtype=np.int64)
    # days since 1970-01-01 (civil-from-days algorithm, proleptic Gregorian)
    y = year - (month <= 2)
    era = np.floor_divide(y, 400)
    yoe = y - era * 400
    mp = (month + 9) % 12
    doy = (153 * mp + 2) // 5 + day - 1
    doe = yoe * 365 + yoe // 4 - yoe // 100 + doy
    days = era * 146097 + doe - 719468
    ns = (
        days * _DAY_NS
        + np.asarray(hour, dtype=np.int64) * 3_600_000_000_000
        + np.asarray(minute, dtype=np.int64) * 60_000_000_000
        + np.rint(np.asarray(second, dtype=np.float64) * 1e9).astype(np.int64)
    )
    return ns.astype("datetime64[ns]")


def from_year_doy(year: int, doy: int, seconds: float = 0.0) -> np.datetime64:
    """Epoch from year, day of year (1-based) and seconds of day."""
    base = np.datetime64(f"{int(year):04d}-01-01", "ns")
    return base + np.timedelta64(int(doy) - 1, "D") + np.timedelta64(int(round(seconds * 1e9)), "ns")


def from_gps_week(week, sow=0.0) -> np.ndarray:
    """Epoch (GPST) from GPS week and seconds of week."""
    week = np.asarray(week, dtype=np.int64)
    ns = week * _WEEK_NS + np.rint(np.asarray(sow, dtype=np.float64) * 1e9).astype(np.int64)
    return GPS_EPOCH + ns.astype("timedelta64[ns]")


def from_mjd(mjd) -> np.ndarray:
    """Epoch from Modified Julian Date (float days)."""
    mjd = np.asarray(mjd, dtype=np.float64)
    days = np.floor(mjd)
    ns = days.astype(np.int64) * _DAY_NS + np.rint((mjd - days) * 86400e9).astype(np.int64)
    return MJD_EPOCH + ns.astype("timedelta64[ns]")


# ---------------------------------------------------------------------------
# decomposition
# ---------------------------------------------------------------------------

def seconds_between(t1: TimeLike, t0: TimeLike) -> np.ndarray:
    """``t1 - t0`` in float seconds (exact integer difference first)."""
    d = to_datetime64(t1) - to_datetime64(t0)
    return d.astype("timedelta64[ns]").astype(np.int64) / 1e9


def add_seconds(t: TimeLike, seconds) -> np.ndarray:
    """``t + seconds`` rounded to the nanosecond."""
    return to_datetime64(t) + np.rint(np.asarray(seconds, dtype=np.float64) * 1e9).astype("timedelta64[ns]")


def gps_week_sow(t: TimeLike) -> Tuple[np.ndarray, np.ndarray]:
    """GPS week and seconds of week of epochs given in GPST."""
    ns = (to_datetime64(t) - GPS_EPOCH).astype(np.int64)
    week = np.floor_divide(ns, _WEEK_NS)
    sow = (ns - week * _WEEK_NS) / 1e9
    return week, sow


def gps_week_dow(t: TimeLike) -> Tuple[np.ndarray, np.ndarray]:
    """GPS week and day of week (0 = Sunday)."""
    week, sow = gps_week_sow(t)
    return week, np.floor_divide(sow, 86400.0).astype(np.int64)


def calendar(t: TimeLike):
    """Calendar components ``(year, month, day, hour, minute, second)``.

    Integers except for ``second`` which is a float.
    """
    t = to_datetime64(t)
    y = t.astype("datetime64[Y]")
    m = t.astype("datetime64[M]")
    d = t.astype("datetime64[D]")
    year = y.astype(np.int64) + 1970
    month = (m - y).astype(np.int64) + 1
    day = (d - m).astype(np.int64) + 1
    ns = (t - d).astype(np.int64)
    hour = ns // 3_600_000_000_000
    ns = ns - hour * 3_600_000_000_000
    minute = ns // 60_000_000_000
    second = (ns - minute * 60_000_000_000) / 1e9
    return year, month, day, hour, minute, second


def year_doy(t: TimeLike) -> Tuple[np.ndarray, np.ndarray]:
    """Year and day of year (1-based)."""
    t = to_datetime64(t)
    y = t.astype("datetime64[Y]")
    doy = (t.astype("datetime64[D]") - y.astype("datetime64[D]")).astype(np.int64) + 1
    return y.astype(np.int64) + 1970, doy


def seconds_of_day(t: TimeLike) -> np.ndarray:
    t = to_datetime64(t)
    return (t - t.astype("datetime64[D]")).astype(np.int64) / 1e9


def mjd(t: TimeLike) -> np.ndarray:
    """Modified Julian Date as float days (about 1 microsecond resolution)."""
    ns = (to_datetime64(t) - MJD_EPOCH).astype(np.int64)
    days = np.floor_divide(ns, _DAY_NS)
    return days + (ns - days * _DAY_NS) / 86400e9


def jd(t: TimeLike) -> np.ndarray:
    """Julian Date as float days."""
    return mjd(t) + 2400000.5


def decimal_year(t: TimeLike) -> np.ndarray:
    t = to_datetime64(t)
    y0 = t.astype("datetime64[Y]")
    y1 = y0 + np.timedelta64(1, "Y")
    return (y0.astype(np.int64) + 1970) + (t - y0.astype("datetime64[ns]")).astype(np.int64) / (
        (y1.astype("datetime64[ns]") - y0.astype("datetime64[ns]")).astype(np.int64)
    )


def julian_centuries_tt(t_gpst: TimeLike) -> np.ndarray:
    """Julian centuries of TT since J2000.0 for epochs given in GPST."""
    return (seconds_between(t_gpst, J2000) + TT_MINUS_GPST) / (36525.0 * 86400.0)


# ---------------------------------------------------------------------------
# time scales
# ---------------------------------------------------------------------------

def tai_minus_utc(t_utc: TimeLike) -> np.ndarray:
    """TAI - UTC [s] at epochs given in UTC."""
    t = to_datetime64(t_utc)
    idx = np.searchsorted(_LEAP_UTC, t, side="right") - 1
    return np.where(idx >= 0, _LEAP_VAL[np.clip(idx, 0, None)], 10).astype(np.int64)


def gpst_minus_utc(t_gpst: TimeLike) -> np.ndarray:
    """GPST - UTC [s] (the "leap seconds" of the GPS navigation message) at
    epochs given in GPST."""
    t = to_datetime64(t_gpst)
    idx = np.searchsorted(_LEAP_GPST, t, side="right") - 1
    return (np.where(idx >= 0, _LEAP_VAL[np.clip(idx, 0, None)], 19) - 19).astype(np.int64)


def gpst_to_utc(t_gpst: TimeLike) -> np.ndarray:
    t = to_datetime64(t_gpst)
    return t - gpst_minus_utc(t) * _SEC


def utc_to_gpst(t_utc: TimeLike) -> np.ndarray:
    t = to_datetime64(t_utc)
    return t + (tai_minus_utc(t) - 19) * _SEC


def convert(t: TimeLike, source: str, target: str) -> np.ndarray:
    """Convert epochs between time scales.

    Supported scales: ``"GPS"``/``"GPST"``, ``"UTC"``, ``"TAI"``, ``"TT"``,
    ``"GAL"``/``"GST"`` (taken equal to GPST), ``"BDT"``/``"BDS"``,
    ``"GLO"`` (UTC, as used in RINEX), ``"QZS"`` (equal to GPST) and
    ``"IRN"`` (equal to GPST).
    """
    alias = {
        "GPST": "GPS", "GST": "GPS", "GAL": "GPS", "QZS": "GPS", "QZSST": "GPS",
        "IRN": "GPS", "IRNSS": "GPS", "BDS": "BDT", "GLO": "UTC", "GLONASST": "UTC",
    }
    src = alias.get(source.upper(), source.upper())
    dst = alias.get(target.upper(), target.upper())
    t = to_datetime64(t)
    if src == dst:
        return t
    # to GPST
    if src == "GPS":
        g = t
    elif src == "UTC":
        g = utc_to_gpst(t)
    elif src == "TAI":
        g = t - np.timedelta64(19, "s")
    elif src == "TT":
        g = t - np.timedelta64(51_184_000_000, "ns")
    elif src == "BDT":
        g = t + np.timedelta64(14, "s")
    else:
        raise ValueError(f"unknown time scale {source!r}")
    if dst == "GPS":
        return g
    if dst == "UTC":
        return gpst_to_utc(g)
    if dst == "TAI":
        return g + np.timedelta64(19, "s")
    if dst == "TT":
        return g + np.timedelta64(51_184_000_000, "ns")
    if dst == "BDT":
        return g - np.timedelta64(14, "s")
    raise ValueError(f"unknown time scale {target!r}")


def gmst(t_gpst: TimeLike, ut1_minus_utc: float = 0.0) -> np.ndarray:
    """Greenwich Mean Sidereal Time [rad] (IAU 1982 model).

    Parameters
    ----------
    t_gpst : epochs in GPS time
    ut1_minus_utc : UT1 - UTC in seconds (from ERP data); 0 if unknown.
    """
    utc = gpst_to_utc(t_gpst)
    ut1 = add_seconds(utc, ut1_minus_utc)
    day = ut1.astype("datetime64[D]")
    sod = (ut1 - day).astype(np.int64) / 1e9
    tu = ((day.astype("datetime64[ns]") - J2000).astype(np.int64) / 1e9 / 86400.0) / 36525.0
    g0 = 24110.54841 + 8640184.812866 * tu + 0.093104 * tu * tu - 6.2e-6 * tu ** 3
    g = g0 + 1.002737909350795 * sod
    return np.mod(g, 86400.0) * (2.0 * np.pi / 86400.0)


def format_epoch(t: TimeLike, decimals: int = 3) -> str:
    """``YYYY-MM-DD HH:MM:SS.sss`` string of a scalar epoch."""
    y, mo, d, h, mi, s = calendar(t)
    width = 3 + decimals if decimals else 2
    return f"{int(y):04d}-{int(mo):02d}-{int(d):02d} {int(h):02d}:{int(mi):02d}:{float(s):0{width}.{decimals}f}"
