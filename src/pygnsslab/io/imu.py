"""Measurements of an inertial measurement unit (IMU).

There is no common file format.  Most receivers and data sets write a table with
one line per measurement; :func:`read_imu` needs to know what the columns
mean, unless a header names them.
"""

from __future__ import annotations

import io as _io
import re
from pathlib import Path
from typing import Optional, Sequence, Union

import numpy as np

from .. import gtime
from .common import FormatError, read_text

#: standard gravity [m/s^2]
STANDARD_GRAVITY = 9.80665
_ACCEL_UNITS = {"m/s2": 1.0, "g": STANDARD_GRAVITY, "mg": 1e-3 * STANDARD_GRAVITY}
_GYRO_UNITS = {"rad/s": 1.0, "deg/s": np.pi / 180.0, "deg/h": np.pi / 180.0 / 3600.0}
_VALUES = ("ax", "ay", "az", "gx", "gy", "gz")
_TIMES = ("week", "tow", "fraction", "epoch", "date", "time", "seconds")
_AXES = {"x": 0, "y": 1, "z": 2}


def axes_matrix(axes: Union[str, np.ndarray]) -> np.ndarray:
    """Rotation from the axes of a sensor to forward, right, down.

    ``axes`` names the sensor axes that point forward, right and down, e.g.
    ``"y x -z"`` for a sensor whose x axis points to the right, y forward and z up; or
    it is a rotation matrix.
    """
    if isinstance(axes, str):
        names = axes.replace(",", " ").split()
        m = np.zeros((3, 3))
        if len(names) != 3 or any(n.lstrip("+-") not in _AXES for n in names):
            raise ValueError(f"axes {axes!r}: expected three of x, y, z with signs, e.g. 'y x -z'")
        for i, n in enumerate(names):
            m[i, _AXES[n.lstrip("+-")]] = -1.0 if n.startswith("-") else 1.0
    else:
        m = np.asarray(axes, dtype=float)
    if m.shape != (3, 3) or np.abs(m @ m.T - np.eye(3)).max() > 1e-6 or np.linalg.det(m) < 0.0:
        raise ValueError(f"axes {axes!r} are not a right-handed system")
    return m


class ImuData:
    """Specific force and angular rate of an IMU.

    Attributes
    ----------
    epochs : (n,) ``datetime64[ns]``, GPS time, increasing
    accel : (n, 3) specific force [m/s^2]; at rest it points upwards with 9.8 m/s^2
    gyro : (n, 3) angular rate [rad/s]
    name : type of the sensor
    """

    def __init__(self, epochs, accel, gyro, name: str = "", axes: Union[str, np.ndarray] = "x y z"):
        self.epochs = np.asarray(gtime.to_datetime64(epochs)).astype("datetime64[ns]")
        self.accel, self.gyro = np.array(accel, dtype=float), np.array(gyro, dtype=float)
        self.name = name
        n = self.epochs.size
        if self.accel.shape != (n, 3) or self.gyro.shape != (n, 3):
            raise ValueError("accel and gyro must have the shape (n_epochs, 3)")
        good = np.isfinite(self.accel).all(axis=1) & np.isfinite(self.gyro).all(axis=1)
        order = np.argsort(self.epochs[good], kind="stable")
        keep = np.where(good)[0][order]
        keep = keep[np.concatenate([[True], np.diff(self.epochs[keep]) > np.timedelta64(0, "ns")])] if keep.size else keep
        self.epochs, self.accel, self.gyro = self.epochs[keep], self.accel[keep], self.gyro[keep]
        if not (isinstance(axes, str) and axes.split() == ["x", "y", "z"]):
            m = axes_matrix(axes)
            self.accel, self.gyro = self.accel @ m.T, self.gyro @ m.T

    @property
    def n_epochs(self) -> int:
        return int(self.epochs.size)

    @property
    def rate(self) -> float:
        """Measurements per second."""
        return 1e9 / float(np.median(np.diff(self.epochs).astype(np.int64))) if self.n_epochs > 1 else float("nan")

    def select(self, start=None, end=None) -> "ImuData":
        """Measurements between two times (both included)."""
        use = np.ones(self.n_epochs, dtype=bool)
        if start is not None:
            use &= self.epochs >= np.datetime64(start, "ns")
        if end is not None:
            use &= self.epochs <= np.datetime64(end, "ns")
        return ImuData(self.epochs[use], self.accel[use], self.gyro[use], self.name)

    def shifted(self, seconds: float) -> "ImuData":
        """The same measurements with time tags changed by ``seconds``."""
        return ImuData(self.epochs + np.timedelta64(int(round(seconds * 1e9)), "ns"), self.accel, self.gyro, self.name)

    def summary(self) -> str:
        """Text about the measurements."""
        if not self.n_epochs:
            return "IMU data: empty"
        gap = float(np.diff(self.epochs).astype(np.int64).max()) / 1e9 if self.n_epochs > 1 else 0.0
        return (f"IMU data {self.name}: {self.n_epochs} measurements, {self.rate:.1f} per second, longest gap {gap:.3f} s\n"
                f"  {gtime.format_epoch(self.epochs[0])} .. {gtime.format_epoch(self.epochs[-1])} GPST\n"
                f"  mean specific force {' '.join(f'{v:.3f}' for v in self.accel.mean(axis=0))} m/s^2")

    def __repr__(self) -> str:
        return f"<ImuData {self.name or 'sensor'} {self.n_epochs} epochs {self.rate:.0f} Hz>"


def _column(text: str) -> str:
    """Meaning of a column from its title; ``-`` if it is not known."""
    t = re.sub(r"\(.*?\)|\[.*?\]", "", text).strip().lower().replace("_", " ")
    if t in _VALUES or t in _TIMES:
        return t
    words = t.split()
    last = {"x": "x", "y": "y", "z": "z", "1": "x", "2": "y", "3": "z"}.get(t[-1:], "")
    if last and re.match(r"acc", t):
        return "a" + last
    if last and re.match(r"(gyro?|ang|rate|omega)", t):
        return "g" + last
    if "week" in words:
        return "week"
    if t in ("wholesec", "tow", "gps tow", "sow", "gps seconds of week", "gpst"):
        return "tow"
    return "fraction" if t == "fracsec" else "-"


def _unit(title: str, units: dict) -> Optional[str]:
    m = re.search(r"[(\[](.*?)[)\]]", title)
    text = re.sub(r"[\^*²\s]", lambda c: "2" if c[0] == "²" else "", m[1]).lower() if m else ""
    return text if text in units else None


def names_imu_columns(lines: Sequence[str]) -> bool:
    """Whether the header of a table names the six columns of an IMU."""
    for line in lines:
        cols = [_column(c) for c in re.split(r"[,;\t]|\s{2,}", line.lstrip("#% "))]
        if all(cols.count(c) == 1 for c in _VALUES):
            return True
    return False


def read_imu(
    path,
    columns: Union[None, str, Sequence[str]] = None,
    axes: Union[str, np.ndarray] = "x y z",
    accel_unit: Optional[str] = None,
    gyro_unit: Optional[str] = None,
    time_system: str = "GPS",
    week: Optional[int] = None,
    start=None,
    name: str = "",
) -> ImuData:
    """Read a table of IMU measurements (text, separated by commas or blanks).

    Parameters
    ----------
    path : file, also compressed
    columns : meaning of the columns: ``ax ay az`` (specific force),
        ``gx gy gz`` (angular rate), ``-`` (not used), and the time as ``week tow``
        (``tow``: seconds of the GPS week, with ``week`` as argument if there is no column), ``fraction``
        (seconds to be added), ``epoch`` (ISO 8601), ``date time``, or ``seconds`` after ``start``.
        Default: taken from the last line of the header
    axes : sensor axes that point forward, right, down (:func:`axes_matrix`)
    accel_unit : ``m/s2`` (default), ``g`` or ``mg``
    gyro_unit : ``rad/s`` (default), ``deg/s`` or ``deg/h``
    time_system : ``GPS`` or ``UTC``
    """
    lines = read_text(path).splitlines()
    head = 0
    while head < len(lines) and (not lines[head].strip() or not re.match(r"\s*[-+]?[\d.]", lines[head])):
        head += 1
    if head == len(lines):
        raise FormatError(f"{path}: no measurements found")
    sep = "," if "," in lines[head] else (";" if ";" in lines[head] else None)
    title = [t.strip() for t in lines[head - 1].lstrip("#% ").split(sep)] if head else []
    if columns is None:
        cols = [_column(t) for t in title]
        if any(cols.count(c) != 1 for c in _VALUES):
            raise FormatError(f"{path}: the header does not name the columns; give them with columns='week tow ax ay az gx gy gz'")
        by_name = dict(zip(cols, title))
        accel_unit, gyro_unit = accel_unit or _unit(by_name["ax"], _ACCEL_UNITS), gyro_unit or _unit(by_name["gx"], _GYRO_UNITS)
    else:
        cols = columns.replace(",", " ").split() if isinstance(columns, str) else [str(c) for c in columns]
        unknown = [c for c in cols if c not in (*_VALUES, *_TIMES, "-")]
        if unknown or any(cols.count(c) != 1 for c in _VALUES):
            raise ValueError(f"columns {columns!r}: each of ax ay az gx gy gz is needed once" + (f"; unknown: {', '.join(unknown)}" if unknown else ""))
    fa, fg = accel_unit or "m/s2", gyro_unit or "rad/s"
    if fa not in _ACCEL_UNITS or fg not in _GYRO_UNITS:
        raise ValueError(f"unknown unit {fa!r} or {fg!r}; available: {', '.join((*_ACCEL_UNITS, *_GYRO_UNITS))}")
    text = [i for i, c in enumerate(cols) if c in ("epoch", "date", "time")]
    numbers = [i for i, c in enumerate(cols) if c not in ("epoch", "date", "time", "-")]
    body = "\n".join(line for line in lines[head:] if line.strip() and line.lstrip()[0] not in "#%")
    table = np.loadtxt(_io.StringIO(body), delimiter=sep, usecols=numbers, ndmin=2)
    value = {cols[i]: table[:, k] for k, i in enumerate(numbers)}
    if text:
        words = np.loadtxt(_io.StringIO(body), delimiter=sep, usecols=text, dtype=str, ndmin=2)
        parts = {cols[i]: words[:, k] for k, i in enumerate(text)}
        stamp = parts["epoch"] if "epoch" in parts else np.char.add(np.char.add(np.char.replace(parts["date"], "/", "-"), "T"), parts["time"])
        epochs = np.char.rstrip(np.char.replace(np.char.strip(stamp), " ", "T"), "Z").astype("datetime64[ns]")
    elif "tow" in value:
        weeks = value["week"] if "week" in value else week
        if weeks is None:
            raise ValueError(f"{path}: the GPS week is not in the file; give it with week=")
        # whole weeks and seconds separately: nanoseconds of the fraction would be lost in one number
        whole = np.floor(value["tow"])
        rest = value["tow"] - whole + value.get("fraction", 0.0)
        epochs = (gtime.GPS_EPOCH + (np.asarray(weeks, dtype=np.int64) * 604800 + whole.astype(np.int64)).astype("timedelta64[s]")
                  + np.rint(rest * 1e9).astype(np.int64).astype("timedelta64[ns]"))
    elif "seconds" in value:
        if start is None:
            raise ValueError(f"{path}: the times are seconds after an unknown beginning; give it with start=")
        epochs = np.datetime64(start, "ns") + np.rint(value["seconds"] * 1e9).astype(np.int64).astype("timedelta64[ns]")
    else:
        raise FormatError(f"{path}: no column with the time")
    if time_system.upper() not in ("GPS", "GPST", "UTC"):
        raise ValueError(f"unknown time system {time_system!r}; available: GPS, UTC")
    if time_system.upper() == "UTC":
        epochs = gtime.utc_to_gpst(epochs)
    accel = np.column_stack([value[c] for c in _VALUES[:3]]) * _ACCEL_UNITS[fa]
    gyro = np.column_stack([value[c] for c in _VALUES[3:]]) * _GYRO_UNITS[fg]
    return ImuData(epochs, accel, gyro, name or Path(str(path)).name, axes)


def write_imu(imu: ImuData, path) -> None:
    """Write IMU measurements as a table that :func:`read_imu` understands without further arguments."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("epoch,ax (m/s2),ay (m/s2),az (m/s2),gx (rad/s),gy (rad/s),gz (rad/s)\n")
        stamp = np.datetime_as_string(imu.epochs, unit="ns")
        for s, a, g in zip(stamp, imu.accel, imu.gyro):
            fh.write(s + "".join(f",{v:.6f}" for v in a) + "".join(f",{v:.9f}" for v in g) + "\n")
