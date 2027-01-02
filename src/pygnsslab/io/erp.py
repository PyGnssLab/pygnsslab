"""Earth rotation parameters: IGS ERP files, IERS finals / C04 series and
the IERS leap second list.

References
----------
* IGS Mail 1943, https://files.igs.org/pub/data/format/erp.txt

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import List, Optional, Sequence

import numpy as np

from .. import gtime
from ..constants import AS2RAD
from .common import FormatError, PathLike, file_errors, names_its_file, read_lines


class ERP:
    """Earth rotation parameter series.

    Attributes
    ----------
    All are arrays over the tabulated epochs.

    mjd : epochs [MJD, UTC]
    xp, yp : pole coordinates [rad]
    ut1_utc : UT1 - UTC [s]
    lod : excess length of day [s/day]
    xp_rate, yp_rate : pole rates [rad/day]
    """

    def __init__(self, mjd, xp, yp, ut1_utc, lod=None, xp_rate=None, yp_rate=None, path=None):
        order = np.argsort(mjd)
        mjd = np.asarray(mjd, dtype=float)[order]
        _, first = np.unique(mjd, return_index=True)
        sel = order[first]
        zero = np.zeros(sel.size)
        self.mjd = np.asarray(mjd)[first]
        self.xp = np.asarray(xp, dtype=float)[sel]
        self.yp = np.asarray(yp, dtype=float)[sel]
        self.ut1_utc = np.asarray(ut1_utc, dtype=float)[sel]
        self.lod = np.asarray(lod, dtype=float)[sel] if lod is not None else zero
        self.xp_rate = np.asarray(xp_rate, dtype=float)[sel] if xp_rate is not None else zero
        self.yp_rate = np.asarray(yp_rate, dtype=float)[sel] if yp_rate is not None else zero
        self.path = path

    def __len__(self) -> int:
        return int(self.mjd.size)

    def at(self, t_gpst):
        """Interpolate to an epoch (GPST): returns ``(xp, yp, ut1_utc, lod)``.

        Linear interpolation between tabulated values; outside the table the
        nearest value is extrapolated with the tabulated rates.  UT1-UTC is
        interpolated after removing leap second steps.
        """
        utc = gtime.gpst_to_utc(t_gpst)
        m = float(gtime.mjd(utc))
        n = self.mjd.size
        if n == 0:
            return 0.0, 0.0, 0.0, 0.0
        if n == 1:
            d = m - self.mjd[0]
            return (
                float(self.xp[0] + self.xp_rate[0] * d),
                float(self.yp[0] + self.yp_rate[0] * d),
                float(self.ut1_utc[0] - self.lod[0] * d),
                float(self.lod[0]),
            )
        k = int(np.clip(np.searchsorted(self.mjd, m) - 1, 0, n - 2))
        w = (m - self.mjd[k]) / (self.mjd[k + 1] - self.mjd[k])
        u0, u1 = self.ut1_utc[k], self.ut1_utc[k + 1]
        if abs(u1 - u0) > 0.5:  # leap second between the nodes
            u1 -= round(u1 - u0)
        return (
            float(self.xp[k] * (1 - w) + self.xp[k + 1] * w),
            float(self.yp[k] * (1 - w) + self.yp[k + 1] * w),
            float(u0 * (1 - w) + u1 * w),
            float(self.lod[k] * (1 - w) + self.lod[k + 1] * w),
        )

    def merge(self, other: "ERP") -> "ERP":
        return ERP(
            np.concatenate([self.mjd, other.mjd]),
            np.concatenate([self.xp, other.xp]),
            np.concatenate([self.yp, other.yp]),
            np.concatenate([self.ut1_utc, other.ut1_utc]),
            np.concatenate([self.lod, other.lod]),
            np.concatenate([self.xp_rate, other.xp_rate]),
            np.concatenate([self.yp_rate, other.yp_rate]),
            self.path,
        )

    def __repr__(self) -> str:
        if not len(self):
            return "<ERP empty>"
        return f"<ERP {len(self)} epochs, MJD {self.mjd[0]:.2f} .. {self.mjd[-1]:.2f}>"


def parse_igs_erp(lines: Sequence[str], path=None) -> ERP:
    """IGS ERP format (version 2), also used by the analysis centres."""
    rows: List[List[float]] = []
    for line in lines:
        p = line.split()
        if len(p) < 5:
            continue
        try:
            mjd = float(p[0])
        except ValueError:
            continue
        if not 30000.0 < mjd < 100000.0:
            continue
        try:
            vals = [float(x) for x in p[:16]]
        except ValueError:
            continue
        vals += [0.0] * (16 - len(vals))
        rows.append(vals)
    if not rows:
        raise FormatError("no ERP records found")
    a = np.array(rows)
    return ERP(
        a[:, 0],
        a[:, 1] * 1e-6 * AS2RAD,
        a[:, 2] * 1e-6 * AS2RAD,
        a[:, 3] * 1e-7,
        a[:, 4] * 1e-7,
        a[:, 12] * 1e-6 * AS2RAD,
        a[:, 13] * 1e-6 * AS2RAD,
        path,
    )


def parse_iers_finals(lines: Sequence[str], path=None) -> ERP:
    """IERS ``finals.all`` / ``finals.data`` (IAU 1980 or 2000A) fixed format."""
    mjd, xp, yp, ut, lod = [], [], [], [], []
    for line in lines:
        if len(line) < 68:
            continue
        try:
            m = float(line[7:15])
            x = float(line[18:27])
            y = float(line[37:46])
            u = float(line[58:68])
        except ValueError:
            continue
        try:
            d = float(line[79:86]) * 1e-3
        except ValueError:
            d = 0.0
        mjd.append(m)
        xp.append(x * AS2RAD)
        yp.append(y * AS2RAD)
        ut.append(u)
        lod.append(d)
    if not mjd:
        raise FormatError("no IERS finals records found")
    return ERP(mjd, xp, yp, ut, lod, path=path)


def parse_iers_c04(lines: Sequence[str], path=None) -> ERP:
    """IERS EOP C04 series (both the 14 C04 and the 20 C04 column layouts)."""
    mjd, xp, yp, ut, lod = [], [], [], [], []
    for line in lines:
        p = line.split()
        if len(p) < 8 or not p[0].isdigit():
            continue
        try:
            if len(p) >= 16 and "." in p[4]:  # 20 C04: y m d h MJD x y ut1 dX dY xrt yrt LOD ...
                m, x, y, u = float(p[4]), float(p[5]), float(p[6]), float(p[7])
                d = float(p[12])
            else:  # 14 C04: y m d MJD x y ut1 LOD ...
                m, x, y, u, d = float(p[3]), float(p[4]), float(p[5]), float(p[6]), float(p[7])
        except ValueError:
            continue
        mjd.append(m)
        xp.append(x * AS2RAD)
        yp.append(y * AS2RAD)
        ut.append(u)
        lod.append(d)
    if not mjd:
        raise FormatError("no C04 records found")
    return ERP(mjd, xp, yp, ut, lod, path=path)


def read_erp(*paths: PathLike) -> ERP:
    """Read Earth rotation parameters; the format is detected automatically
    (IGS ERP, IERS finals or IERS C04).  Several files are merged."""
    out: Optional[ERP] = None
    for p in paths:
        with file_errors(p):
            lines = read_lines(p)
            head = "\n".join(lines[:40]).lower()
            if "version 2" in head or "mjd" in head and "xpole" in head:
                e = parse_igs_erp(lines, str(p))
            elif "c04" in head or "eop (iers)" in head:
                e = parse_iers_c04(lines, str(p))
            else:
                try:
                    e = parse_igs_erp(lines, str(p))
                except FormatError:
                    try:
                        e = parse_iers_finals(lines, str(p))
                    except FormatError:
                        e = parse_iers_c04(lines, str(p))
        out = e if out is None else out.merge(e)
    if out is None:
        raise ValueError("no file given")
    return out


@names_its_file
def read_leap_seconds(path: PathLike):
    """Read an IERS ``Leap_Second.dat`` file.

    Returns a list of ``(utc_date, tai_minus_utc)`` pairs suitable for
    :func:`pygnsslab.gtime.set_leap_seconds`.
    """
    out = []
    for line in read_lines(path):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 5:
            continue
        try:
            day, month, year, val = int(p[1]), int(p[2]), int(p[3]), int(p[4])
        except ValueError:
            continue
        out.append((f"{year:04d}-{month:02d}-{day:02d}", val))
    if not out:
        raise FormatError("no leap second records found")
    return out
