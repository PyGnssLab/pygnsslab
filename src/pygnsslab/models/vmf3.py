"""Vienna Mapping Functions 3 (VMF3) and the GRAD horizontal gradients.

VMF3 (Landskron & Böhm 2018) is the successor of VMF1.  Its hydrostatic and
wet mapping functions have the continued-fraction form of Marini (1972)

.. math::

    m(e) = \\frac{1 + \\frac{a}{1 + \\frac{b}{1 + c}}}
                {\\sin e + \\frac{a}{\\sin e + \\frac{b}{\\sin e + c}}}

where the ``a`` coefficients are determined every six hours (00, 06, 12,
18 UT) by ray-tracing through the ECMWF numerical weather model at 3°
elevation and eight azimuths, and the ``b`` and ``c`` coefficients come from
an empirical spherical-harmonic model (degree and order 12, mean value plus
annual and semi-annual terms; :mod:`._vmf3_coefficients`).  The GRAD model
(Landskron & Böhm 2018b) provides hydrostatic and wet linear horizontal
gradients from the same ray-tracing, meant for the gradient formula of Chen
& Herring (1997) with ``C = 0.0031`` (hydrostatic) and ``C = 0.0007`` (wet).

The VMF Data Server of TU Wien (https://vmf.geo.tuwien.ac.at) publishes

* **grid-wise** files ``VMF3_YYYYMMDD.Hhh`` (``lat lon ah aw zhd zwd``) and
  ``V3GR_YYYYMMDD.Hhh`` (the same plus ``Gn_h Ge_h Gn_w Ge_w`` in mm) on a
  1°x1° or 5°x5° grid; the zenith delays refer to the ellipsoidal height of
  the grid points (``orography_ell_1x1`` / ``orography_ell_5x5``) and the
  ``a`` coefficients to zero height;
* **site-wise** daily files ``YYYYDDD.vmf3_g`` / ``YYYYDDD.v3gr_g`` for the
  GNSS stations of ``gnss.ell`` (``name mjd ah aw zhd zwd p T e`` and for
  V3GR the four gradients), valid at the station height.

This module reads both, interpolates them in time (linearly between the
six-hourly epochs) and space (bilinearly between the four surrounding grid
points, after reducing each one to the station height as in Kouba 2008),
and evaluates the mapping functions.  The algorithms follow the reference
implementations ``vmf3.m``, ``vmf3_ht.m``, ``vmf3_grid.m`` and
``grad_grid.m`` of TU Wien.

References
----------
Landskron D, Böhm J (2018) VMF3/GPT3: refined discrete and empirical
troposphere mapping functions. J Geod 92:349-360, doi:10.1007/s00190-017-1066-2

Landskron D, Böhm J (2018b) Refined discrete and empirical horizontal
gradients in VLBI analysis. J Geod 92:1387-1399, doi:10.1007/s00190-018-1127-1

Kouba J (2008) Implementation and testing of the gridded Vienna Mapping
Function 1 (VMF1). J Geod 82:193-205, doi:10.1007/s00190-007-0170-0

Chen G, Herring TA (1997) Effects of atmospheric azimuthal asymmetry on the
analysis of space geodetic data. J Geophys Res 102(B9):20489-20502
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, Iterable, Optional, Sequence, Tuple, Union

import numpy as np

from .. import gtime
from ..io.common import FormatError, PathLike, read_lines
from . import _vmf3_coefficients as _coef
from . import troposphere as _tropo

#: Chen & Herring constant of the hydrostatic gradients (GRAD, GPT3)
GRADIENT_C_HYDROSTATIC = 0.0031
#: Chen & Herring constant of the wet gradients (GRAD, GPT3)
GRADIENT_C_WET = 0.0007

_NMAX = 12
# (2: anm/bnm, 4: bh/bw/ch/cw, 91 terms, 5: A0 A1 B1 A2 B2)
_COEF = np.array([
    [_coef.ANM_BH, _coef.ANM_BW, _coef.ANM_CH, _coef.ANM_CW],
    [_coef.BNM_BH, _coef.BNM_BW, _coef.BNM_CH, _coef.BNM_CW],
])
_MJD0 = np.datetime64("1858-11-17T00:00:00", "ns")


# ---------------------------------------------------------------------------
# mapping functions
# ---------------------------------------------------------------------------


def _legendre_vw(lat: float, lon: float) -> Tuple[np.ndarray, np.ndarray]:
    """Unnormalised spherical harmonics V (cosine) and W (sine) up to
    degree and order 12, recursions as in ``vmf3.m``."""
    pd = np.pi / 2.0 - lat
    x, y, z = np.sin(pd) * np.cos(lon), np.sin(pd) * np.sin(lon), np.cos(pd)
    n1 = _NMAX + 1
    v = np.zeros((n1 + 1, n1 + 1))
    w = np.zeros((n1 + 1, n1 + 1))
    v[0, 0] = 1.0
    v[1, 0] = z
    for n in range(2, n1):
        v[n, 0] = ((2 * n - 1) * z * v[n - 1, 0] - (n - 1) * v[n - 2, 0]) / n
    for m in range(1, n1):
        v[m, m] = (2 * m - 1) * (x * v[m - 1, m - 1] - y * w[m - 1, m - 1])
        w[m, m] = (2 * m - 1) * (x * w[m - 1, m - 1] + y * v[m - 1, m - 1])
        if m < _NMAX:
            v[m + 1, m] = (2 * m + 1) * z * v[m, m]
            w[m + 1, m] = (2 * m + 1) * z * w[m, m]
        for n in range(m + 2, n1):
            v[n, m] = ((2 * n - 1) * z * v[n - 1, m] - (n + m - 1) * v[n - 2, m]) / (n - m)
            w[n, m] = ((2 * n - 1) * z * w[n - 1, m] - (n + m - 1) * w[n - 2, m]) / (n - m)
    return v, w


@lru_cache(maxsize=4096)
def _bc_terms(lat: float, lon: float) -> np.ndarray:
    """Seasonal terms (A0, A1, B1, A2, B2) of bh, bw, ch, cw at a location;
    shape (4, 5)."""
    v, w = _legendre_vw(lat, lon)
    vv, ww = [], []
    for n in range(_NMAX + 1):
        for m in range(n + 1):
            vv.append(v[n, m])
            ww.append(w[n, m])
    vv, ww = np.array(vv), np.array(ww)
    return np.einsum("i,kij->kj", vv, _COEF[0]) + np.einsum("i,kij->kj", ww, _COEF[1])


def day_of_year(t) -> float:
    """Day of year (1.0 on 1 January 0h) with the fraction of the day, the
    time argument of the empirical VMF3/GPT3 coefficients."""
    t = gtime.to_datetime64(t)
    year, doy = gtime.year_doy(t)
    return float(doy) + float(gtime.seconds_of_day(t)) / 86400.0


def vmf3_bc(lat: float, lon: float, t) -> Tuple[float, float, float, float]:
    """Empirical ``(bh, bw, ch, cw)`` of VMF3 at a location [rad] and epoch."""
    doy = day_of_year(t)
    ph = doy / 365.25 * 2.0 * np.pi
    season = np.array([1.0, np.cos(ph), np.sin(ph), np.cos(2.0 * ph), np.sin(2.0 * ph)])
    terms = _bc_terms(round(float(lat), 12), round(float(lon), 12))
    bh, bw, ch, cw = terms @ season
    return float(bh), float(bw), float(ch), float(cw)


def _fraction(sin_el, a, b, c):
    return (1.0 + a / (1.0 + b / (1.0 + c))) / (sin_el + a / (sin_el + b / (sin_el + c)))


def height_correction(elevation, h_ell: float):
    """Niell (1996) height correction of the hydrostatic mapping function
    for coefficients that refer to zero height (added to ``mh``)."""
    sin_el = np.sin(np.asarray(elevation, dtype=float))
    return (1.0 / sin_el - _fraction(sin_el, 2.53e-5, 5.49e-3, 1.14e-3)) * h_ell / 1000.0


def vmf3_mapping(elevation, ah: float, aw: float, t, lat: float, lon: float, h_ell: Optional[float] = None):
    """Hydrostatic and wet VMF3 mapping factors.

    Parameters
    ----------
    elevation : elevation angle(s) [rad]
    ah, aw : hydrostatic and wet "a" coefficients
    t : epoch
    lat, lon : location of the "a" coefficients [rad]; the empirical b and c
        coefficients are evaluated there
    h_ell : ellipsoidal height [m] of the receiver if ``ah`` refers to zero
        height (grids, GPT3): the Niell height correction is added then, as
        in ``vmf3_ht.m``.  ``None`` for site-wise coefficients that are valid
        at the station (``vmf3.m``).

    Returns ``(m_hydrostatic, m_wet)``.
    """
    el = np.asarray(elevation, dtype=float)
    sin_el = np.sin(np.maximum(el, np.radians(1.0)))
    bh, bw, ch, cw = vmf3_bc(lat, lon, t)
    mh = _fraction(sin_el, ah, bh, ch)
    mw = _fraction(sin_el, aw, bw, cw)
    if h_ell is not None:
        mh = mh + height_correction(np.maximum(el, np.radians(1.0)), h_ell)
    return mh, mw


def gradient_delay(elevation, azimuth, gn_h: float, ge_h: float, gn_w: float, ge_w: float):
    """Slant delay [m] of hydrostatic and wet linear horizontal gradients
    [m] with the Chen & Herring mapping function (C = 0.0031 / 0.0007)."""
    el = np.maximum(np.asarray(elevation, dtype=float), np.radians(1.0))
    az = np.asarray(azimuth, dtype=float)
    ca, sa = np.cos(az), np.sin(az)
    mgh = _tropo.chen_herring_mapping(el, GRADIENT_C_HYDROSTATIC)
    mgw = _tropo.chen_herring_mapping(el, GRADIENT_C_WET)
    return mgh * (gn_h * ca + ge_h * sa) + mgw * (gn_w * ca + ge_w * sa)


def _zhd_to_height(zhd: float, lat: float, h_from, h_to: float):
    """Move a zenith hydrostatic delay between heights through the pressure
    (Saastamoinen inverted, standard atmosphere lift; Kouba 2008)."""
    p = zhd / 0.0022768 * (1.0 - 0.00266 * np.cos(2.0 * lat) - 0.28e-6 * h_from)
    p = p * (1.0 - 0.0000226 * (h_to - h_from)) ** 5.225
    return 0.0022768 * p / (1.0 - 0.00266 * np.cos(2.0 * lat) - 0.28e-6 * h_to)


def _zwd_to_height(zwd, h_from, h_to: float):
    """Exponential reduction of the zenith wet delay (scale height 2 km)."""
    return zwd * np.exp(-(h_to - h_from) / 2000.0)


# ---------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------


@dataclass
class VMF3GridEpoch:
    """One grid-wise VMF3 / V3GR / GRAD file."""

    epoch: np.datetime64
    data_type: str                 # "VMF3", "V3GR" or "GRAD"
    lat: np.ndarray                # grid latitudes [deg], decreasing
    lon: np.ndarray                # grid longitudes [deg], increasing in [0, 360)
    values: Dict[str, np.ndarray]  # column name -> (nlat, nlon)
    resolution: float
    path: Optional[str] = None

    @property
    def has_gradients(self) -> bool:
        return "Gn_h" in self.values

    @property
    def has_delays(self) -> bool:
        return "ah" in self.values


_GRID_COLUMNS = {
    "VMF3": ("ah", "aw", "zhd", "zwd"),
    "V3GR": ("ah", "aw", "zhd", "zwd", "Gn_h", "Ge_h", "Gn_w", "Ge_w"),
    "GRAD": ("Gn_h", "Ge_h", "Gn_w", "Ge_w"),
}


def _epoch_from_name(path) -> Optional[np.datetime64]:
    m = re.search(r"_(\d{8})\.H(\d{2})", str(path))
    if not m:
        return None
    d = m.group(1)
    return np.datetime64(f"{d[:4]}-{d[4:6]}-{d[6:]}T{m.group(2)}:00:00", "ns")


def read_vmf3_grid(path: PathLike) -> VMF3GridEpoch:
    """Read a grid-wise ``VMF3_*``, ``V3GR_*`` or ``GRAD_*`` file of TU Wien.

    Regional extracts (any rectangular part of the global grid) are accepted
    as well.  The epoch is taken from the ``! Epoch:`` header line or the
    file name.
    """
    epoch = None
    dtype = None
    rows = []
    for line in read_lines(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("!") or s.startswith("%"):
            if "Data_types" in s:
                m = re.search(r"(VMF3|V3GR|GRAD)", s)
                dtype = m.group(1) if m else None
            elif s.lstrip("!% ").startswith("Epoch"):
                p = s.split(":", 1)[1].split()
                if len(p) >= 5:
                    sec = float(p[5]) if len(p) > 5 else 0.0
                    epoch = np.datetime64(
                        f"{int(p[0]):04d}-{int(p[1]):02d}-{int(p[2]):02d}T{int(p[3]):02d}:{int(p[4]):02d}:00", "ns"
                    ) + np.timedelta64(int(round(sec * 1e9)), "ns")
            continue
        rows.append(s.split())
    if not rows:
        raise FormatError(f"no data in VMF3 grid file {path}")
    try:
        table = np.array(rows, dtype=float)
    except ValueError as exc:
        raise FormatError(f"cannot read VMF3 grid file {path}") from exc
    if dtype is None:
        dtype = {6: "VMF3", 10: "V3GR"}.get(table.shape[1])
        name = str(path).rsplit("/", 1)[-1].upper()
        for k in _GRID_COLUMNS:
            if name.startswith(k):
                dtype = k
        if dtype is None:
            raise FormatError(f"unknown VMF3 grid type in {path}")
    cols = _GRID_COLUMNS[dtype]
    if table.shape[1] < 2 + len(cols):
        raise FormatError(f"{path}: {dtype} needs {2 + len(cols)} columns")
    if epoch is None:
        epoch = _epoch_from_name(path)
        if epoch is None:
            raise FormatError(f"no epoch in VMF3 grid file {path}")
    lat_c = table[:, 0]
    lon_c = np.mod(table[:, 1], 360.0)
    lats = np.unique(lat_c)[::-1]
    lons = np.unique(lon_c)
    if lats.size * lons.size != table.shape[0]:
        raise FormatError(f"{path} is not a complete rectangular grid")
    ii = np.searchsorted(-lats, -lat_c)
    jj = np.searchsorted(lons, lon_c)
    res = float(np.min(np.diff(lons))) if lons.size > 1 else float(abs(np.diff(lats)).min())
    values = {}
    for k, name in enumerate(cols):
        a = np.full((lats.size, lons.size), np.nan)
        a[ii, jj] = table[:, 2 + k]
        values[name] = a
    return VMF3GridEpoch(epoch, dtype, lats, lons, values, res, str(path))


@dataclass
class Orography:
    """Ellipsoidal heights of the VMF3 grid points."""

    lat: np.ndarray       # decreasing [deg]
    lon: np.ndarray       # increasing [deg]
    height: np.ndarray    # (nlat, nlon) [m]

    def at(self, lat_deg, lon_deg) -> np.ndarray:
        i = np.searchsorted(-self.lat, -np.asarray(lat_deg) - 1e-6)
        j = np.searchsorted(self.lon, np.mod(np.asarray(lon_deg), 360.0) - 1e-6)
        ok = (i < self.lat.size) & (j < self.lon.size)
        i, j = np.minimum(i, self.lat.size - 1), np.minimum(j, self.lon.size - 1)
        ok &= (np.abs(self.lat[i] - lat_deg) < 1e-4) & (np.abs(self.lon[j] - np.mod(lon_deg, 360.0)) < 1e-4)
        if not np.all(ok):
            raise ValueError("grid point not covered by the orography file")
        return self.height[i, j]


def read_orography(path: PathLike) -> Orography:
    """Read the ellipsoidal heights of the grid points.

    Accepts the TU Wien files ``orography_ell_1x1`` / ``orography_ell_5x5``
    (one height per line, rows from 89.5° (87.5°) north to south and
    eastwards from 0.5° (2.5°) longitude) and the point lists
    ``gridpoint_coord_1x1.txt`` / ``gridpoint_coord_5x5.txt`` (name, latitude,
    longitude, ellipsoidal height, ...) or any ``lat lon h_ell`` table, also
    regional extracts of them.
    """
    rows = [ln.split() for ln in read_lines(path) if ln.strip() and not ln.lstrip().startswith(("%", "!", "#"))]
    if not rows:
        raise FormatError(f"no data in orography file {path}")
    if len(rows[0]) == 1:
        h = np.array([float(r[0]) for r in rows])
        for res in (1.0, 5.0, 2.5, 2.0, 0.5):
            nlat, nlon = int(round(180 / res)), int(round(360 / res))
            if h.size == nlat * nlon:
                lat = 90.0 - res / 2.0 - res * np.arange(nlat)
                lon = res / 2.0 + res * np.arange(nlon)
                return Orography(lat, lon, h.reshape(nlat, nlon))
        raise FormatError(f"{path}: {h.size} heights do not form a global grid")
    if not _is_number(rows[0][0]):
        rows = [r[1:] for r in rows]
    t = np.array([r[:3] for r in rows], dtype=float)
    lats = np.unique(t[:, 0])[::-1]
    lons = np.unique(np.mod(t[:, 1], 360.0))
    hh = np.full((lats.size, lons.size), np.nan)
    hh[np.searchsorted(-lats, -t[:, 0]), np.searchsorted(lons, np.mod(t[:, 1], 360.0))] = t[:, 2]
    return Orography(lats, lons, hh)


def _is_number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def read_station_ell(path: PathLike) -> Dict[str, Tuple[float, float, float]]:
    """Station coordinates of the site-wise products (``gnss.ell``):
    name -> (latitude [deg], longitude [deg], ellipsoidal height [m])."""
    out = {}
    for line in read_lines(path):
        p = line.split()
        if len(p) < 4 or line.lstrip().startswith(("%", "!", "#")):
            continue
        try:
            out[p[0].upper()] = (float(p[1]), float(p[2]), float(p[3]))
        except ValueError:
            continue
    return out


_SITE_COLUMNS = ("mjd", "ah", "aw", "zhd", "zwd", "pressure", "temperature", "e",
                 "Gn_h", "Ge_h", "Gn_w", "Ge_w")


def read_vmf3_sites(path: PathLike, stations: Optional[Iterable[str]] = None) -> Dict[str, np.ndarray]:
    """Read a site-wise ``*.vmf3_g`` or ``*.v3gr_g`` file (daily or yearly).

    Returns station name -> array of rows ``mjd ah aw zhd zwd p T e`` plus,
    for V3GR, ``Gn_h Ge_h Gn_w Ge_w`` [mm]; rows are sorted by time.
    ``stations`` restricts the result to these names (4 characters).
    """
    want = {s[:4].upper() for s in stations} if stations is not None else None
    tmp: Dict[str, list] = {}
    for line in read_lines(path):
        p = line.split()
        if len(p) < 9 or line.lstrip().startswith(("%", "!", "#")):
            continue
        name = p[0].upper()
        if want is not None and name not in want:
            continue
        try:
            tmp.setdefault(name, []).append([float(v) for v in p[1:13]])
        except ValueError as exc:
            raise FormatError(f"cannot read line of {path}: {line!r}") from exc
    out = {}
    for k, v in tmp.items():
        n = min(len(r) for r in v)
        a = np.array([r[:n] for r in v])
        out[k] = a[np.argsort(a[:, 0], kind="stable")]
    return out


# ---------------------------------------------------------------------------
# models
# ---------------------------------------------------------------------------


def _mjd(t) -> float:
    return float(gtime.mjd(t))


def _time_weights(mjds: np.ndarray, mjd: float, what: str) -> Tuple[int, int, float]:
    """Indices of the bracketing epochs and the weight of the second one."""
    eps = 1e-7
    if mjd < mjds[0] - eps or mjd > mjds[-1] + eps:
        a = gtime.to_datetime64(_MJD0 + np.timedelta64(int(round(mjds[0] * 86400e9)), "ns"))
        b = gtime.to_datetime64(_MJD0 + np.timedelta64(int(round(mjds[-1] * 86400e9)), "ns"))
        t = _MJD0 + np.timedelta64(int(round(mjd * 86400e9)), "ns")
        raise ValueError(f"{what}: epoch {t} outside the loaded data {a} .. {b}; load the files before and after")
    k = int(np.searchsorted(mjds, mjd - eps))
    if k < mjds.size and abs(mjds[k] - mjd) <= eps:
        return k, k, 0.0
    k0, k1 = k - 1, k
    return k0, k1, (mjd - mjds[k0]) / (mjds[k1] - mjds[k0])


class VMF3Grid:
    """Grid-wise VMF3 (optionally with GRAD gradients) for any location.

    Parameters
    ----------
    epochs : grid files read with :func:`read_vmf3_grid`, of type ``VMF3``
        or ``V3GR``, covering the processing interval (the six-hourly files
        before the first and after the last epoch)
    orography : ellipsoidal heights of the grid points (:func:`read_orography`)
    gradients : optional ``GRAD`` files (only needed with ``VMF3`` files;
        ``V3GR`` files contain the gradients already)
    apply_gradients : add the a priori slant delay of the gradients

    The evaluation follows ``vmf3_grid.m`` / ``grad_grid.m`` of TU Wien:
    linear interpolation in time at the four surrounding grid points,
    reduction of the zenith delays from the grid height to the receiver
    height (hydrostatic through the pressure, Kouba 2008; wet with a scale
    height of 2 km), mapping factors at each grid point (empirical b, c at
    the grid point, Niell height correction for the receiver height), and
    finally bilinear interpolation of zenith delays, mapping factors and
    gradients to the receiver.
    """

    zwd_is_informative = True

    def __init__(
        self,
        epochs: Sequence[VMF3GridEpoch],
        orography: Orography,
        gradients: Optional[Sequence[VMF3GridEpoch]] = None,
        apply_gradients: bool = True,
    ):
        ep = sorted((e for e in epochs if e.has_delays), key=lambda e: e.epoch)
        if not ep:
            raise ValueError("no VMF3 or V3GR grid epochs given")
        self.epochs = ep
        self.mjd = np.array([_mjd(e.epoch) for e in ep])
        if np.any(np.diff(self.mjd) <= 0):
            raise ValueError("duplicate VMF3 grid epochs")
        g0 = ep[0]
        for e in ep[1:]:
            if e.lat.shape != g0.lat.shape or e.lon.shape != g0.lon.shape or not (
                np.allclose(e.lat, g0.lat) and np.allclose(e.lon, g0.lon)
            ):
                raise ValueError("VMF3 grid epochs with different grids")
        self.lat, self.lon, self.resolution = g0.lat, g0.lon, g0.resolution
        self.global_lon = abs(self.lon.size * self.resolution - 360.0) < 1e-6
        self.orography = orography.at(self.lat[:, None], self.lon[None, :])
        self._stack = {k: np.stack([e.values[k] for e in ep]) for k in ("ah", "aw", "zhd", "zwd")}
        grads = None
        if all(e.has_gradients for e in ep):
            grads = ep
            self._gmjd = self.mjd
        elif gradients:
            grads = sorted(gradients, key=lambda e: e.epoch)
            self._gmjd = np.array([_mjd(e.epoch) for e in grads])
        self._gstack = None
        if grads is not None:
            self._gstack = {k: np.stack([e.values[k] for e in grads]) / 1000.0 for k in ("Gn_h", "Ge_h", "Gn_w", "Ge_w")}
        self.apply_gradients = apply_gradients and self._gstack is not None
        kind = "V3GR" if all(e.data_type == "V3GR" for e in ep) else "VMF3"
        self.name = f"VMF3 grid {self.resolution:g}x{self.resolution:g}" + (" + GRAD gradients" if self.apply_gradients else "")
        self.kind = kind

    @classmethod
    def read(
        cls,
        paths: Sequence[PathLike],
        orography: Union[PathLike, Orography],
        gradient_paths: Optional[Sequence[PathLike]] = None,
        apply_gradients: bool = True,
    ) -> "VMF3Grid":
        """Read grid files (``VMF3_*``/``V3GR_*``; ``GRAD_*`` files in
        ``paths`` are recognised and used as gradients) and the orography."""
        eps, grads = [], []
        for p in paths:
            g = read_vmf3_grid(p)
            (eps if g.has_delays else grads).append(g)
        for p in gradient_paths or ():
            grads.append(read_vmf3_grid(p))
        oro = orography if isinstance(orography, Orography) else read_orography(orography)
        return cls(eps, oro, grads or None, apply_gradients)

    @property
    def start(self) -> np.datetime64:
        return self.epochs[0].epoch

    @property
    def end(self) -> np.datetime64:
        return self.epochs[-1].epoch

    def _nodes(self, lat_deg: float, lon_deg: float):
        """Indices of the four surrounding grid points (as ``vmf3_grid.m``)
        and the bilinear weights."""
        lat_deg = round(lat_deg, 10)
        lon_deg = round(lon_deg % 360.0, 10)
        dl = lat_deg - self.lat
        i0 = int(np.argmin(np.abs(dl)))
        i1 = i0 - int(np.sign(dl[i0]))
        i1 = min(max(i1, 0), self.lat.size - 1)
        dlon = lon_deg - self.lon
        if self.global_lon:
            dlon = (dlon + 180.0) % 360.0 - 180.0
        j0 = int(np.argmin(np.abs(dlon)))
        j1 = j0 + int(np.sign(dlon[j0]))
        if self.global_lon:
            j1 %= self.lon.size
        elif j1 < 0 or j1 >= self.lon.size:
            if abs(dlon[j0]) > 1e-9:
                raise ValueError(f"longitude {lon_deg:.4f} deg outside the regional VMF3 grid")
            j1 = j0
        if not self.global_lon and abs(dlon[j0]) > self.resolution:
            raise ValueError(f"longitude {lon_deg:.4f} deg outside the regional VMF3 grid")
        if abs(dl[i0]) > self.resolution and not (abs(lat_deg) > 90.0 - self.resolution):
            raise ValueError(f"latitude {lat_deg:.4f} deg outside the regional VMF3 grid")
        # weights (linear in degrees between the node coordinates)
        if i1 == i0:
            wlat = 0.0
        else:
            wlat = (lat_deg - self.lat[i0]) / (self.lat[i1] - self.lat[i0])
        if j1 == j0:
            wlon = 0.0
        else:
            dj = (self.lon[j1] - self.lon[j0] + 180.0) % 360.0 - 180.0
            wlon = ((lon_deg - self.lon[j0] + 180.0) % 360.0 - 180.0) / dj
        ii = (i0, i0, i1, i1)
        jj = (j0, j1, j0, j1)
        w = np.array([(1 - wlat) * (1 - wlon), (1 - wlat) * wlon, wlat * (1 - wlon), wlat * wlon])
        return ii, jj, w

    def zenith(self, t, lat: float, lon: float, h_ell: float):
        """Zenith delays at the receiver and the per-node quantities.

        Returns ``(zhd, zwd, nodes)`` where ``nodes`` holds the indices,
        weights and time-interpolated ``ah``/``aw`` of the four grid points.
        """
        mjd = _mjd(t)
        k0, k1, wt = _time_weights(self.mjd, mjd, "VMF3 grid")
        ii, jj, w = self._nodes(np.degrees(lat), np.degrees(lon))
        ii, jj = np.array(ii), np.array(jj)
        v = {k: (1 - wt) * s[k0, ii, jj] + wt * s[k1, ii, jj] for k, s in self._stack.items()}
        if np.any(~np.isfinite(v["zhd"])):
            raise ValueError("missing values in the VMF3 grid at this location")
        ho = self.orography[ii, jj]
        zhd_n = _zhd_to_height(v["zhd"], lat, ho, h_ell)
        zwd_n = _zwd_to_height(v["zwd"], ho, h_ell)
        return float(w @ zhd_n), float(w @ zwd_n), (ii, jj, w, v["ah"], v["aw"])

    def gradients(self, t, lat: float, lon: float) -> Optional[Tuple[float, float, float, float]]:
        """Interpolated ``(Gn_h, Ge_h, Gn_w, Ge_w)`` [m] or ``None``."""
        if self._gstack is None:
            return None
        k0, k1, wt = _time_weights(self._gmjd, _mjd(t), "GRAD grid")
        ii, jj, w = self._nodes(np.degrees(lat), np.degrees(lon))
        ii, jj = np.array(ii), np.array(jj)
        return tuple(float(w @ ((1 - wt) * s[k0, ii, jj] + wt * s[k1, ii, jj])) for s in self._gstack.values())

    def delay(self, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> "_tropo.TroposphereDelay":
        """A priori troposphere (common interface, see
        :func:`pygnsslab.models.troposphere.model_delay`)."""
        zhd, zwd, (ii, jj, w, ah, aw) = self.zenith(t, lat, lon, h_ell)
        el = np.asarray(elevation, dtype=float)
        mh = np.zeros(el.shape)
        mw = np.zeros(el.shape)
        done = {}
        for k in range(4):
            if w[k] == 0.0 and k > 0:
                continue
            key = (ii[k], jj[k])
            if key in done and done[key][2] == ah[k]:
                m1, m2 = done[key][:2]
            else:
                m1, m2 = vmf3_mapping(el, ah[k], aw[k], t, np.radians(self.lat[ii[k]]), np.radians(self.lon[jj[k]]), h_ell)
                done[key] = (m1, m2, ah[k])
            mh = mh + w[k] * m1
            mw = mw + w[k] * m2
        grad = 0.0
        if self.apply_gradients and azimuth is not None:
            g = self.gradients(t, lat, lon)
            grad = gradient_delay(el, azimuth, *g)
        return _tropo.TroposphereDelay(zhd, zwd, mh, mw, grad)

    def __repr__(self) -> str:
        return f"<VMF3Grid {self.kind} {self.resolution:g} deg, {len(self.epochs)} epochs {self.start} .. {self.end}>"


class VMF3Sites:
    """Site-wise VMF3 (``*.vmf3_g``) or VMF3 + GRAD (``*.v3gr_g``) values.

    A receiver is matched with the nearest station of the coordinate list
    (``gnss.ell``) within ``max_distance``; its values are interpolated
    linearly in time and, if the receiver height differs from the station
    height, the zenith delays are moved to the receiver height.  Receivers
    without a station nearby (e.g. a rover of a kinematic survey) use
    ``fallback`` (typically a :class:`VMF3Grid`); without a fallback an
    error is raised.

    Parameters
    ----------
    records : station -> rows as returned by :func:`read_vmf3_sites`
    coordinates : station -> (lat [deg], lon [deg], h_ell [m]) from
        :func:`read_station_ell`
    fallback : model for receivers far from every station
    max_distance : horizontal distance [m] up to which a station is used
    apply_gradients : add the a priori slant delay of the gradients (V3GR)
    """

    zwd_is_informative = True

    def __init__(
        self,
        records: Dict[str, np.ndarray],
        coordinates: Dict[str, Tuple[float, float, float]],
        fallback=None,
        max_distance: float = 2000.0,
        apply_gradients: bool = True,
    ):
        self.records = {k: v for k, v in records.items() if k in coordinates}
        if not self.records:
            raise ValueError("no site-wise VMF3 record with known coordinates")
        self.coordinates = {k: coordinates[k] for k in self.records}
        self.fallback = fallback
        self.max_distance = float(max_distance)
        self.has_gradients = all(v.shape[1] >= 12 for v in self.records.values())
        self.apply_gradients = apply_gradients and self.has_gradients
        names = list(self.coordinates)
        c = np.radians(np.array([self.coordinates[n][:2] for n in names]))
        self._names = names
        self._xyz = np.stack([np.cos(c[:, 0]) * np.cos(c[:, 1]), np.cos(c[:, 0]) * np.sin(c[:, 1]), np.sin(c[:, 0])], axis=1)
        self.used: Dict[str, int] = {}
        self.name = "VMF3 site-wise" + (" + GRAD gradients" if self.apply_gradients else "")
        if fallback is not None:
            self.name += f" (fallback: {_tropo.model_name(fallback)})"
        self._match_cache: Dict[tuple, Optional[str]] = {}

    @classmethod
    def read(
        cls,
        paths: Union[PathLike, Sequence[PathLike]],
        coordinates: Union[PathLike, Dict[str, Tuple[float, float, float]]],
        stations: Optional[Iterable[str]] = None,
        fallback=None,
        max_distance: float = 2000.0,
        apply_gradients: bool = True,
    ) -> "VMF3Sites":
        """Read one or more daily/yearly site-wise files and ``gnss.ell``."""
        if isinstance(paths, (str, bytes)) or not isinstance(paths, Sequence):
            paths = [paths]
        rec: Dict[str, list] = {}
        for p in paths:
            for k, v in read_vmf3_sites(p, stations).items():
                rec.setdefault(k, []).append(v)
        records = {}
        for k, parts in rec.items():
            n = min(a.shape[1] for a in parts)
            a = np.vstack([x[:, :n] for x in parts])
            a = a[np.argsort(a[:, 0], kind="stable")]
            keep = np.concatenate([[True], np.diff(a[:, 0]) > 1e-7])
            records[k] = a[keep]
        coords = coordinates if isinstance(coordinates, dict) else read_station_ell(coordinates)
        return cls(records, coords, fallback, max_distance, apply_gradients)

    def station_for(self, lat: float, lon: float) -> Optional[str]:
        """Name of the station within ``max_distance`` of a location [rad]."""
        key = (round(lat, 7), round(lon, 7))
        if key in self._match_cache:
            return self._match_cache[key]
        u = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
        d = np.linalg.norm(self._xyz - u, axis=1) * 6371000.0
        k = int(np.argmin(d))
        out = self._names[k] if d[k] <= self.max_distance else None
        if len(self._match_cache) > 10000:
            self._match_cache.clear()
        self._match_cache[key] = out
        return out

    def values(self, station: str, t) -> np.ndarray:
        """Row of a station interpolated to an epoch (``mjd ah aw zhd zwd
        p T e [Gn_h Ge_h Gn_w Ge_w]``, gradients in mm)."""
        a = self.records[station]
        k0, k1, wt = _time_weights(a[:, 0], _mjd(t), f"VMF3 site-wise {station}")
        return (1 - wt) * a[k0] + wt * a[k1]

    def delay(self, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> "_tropo.TroposphereDelay":
        """A priori troposphere (common interface, see
        :func:`pygnsslab.models.troposphere.model_delay`)."""
        st = self.station_for(lat, lon)
        if st is None:
            if self.fallback is None:
                raise ValueError(
                    f"no site-wise VMF3 station within {self.max_distance:.0f} m of "
                    f"{np.degrees(lat):.4f} {np.degrees(lon):.4f} and no fallback model"
                )
            self.used["fallback"] = self.used.get("fallback", 0) + 1
            return self.fallback.delay(t, lat, lon, h_ell, elevation, azimuth)
        self.used[st] = self.used.get(st, 0) + 1
        v = self.values(st, t)
        lat_s, lon_s, h_s = self.coordinates[st]
        zhd = float(_zhd_to_height(v[3], lat, h_s, h_ell))
        zwd = float(_zwd_to_height(v[4], h_s, h_ell))
        mh, mw = vmf3_mapping(elevation, v[1], v[2], t, np.radians(lat_s), np.radians(lon_s), None)
        grad = 0.0
        if self.apply_gradients and azimuth is not None:
            grad = gradient_delay(elevation, azimuth, *(v[8:12] / 1000.0))
        return _tropo.TroposphereDelay(zhd, zwd, mh, mw, grad)

    def __repr__(self) -> str:
        return f"<VMF3Sites {len(self.records)} stations>"
