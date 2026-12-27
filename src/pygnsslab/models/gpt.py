"""Empirical troposphere models GPT2w and GPT3, and the Vienna Mapping
Function 1.

GPT2w (Böhm et al. 2015, GPS Solutions, doi:10.1007/s10291-014-0403-7)
provides pressure, temperature, water vapour pressure and the VMF1 mapping
function coefficients anywhere on Earth from a global grid of mean values
and annual / semi-annual amplitudes.  GPT3 (Landskron & Böhm 2018, J Geod
92:349-360, doi:10.1007/s00190-017-1066-2) has the same structure, gives the
"a" coefficients of VMF3 instead of VMF1 and in addition empirical
horizontal gradients.  The grid files (``gpt2_5w.grd``, ``gpt2_1w.grd``,
``gpt3_5.grd``, ``gpt3_1.grd``) are published by TU Wien and are not part of
this package; :meth:`pygnsslab.download.Downloader.gpt_grid` fetches them.

VMF1: Böhm, Werl & Schuh (2006), J. Geophys. Res. 111, B02406.

References
----------
* Böhm et al. (2015), doi:10.1007/s10291-014-0403-7
* Landskron and Böhm (2018a), doi:10.1007/s00190-017-1066-2
* Boehm et al. (2006), doi:10.1029/2005JB003629
* Askne and Nordius (1987), doi:10.1029/RS022i003p00379
* Thayer (1974), doi:10.1029/RS009i010p00803

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from .. import gtime
from ..io.common import FormatError, PathLike, read_lines
from . import troposphere as _tropo

_GM = 9.80665            # mean gravity [m/s^2]
_M_DRY = 28.965e-3       # molar mass of dry air [kg/mol]
_R_GAS = 8.3143          # universal gas constant [J/K/mol]


@dataclass
class Meteo:
    """Meteorological quantities at a site from an empirical model."""

    pressure: float          # [hPa]
    temperature: float       # [deg C]
    lapse_rate: float        # [K/km]
    tm: float                # mean temperature of the water vapour [K]
    e: float                 # water vapour pressure [hPa]
    ah: float                # hydrostatic VMF1 coefficient (zero height)
    aw: float                # wet VMF1 coefficient
    la: float                # water vapour decrease factor
    undulation: float        # geoid undulation [m]
    # empirical horizontal gradients [m] (GPT3 only, zero for GPT2w)
    gn_h: float = 0.0
    ge_h: float = 0.0
    gn_w: float = 0.0
    ge_w: float = 0.0


class GPT2w:
    """The GPT2w model evaluated from its grid file.

    The model implements the common troposphere interface (:meth:`delay`):
    zenith hydrostatic delay from the GPT2w pressure (Saastamoinen), zenith
    wet delay after Askne & Nordius, VMF1 mapping functions with the
    empirical "a" coefficients, no gradients.
    """

    name = "GPT2w + VMF1"
    zwd_is_informative = True
    _NCOLS = 44

    def __init__(self, table: np.ndarray, path=None):
        table = np.asarray(table, dtype=float)
        if table.ndim != 2 or table.shape[1] < self._NCOLS:
            raise FormatError(f"{type(self).__name__} grid must have {self._NCOLS} columns")
        lats = np.unique(table[:, 0])
        lon_col = np.mod(table[:, 1], 360.0)   # the files give 180..360 as negative values
        lons = np.unique(lon_col)
        self.step = float(lons[1] - lons[0])
        self.nlat, self.nlon = lats.size, lons.size
        if table.shape[0] != self.nlat * self.nlon:
            raise FormatError("GPT2w grid is not complete")
        # rows run from north to south, and eastwards from 0 within a latitude band
        if not (table[0, 0] > table[-1, 0] and np.all(np.diff(lon_col[: self.nlon]) > 0)):
            raise FormatError("unexpected ordering of the GPT2w grid")
        g = table.reshape(self.nlat, self.nlon, table.shape[1])
        self._p = g[:, :, 2:7]                 # pressure [Pa]
        self._t = g[:, :, 7:12]                # temperature [K]
        self._q = g[:, :, 12:17] / 1000.0      # specific humidity [kg/kg]
        self._dt = g[:, :, 17:22] / 1000.0     # temperature lapse rate [K/m]
        self._undu = g[:, :, 22]               # geoid undulation [m]
        self._hs = g[:, :, 23]                 # orthometric height of the grid [m]
        self._ah = g[:, :, 24:29] / 1000.0
        self._aw = g[:, :, 29:34] / 1000.0
        self._la = g[:, :, 34:39]
        self._tm = g[:, :, 39:44]
        self._extra(g)
        self.path = path
        self._cache: Dict[tuple, Meteo] = {}

    def _extra(self, g: np.ndarray) -> None:
        """Further grid columns of derived models."""

    @staticmethod
    def _table(path: PathLike) -> np.ndarray:
        rows = [line.split() for line in read_lines(path) if line.strip() and not line.lstrip().startswith("%")]
        try:
            return np.array(rows, dtype=float)
        except ValueError as exc:
            raise FormatError(f"cannot read GPT grid {path}") from exc

    @classmethod
    def read(cls, path: PathLike) -> "GPT2w":
        """Read a grid file.  Called on :class:`GPT2w` it also accepts GPT3
        grids (64 columns) and returns a :class:`GPT3` model then."""
        table = cls._table(path)
        if cls is GPT2w and table.ndim == 2 and table.shape[1] >= GPT3._NCOLS:
            return GPT3(table, str(path))
        return cls(table, str(path))

    def _season(self, mjd: float, time_variation: bool) -> np.ndarray:
        """Factors of the mean value and the annual / semi-annual terms."""
        if not time_variation:
            return np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        ph = (mjd - 51544.5) / 365.25 * 2.0 * np.pi
        return np.array([1.0, np.cos(ph), np.sin(ph), np.cos(2.0 * ph), np.sin(2.0 * ph)])

    def _node(self, i: int, j: int, season: np.ndarray, h_ell: float):
        """Quantities of one grid node reduced to the station height."""
        t0 = float(self._t[i, j] @ season)
        p0 = float(self._p[i, j] @ season)
        q = float(self._q[i, j] @ season)
        dt = float(self._dt[i, j] @ season)
        undu = float(self._undu[i, j])
        redh = (h_ell - undu) - float(self._hs[i, j])
        temp = t0 + dt * redh - 273.15
        tv = t0 * (1.0 + 0.6077 * q)
        p = p0 * np.exp(-_GM * _M_DRY / (_R_GAS * tv) * redh) / 100.0
        la = float(self._la[i, j] @ season)
        e0 = q * p0 / (0.622 + 0.378 * q) / 100.0
        e = e0 * (100.0 * p / p0) ** (la + 1.0)
        return np.array([
            p, temp, dt * 1000.0, float(self._tm[i, j] @ season), e,
            float(self._ah[i, j] @ season), float(self._aw[i, j] @ season), la, undu,
        ] + self._node_extra(i, j, season))

    def _node_extra(self, i: int, j: int, season: np.ndarray) -> list:
        return []

    def at(self, t_gpst, lat: float, lon: float, h_ell: float, time_variation: bool = True) -> Meteo:
        """Evaluate the model.

        Parameters
        ----------
        t_gpst : epoch
        lat, lon : ellipsoidal latitude and longitude [rad]
        h_ell : ellipsoidal height [m]
        time_variation : include the annual and semi-annual terms
        """
        mjd = float(gtime.mjd(t_gpst))
        key = (round(mjd * 24.0), round(lat, 9), round(lon, 9), round(h_ell, 2), time_variation)
        hit = self._cache.get(key)
        if hit is not None:
            return hit
        season = self._season(mjd, time_variation)
        step = self.step
        ppod = 90.0 - np.degrees(lat)                 # polar distance
        plon = np.mod(np.degrees(lon), 360.0)
        ipod = int(np.floor((ppod + step) / step))    # 1-based cell indices
        ilon = int(np.floor((plon + step) / step))
        dpod = (ppod - (ipod * step - step / 2.0)) / step
        dlon = (plon - (ilon * step - step / 2.0)) / step
        ipod = min(ipod, self.nlat)
        ilon = (ilon - 1) % self.nlon + 1
        if not (step / 2.0 < ppod < 180.0 - step / 2.0):
            vals = self._node(ipod - 1, ilon - 1, season, h_ell)      # nearest neighbour at the poles
        else:
            ipod1 = ipod + int(np.sign(dpod))
            ilon1 = (ilon + int(np.sign(dlon)) - 1) % self.nlon + 1
            wp, wl = abs(dpod), abs(dlon)
            vals = (
                (1 - wp) * (1 - wl) * self._node(ipod - 1, ilon - 1, season, h_ell)
                + wp * (1 - wl) * self._node(ipod1 - 1, ilon - 1, season, h_ell)
                + (1 - wp) * wl * self._node(ipod - 1, ilon1 - 1, season, h_ell)
                + wp * wl * self._node(ipod1 - 1, ilon1 - 1, season, h_ell)
            )
        out = Meteo(*[float(v) for v in vals])
        if len(self._cache) > 5000:
            self._cache.clear()
        self._cache[key] = out
        return out

    def delay(self, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> "_tropo.TroposphereDelay":
        """A priori troposphere (common interface, see
        :func:`pygnsslab.models.troposphere.model_delay`)."""
        met = self.at(t, lat, lon, h_ell)
        zhd = float(_tropo.saastamoinen_zhd(met.pressure, lat, h_ell))
        zwd = float(askne_nordius_zwd(met.e, met.tm, met.la))
        mh, mw = vmf1_mapping(elevation, met.ah, met.aw, t, lat, h_ell)
        return _tropo.TroposphereDelay(zhd, zwd, mh, mw, 0.0)

    def __repr__(self) -> str:
        return f"<{type(self).__name__} grid {self.step:g} deg>"


class GPT3(GPT2w):
    """The GPT3 model (Landskron & Böhm 2018) evaluated from its grid file.

    Same quantities as :class:`GPT2w` plus empirical hydrostatic and wet
    horizontal gradients; the "a" coefficients belong to VMF3.  Through
    :meth:`delay` the model gives Saastamoinen zenith hydrostatic delay from
    the GPT3 pressure, Askne & Nordius zenith wet delay, VMF3 mapping
    functions (empirical b and c coefficients, height correction for
    coefficients that refer to zero height, as in ``vmf3_ht.m``) and, if
    ``apply_gradients`` is set, the slant delay of the empirical gradients
    with the Chen & Herring mapping function (C = 0.0031 hydrostatic,
    0.0007 wet).

    The seasonal terms use the day of year as phase (``doy / 365.25``), as
    the reference implementation ``gpt3_5.m`` / ``gpt3_1.m`` does; GPT2w
    counts from J2000 instead.
    """

    name = "GPT3 + VMF3"
    _NCOLS = 64

    def __init__(self, table: np.ndarray, path=None, apply_gradients: bool = True):
        super().__init__(table, path)
        self.apply_gradients = apply_gradients
        if apply_gradients:
            self.name = "GPT3 + VMF3 + GPT3 gradients"

    def _extra(self, g: np.ndarray) -> None:
        self._gn_h = g[:, :, 44:49] / 1e5      # [m]
        self._ge_h = g[:, :, 49:54] / 1e5
        self._gn_w = g[:, :, 54:59] / 1e5
        self._ge_w = g[:, :, 59:64] / 1e5

    def _node_extra(self, i: int, j: int, season: np.ndarray) -> list:
        return [float(self._gn_h[i, j] @ season), float(self._ge_h[i, j] @ season),
                float(self._gn_w[i, j] @ season), float(self._ge_w[i, j] @ season)]

    def _season(self, mjd: float, time_variation: bool) -> np.ndarray:
        if not time_variation:
            return np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        doy = _day_of_year(mjd)
        ph = doy / 365.25 * 2.0 * np.pi
        return np.array([1.0, np.cos(ph), np.sin(ph), np.cos(2.0 * ph), np.sin(2.0 * ph)])

    @classmethod
    def read(cls, path: PathLike, apply_gradients: bool = True) -> "GPT3":
        return cls(cls._table(path), str(path), apply_gradients)

    def delay(self, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> "_tropo.TroposphereDelay":
        from .vmf3 import gradient_delay, vmf3_mapping

        met = self.at(t, lat, lon, h_ell)
        zhd = float(_tropo.saastamoinen_zhd(met.pressure, lat, h_ell))
        zwd = float(askne_nordius_zwd(met.e, met.tm, met.la))
        mh, mw = vmf3_mapping(elevation, met.ah, met.aw, t, lat, lon, h_ell)
        grad = 0.0
        if self.apply_gradients and azimuth is not None:
            grad = gradient_delay(elevation, azimuth, met.gn_h, met.ge_h, met.gn_w, met.ge_w)
        return _tropo.TroposphereDelay(zhd, zwd, mh, mw, grad)


def _day_of_year(mjd: float) -> float:
    """Day of year (1 on 1 January 0h) with the fraction of the day, as the
    TU Wien reference codes compute it."""
    day = int(np.floor(mjd))
    d = np.datetime64("1858-11-17") + np.timedelta64(day, "D")
    jan1 = d.astype("datetime64[Y]").astype("datetime64[D]")
    return float((d - jan1).astype(int) + 1) + (mjd - day)


def _fraction(sin_el, a, b, c):
    return (1.0 + a / (1.0 + b / (1.0 + c))) / (sin_el + a / (sin_el + b / (sin_el + c)))


def vmf1_mapping(elevation, ah: float, aw: float, t_gpst, lat: float, h_ell: float):
    """Vienna Mapping Function 1 (height-corrected version for coefficients
    that refer to zero height, as delivered by GPT2w and the VMF1 grids).

    Returns ``(m_hydrostatic, m_wet)`` for elevation angle(s) in radians.
    """
    el = np.asarray(elevation, dtype=float)
    sin_el = np.sin(np.maximum(el, np.radians(1.0)))
    doy = float(gtime.mjd(t_gpst)) - 44239.0 + 1.0 - 28.0      # days since 28 January
    if lat < 0.0:
        phase, c11, c10 = np.pi, 0.007, 0.002
    else:
        phase, c11, c10 = 0.0, 0.005, 0.001
    bh = 0.0029
    ch = 0.062 + ((np.cos(doy / 365.25 * 2.0 * np.pi + phase) + 1.0) * c11 / 2.0 + c10) * (1.0 - np.cos(lat))
    mh = _fraction(sin_el, ah, bh, ch)
    # height correction of the hydrostatic part (Niell 1996)
    mh = mh + (1.0 / sin_el - _fraction(sin_el, 2.53e-5, 5.49e-3, 1.14e-3)) * h_ell / 1000.0
    mw = _fraction(sin_el, aw, 0.00146, 0.04391)
    return mh, mw


def askne_nordius_zwd(e: float, tm: float, la: float) -> float:
    """Zenith wet delay [m] from water vapour pressure [hPa], mean
    temperature [K] and the vapour decrease factor (Askne & Nordius 1987)."""
    k1, k2, k3 = 77.604, 64.79, 377600.0
    k2p = k2 - k1 * 18.0152 / 28.9644
    rd = _R_GAS / _M_DRY
    return 1e-6 * (k2p + k3 / tm) * rd / (la + 1.0) / _GM * e
