"""Empirical troposphere model GPT2w and the Vienna Mapping Function 1.

GPT2w (Böhm et al. 2014, GPS Solutions, doi:10.1007/s10291-014-0403-7)
provides pressure, temperature, water vapour pressure and the VMF1 mapping
function coefficients anywhere on Earth from a global grid of mean values
and annual / semi-annual amplitudes.  The grid file (``gpt2_5w.grd`` or
``gpt2_1w.grd``) is published by TU Wien and is not part of this package;
:meth:`pygnsslab.download.Downloader.gpt_grid` fetches it.

VMF1: Böhm, Werl & Schuh (2006), J. Geophys. Res. 111, B02406.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from .. import gtime
from ..io.common import FormatError, PathLike, read_lines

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


class GPT2w:
    """The GPT2w model evaluated from its grid file."""

    def __init__(self, table: np.ndarray, path=None):
        table = np.asarray(table, dtype=float)
        if table.ndim != 2 or table.shape[1] < 44:
            raise FormatError("GPT2w grid must have 44 columns")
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
        self.path = path
        self._cache: Dict[tuple, Meteo] = {}

    @classmethod
    def read(cls, path: PathLike) -> "GPT2w":
        rows = [line.split() for line in read_lines(path) if line.strip() and not line.lstrip().startswith("%")]
        try:
            table = np.array(rows, dtype=float)
        except ValueError as exc:
            raise FormatError(f"cannot read GPT2w grid {path}") from exc
        return cls(table, str(path))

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
        ])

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
        if time_variation:
            ph = (mjd - 51544.5) / 365.25 * 2.0 * np.pi
            season = np.array([1.0, np.cos(ph), np.sin(ph), np.cos(2.0 * ph), np.sin(2.0 * ph)])
        else:
            season = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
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

    def __repr__(self) -> str:
        return f"<GPT2w grid {self.step:g} deg>"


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
