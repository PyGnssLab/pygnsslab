"""Tropospheric delay models: standard atmosphere, Saastamoinen zenith
delays, Niell mapping functions and the gradient mapping function."""

from __future__ import annotations

from typing import Tuple

import numpy as np


def standard_atmosphere(height: float, humidity: float = 0.5) -> Tuple[float, float, float]:
    """Pressure [hPa], temperature [K] and water vapour pressure [hPa] of the
    standard atmosphere at an (orthometric) height in metres."""
    h = float(np.clip(height, -500.0, 20000.0))
    pressure = 1013.25 * (1.0 - 2.2557e-5 * h) ** 5.2568
    temperature = 15.0 - 6.5e-3 * h + 273.15
    e = 6.108 * humidity * np.exp((17.15 * temperature - 4684.0) / (temperature - 38.45))
    return float(pressure), float(temperature), float(e)


def saastamoinen_zhd(pressure: float, lat: float, height: float) -> float:
    """Zenith hydrostatic delay [m] (Saastamoinen, Davis et al. 1985)."""
    return 0.0022768 * pressure / (1.0 - 0.00266 * np.cos(2.0 * lat) - 0.28e-6 * height)


def saastamoinen_zwd(temperature: float, e: float) -> float:
    """Zenith wet delay [m] (Saastamoinen)."""
    return 0.002277 * (1255.0 / temperature + 0.05) * e


def zenith_delays(lat: float, height: float, humidity: float = 0.5) -> Tuple[float, float]:
    """A priori zenith hydrostatic and wet delays [m] from the standard atmosphere."""
    p, t, e = standard_atmosphere(height, humidity)
    return float(saastamoinen_zhd(p, lat, height)), float(saastamoinen_zwd(t, e))


# ---------------------------------------------------------------------------
# Niell (1996) mapping functions
# ---------------------------------------------------------------------------

_NMF_LAT = np.array([15.0, 30.0, 45.0, 60.0, 75.0])
_NMF_HYD_AVG = np.array(
    [
        [1.2769934e-3, 1.2683230e-3, 1.2465397e-3, 1.2196049e-3, 1.2045996e-3],
        [2.9153695e-3, 2.9152299e-3, 2.9288445e-3, 2.9022565e-3, 2.9024912e-3],
        [62.610505e-3, 62.837393e-3, 63.721774e-3, 63.824265e-3, 64.258455e-3],
    ]
)
_NMF_HYD_AMP = np.array(
    [
        [0.0, 1.2709626e-5, 2.6523662e-5, 3.4000452e-5, 4.1202191e-5],
        [0.0, 2.1414979e-5, 3.0160779e-5, 7.2562722e-5, 11.723375e-5],
        [0.0, 9.0128400e-5, 4.3497037e-5, 84.795348e-5, 170.37206e-5],
    ]
)
_NMF_WET = np.array(
    [
        [5.8021897e-4, 5.6794847e-4, 5.8118019e-4, 5.9727542e-4, 6.1641693e-4],
        [1.4275268e-3, 1.5138625e-3, 1.4572752e-3, 1.5007428e-3, 1.7599082e-3],
        [4.3472961e-2, 4.6729510e-2, 4.3908931e-2, 4.4626982e-2, 5.4736038e-2],
    ]
)
_NMF_HEIGHT = (2.53e-5, 5.49e-3, 1.14e-3)


def _marini(sin_el, a, b, c):
    """Continued fraction form normalised to one at the zenith."""
    return (1.0 + a / (1.0 + b / (1.0 + c))) / (sin_el + a / (sin_el + b / (sin_el + c)))


def niell_mapping(elevation, lat: float, height: float, doy: float):
    """Niell hydrostatic and wet mapping functions.

    Parameters
    ----------
    elevation : elevation angle(s) [rad]
    lat : latitude [rad]
    height : height above sea level [m]
    doy : day of year (fractional)

    Returns ``(m_hydrostatic, m_wet)``.
    """
    el = np.asarray(elevation, dtype=float)
    sin_el = np.sin(np.maximum(el, np.radians(1.0)))
    alat = abs(np.degrees(lat))
    # seasonal term, phase shifted by half a year in the southern hemisphere
    phase = 2.0 * np.pi * (doy - 28.0) / 365.25 + (np.pi if lat < 0 else 0.0)
    cosy = np.cos(phase)
    avg = [np.interp(alat, _NMF_LAT, _NMF_HYD_AVG[k]) for k in range(3)]
    amp = [np.interp(alat, _NMF_LAT, _NMF_HYD_AMP[k]) for k in range(3)]
    a, b, c = (avg[k] - amp[k] * cosy for k in range(3))
    mh = _marini(sin_el, a, b, c)
    aht, bht, cht = _NMF_HEIGHT
    mh = mh + (1.0 / sin_el - _marini(sin_el, aht, bht, cht)) * height / 1000.0
    aw, bw, cw = (np.interp(alat, _NMF_LAT, _NMF_WET[k]) for k in range(3))
    mw = _marini(sin_el, aw, bw, cw)
    return mh, mw


def gradient_mapping(elevation):
    """Chen & Herring (1997) gradient mapping function."""
    el = np.asarray(elevation, dtype=float)
    return 1.0 / (np.sin(el) * np.tan(el) + 0.0032)


def simple_mapping(elevation):
    """1/sin(el) with a small curvature term (rough, for single point use)."""
    el = np.asarray(elevation, dtype=float)
    return 1.001 / np.sqrt(0.002001 + np.sin(el) ** 2)
