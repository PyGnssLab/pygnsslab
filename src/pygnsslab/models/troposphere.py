"""Tropospheric delay models: standard atmosphere, Saastamoinen zenith
delays, Niell mapping functions, the gradient mapping function, and the
common interface of all a priori troposphere models.

Every troposphere model of the package (:class:`NiellModel` here,
:class:`~pygnsslab.models.gpt.GPT2w`, :class:`~pygnsslab.models.gpt.GPT3`,
:class:`~pygnsslab.models.vmf3.VMF3Grid` and
:class:`~pygnsslab.models.vmf3.VMF3Sites`) has a method

``delay(t, lat, lon, h_ell, elevation, azimuth=None) -> TroposphereDelay``

that returns the zenith delays, the mapping factors and, where the model
provides them, the a priori slant delay of the horizontal gradients.  The
positioning engines only call :func:`model_delay`, so any object with this
method can be passed where they take a troposphere model (their argument
``troposphere``).  See ``docs/troposphere.md``.

References
----------
* Saastamoinen (1972), doi:10.1029/GM015p0247
* Davis et al. (1985), doi:10.1029/RS020i006p01593
* Marini (1972), doi:10.1029/RS007i002p00223
* Niell (1996), doi:10.1029/95JB03048
* Chen and Herring (1997), doi:10.1029/97JB01739

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Tuple, Union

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


def chen_herring_mapping(elevation, c: float):
    """Chen & Herring (1997) gradient mapping function
    ``1 / (sin(e) tan(e) + C)`` with a free constant ``C``."""
    el = np.asarray(elevation, dtype=float)
    return 1.0 / (np.sin(el) * np.tan(el) + c)


def simple_mapping(elevation):
    """1/sin(el) with a small curvature term (rough, for single point use)."""
    el = np.asarray(elevation, dtype=float)
    return 1.001 / np.sqrt(0.002001 + np.sin(el) ** 2)


# ---------------------------------------------------------------------------
# common interface of the a priori models
# ---------------------------------------------------------------------------


@dataclass
class TroposphereDelay:
    """A priori troposphere of one receiver at one epoch.

    Attributes
    ----------
    zhd, zwd : zenith hydrostatic and wet delay [m] at the receiver height
    mh, mw : hydrostatic and wet mapping factors, one per elevation angle
    gradient : slant delay of the a priori horizontal gradients [m] (zero
        when the model has none or they are switched off)
    """

    zhd: float
    zwd: float
    mh: np.ndarray
    mw: np.ndarray
    gradient: Union[np.ndarray, float] = 0.0

    @property
    def a_priori(self) -> np.ndarray:
        """Modelled slant delay without the wet zenith part, i.e.
        ``mh * zhd + gradient``; the engines estimate the wet zenith delay
        on top of it."""
        return self.mh * self.zhd + self.gradient

    @property
    def total(self) -> np.ndarray:
        """Full modelled slant delay ``mh * zhd + mw * zwd + gradient`` [m]."""
        return self.mh * self.zhd + self.mw * self.zwd + self.gradient


class NiellModel:
    """Standard atmosphere (50 % humidity) with Saastamoinen zenith delays
    and the Niell (1996) mapping functions; needs no file.  This is the model
    the engines use when no other one is given."""

    name = "standard atmosphere + Niell"
    #: the wet zenith delay of the standard atmosphere is too crude to
    #: initialise the estimated one; the engines keep their default then
    zwd_is_informative = False

    def delay(self, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> TroposphereDelay:
        from .. import gtime

        zhd, zwd = zenith_delays(lat, h_ell)
        doy = float(gtime.year_doy(t)[1]) + float(gtime.seconds_of_day(t)) / 86400.0
        mh, mw = niell_mapping(elevation, lat, h_ell, doy)
        return TroposphereDelay(float(zhd), float(zwd), mh, mw, 0.0)

    def __repr__(self) -> str:
        return "<NiellModel>"


_NIELL = NiellModel()


def model_delay(model, t, lat: float, lon: float, h_ell: float, elevation, azimuth=None) -> TroposphereDelay:
    """Evaluate any troposphere model (``None`` = :class:`NiellModel`).

    Parameters
    ----------
    model : object with a ``delay`` method (GPT2w, GPT3, VMF3Grid,
        VMF3Sites, NiellModel) or ``None``
    t : epoch (datetime64, GPS time)
    lat, lon : ellipsoidal latitude and longitude [rad]
    h_ell : ellipsoidal height [m]
    elevation, azimuth : angles of the satellites [rad]; the azimuth is
        needed for the a priori gradients only
    """
    return (model if model is not None else _NIELL).delay(t, lat, lon, h_ell, elevation, azimuth)


def model_name(model) -> str:
    """Human readable name of a troposphere model for the solution info."""
    if model is None:
        return _NIELL.name
    if isinstance(model, str):
        raise TypeError(f"the engines need a loaded troposphere model instead of the name {model!r}: pipeline.troposphere_model({model!r}, date)")
    return str(getattr(model, "name", type(model).__name__))
