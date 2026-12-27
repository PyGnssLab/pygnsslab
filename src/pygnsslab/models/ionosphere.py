"""Ionospheric delay models for single-frequency use: Klobuchar broadcast
model and single-layer mapping.

References
----------
* Klobuchar (1987), doi:10.1109/TAES.1987.310829
* IS-GPS-200, https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf
* Schaer (1999)
* Bassiri and Hajj (1993), doi:10.1007/BF03655319
* Petit and Luzum (2010), https://www.iers.org/iers/en/publications/technicalnotes/tn36
* Hernández-Pajares et al. (2007), doi:10.1029/2006JB004707
* Fritsche et al. (2005), doi:10.1029/2005GL024342

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import numpy as np

from .. import gtime
from ..constants import C, EARTH_RADIUS, K_IONO

_F_L1 = 1575.42e6


def klobuchar(t_gpst, lat: float, lon: float, azimuth, elevation, alpha, beta, frequency: float = _F_L1):
    """Klobuchar ionospheric delay [m].

    Parameters
    ----------
    t_gpst : epoch (GPST)
    lat, lon : receiver geodetic latitude and longitude [rad]
    azimuth, elevation : satellite direction(s) [rad]
    alpha, beta : the eight broadcast coefficients
    frequency : carrier frequency [Hz] the delay is wanted for
    """
    az = np.asarray(azimuth, dtype=float)
    el = np.asarray(elevation, dtype=float)
    a = np.asarray(alpha, dtype=float)
    b = np.asarray(beta, dtype=float)
    sc = np.pi  # semicircle
    e = el / sc
    psi = 0.0137 / (e + 0.11) - 0.022
    phi = lat / sc + psi * np.cos(az)
    phi = np.clip(phi, -0.416, 0.416)
    lam = lon / sc + psi * np.sin(az) / np.cos(phi * sc)
    phi_m = phi + 0.064 * np.cos((lam - 1.617) * sc)
    tow = float(gtime.gps_week_sow(t_gpst)[1])
    tt = np.mod(43200.0 * lam + tow, 86400.0)
    f = 1.0 + 16.0 * (0.53 - e) ** 3
    amp = a[0] + phi_m * (a[1] + phi_m * (a[2] + phi_m * a[3]))
    per = b[0] + phi_m * (b[1] + phi_m * (b[2] + phi_m * b[3]))
    amp = np.maximum(amp, 0.0)
    per = np.maximum(per, 72000.0)
    x = 2.0 * np.pi * (tt - 50400.0) / per
    day = 5e-9 + amp * (1.0 - x * x / 2.0 + x ** 4 / 24.0)
    delay = C * f * np.where(np.abs(x) < 1.57, day, 5e-9)
    return delay * (_F_L1 / frequency) ** 2


def slm_mapping(elevation, height: float = 450e3, radius: float = EARTH_RADIUS):
    """Single-layer model mapping function for a shell at ``height`` [m]."""
    el = np.asarray(elevation, dtype=float)
    s = radius / (radius + height) * np.cos(el)
    return 1.0 / np.sqrt(1.0 - s * s)


def pierce_point(lat: float, lon: float, azimuth, elevation, height: float = 450e3, radius: float = EARTH_RADIUS):
    """Latitude and longitude [rad] of the ionospheric pierce point."""
    az = np.asarray(azimuth, dtype=float)
    el = np.asarray(elevation, dtype=float)
    psi = np.pi / 2.0 - el - np.arcsin(radius / (radius + height) * np.cos(el))
    plat = np.arcsin(np.sin(lat) * np.cos(psi) + np.cos(lat) * np.sin(psi) * np.cos(az))
    plon = lon + np.arcsin(np.sin(psi) * np.sin(az) / np.cos(plat))
    return plat, plon


def tec_to_delay(tec_tecu, frequency: float):
    """First-order group delay [m] of a total electron content in TECU."""
    return K_IONO * np.asarray(tec_tecu, dtype=float) * 1e16 / (frequency * frequency)


#: second-order constant [m^3 s^-2 Hz / T]: first-order constant times the
#: electron gyration frequency per magnetic flux density, e / (2 pi m)
K_IONO_2 = K_IONO * 2.799249e10


class SecondOrderIonosphere:
    """Second-order effect of the ionosphere on code and phase.

    The first-order delay is proportional to 1 / f^2 and vanishes in the
    ionosphere-free combination.  The magnetic field of the Earth adds a term
    proportional to 1 / f^3 of some millimetres (IERS Conventions 2010, section
    9.4.1; Bassiri and Hajj 1993), which does not vanish:

        phase - s / f^3,    code + 2 s / f^3,    s = K_IONO_2 * STEC * B . k

    with the field B at the point where the signal passes the layer of the
    TEC map and k its direction from the satellite to the receiver (right-hand
    circular polarisation).

    Parameters
    ----------
    ionex : TEC maps (:class:`~pygnsslab.io.ionex.Ionex`)
    epochs : epochs of the session; ``ValueError`` if the maps do not cover them
    """

    def __init__(self, ionex, epochs):
        from .geomagnetic import MagneticField

        epochs = np.atleast_1d(epochs)
        margin = np.timedelta64(3600, "s")
        if epochs[0] < ionex.epochs[0] - margin or epochs[-1] > ionex.epochs[-1] + margin:
            raise ValueError(f"the TEC maps ({ionex.epochs[0]} to {ionex.epochs[-1]}) do not cover the "
                             f"observations ({epochs[0]} to {epochs[-1]})")
        self.ionex = ionex
        self.field = MagneticField(epochs[0])

    def __call__(self, t, receiver, direction) -> np.ndarray:
        """The term s [m Hz^3] at epoch ``t`` for a receiver position (3,) and
        unit vectors from the receiver to the satellites (n, 3), Earth-fixed;
        zero for satellites without a position (NaN)."""
        r = np.asarray(receiver, dtype=float)
        every = np.atleast_2d(direction)
        known = np.isfinite(every).all(axis=1)
        out = np.zeros(known.size)
        if not known.any():
            return out
        u = every[known]
        layer = self.ionex.base_radius + self.ionex.height
        ru = u @ r
        point = r + u * (np.sqrt(ru ** 2 - r @ r + layer ** 2) - ru)[:, None]
        t = np.clip(np.datetime64(t, "ns"), self.ionex.epochs[0], self.ionex.epochs[-1])
        vtec = self.ionex.vtec(t, np.arcsin(point[:, 2] / layer), np.arctan2(point[:, 1], point[:, 0]))
        stec = np.maximum(np.nan_to_num(vtec), 0.0) * 1e16 / (np.sum(u * point, axis=1) / layer)
        out[known] = -K_IONO_2 * stec * np.sum(self.field(point) * u, axis=1)
        return out
