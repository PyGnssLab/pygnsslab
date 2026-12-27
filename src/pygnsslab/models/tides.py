"""Site displacements: solid Earth tides, pole tide and ocean tide loading.

All functions return the displacement of the station as an ECEF vector in
metres, to be *added* to the (tide-free) coordinates to obtain the
instantaneous position.

References
----------
* Petit and Luzum (2010), https://www.iers.org/iers/en/publications/technicalnotes/tn36
* Mathews et al. (1997), doi:10.1029/97JB01515
* Scherneck (1991), doi:10.1111/j.1365-246X.1991.tb06339.x
* Bos and Scherneck (2013), doi:10.1007/978-3-642-28000-9_1
* Bos and Scherneck, loading provider, https://barre.oso.chalmers.se/loading/
* Lyard et al. (2021), doi:10.5194/os-17-615-2021

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .. import gtime
from ..constants import AS2RAD, DEG2RAD
from ..coords import ecef_to_geodetic, enu_to_ecef

_RE = 6378136.6
_MASS_RATIO_SUN = 332946.0482
_MASS_RATIO_MOON = 0.0123000371


def solid_earth_tide(xyz, sun, moon, gmst: Optional[float] = None, remove_permanent: bool = False) -> np.ndarray:
    """Solid Earth tide displacement (IERS Conventions 2010, section 7.1.1).

    Implements step 1 of the conventional model in the time domain (degree 2
    and 3 tides of Moon and Sun with latitude dependent Love and Shida
    numbers) and the dominant frequency dependent correction of step 2 (the
    K1 diurnal term).  The neglected terms are 1.7 mm (RMS) and at most 5 mm in
    the height, and nearly zero in the mean of a day.

    Parameters
    ----------
    xyz : station position, ECEF [m]
    sun, moon : geocentric positions of Sun and Moon, ECEF [m]
    gmst : Greenwich mean sidereal time [rad]; needed for the K1 correction
    remove_permanent : subtract the permanent tide to obtain "mean tide"
        coordinates.  ITRF and IGS coordinates are conventional tide free,
        so the default is False.
    """
    xyz = np.asarray(xyz, dtype=float)
    rsta = float(np.linalg.norm(xyz))
    if rsta < 1.0:
        return np.zeros(3)
    usta = xyz / rsta
    cosphi = np.hypot(xyz[0], xyz[1]) / rsta
    sinphi = xyz[2] / rsta
    h2 = 0.6078 - 0.0006 * (1.0 - 1.5 * cosphi * cosphi)
    l2 = 0.0847 + 0.0002 * (1.0 - 1.5 * cosphi * cosphi)
    h3, l3 = 0.292, 0.015
    dx = np.zeros(3)
    for body, ratio in ((np.asarray(sun, dtype=float), _MASS_RATIO_SUN), (np.asarray(moon, dtype=float), _MASS_RATIO_MOON)):
        rb = float(np.linalg.norm(body))
        ub = body / rb
        sc = float(usta @ ub)
        fac2 = ratio * _RE * (_RE / rb) ** 3
        fac3 = fac2 * (_RE / rb)
        p2 = 3.0 * (h2 / 2.0 - l2) * sc * sc - h2 / 2.0
        x2 = 3.0 * l2 * sc
        p3 = 2.5 * (h3 - 3.0 * l3) * sc ** 3 + 1.5 * (l3 - h3) * sc
        x3 = 1.5 * l3 * (5.0 * sc * sc - 1.0)
        dx += fac2 * (x2 * ub + p2 * usta) + fac3 * (x3 * ub + p3 * usta)
    lon = np.arctan2(xyz[1], xyz[0])
    if gmst is not None:
        # step 2: K1 frequency dependence of the Love number (radial)
        dx += -0.0253 * sinphi * cosphi * np.sin(gmst + lon) * usta
    if remove_permanent:
        # permanent part of the model (IERS 2010 eq. 7.14), i.e. the vector
        # from the conventional tide-free to the mean-tide position
        north = np.array([-sinphi * np.cos(lon), -sinphi * np.sin(lon), cosphi])
        p2 = 1.5 * sinphi * sinphi - 0.5
        dx -= (-0.1206 + 0.0001 * p2) * p2 * usta
        dx -= (-0.0252 - 0.0001 * p2) * 2.0 * sinphi * cosphi * north
    return dx


def mean_pole(t_gpst, model: str = "secular"):
    """Conventional mean pole coordinates [rad].

    ``"secular"`` is the linear model adopted in 2018 (used for ITRF2020 and
    the IGS20 products); ``"iers2010"`` the original cubic/linear model of
    the IERS Conventions 2010.
    """
    y = float(gtime.decimal_year(t_gpst)) - 2000.0
    if model == "secular":
        xm = 55.0 + 1.677 * y
        ym = 320.5 + 3.460 * y
    elif model == "iers2010":
        if y < 10.0:
            xm = 55.974 + 1.8243 * y + 0.18413 * y * y + 0.007024 * y ** 3
            ym = 346.346 + 1.7896 * y - 0.10729 * y * y - 0.000908 * y ** 3
        else:
            xm = 23.513 + 7.6141 * y
            ym = 358.891 - 0.6287 * y
    else:
        raise ValueError("model must be 'secular' or 'iers2010'")
    return xm * 1e-3 * AS2RAD, ym * 1e-3 * AS2RAD


def pole_tide(xyz, t_gpst, xp: float, yp: float, model: str = "secular") -> np.ndarray:
    """Solid Earth pole tide displacement (IERS Conventions 2010, 7.1.4).

    Parameters
    ----------
    xp, yp : pole coordinates [rad] at the epoch
    """
    xyz = np.asarray(xyz, dtype=float)
    lat, lon, _ = ecef_to_geodetic(xyz)
    lat, lon = float(lat), float(lon)
    xm, ym = mean_pole(t_gpst, model)
    m1 = (xp - xm) / AS2RAD
    m2 = -(yp - ym) / AS2RAD
    colat = np.pi / 2.0 - lat
    sl, cl = np.sin(lon), np.cos(lon)
    up = -33.0e-3 * np.sin(2.0 * colat) * (m1 * cl + m2 * sl)
    south = -9.0e-3 * np.cos(2.0 * colat) * (m1 * cl + m2 * sl)
    east = 9.0e-3 * np.cos(colat) * (m1 * sl - m2 * cl)
    return enu_to_ecef(np.array([east, -south, up]), lat, lon)


# ocean loading: Doodson-like arguments of the 11 main constituents
# (rate [rad/s], multipliers of mean solar longitude H0, lunar longitude S0,
# lunar perigee P0, and a phase in units of 2 pi), order of the BLQ columns:
# M2 S2 N2 K2 K1 O1 P1 Q1 Mf Mm Ssa
_OTL_ARGS = np.array(
    [
        [1.40519e-4, 2.0, -2.0, 0.0, 0.00],
        [1.45444e-4, 0.0, 0.0, 0.0, 0.00],
        [1.37880e-4, 2.0, -3.0, 1.0, 0.00],
        [1.45842e-4, 2.0, 0.0, 0.0, 0.00],
        [0.72921e-4, 1.0, 0.0, 0.0, 0.25],
        [0.67598e-4, 1.0, -2.0, 0.0, -0.25],
        [0.72523e-4, -1.0, 0.0, 0.0, -0.25],
        [0.64959e-4, 1.0, -3.0, 1.0, -0.25],
        [0.53234e-5, 0.0, 2.0, 0.0, 0.00],
        [0.26392e-5, 0.0, 1.0, -1.0, 0.00],
        [0.03982e-5, 2.0, 0.0, 0.0, 0.00],
    ]
)


def ocean_loading(xyz, t_gpst, amplitude: np.ndarray, phase: np.ndarray) -> np.ndarray:
    """Ocean tide loading displacement from BLQ coefficients.

    Parameters
    ----------
    amplitude : (3, 11) amplitudes [m] in the BLQ order radial, west, south
    phase : (3, 11) phases [deg]

    Uses the eleven main constituents with the astronomical arguments of the
    IERS routine ``ARG``; nodal modulation and minor constituents are
    neglected (errors of a few millimetres at sites with large loading).
    """
    utc = gtime.gpst_to_utc(t_gpst)
    fday = float(gtime.seconds_of_day(utc))
    day0 = utc.astype("datetime64[D]")
    days = float((day0 - np.datetime64("1975-01-01", "D")).astype(np.int64)) + 1.0
    t = (27392.500528 + 1.000000035 * days) / 36525.0
    h0 = (279.69668 + 36000.768930485 * t + 3.03e-4 * t * t) * DEG2RAD
    s0 = (270.434358 + 481267.88314137 * t - 0.001133 * t * t + 1.9e-6 * t ** 3) * DEG2RAD
    p0 = (334.329653 + 4069.0340329577 * t - 0.010325 * t * t - 1.2e-5 * t ** 3) * DEG2RAD
    a = np.array([fday, h0, s0, p0, 2.0 * np.pi])
    ang = _OTL_ARGS @ a
    amplitude = np.asarray(amplitude, dtype=float)
    phase = np.asarray(phase, dtype=float) * DEG2RAD
    d = np.sum(amplitude * np.cos(ang[None, :] - phase), axis=1)  # radial, west, south
    lat, lon, _ = ecef_to_geodetic(np.asarray(xyz, dtype=float))
    return enu_to_ecef(np.array([-d[1], -d[2], d[0]]), float(lat), float(lon))
