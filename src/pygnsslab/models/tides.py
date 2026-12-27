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
from ..orbits.sunmoon import _fundamental_args

_RE = 6378136.6
_MASS_RATIO_SUN = 332946.0482
_MASS_RATIO_MOON = 0.0123000371


#: Corrections of step 2 for the single constituents (IERS Conventions 2010, tables 7.3a and 7.3b): multipliers of
#: the Delaunay arguments l, l', F, D, Omega; radial correction in and out of phase, transverse correction in and out of phase [mm]
_DIURNAL = np.array([
    (1, 0, 2, 0, 2, -0.08, 0.00, -0.01, 0.01),            # Q1
    (0, 0, 2, 0, 1, -0.10, 0.00, 0.00, 0.00),
    (0, 0, 2, 0, 2, -0.51, 0.00, -0.02, 0.03),            # O1
    (1, 0, 0, 0, 0, 0.06, 0.00, 0.00, 0.00),              # No1
    (0, 1, 2, -2, 2, -0.06, 0.00, 0.00, 0.00),            # pi1
    (0, 0, 2, -2, 2, -1.23, -0.07, 0.06, 0.01),           # P1
    (0, 0, 0, 0, -1, -0.22, 0.01, 0.01, 0.00),
    (0, 0, 0, 0, 0, 12.00, -0.78, -0.67, -0.03),          # K1
    (0, 0, 0, 0, 1, 1.73, -0.12, -0.10, 0.00),
    (0, -1, 0, 0, 0, -0.50, -0.01, 0.03, 0.00),           # psi1
    (0, 0, -2, 2, -2, -0.11, 0.01, 0.01, 0.00),           # phi1
])
_LONG_PERIOD = np.array([
    (0, 0, 0, 0, 1, 0.47, 0.16, 0.23, 0.07),              # 18.6 years
    (0, 0, -2, 2, -2, -0.20, -0.11, -0.12, -0.05),        # Ssa
    (-1, 0, 0, 0, 0, -0.11, -0.09, -0.08, -0.04),         # Mm
    (0, 0, -2, 0, -2, -0.13, -0.15, -0.11, -0.07),        # Mf
    (0, 0, -2, 0, -1, -0.05, -0.06, -0.05, -0.03),
])


def _frequency_dependence(t, gmst: float, lon: float, sinphi: float, cosphi: float):
    """Step 2 of the solid tide: up, north and east [m] at the epoch ``t`` (GPST), or only the term K1 without it."""
    if t is None:
        rows, turns = _DIURNAL[7:8], np.zeros(1)
    else:
        arguments = np.array(_fundamental_args(float(gtime.julian_centuries_tt(t))))
        rows, turns = _DIURNAL, _DIURNAL[:, :5] @ arguments
    angle = gmst + np.pi + lon - turns
    si, co = np.sin(angle), np.cos(angle)
    up = 2.0 * sinphi * cosphi * (rows[:, 5] @ si + rows[:, 6] @ co)
    north = (cosphi ** 2 - sinphi ** 2) * (rows[:, 7] @ si + rows[:, 8] @ co)
    east = sinphi * (rows[:, 7] @ co - rows[:, 8] @ si)
    if t is not None:
        angle = -_LONG_PERIOD[:, :5] @ arguments
        si, co = np.sin(angle), np.cos(angle)
        up += (1.5 * sinphi ** 2 - 0.5) * (_LONG_PERIOD[:, 5] @ co + _LONG_PERIOD[:, 6] @ si)
        north += 2.0 * sinphi * cosphi * (_LONG_PERIOD[:, 7] @ co + _LONG_PERIOD[:, 8] @ si)
    return 1e-3 * up, 1e-3 * north, 1e-3 * east


def solid_earth_tide(xyz, sun, moon, gmst: Optional[float] = None, remove_permanent: bool = False, t=None) -> np.ndarray:
    """Solid Earth tide displacement (IERS Conventions 2010, section 7.1.1).

    Step 1 in the time domain: tides of degree 2 and 3 of Moon and Sun with latitude dependent
    Love and Shida numbers, their small part out of phase, and the additional Shida number of the diurnal and semi-diurnal band.  Step 2:
    corrections of the single constituents for the frequency dependence of the Love numbers.
    The test example of the IERS programme is reproduced to better than 0.1 mm.

    Parameters
    ----------
    xyz : station position, ECEF [m]
    sun, moon : geocentric positions of Sun and Moon, ECEF [m]
    gmst : Greenwich mean sidereal time [rad]; computed from ``t`` if omitted
    remove_permanent : subtract the permanent tide to obtain "mean tide"
        coordinates.  ITRF and IGS coordinates are conventional tide free,
        so the default is False.
    t : epoch (GPST), needed for step 2.  With ``gmst`` alone only the largest term of
        step 2 (K1) is applied; the others are 1.7 mm (RMS) and at most 5 mm in the height
    """
    xyz = np.asarray(xyz, dtype=float)
    rsta = float(np.linalg.norm(xyz))
    if rsta < 1.0:
        return np.zeros(3)
    usta = xyz / rsta
    cosphi = np.hypot(xyz[0], xyz[1]) / rsta
    sinphi = xyz[2] / rsta
    sin2phi, cos2phi = 2.0 * sinphi * cosphi, cosphi ** 2 - sinphi ** 2
    lon = np.arctan2(xyz[1], xyz[0])
    sinlam, coslam = np.sin(lon), np.cos(lon)
    unorth = np.array([-sinphi * coslam, -sinphi * sinlam, cosphi])
    ueast = np.array([-sinlam, coslam, 0.0])
    h2 = 0.6078 - 0.0006 * (1.0 - 1.5 * cosphi * cosphi)
    l2 = 0.0847 + 0.0002 * (1.0 - 1.5 * cosphi * cosphi)
    h3, l3 = 0.292, 0.015
    dx = np.zeros(3)
    up = north = east = 0.0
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
        # sine of the declination, and cosine and sine of the hour angle times the cosine of the declination
        z, c1, s1 = ub[2], ub[0] * coslam + ub[1] * sinlam, ub[0] * sinlam - ub[1] * coslam
        c2, s2 = c1 * c1 - s1 * s1, 2.0 * s1 * c1
        # part out of phase, because the mantle is not perfectly elastic (7.10, 7.11), and the Shida number l(1) (7.8, 7.9)
        up += fac2 * (0.0025 * 1.5 * sin2phi * z * s1 + 0.0022 * 0.75 * cosphi ** 2 * s2)
        north += fac2 * (0.0007 * (3.0 * cos2phi * z * s1 - 0.75 * sin2phi * s2) - 3.0 * sinphi * (0.0012 * sinphi * z * c1 + 0.0012 * cosphi * c2))
        east += fac2 * (0.0007 * (3.0 * sinphi * z * c1 + 1.5 * cosphi * c2) + 3.0 * sinphi * (0.0012 * cos2phi * z * s1 - 0.0012 * sinphi * cosphi * s2))
    if gmst is not None or t is not None:
        extra = _frequency_dependence(t, float(gtime.gmst(t)) if gmst is None else gmst, lon, sinphi, cosphi)
        up, north, east = up + extra[0], north + extra[1], east + extra[2]
    dx += up * usta + north * unorth + east * ueast
    if remove_permanent:
        # permanent part of the model (IERS 2010 eq. 7.14), i.e. the vector
        # from the conventional tide-free to the mean-tide position
        p2 = 1.5 * sinphi * sinphi - 0.5
        dx -= (-0.1206 + 0.0001 * p2) * p2 * usta
        dx -= (-0.0252 - 0.0001 * p2) * 2.0 * sinphi * cosphi * unorth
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
