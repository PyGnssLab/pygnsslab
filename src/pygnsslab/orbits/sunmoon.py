"""Low-precision Sun and Moon positions.

Analytical series (Montenbruck & Gill, *Satellite Orbits*, section 3.3.2)
referred to the mean equator and equinox of date; accurate to roughly
0.1-1 % in direction and distance, which is ample for tidal displacements,
satellite attitude and eclipse detection.

References
----------
* Montenbruck and Gill (2000), doi:10.1007/978-3-642-58351-3

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from .. import gtime
from ..constants import AU, DEG2RAD, WGS84_A


def _fundamental_args(t: float):
    """Delaunay arguments l, l', F, D, Omega [rad] at Julian centuries TT ``t``."""
    coef = (
        (134.96340251, 1717915923.2178, 31.8792, 0.051635, -0.00024470),
        (357.52910918, 129596581.0481, -0.5532, 0.000136, -0.00001149),
        (93.27209062, 1739527262.8478, -12.7512, -0.001037, 0.00000417),
        (297.85019547, 1602961601.2090, -6.3706, 0.006593, -0.00003169),
        (125.04455501, -6962890.2665, 7.4722, 0.007702, -0.00005939),
    )
    out = []
    for c0, c1, c2, c3, c4 in coef:
        v = c0 + (c1 * t + c2 * t * t + c3 * t ** 3 + c4 * t ** 4) / 3600.0
        out.append(np.mod(v, 360.0) * DEG2RAD)
    return out


def sun_moon_inertial(t_gpst) -> Tuple[np.ndarray, np.ndarray]:
    """Geocentric Sun and Moon positions [m] in the mean-of-date equatorial frame."""
    t = float(gtime.julian_centuries_tt(t_gpst))
    f = _fundamental_args(t)
    eps = (23.439291 - 0.0130042 * t) * DEG2RAD
    sin_e, cos_e = np.sin(eps), np.cos(eps)

    # Sun
    ms = (357.5277233 + 35999.05034 * t) * DEG2RAD
    ls = (280.460 + 36000.770 * t + 1.914666471 * np.sin(ms) + 0.019994643 * np.sin(2.0 * ms)) * DEG2RAD
    rs = AU * (1.000140612 - 0.016708617 * np.cos(ms) - 0.000139589 * np.cos(2.0 * ms))
    sun = np.array([rs * np.cos(ls), rs * cos_e * np.sin(ls), rs * sin_e * np.sin(ls)])

    # Moon
    lm = (
        218.32 + 481267.883 * t + 6.29 * np.sin(f[0]) - 1.27 * np.sin(f[0] - 2.0 * f[3])
        + 0.66 * np.sin(2.0 * f[3]) + 0.21 * np.sin(2.0 * f[0]) - 0.19 * np.sin(f[1])
        - 0.11 * np.sin(2.0 * f[2])
    ) * DEG2RAD
    pm = (
        5.13 * np.sin(f[2]) + 0.28 * np.sin(f[0] + f[2]) - 0.28 * np.sin(f[2] - f[0])
        - 0.17 * np.sin(f[2] - 2.0 * f[3])
    ) * DEG2RAD
    par = (
        0.9508 + 0.0518 * np.cos(f[0]) + 0.0095 * np.cos(f[0] - 2.0 * f[3])
        + 0.0078 * np.cos(2.0 * f[3]) + 0.0028 * np.cos(2.0 * f[0])
    ) * DEG2RAD
    rm = WGS84_A / np.sin(par)
    sl, cl = np.sin(lm), np.cos(lm)
    sp, cp = np.sin(pm), np.cos(pm)
    moon = np.array(
        [rm * cp * cl, rm * (cos_e * cp * sl - sin_e * sp), rm * (sin_e * cp * sl + cos_e * sp)]
    )
    return sun, moon


def sun_moon_ecef(t_gpst, ut1_minus_utc: float = 0.0) -> Tuple[np.ndarray, np.ndarray]:
    """Geocentric Sun and Moon positions [m] in the Earth-fixed frame.

    The rotation uses Greenwich mean sidereal time only (nutation and polar
    motion are far below the accuracy of the series).
    """
    sun, moon = sun_moon_inertial(t_gpst)
    g = float(gtime.gmst(t_gpst, ut1_minus_utc))
    c, s = np.cos(g), np.sin(g)
    rot = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    return rot @ sun, rot @ moon
