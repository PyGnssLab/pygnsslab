"""Physical and geodetic constants used throughout pygnsslab.

All values are in SI units unless stated otherwise.
"""

from __future__ import annotations

#: Speed of light in vacuum [m/s]
C = 299_792_458.0

# --- Earth -----------------------------------------------------------------
#: WGS84 / GRS80 semi-major axis [m]
WGS84_A = 6_378_137.0
#: WGS84 flattening
WGS84_F = 1.0 / 298.257223563
#: WGS84 first eccentricity squared
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
#: Mean Earth radius used for single-layer ionosphere models [m]
EARTH_RADIUS = 6_371_000.0

#: Geocentric gravitational constant per system (as used in the ICDs) [m^3/s^2]
GM = {
    "G": 3.986005e14,
    "J": 3.986005e14,
    "E": 3.986004418e14,
    "C": 3.986004418e14,
    "I": 3.986005e14,
    "R": 3.9860044e14,
    "S": 3.986005e14,
}
#: Geocentric gravitational constant, IERS 2010 [m^3/s^2]
GM_EARTH = 3.986004418e14
#: Heliocentric gravitational constant [m^3/s^2]
GM_SUN = 1.32712440018e20
#: Selenocentric gravitational constant [m^3/s^2]
GM_MOON = 4.902800066e12

#: Earth rotation rate per system (as used in the ICDs) [rad/s]
OMEGA_E = {
    "G": 7.2921151467e-5,
    "J": 7.2921151467e-5,
    "E": 7.2921151467e-5,
    "I": 7.2921151467e-5,
    "C": 7.292115e-5,
    "R": 7.292115e-5,
    "S": 7.2921151467e-5,
}
#: Nominal Earth rotation rate [rad/s]
OMEGA_EARTH = 7.2921151467e-5

# PZ-90.11 constants for GLONASS orbit integration
PZ90_A = 6_378_136.0
PZ90_GM = 3.9860044e14
PZ90_J2 = 1.0826257e-3
PZ90_OMEGA = 7.292115e-5

#: Astronomical unit [m]
AU = 149_597_870_700.0

#: Relativistic clock correction constant F = -2 sqrt(GM) / c^2 [s / sqrt(m)]
F_REL = -4.442807633e-10

# --- Angles / time ----------------------------------------------------------
import math as _math

DEG2RAD = _math.pi / 180.0
RAD2DEG = 180.0 / _math.pi
AS2RAD = DEG2RAD / 3600.0
SECONDS_PER_DAY = 86400.0
SECONDS_PER_WEEK = 604800.0

#: TEC unit [electrons / m^2]
TECU = 1.0e16
#: First-order ionospheric constant [m^3 / s^2]: delay = K_IONO * TEC / f^2
K_IONO = 40.3082
