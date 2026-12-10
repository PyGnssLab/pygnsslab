"""Coordinate transformations: ECEF, geodetic, local topocentric frames.

All functions are vectorised: positions are arrays whose last axis has
length 3.  Angles are in radians unless the function name says otherwise.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from .constants import WGS84_A, WGS84_E2, WGS84_F


def geodetic_to_ecef(lat, lon, h, a: float = WGS84_A, f: float = WGS84_F) -> np.ndarray:
    """Geodetic latitude, longitude [rad] and ellipsoidal height [m] to ECEF."""
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    h = np.asarray(h, dtype=float)
    e2 = f * (2.0 - f)
    sl, cl = np.sin(lat), np.cos(lat)
    n = a / np.sqrt(1.0 - e2 * sl * sl)
    x = (n + h) * cl * np.cos(lon)
    y = (n + h) * cl * np.sin(lon)
    z = (n * (1.0 - e2) + h) * sl
    return np.stack([x, y, z], axis=-1)


def ecef_to_geodetic(xyz, a: float = WGS84_A, f: float = WGS84_F) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ECEF to geodetic latitude, longitude [rad] and ellipsoidal height [m].

    Fixed-point iteration on the latitude; converges to well below 0.01 mm for
    any point from the Earth's centre region to GNSS orbit height.
    """
    xyz = np.asarray(xyz, dtype=float)
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    e2 = f * (2.0 - f)
    p = np.hypot(x, y)
    lon = np.arctan2(y, x)
    lat = np.arctan2(z, p * (1.0 - e2))
    for _ in range(8):
        sl = np.sin(lat)
        n = a / np.sqrt(1.0 - e2 * sl * sl)
        lat = np.arctan2(z + e2 * n * sl, p)
    sl = np.sin(lat)
    n = a / np.sqrt(1.0 - e2 * sl * sl)
    cl = np.cos(lat)
    # height formula that stays well conditioned near the poles
    h = np.where(np.abs(cl) > 1e-6, p / np.where(np.abs(cl) > 1e-6, cl, 1.0) - n, np.abs(z) / np.maximum(np.abs(sl), 1e-12) - n * (1.0 - e2))
    return lat, lon, h


def enu_rotation(lat: float, lon: float) -> np.ndarray:
    """3x3 matrix R such that ``enu = R @ d_ecef`` at geodetic (lat, lon)."""
    sl, cl = np.sin(lat), np.cos(lat)
    so, co = np.sin(lon), np.cos(lon)
    return np.array(
        [
            [-so, co, 0.0],
            [-sl * co, -sl * so, cl],
            [cl * co, cl * so, sl],
        ]
    )


def ecef_to_enu(d_xyz, lat: float, lon: float) -> np.ndarray:
    """Rotate ECEF difference vectors into local east, north, up."""
    return np.asarray(d_xyz, dtype=float) @ enu_rotation(lat, lon).T


def enu_to_ecef(enu, lat: float, lon: float) -> np.ndarray:
    """Rotate local east, north, up vectors into ECEF differences."""
    return np.asarray(enu, dtype=float) @ enu_rotation(lat, lon)


def azimuth_elevation(receiver_xyz, sat_xyz) -> Tuple[np.ndarray, np.ndarray]:
    """Azimuth (clockwise from north, 0..2pi) and elevation of satellites.

    ``receiver_xyz`` is a single ECEF position, ``sat_xyz`` an array (..., 3).
    """
    receiver_xyz = np.asarray(receiver_xyz, dtype=float)
    lat, lon, _ = ecef_to_geodetic(receiver_xyz)
    enu = ecef_to_enu(np.asarray(sat_xyz, dtype=float) - receiver_xyz, float(lat), float(lon))
    e, n, u = enu[..., 0], enu[..., 1], enu[..., 2]
    az = np.mod(np.arctan2(e, n), 2.0 * np.pi)
    el = np.arctan2(u, np.hypot(e, n))
    return az, el


def geocentric_latitude(xyz) -> np.ndarray:
    xyz = np.asarray(xyz, dtype=float)
    return np.arctan2(xyz[..., 2], np.hypot(xyz[..., 0], xyz[..., 1]))


def rot1(angle: float) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def rot2(angle: float) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]])


def rot3(angle: float) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def dms_string(angle_rad: float, is_lat: bool = True) -> str:
    """Format an angle as degrees, minutes, seconds with hemisphere letter."""
    deg = abs(angle_rad) * 180.0 / np.pi
    d = int(deg)
    m = int((deg - d) * 60.0)
    s = (deg - d - m / 60.0) * 3600.0
    hemi = ("N" if angle_rad >= 0 else "S") if is_lat else ("E" if angle_rad >= 0 else "W")
    return f"{d:3d}° {m:02d}' {s:08.5f}\" {hemi}"
