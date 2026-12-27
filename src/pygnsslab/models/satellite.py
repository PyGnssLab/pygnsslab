"""Satellite related models: nominal attitude, eclipse detection, phase
wind-up, antenna phase centre corrections, relativistic effects.

References
----------
* Wu et al. (1993), doi:10.1007/BF03655303
* Montenbruck et al. (2015), doi:10.1016/j.asr.2015.06.019
* Petit and Luzum (2010), https://www.iers.org/iers/en/publications/technicalnotes/tn36

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np

from ..constants import C, GM_EARTH, OMEGA_EARTH, WGS84_A
from ..coords import ecef_to_geodetic, enu_rotation


def nominal_attitude(sat_pos: np.ndarray, sun: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Body-fixed unit vectors of yaw-steering satellites in ECEF.

    ``z`` points to the Earth's centre, ``y`` along the solar panel axis
    (perpendicular to the Sun direction) and ``x`` completes the right-handed
    system, pointing towards the hemisphere containing the Sun (the IGS
    convention).

    Parameters
    ----------
    sat_pos : (n, 3) satellite positions [m]
    sun : geocentric Sun position [m]
    """
    sat_pos = np.atleast_2d(np.asarray(sat_pos, dtype=float))
    ez = -sat_pos / np.linalg.norm(sat_pos, axis=1)[:, None]
    es = np.asarray(sun, dtype=float)[None, :] - sat_pos
    es = es / np.linalg.norm(es, axis=1)[:, None]
    ey = np.cross(ez, es)
    norm = np.linalg.norm(ey, axis=1)
    # Sun exactly on the Earth-satellite line: the yaw angle is undefined,
    # take any direction perpendicular to z
    degenerate = norm < 1e-9
    if np.any(degenerate):
        ey[degenerate] = np.cross(ez[degenerate], np.array([0.0, 0.0, 1.0]))
        norm = np.linalg.norm(ey, axis=1)
    ey = ey / norm[:, None]
    ex = np.cross(ey, ez)
    return ex, ey, ez


def in_eclipse(sat_pos: np.ndarray, sun: np.ndarray, radius: float = WGS84_A) -> np.ndarray:
    """True for satellites inside the Earth's cylindrical shadow."""
    sat_pos = np.atleast_2d(np.asarray(sat_pos, dtype=float))
    es = np.asarray(sun, dtype=float) / np.linalg.norm(sun)
    along = sat_pos @ es
    perp = np.linalg.norm(sat_pos - along[:, None] * es[None, :], axis=1)
    return (along < 0.0) & (perp < radius)


def sun_elevation_beta(sat_pos: np.ndarray, sat_vel: np.ndarray, sun: np.ndarray) -> np.ndarray:
    """Elevation of the Sun above the orbital plane (beta angle) [rad].

    ``sat_vel`` must be the ECEF velocity; the Earth rotation term is added
    internally to obtain the orbit normal.
    """
    sat_pos = np.atleast_2d(np.asarray(sat_pos, dtype=float))
    v = np.atleast_2d(np.asarray(sat_vel, dtype=float)).copy()
    v[:, 0] -= OMEGA_EARTH * sat_pos[:, 1]
    v[:, 1] += OMEGA_EARTH * sat_pos[:, 0]
    n = np.cross(sat_pos, v)
    n = n / np.linalg.norm(n, axis=1)[:, None]
    es = np.asarray(sun, dtype=float) / np.linalg.norm(sun)
    return np.arcsin(np.clip(n @ es, -1.0, 1.0))


def phase_windup(
    receiver_xyz: np.ndarray,
    sat_pos: np.ndarray,
    ex_sat: np.ndarray,
    ey_sat: np.ndarray,
    previous: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Carrier phase wind-up in cycles (Wu et al. 1993).

    Parameters
    ----------
    receiver_xyz : receiver position [m]
    sat_pos : (n, 3) satellite positions [m]
    ex_sat, ey_sat : (n, 3) satellite body x and y unit vectors
    previous : wind-up of the previous epoch for the same satellites (NaN
        for new ones); used to keep the correction continuous across turns.
    """
    receiver_xyz = np.asarray(receiver_xyz, dtype=float)
    sat_pos = np.atleast_2d(np.asarray(sat_pos, dtype=float))
    lat, lon, _ = ecef_to_geodetic(receiver_xyz)
    rot = enu_rotation(float(lat), float(lon))
    exr = rot[1]        # north
    eyr = -rot[0]       # west
    k = receiver_xyz[None, :] - sat_pos
    k = k / np.linalg.norm(k, axis=1)[:, None]      # satellite -> receiver
    ds = ex_sat - k * np.sum(k * ex_sat, axis=1)[:, None] - np.cross(k, ey_sat)
    dr = exr[None, :] - k * (k @ exr)[:, None] + np.cross(k, np.broadcast_to(eyr, k.shape))
    cosp = np.sum(ds * dr, axis=1) / (np.linalg.norm(ds, axis=1) * np.linalg.norm(dr, axis=1))
    ph = np.arccos(np.clip(cosp, -1.0, 1.0)) / (2.0 * np.pi)
    sign = np.sum(k * np.cross(ds, dr), axis=1)
    ph = np.where(sign < 0.0, -ph, ph)
    if previous is not None:
        prev = np.asarray(previous, dtype=float)
        ok = np.isfinite(prev)
        ph = np.where(ok, ph + np.floor(np.where(ok, prev, 0.0) - ph + 0.5), ph)
    return ph


def shapiro_delay(receiver_xyz: np.ndarray, sat_pos: np.ndarray) -> np.ndarray:
    """Relativistic signal propagation delay in the Earth's gravity field [m]."""
    rr = np.linalg.norm(receiver_xyz)
    rs = np.linalg.norm(sat_pos, axis=-1)
    rho = np.linalg.norm(np.asarray(sat_pos) - np.asarray(receiver_xyz), axis=-1)
    return 2.0 * GM_EARTH / (C * C) * np.log((rs + rr + rho) / (rs + rr - rho))


def sagnac_rotate(sat_pos: np.ndarray, travel_time) -> np.ndarray:
    """Rotate satellite positions given in the ECEF frame of the emission
    epoch into the ECEF frame of the reception epoch."""
    ang = OMEGA_EARTH * np.asarray(travel_time, dtype=float)
    c, s = np.cos(ang), np.sin(ang)
    out = np.array(sat_pos, dtype=float, copy=True)
    x, y = sat_pos[..., 0], sat_pos[..., 1]
    out[..., 0] = c * x + s * y
    out[..., 1] = -s * x + c * y
    return out


def satellite_pco_ecef(pco_body: np.ndarray, ex: np.ndarray, ey: np.ndarray, ez: np.ndarray) -> np.ndarray:
    """Phase centre offset vector(s) in ECEF from body-frame offsets (n, 3)."""
    return pco_body[:, 0:1] * ex + pco_body[:, 1:2] * ey + pco_body[:, 2:3] * ez


def nadir_angle(receiver_xyz: np.ndarray, sat_pos: np.ndarray) -> np.ndarray:
    """Nadir angle [rad] of the receiver as seen from the satellites."""
    d = np.asarray(receiver_xyz)[None, :] - sat_pos
    d = d / np.linalg.norm(d, axis=1)[:, None]
    ez = -sat_pos / np.linalg.norm(sat_pos, axis=1)[:, None]
    return np.arccos(np.clip(np.sum(d * ez, axis=1), -1.0, 1.0))
