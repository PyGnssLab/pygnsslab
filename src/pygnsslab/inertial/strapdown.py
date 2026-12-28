"""Strapdown inertial navigation in the Earth-fixed frame.

An inertial measurement unit (IMU) that is fixed to a vehicle measures the
rotation of the vehicle and the *specific force*, the acceleration without the
gravitational attraction.  From a known start the position follows by
integration::

    C' = C [w x] - [W x] C          attitude, body to Earth-fixed axes
    v' = C f + g(r) - 2 W x v       velocity
    r' = v                          position

with the measured angular rate ``w`` and specific force ``f``, the rotation
``W`` of the Earth and gravity ``g``.

The measurements are first summed up over short intervals (:func:`increments`),
together with the corrections for the rotation during the interval (coning and
sculling), so that the slower loop over the intervals (:func:`advance`) loses nothing.

Body axes are forward, right, down.

References
----------
* Savage (1998a), doi:10.2514/2.4228
* Savage (1998b), doi:10.2514/2.4242
* Groves (2013)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from ..constants import GM_EARTH, OMEGA_EARTH, WGS84_A
from ..coords import ecef_to_geodetic, enu_rotation

#: zonal coefficients of the normal gravity field of WGS84
_J2, _J4 = 1.08262982131e-3, -2.37091120053e-6
#: east, north, up -> north, east, down
_NED = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])


def skew(v) -> np.ndarray:
    """Matrix ``S`` with ``S @ u = v x u``."""
    x, y, z = v
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def rotation(phi) -> np.ndarray:
    """Rotation matrix of a rotation vector [rad]."""
    x, y, z = phi
    a2 = x * x + y * y + z * z
    if a2 < 1e-8:
        s, c = 1.0 - a2 / 6.0, 0.5 - a2 / 24.0
    else:
        a = a2 ** 0.5
        s, c = np.sin(a) / a, (1.0 - np.cos(a)) / a2
    return np.array([
        [1.0 - c * (y * y + z * z), c * x * y - s * z, c * x * z + s * y],
        [c * x * y + s * z, 1.0 - c * (x * x + z * z), c * y * z - s * x],
        [c * x * z - s * y, c * y * z + s * x, 1.0 - c * (x * x + y * y)],
    ])


def gravitation(r) -> np.ndarray:
    """Attraction of the Earth [m/s^2] at an Earth-fixed position, normal field of WGS84."""
    x, y, z = (float(u) for u in r)
    r2 = x * x + y * y + z * z
    s2, q = z * z / r2, WGS84_A * WGS84_A / r2
    j2, j4 = 1.5 * _J2 * q, 1.875 * _J4 * q * q
    k = -GM_EARTH / (r2 * r2 ** 0.5)
    h = k * (1.0 + j2 * (1.0 - 5.0 * s2) - j4 * (1.0 - 14.0 * s2 + 21.0 * s2 * s2))
    v = k * (1.0 + j2 * (3.0 - 5.0 * s2) - j4 * (5.0 - 70.0 / 3.0 * s2 + 21.0 * s2 * s2))
    return np.array([h * x, h * y, v * z])


def gravity(r) -> np.ndarray:
    """Gravity [m/s^2]: attraction and centrifugal acceleration."""
    g = gravitation(r)
    g[0] += OMEGA_EARTH ** 2 * r[0]
    g[1] += OMEGA_EARTH ** 2 * r[1]
    return g


def euler_to_matrix(roll, pitch, heading) -> np.ndarray:
    """Body axes to north, east, down; angles [rad]."""
    cr, sr, cp, sp, ch, sh = np.cos(roll), np.sin(roll), np.cos(pitch), np.sin(pitch), np.cos(heading), np.sin(heading)
    return np.array([
        [cp * ch, sr * sp * ch - cr * sh, cr * sp * ch + sr * sh],
        [cp * sh, sr * sp * sh + cr * ch, cr * sp * sh - sr * ch],
        [-sp, sr * cp, cr * cp],
    ])


def matrix_to_euler(c) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Roll, pitch and heading [rad] of matrices (..., 3, 3) from body axes to north, east, down."""
    c = np.asarray(c)
    return (np.arctan2(c[..., 2, 1], c[..., 2, 2]), -np.arcsin(np.clip(c[..., 2, 0], -1.0, 1.0)),
            np.arctan2(c[..., 1, 0], c[..., 0, 0]) % (2.0 * np.pi))


def ned_rotation(r) -> np.ndarray:
    """Matrix from Earth-fixed axes to north, east, down at a position."""
    lat, lon, _ = ecef_to_geodetic(r)
    return _NED @ enu_rotation(float(lat), float(lon))


def increments(t: np.ndarray, accel: np.ndarray, gyro: np.ndarray, edges: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Sums of the measurements between the times ``edges``.

    Parameters
    ----------
    t : (n,) times of the measurements [s], increasing
    accel, gyro : (n, 3) specific force [m/s^2] and angular rate [rad/s]
    edges : (m + 1,) increasing times within ``t``; intervals of 0.1 s or less

    Returns
    -------
    rotation vectors (m, 3) [rad], and changes of the velocity (m, 3) [m/s] in
    the body axes at the beginning of every interval
    """
    if edges[0] < t[0] - 1e-9 or edges[-1] > t[-1] + 1e-9:
        raise ValueError("the intervals reach beyond the measurements")
    inside = (t > edges[0]) & (t < edges[-1])
    tu = np.unique(np.concatenate([edges, t[inside]]))
    w = np.column_stack([np.interp(tu, t, gyro[:, k]) for k in range(3)])
    f = np.column_stack([np.interp(tu, t, accel[:, k]) for k in range(3)])
    dt = np.diff(tu)[:, None]
    da, dv = 0.5 * (w[1:] + w[:-1]) * dt, 0.5 * (f[1:] + f[:-1]) * dt
    first = np.searchsorted(tu, edges[:-1])
    count = np.diff(np.append(first, dt.shape[0]))
    before = np.vstack([np.zeros(3), np.cumsum(da, axis=0)])[:-1]
    before -= np.repeat(before[first], count, axis=0)       # rotation since the beginning of the interval
    coning = 0.5 * np.cross(before, da) + np.cross(w[:-1], w[1:]) * dt ** 2 / 12.0
    middle = before + 0.5 * da
    turned = np.cross(middle, dv)
    dv = dv + turned + 0.5 * np.cross(middle, turned)
    return np.add.reduceat(da + coning, first, axis=0), np.add.reduceat(dv, first, axis=0)


def advance(r, v, c, phi, dv, dt: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """One interval of the navigation equations.

    ``phi`` and ``dv`` are corrected increments of :func:`increments`.  Returns
    the new position, velocity and attitude, and the change of the velocity due
    to the specific force in Earth-fixed axes.
    """
    turn = OMEGA_EARTH * dt
    # Earth-fixed axes turn during the interval: half of it for the velocity, all of it for the attitude
    h = 0.5 * turn
    force = c @ dv
    force = np.array([force[0] + h * force[1], force[1] - h * force[0], force[2]])
    middle = r + 0.5 * dt * v
    g = gravity(middle)
    vm = v + 0.5 * (force + g * dt)                         # velocity in the middle, for the Coriolis term
    vn = v + force + np.array([g[0] + 2.0 * OMEGA_EARTH * vm[1], g[1] - 2.0 * OMEGA_EARTH * vm[0], g[2]]) * dt
    cn = c @ rotation(phi)
    cn = np.array([cn[0] + turn * cn[1] - 0.5 * turn * turn * cn[0], cn[1] - turn * cn[0] - 0.5 * turn * turn * cn[1], cn[2]])
    return r + 0.5 * dt * (v + vn), vn, cn, force


def orthonormal(c) -> np.ndarray:
    """Nearest rotation matrix to a matrix that is one but for rounding."""
    return c @ (1.5 * np.eye(3) - 0.5 * (c.T @ c))
