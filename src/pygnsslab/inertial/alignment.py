"""First attitude of an IMU, and times at which the vehicle stands still.

Roll and pitch follow from the direction of gravity.  The heading becomes visible when the
velocity changes: GNSS gives the change in Earth-fixed axes, the accelerometers
the same change in body axes.  :func:`align` compares both over some time and finds the rotation
between the axes by least squares (Wahba's problem).  It needs no assumption about the
direction in which the vehicle moves.

References
----------
* Wahba (1965), doi:10.1137/1007077
* Wu and Pan (2013), doi:10.1109/TAES.2013.6494388

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np

from ..constants import OMEGA_EARTH
from .strapdown import gravitation, increments, orthonormal, rotation, skew

W_EARTH = np.array([0.0, 0.0, OMEGA_EARTH])


class AlignmentError(ValueError):
    """The data do not determine the attitude."""


def _turned(v, angle):
    """Vectors (n, 3) in axes that turned about z by ``-angle`` (n,)."""
    c, s = np.cos(angle), np.sin(angle)
    return np.column_stack([c * v[:, 0] - s * v[:, 1], s * v[:, 0] + c * v[:, 1], v[:, 2]])


def align(
    t_imu: np.ndarray, accel: np.ndarray, gyro: np.ndarray, t: np.ndarray, xyz: np.ndarray, velocity: np.ndarray, sigma: np.ndarray,
    lever: np.ndarray, accel_sigma: float, gyro_sigma: float, heading_sigma: float = np.radians(2.0),
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Attitude at the time ``t[0]``.

    Parameters
    ----------
    t_imu, accel, gyro : measurements of the IMU, the gyroscopes corrected for their known bias
    t : (n,) times of the GNSS velocities
    xyz, velocity : (n, 3) Earth-fixed positions (approximate) and velocities of the antenna
    sigma : (n,) standard deviations of a component of the velocity [m/s]
    lever : antenna seen from the IMU, body axes [m]
    accel_sigma, gyro_sigma : standard deviations of the unknown biases
    heading_sigma : the comparison ends as soon as the heading is known this well [rad]

    Returns
    -------
    matrix from body to Earth-fixed axes, its covariance (small rotations about the Earth-fixed axes), and the number of
    velocities that were used
    """
    n = t.size
    edges = [t[0]]
    for a, b in zip(t[:-1], t[1:]):
        m = max(1, int(np.ceil((b - a) / 0.1 - 1e-6)))
        edges += list(a + (b - a) * np.arange(1, m + 1) / m)
    edges = np.array(edges)
    phi, dv = increments(t_imu, accel, gyro, edges)
    marks = np.searchsorted(edges, t - 1e-6)
    # velocity change due to the specific force, in the body axes of the first epoch
    beta, turn, b = np.zeros((n, 3)), np.eye(3), np.zeros(3)
    turned = np.zeros(n)                                    # largest rotation so far
    most = 0.0
    rate = np.column_stack([np.interp(t, t_imu, gyro[:, k]) for k in range(3)])
    swing = np.zeros((n, 3))                                # velocity of the antenna relative to the IMU
    swing[0] = np.cross(rate[0], lever)
    k = 1
    for i in range(phi.shape[0]):
        b = b + turn @ dv[i]
        turn = turn @ rotation(phi[i])
        if i % 100 == 99:
            turn = orthonormal(turn)
        if i + 1 == marks[k]:
            most = max(most, float(np.sqrt(max(3.0 - np.trace(turn), 0.0))))
            beta[k], swing[k], turned[k] = b, turn @ np.cross(rate[k], lever), most
            k += 1
            if k == n:
                break
    # the same change from GNSS, in axes that do not rotate and agree with the Earth-fixed ones at the first epoch
    angle = OMEGA_EARTH * (t - t[0])
    inertial = _turned(velocity + np.cross(W_EARTH, xyz), angle)
    pull = _turned(np.array([gravitation(x) for x in xyz]), angle)
    pulled = np.vstack([np.zeros(3), np.cumsum(0.5 * (pull[1:] + pull[:-1]) * np.diff(t)[:, None], axis=0)])
    alpha = inertial - inertial[0] - pulled
    body = beta + swing - swing[0]
    since = t - t[0]
    # a constant bias of the accelerometers tilts the result, but the heading does not notice it until the vehicle turns
    noise = sigma ** 2 + sigma[0] ** 2 + (accel_sigma * since * (0.05 + np.minimum(turned, 1.0))) ** 2 + (0.5 * 9.8 * gyro_sigma * since ** 2) ** 2 + 0.02 ** 2
    up = xyz[0] / np.linalg.norm(xyz[0])
    normal, h, used, cov = np.zeros((3, 3)), np.zeros((3, 3)), 0, None
    for k in range(1, n):
        w = 1.0 / noise[k]
        s = skew(alpha[k])
        normal += w * s.T @ s
        h += w * np.outer(alpha[k], body[k])
        used = k + 1
        if k >= 5:
            try:
                # neighbouring values share the errors of the biases and of the first velocity
                cov = np.linalg.inv(normal) * min(k, 20)
            except np.linalg.LinAlgError:
                continue
            if up @ cov @ up < heading_sigma ** 2:
                break
    if cov is None or not up @ cov @ up < (10.0 * heading_sigma) ** 2:
        raise AlignmentError(
            "the heading cannot be determined: it needs changes of the velocity, e.g. a start after a stop; "
            "or give it as InsConfig(heading=...)")
    u, _, vt = np.linalg.svd(h)
    c = u @ np.diag([1.0, 1.0, np.linalg.det(u) * np.linalg.det(vt)]) @ vt
    return c, cov, used


def level(accel: np.ndarray, xyz: np.ndarray, heading: float) -> np.ndarray:
    """Matrix from body to Earth-fixed axes from the mean specific force at rest and a known heading [rad]."""
    from .strapdown import euler_to_matrix, ned_rotation

    f = accel / np.linalg.norm(accel)
    return ned_rotation(xyz).T @ euler_to_matrix(np.arctan2(-f[1], -f[2]), np.arcsin(np.clip(f[0], -1.0, 1.0)), heading)


def activity(t_imu: np.ndarray, accel: np.ndarray, gyro: np.ndarray, times: np.ndarray, width: float = 1.0) -> Tuple[np.ndarray, np.ndarray]:
    """Scatter of the specific force and of the angular rate (norm of the three standard deviations)
    within ``width`` seconds around ``times``."""
    lo, hi = np.searchsorted(t_imu, times - 0.5 * width), np.searchsorted(t_imu, times + 0.5 * width)
    lo, hi = np.minimum(lo, t_imu.size - 2), np.maximum(hi, np.minimum(lo, t_imu.size - 2) + 2)
    out = []
    for x in (accel - accel.mean(axis=0), gyro - gyro.mean(axis=0)):
        s1, s2 = (np.vstack([np.zeros(3), np.cumsum(v, axis=0)]) for v in (x, x * x))
        m = (hi - lo)[:, None]
        var = (s2[hi] - s2[lo]) / m - ((s1[hi] - s1[lo]) / m) ** 2
        out.append(np.sqrt(np.maximum(var, 0.0).sum(axis=1)))
    return out[0], out[1]


def standing(
    t_imu: np.ndarray, accel: np.ndarray, gyro: np.ndarray, times: np.ndarray, t_gnss: np.ndarray, speed: np.ndarray, speed_sigma: np.ndarray,
    width: float = 2.0,
) -> Tuple[np.ndarray, Optional[Tuple[float, float]]]:
    """Whether the vehicle stands still at ``times``.

    How much an IMU trembles at rest depends on the sensor and on the engine.  The limits for the scatter of
    specific force and angular rate within ``width`` seconds are therefore learned from the data: from the epochs at which GNSS
    shows no speed, and so that at most one of 200 epochs with a speed passes.  Where GNSS shows a
    speed, the vehicle does not stand, whatever the IMU says.  Returns the answer and the two limits
    [m/s^2, rad/s], ``None`` if they could not be learned.
    """
    inside = (t_gnss > t_imu[0] + 0.5 * width) & (t_gnss < t_imu[-1] - 0.5 * width)
    good = np.isfinite(speed) & (speed_sigma < 0.1) & inside
    rest, moves = good & (speed < 0.05 + 2.0 * speed_sigma), good & (speed > 0.5)
    if rest.sum() < 10:
        return np.zeros(times.size, dtype=bool), None
    a, g = activity(t_imu, accel, gyro, t_gnss, width)
    la, lg = float(np.percentile(a[rest], 90)), float(np.percentile(g[rest], 90))
    factor = 1.5
    if moves.any():
        factor = min(factor, float(np.percentile(np.maximum(a / la, g / lg)[moves], 0.5)))
    la, lg = factor * la, factor * lg
    at, gt = activity(t_imu, accel, gyro, times, width)
    out = (at < la) & (gt < lg)
    known = np.where(good)[0]
    k = known[np.minimum(np.searchsorted(t_gnss[known], times), known.size - 1)]
    for j in (k, known[np.maximum(np.searchsorted(t_gnss[known], times) - 1, 0)]):
        out &= ~((np.abs(t_gnss[j] - times) < 1.0) & (speed[j] > 0.05 + 3.0 * speed_sigma[j]))
    return out, (la, lg)
