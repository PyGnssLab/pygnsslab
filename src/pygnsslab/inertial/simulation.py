"""Measurements that an IMU would give on a known trajectory, for tests and planning."""

from __future__ import annotations

from typing import Optional, Union

import numpy as np

from ..constants import OMEGA_EARTH
from ..io.imu import STANDARD_GRAVITY, ImuData
from .sensors import DEG, ImuNoise, imu_noise
from .strapdown import euler_to_matrix, gravity, ned_rotation


def rotation_vector(c: np.ndarray) -> np.ndarray:
    """Rotation vectors [rad] of matrices (n, 3, 3) that turn by less than half a turn."""
    v = 0.5 * np.stack([c[:, 2, 1] - c[:, 1, 2], c[:, 0, 2] - c[:, 2, 0], c[:, 1, 0] - c[:, 0, 1]], axis=1)
    s = np.linalg.norm(v, axis=1)
    a = np.arctan2(s, 0.5 * (np.trace(c, axis1=1, axis2=2) - 1.0))
    return v * np.where(s > 1e-9, a / np.maximum(s, 1e-12), 1.0)[:, None]


def simulate_imu(epochs, xyz, roll, pitch, heading, noise: Union[None, str, ImuNoise] = None, seed: Optional[int] = None) -> ImuData:
    """Specific force and angular rate on a trajectory.

    Parameters
    ----------
    epochs : (n,) times in constant intervals, at the rate of the IMU
    xyz : (n, 3) Earth-fixed positions of the IMU [m], smooth
    roll, pitch, heading : (n,) attitude [deg]
    noise : class of the IMU or an ``ImuNoise``: adds its noise and biases; ``None``: perfect sensors
    seed : of the random numbers

    The true biases are in the attributes ``true_gyro_bias`` [rad/s] and ``true_accel_bias`` [m/s^2] (n, 3).
    """
    t = np.asarray(epochs).astype("datetime64[ns]")
    dt = float(np.median(np.diff(t).astype(np.int64))) / 1e9
    x = np.asarray(xyz, dtype=float)
    n = t.size
    ned = np.array([ned_rotation(u) for u in x[:: max(1, n // 2000)]])            # changes by 1e-5 degrees per metre
    which = np.minimum(np.arange(n) // max(1, n // 2000), len(ned) - 1)
    c = np.einsum("nji,njk->nik", ned[which], euler_to_matrix(*(np.radians(np.asarray(u, dtype=float)) for u in (roll, pitch, heading))).transpose(2, 0, 1))
    # central differences: the measurement k belongs to the time k
    def slope(u):
        return np.gradient(u, dt, axis=0, edge_order=2)

    v = slope(x)
    a = slope(v)
    w = np.array([0.0, 0.0, OMEGA_EARTH])
    g = np.array([gravity(u) for u in x[:: max(1, n // 2000)]])[which]
    force = np.einsum("nji,nj->ni", c, a - g + 2.0 * np.cross(w, v))
    before, after = np.arange(n) - 1, np.arange(n) + 1
    before[0], after[-1] = 0, n - 1
    turn = rotation_vector(np.einsum("nji,njk->nik", c[before], c[after])) / ((after - before) * dt)[:, None]
    rate = turn + np.einsum("nji,j->ni", c, w)
    bg, ba = np.zeros((n, 3)), np.zeros((n, 3))
    if noise is not None:
        q, rng = imu_noise(noise), np.random.default_rng(seed)
        ng, na, gb, ab, gs, as_ = q.si()
        keep = np.exp(-dt / q.correlation_time)
        for out, slow, start in ((bg, gb, gs), (ba, ab, as_)):
            step = rng.normal(size=(n, 3)) * slow * np.sqrt(1.0 - keep ** 2)
            state = rng.normal(size=3) * slow
            for k in range(n):
                state = keep * state + step[k]
                out[k] = state
            out += rng.normal(size=3) * start
        rate = rate + bg + rng.normal(size=(n, 3)) * ng / np.sqrt(dt)
        force = force + ba + rng.normal(size=(n, 3)) * na / np.sqrt(dt)
    data = ImuData(t, force, rate, "simulated")
    data.true_gyro_bias, data.true_accel_bias = bg, ba
    return data


__all__ = ["DEG", "STANDARD_GRAVITY", "rotation_vector", "simulate_imu"]
