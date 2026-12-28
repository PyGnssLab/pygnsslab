"""The trajectory of an IMU, how its errors develop, and what is known about its motion.

Used by both ways to combine an IMU with GNSS: with the positions
(:mod:`.coupled`) and with the observations (:mod:`.tight`).

Error state (Earth-fixed axes, truth minus estimate): attitude 3, velocity 3, position 3,
biases of the gyroscopes 3 and accelerometers 3, and for vehicles two angles between
the IMU and the direction of motion.

References
----------
* Farrell and Barth (1999)
* Groves (2013)
* Dissanayake et al. (2001), doi:10.1109/70.964672

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from ..constants import GM_EARTH, OMEGA_EARTH
from .sensors import ImuNoise
from .strapdown import advance, orthonormal, rotation, skew

W_EARTH = np.array([0.0, 0.0, OMEGA_EARTH])
PSI, VEL, POS, GYR, ACC, MNT = slice(0, 3), slice(3, 6), slice(6, 9), slice(9, 12), slice(12, 15), slice(15, 17)


class Navigator:
    """Position ``r``, velocity ``v`` and attitude ``c`` (body to Earth-fixed axes) of the IMU, and its biases."""

    def __init__(self, noise: ImuNoise, r, v, c, bias_gyro, lever, vehicle: bool = False, rear_axle=(0.0, 0.0, 0.0)):
        self.ng, self.na, self.gb, self.ab, _, _ = noise.si()
        self.correlation_time = noise.correlation_time
        self.r, self.v, self.c = (np.array(u, dtype=float) for u in (r, v, c))
        self.bias_gyro, self.bias_accel, self.mount = np.array(bias_gyro, dtype=float), np.zeros(3), np.zeros(2)
        self.lever, self.axle = np.asarray(lever, dtype=float), np.asarray(rear_axle, dtype=float)
        self.vehicle = vehicle
        self.n = 17 if vehicle else 15
        self._steps = 0

    # ---- motion ------------------------------------------------------------
    def step(self, phi, dv, dt: float) -> Tuple[np.ndarray, np.ndarray]:
        """One interval with the increments of :func:`~.strapdown.increments`.

        Returns the transition matrix of the errors and the variances that are added."""
        bg, ba = self.bias_gyro, self.bias_accel
        push = dv - ba * dt - 0.5 * np.cross(phi, ba) * dt - 0.5 * np.cross(bg, dv) * dt
        c_old = self.c
        self.r, self.v, self.c, force = advance(self.r, self.v, self.c, phi - bg * dt, push, dt)
        self._steps += 1
        if self._steps % 100 == 0:
            self.c = orthonormal(self.c)
        n = self.n
        f, fx, w = np.eye(n), skew(force), OMEGA_EARTH * dt
        f[0, 1], f[1, 0] = w, -w
        f[3, 4], f[4, 3] = 2.0 * w, -2.0 * w
        f[VEL, PSI] = -fx
        f[POS, PSI] = -0.5 * dt * fx
        f[POS, VEL] = dt * np.eye(3)
        size = float(np.sqrt(self.r @ self.r))
        e = self.r / size
        f[VEL, POS] = -GM_EARTH / size ** 3 * dt * (np.eye(3) - 3.0 * np.outer(e, e))
        cd = c_old * dt
        f[PSI, GYR] = -cd
        f[VEL, GYR] = 0.5 * fx @ cd
        f[VEL, ACC] = -cd
        f[POS, ACC] = -0.5 * dt * cd
        lost = 1.0 - np.exp(-2.0 * dt / self.correlation_time)
        q = np.zeros(n)
        q[PSI], q[VEL], q[GYR], q[ACC] = self.ng ** 2 * dt, self.na ** 2 * dt, self.gb ** 2 * lost, self.ab ** 2 * lost
        if self.vehicle:
            q[MNT] = np.radians(0.1) ** 2 * dt / 3600.0
        return f, q

    def correct(self, dx) -> None:
        """Remove estimated errors."""
        self.c = rotation(dx[PSI]) @ self.c
        self.v, self.r = self.v + dx[VEL], self.r + dx[POS]
        self.bias_gyro, self.bias_accel = self.bias_gyro + dx[GYR], self.bias_accel + dx[ACC]
        if self.vehicle:
            self.mount = self.mount + dx[MNT]

    # ---- antenna -----------------------------------------------------------
    @property
    def arm(self) -> np.ndarray:
        """Vector from the IMU to the antenna, Earth-fixed axes."""
        return self.c @ self.lever

    @property
    def antenna(self) -> np.ndarray:
        return self.r + self.arm

    # ---- equations: misclosure, design matrix, covariance -------------------
    def position_equation(self, xyz, cov):
        """Position of the antenna."""
        h = np.zeros((3, self.n))
        h[:, PSI], h[:, POS] = -skew(self.arm), np.eye(3)
        return xyz - self.antenna, h, cov

    def velocity_equation(self, velocity, sigma: float, rate):
        """Velocity of the antenna; ``rate``: measured angular rate."""
        swing = self.c @ np.cross(rate - self.bias_gyro, self.lever)
        h = np.zeros((3, self.n))
        h[:, PSI], h[:, VEL], h[:, GYR] = -skew(swing), np.eye(3), self.c @ skew(self.lever)
        return velocity - self.v - swing + np.cross(W_EARTH, self.arm), h, np.eye(3) * sigma ** 2

    def standing_equation(self, rate, sigma: float):
        """The vehicle stands: no velocity, and the gyroscopes show the rotation of the Earth and their biases.
        ``rate``: mean of the measured angular rates over a second."""
        h = np.zeros((6, self.n))
        h[:3, VEL], h[3:, GYR] = np.eye(3), np.eye(3)
        z = np.concatenate([-self.v, rate - self.bias_gyro - self.c.T @ W_EARTH])
        return z, h, np.diag([sigma ** 2] * 3 + [self.ng ** 2 + (0.1 * self.gb) ** 2 + (0.2 * OMEGA_EARTH) ** 2] * 3)

    def vehicle_equation(self, rate, sigma: float):
        """A car moves neither sideways nor upwards; ``None`` if it is too slow for this equation."""
        vb = self.c.T @ self.v + np.cross(rate - self.bias_gyro, self.axle)
        if vb[0] <= 1.0:
            return None
        # velocity in the axes of the car: turned by the small angles about down and right
        a = np.array([[-self.mount[0], 1.0, 0.0], [self.mount[1], 0.0, 1.0]])
        h = np.zeros((2, self.n))
        h[:, VEL] = a @ self.c.T
        h[:, PSI] = a @ self.c.T @ skew(self.v)
        h[:, GYR] = a @ skew(self.axle)
        h[0, 15], h[1, 16] = -vb[0], vb[0]
        return -(a @ vb), h, np.eye(2) * sigma ** 2


def kalman_update(p: np.ndarray, z, h, r, limit: float) -> Tuple[np.ndarray, np.ndarray, float]:
    """Change of the state, new covariance, and the weight that the values got.

    Values that differ from the prediction by more than ``limit`` standard deviations (root mean square)
    get a smaller weight, but never none: if the prediction is wrong, they win in the end."""
    ph = p @ h.T
    s = h @ ph + r
    d2 = float(z @ np.linalg.solve(s, z)) / z.size
    weight = 1.0
    if d2 > limit ** 2:
        weight = limit ** 2 / d2
        r = r / weight ** 2
        s = h @ ph + r
    k = np.linalg.solve(s, ph.T).T
    a = np.eye(p.shape[0]) - k @ h
    p = a @ p @ a.T + k @ r @ k.T
    return k @ z, 0.5 * (p + p.T), weight
