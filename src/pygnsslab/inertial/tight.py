"""An IMU inside the filter of a GNSS engine (tight coupling).

The loose coupling (:mod:`.coupled`) uses positions.  Where few satellites are
visible, a position is poor or missing, and reflected signals make it wrong by metres without a sign.  Here
the errors of the IMU are states of the filter that processes the
observations, together with the ambiguities.  The IMU predicts the antenna position from
one epoch to the next to some centimetres, instead of the 100 m of a receiver that may be anywhere.
Therefore

* one or two satellites already improve the trajectory;
* after an interruption the integers are found again as soon as the phases are back;
* reflected code observations and cycle slips differ from the prediction and are left out.

:class:`InertialMotion` is what the engine sees: how the position states develop, and what else is
known about them at an epoch.

References
----------
* Baarda (1968), doi:10.54419/t8w4sg
* Groves (2013)
* Petovello (2003), doi:10.11575/PRISM/23031

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Iterator, List, Optional, Tuple

import numpy as np

from ..io.imu import ImuData
from ..positioning.solution import PositionSolution
from .coupled import InsConfig, _first_attitude, _gnss, start_covariance
from .alignment import standing
from .navigator import MNT, POS, PSI, VEL, Navigator, kalman_update
from .sensors import imu_noise
from .strapdown import increments, matrix_to_euler, ned_rotation, rotation, skew


class InertialMotion:
    """Motion model of the rover from an IMU.

    Parameters
    ----------
    imu : measurements in the axes forward, right, down
    first : solution of the same receiver without the IMU, with velocities: gives the first attitude, and the
        velocities are used at all epochs
    config : options; those about the GNSS positions have no meaning here
    """

    def __init__(self, imu: ImuData, first: PositionSolution, config: InsConfig):
        cfg = self.config = config
        self.imu, self.noise = imu, imu_noise(cfg.noise)
        self.t0 = imu.epochs[0]
        self.imu_t = (imu.epochs - self.t0).astype(np.int64) / 1e9
        lever = np.asarray(cfg.lever_arm, dtype=float)
        t, xyz, cov, ok, vel, vsig, own = _gnss(first, cfg, self.t0)
        fine = np.arange(self.imu_t[0], self.imu_t[-1], 0.5)
        still, limits = np.zeros(fine.size, dtype=bool), None
        inside = (t >= self.imu_t[0]) & (t <= self.imu_t[-1])
        if cfg.zero_velocity:
            speed = np.linalg.norm(vel, axis=1)
            if not own:
                speed = np.where(speed < 2.0 * vsig, 0.0, speed)
            still, limits = standing(self.imu_t, imu.accel, imu.gyro, fine, t[inside], speed[inside],
                                     vsig[inside] if own else np.minimum(vsig[inside], 0.09))
        k, c, p_att, bias, bias_sigma = _first_attitude(self.imu_t, imu, t, xyz, ok, vel, vsig, self.noise, cfg, (fine, still), lever)
        v = vel[k] if np.isfinite(vel[k]).all() else np.zeros(3)
        self.nav = Navigator(self.noise, xyz[k] - c @ lever, v, c, bias, lever, cfg.vehicle, cfg.rear_axle)
        n = self.n = self.nav.n
        self._p0 = start_covariance(n, p_att, 4.0 * vsig[k] ** 2 if np.isfinite(vsig[k]) else 100.0, np.eye(3), bias_sigma, self.noise.si()[5])
        #: order of the states in the engine: position first
        self.others = np.concatenate([np.arange(0, 6), np.arange(9, n)])
        self.order = np.concatenate([np.arange(6, 9), self.others])
        self.begin = first.epochs[k]
        self._offset = (first.reception_epochs() - first.epochs).astype(np.int64) / 1e9
        self._first = first
        self._still, self._limits = (fine, still), limits
        self._velocity = {int(e): (vel[i], vsig[i]) for i, e in enumerate(first.epochs.astype("datetime64[ns]").astype(np.int64))
                          if own and cfg.use_velocity and np.isfinite(vel[i]).all()}
        self.now: Optional[float] = None
        self._fixed_since: Optional[float] = None
        self.track: List[tuple] = []
        self.count = dict(velocity=0, standing=0, vehicle=0)

    # ---- time ---------------------------------------------------------------
    def _seconds(self, epoch) -> float:
        """Time of an epoch of the engine in the time of the IMU; the clock error of the receiver is taken from the first solution."""
        e = self._first.epochs
        i = min(int(np.searchsorted(e, epoch)), e.size - 1)
        return float((epoch.astype("datetime64[ns]") - self.t0).astype(np.int64)) / 1e9 + float(self._offset[i])

    @property
    def running(self) -> bool:
        return self.now is not None

    def covers(self, epoch) -> bool:
        """Whether the IMU data reach the epoch."""
        return self._seconds(epoch) <= self.imu_t[-1]

    # ---- called by the engine -------------------------------------------------
    # ``x``, ``p``: state and covariance of the engine; ``ride``: indices of the position and of the other states
    # of the motion in them.  The other states are errors: they are zero whenever the engine goes on.

    def advance(self, epoch, x, p, ride) -> np.ndarray:
        """Time update of the motion states, in place; returns their transition matrix."""
        x[:3], link, q = self.predict(epoch)
        p[ride, :] = link @ p[ride, :]
        p[:, ride] = p[:, ride] @ link.T
        p[np.ix_(ride, ride)] += q
        return link

    def _hand_over(self, x, ride) -> np.ndarray:
        found = x[ride[3:]].copy()
        self.correct(x[:3], found)
        x[ride[3:]] = 0.0
        return found

    def settle(self, epoch, x, p, ride):
        """After the observations: take over the estimated errors and use what else is known at the epoch.
        Returns state, covariance and the sum of the errors."""
        total = self._hand_over(x, ride)
        for z, hm, r, limit in self.equations(epoch):
            h = np.zeros((z.size, x.size))
            h[:, ride] = hm
            dx, p, _ = kalman_update(p, z, h, r, limit)
            x = x + dx
            total += self._hand_over(x, ride)
        return x, p, total

    def board(self, epoch, x, p, p_pred, ride) -> np.ndarray:
        """First epoch of the motion: covariances of its states, in place; returns the sum of the errors (zero)."""
        extra = ride[3:]
        start = self.start(epoch, x[:3])
        for m in (p, p_pred):
            m[extra, :], m[:, extra] = 0.0, 0.0
            m[np.ix_(extra, extra)] = start
        x[extra] = 0.0
        self._fixed_since = None
        return np.zeros(extra.size)

    def keep_integers(self, epoch, x, p, ride, result, ambiguities, total):
        """Go on with the integers of ``result`` once the ambiguities have been fixed for some time; a little noise lets the
        filter leave them again."""
        if result is None:
            self._fixed_since = None
            return x, p, total
        if self._fixed_since is None:
            self._fixed_since = self.now
        if not self.config.hold_time or self.now - self._fixed_since < self.config.hold_time:
            return x, p, total
        x, p = result.x.copy(), result.cov(np.arange(x.size))
        p = 0.5 * (p + p.T)
        p[ambiguities, ambiguities] += self.config.hold_sigma ** 2
        return x, p, total + self._hand_over(x, ride)

    def doubt(self, p) -> None:
        """The prediction was wrong: the position is no longer known well (in place)."""
        p[np.arange(3), np.arange(3)] += 1.0
        self._fixed_since = None

    @property
    def size(self) -> int:
        """Number of states besides the position."""
        return self.others.size

    def _to_antenna(self) -> np.ndarray:
        """Errors with the position of the antenna instead of that of the IMU."""
        m = np.eye(self.n)
        m[POS, PSI] = -skew(self.nav.arm)
        return m

    def start(self, epoch, xyz) -> np.ndarray:
        """Begin at an epoch whose position is known; returns the covariance of the other states."""
        self.now = self._seconds(epoch)
        self.nav.r = np.asarray(xyz, dtype=float) - self.nav.arm
        return self._p0[np.ix_(self.others, self.others)]

    def predict(self, epoch) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Position of the antenna at the next epoch, transition matrix of the states (position first) and the noise added."""
        end = self._seconds(epoch)
        steps = max(1, int(np.ceil((end - self.now) / self.config.step - 1e-6)))
        edges = np.linspace(self.now, end, steps + 1)
        phi, dv = increments(self.imu_t, self.imu.accel, self.imu.gyro, edges)
        n = self.n
        before = self._to_antenna()
        before[POS, PSI] *= -1.0                            # inverse
        f, q = np.eye(n), np.zeros((n, n))
        for a, b, dt in zip(phi, dv, np.diff(edges)):
            fi, qi = self.nav.step(a, b, float(dt))
            f = fi @ f
            q = fi @ q @ fi.T
            q[np.arange(n), np.arange(n)] += qi
        after = self._to_antenna()
        f, q = after @ f @ before, after @ q @ after.T
        self.now = end
        o = np.ix_(self.order, self.order)
        return self.nav.antenna, f[o], q[o]

    def screen(self, h, z, r, p, clocks: slice, n_code: int) -> Optional[np.ndarray]:
        """Observations that contradict the prediction and the other observations.

        ``h``, ``z``, ``r``: design matrix, misclosures and variances (first ``n_code`` codes, then phases), ``p``:
        predicted covariance, ``clocks``: columns of the receiver clocks, about which nothing is known.
        Returns a mask, or ``None`` if most phases contradict the prediction.  Each value is compared with what the prediction and all others say about it, in units of the
        standard deviation of this difference (w-test); the worst one is taken away until all are within the limit."""
        limit = self.config.screen_sigma
        out = np.zeros(z.size, dtype=bool)
        if not limit:
            return out
        hc = h[:, clocks]
        hc = hc[:, np.abs(hc).any(axis=0)]
        others = h.copy()
        others[:, clocks] = 0.0
        s = others @ p @ others.T
        s[np.diag_indices_from(s)] += r
        try:
            w = np.linalg.inv(s)
            wc = w @ hc
            q = w - wc @ np.linalg.solve(hc.T @ wc, wc.T)
        except np.linalg.LinAlgError:
            return out
        t = q @ z
        left = np.maximum(np.diag(q).copy(), 1e-12)
        redundant = left * np.diag(s) > 1e-3                # values that nothing else controls cannot be judged
        for _ in range(z.size):
            size = np.where(out | ~redundant, 0.0, np.abs(t) / np.sqrt(left))
            i = int(np.argmax(size))
            if size[i] <= limit:
                break
            out[i] = True
            c = q[:, i] / q[i, i]
            t = t - c * t[i]
            q = q - np.outer(c, q[i])
            left = np.maximum(np.diag(q).copy(), 1e-12)
            redundant &= left * np.diag(s) > 1e-3
        phases = out[n_code:]
        if phases.mean() > 0.5:                             # not all of them can be wrong: it is the prediction
            self.count["distrusted"] = self.count.get("distrusted", 0) + 1
            return None
        self.count["screened_code"] = self.count.get("screened_code", 0) + int(out[:n_code].sum())
        self.count["screened_phase"] = self.count.get("screened_phase", 0) + int(phases.sum())
        return out

    def equations(self, epoch) -> Iterator[tuple]:
        """What is known at the epoch besides the observations: misclosure, design matrix, covariance, limit.

        Every equation is made with the trajectory as corrected by the ones before."""
        cfg, t = self.config, self.now
        rate = np.array([np.interp(t, self.imu_t[a:b], self.imu.gyro[a:b, k]) for a, b in [self._around(t, 0.1)] for k in range(3)])
        known = self._velocity.get(int(epoch.astype("datetime64[ns]").astype(np.int64)))
        if known is not None:
            self.count["velocity"] += 1
            yield self._ordered(self.nav.velocity_equation(known[0], known[1], rate), cfg.outlier_sigma)
        if np.interp(t, *(np.asarray(u, dtype=float) for u in self._still)) > 0.99:
            a, b = self._around(t, 0.5)
            self.count["standing"] += 1
            yield self._ordered(self.nav.standing_equation(self.imu.gyro[a:b].mean(axis=0), cfg.zero_velocity_sigma), 5.0)
        elif cfg.vehicle:
            e = self.nav.vehicle_equation(rate, cfg.vehicle_sigma)
            if e is not None:
                self.count["vehicle"] += 1
                yield self._ordered(e, cfg.outlier_sigma)

    def _around(self, t: float, width: float) -> Tuple[int, int]:
        a, b = int(np.searchsorted(self.imu_t, t - width)), int(np.searchsorted(self.imu_t, t + width))
        return max(a - 1, 0), min(max(b + 1, a + 2), self.imu_t.size)

    def _ordered(self, equation, limit: float) -> tuple:
        z, h, r = equation
        back = self._to_antenna()
        back[POS, PSI] *= -1.0
        return z, (h @ back)[:, self.order], r, limit

    def correct(self, xyz, others) -> None:
        """Take over the estimated antenna position and the estimated errors of the other states."""
        dx = np.zeros(self.n)
        dx[self.others] = others
        self.nav.correct(dx)
        self.nav.r = np.asarray(xyz, dtype=float) - self.nav.arm

    # ---- results ----------------------------------------------------------------
    def remember(self, k: int, p: np.ndarray, total: np.ndarray) -> None:
        """Keep the trajectory of epoch number ``k``: covariance of the states (position first), and the
        errors that were removed from the prediction."""
        nav, t = self.nav, self.now
        a, b = self._around(t, 0.1)
        rate = np.array([np.interp(t, self.imu_t[a:b], self.imu.gyro[a:b, i]) for i in range(3)])
        self.track.append((k, nav.v.copy(), nav.c.copy(), np.concatenate([nav.bias_gyro, nav.bias_accel]), nav.mount.copy(),
                           np.array(p), np.array(total), rate))

    def smoothed(self, states: dict) -> None:
        """Replace the kept trajectory by the smoothed one; ``states``: epoch number -> state (errors relative to
        the prediction) and covariance, position first."""
        out = []
        for k, v, c, bias, mount, p, total, rate in self.track:
            if k in states:
                x, p = states[k]
                dx = np.zeros(self.n)
                dx[self.others] = x[3:] - total
                c, v, bias = rotation(dx[PSI]) @ c, v + dx[VEL], bias + dx[9:15]
                mount = mount + dx[MNT] if self.n > 15 else mount
            out.append((k, v, c, bias, mount, p, total, rate))
        self.track = out

    def fill(self, sol: PositionSolution) -> None:
        """Velocity, attitude and biases in ``extra`` and ``info`` of the solution."""
        n = sol.epochs.size
        ex = sol.extra
        names = ("roll", "pitch", "heading", "roll_sigma", "pitch_sigma", "heading_sigma", "speed", "velocity_east", "velocity_north", "velocity_up")
        for name in names:
            ex[name] = np.full(n, np.nan)
        ex["velocity"], ex["velocity_sigma"] = np.full((n, 3), np.nan), np.full((n, 3), np.nan)
        for k, v, c, bias, mount, p, _, rate in self.track:
            r = sol.xyz[k]
            if not np.isfinite(r).all():
                continue
            ned = ned_rotation(r)
            ex["velocity"][k] = v + c @ np.cross(rate - bias[:3], self.nav.lever)
            u = ned @ ex["velocity"][k]
            ex["velocity_north"][k], ex["velocity_east"][k], ex["velocity_up"][k] = u[0], u[1], -u[2]
            ex["speed"][k] = np.hypot(u[0], u[1])
            a, b, h = matrix_to_euler(ned @ c)
            ex["roll"][k], ex["pitch"][k], ex["heading"][k] = np.degrees(a), np.degrees(b), np.degrees(h)
            q = ned @ p[3:6, 3:6] @ ned.T
            s = np.array([[np.cos(h), np.sin(h), 0.0], [-np.sin(h), np.cos(h), 0.0], [0.0, 0.0, 1.0]])
            d = np.degrees(np.sqrt(np.maximum(np.diag(s @ q @ s.T), 0.0)))
            ex["roll_sigma"][k], ex["pitch_sigma"][k], ex["heading_sigma"][k] = d
            ex["velocity_sigma"][k] = np.sqrt(np.maximum(np.diag(p)[6:9], 0.0))
        if self.track:
            bias, mount = self.track[-1][3], self.track[-1][4]
            sol.info.update(gyro_bias=np.degrees(bias[:3]) * 3600.0, accel_bias=bias[3:] / 9.80665e-3)
            if self.n > 15:
                sol.info["mounting_angles"] = np.degrees(mount)
        sol.info.update(imu=self.imu.name, lever_arm=[float(x) for x in self.nav.lever], inertial_updates=self.count, standing_limits=self._limits)
