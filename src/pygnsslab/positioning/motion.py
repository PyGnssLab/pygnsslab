"""Motion of a rover from epoch to epoch, without other sensors.

Without a motion model the position of a moving receiver is unknown again at every epoch, as if it could have
jumped anywhere.  A car cannot.  Its velocity changes by a few metres per second in a second, so five times per second the next position is
known to a few centimetres before a single satellite has been observed.  This helps where buildings hide the satellites:

* after an interruption of a second or two the ambiguities are found again at once;
* reflected codes and cycle slips contradict the prediction and are left out;
* two or three satellites still improve the position.

:class:`SmoothMotion` assumes that the acceleration is random, but changes gradually: a first-order Gauss-Markov process (Singer, 1970).  The
velocities from Doppler observations, if there are any, are used as well.  :class:`Motion` contains what this model has in common with that of an
inertial sensor (:mod:`pygnsslab.inertial.tight`).

References
----------
* Baarda (1968), doi:10.54419/t8w4sg
* Singer (1970), doi:10.1109/TAES.1970.310128

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from ..coords import ecef_to_geodetic, enu_rotation


@dataclass
class MotionConfig:
    """Options of :class:`SmoothMotion`."""

    #: standard deviation of the acceleration, horizontal and vertical [m/s^2], and time over which it changes [s]
    acceleration: Sequence[float] = (1.5, 0.3)
    acceleration_time: float = 3.0
    #: use the velocities from Doppler observations; their standard deviations are not taken smaller than the floor [m/s].  Typical
    #: errors are 0.1 m/s in a city, but reflections make some of them much larger: 0.05 m/s was too much trust and gave fewer integers
    use_velocity: bool = True
    velocity_floor: float = 0.5
    #: velocities that differ from the prediction by more than this many standard deviations get a smaller weight
    outlier_sigma: float = 3.0
    #: observations that differ from the prediction by more than this many standard deviations are left out (0: none)
    screen_sigma: float = 4.5
    #: the motion begins anew after a longer gap [s]; the model is not used if the epochs are farther apart than this
    max_gap: float = 10.0


def singer(dt: float, tau: float) -> Tuple[np.ndarray, np.ndarray]:
    """Transition matrix of position, velocity and acceleration after ``dt`` [s], and the covariance that is added for an
    acceleration of 1 m/s^2 (standard deviation) with the correlation time ``tau`` [s]."""
    a, t = 1.0 / tau, dt
    e, e2 = np.exp(-a * t), np.exp(-2.0 * a * t)
    phi = np.array([[1.0, t, (a * t - 1.0 + e) / a ** 2], [0.0, 1.0, (1.0 - e) / a], [0.0, 0.0, e]])
    q = np.empty((3, 3))
    q[0, 0] = (1.0 - e2 + 2.0 * a * t + 2.0 * (a * t) ** 3 / 3.0 - 2.0 * (a * t) ** 2 - 4.0 * a * t * e) / a ** 4
    q[0, 1] = q[1, 0] = (e2 + 1.0 - 2.0 * e + 2.0 * a * t * e - 2.0 * a * t + (a * t) ** 2) / a ** 3
    q[0, 2] = q[2, 0] = (1.0 - e2 - 2.0 * a * t * e) / a ** 2
    q[1, 1] = (4.0 * e - 3.0 - e2 + 2.0 * a * t) / a ** 2
    q[1, 2] = q[2, 1] = (e2 + 1.0 - 2.0 * e) / a
    q[2, 2] = 1.0 - e2
    return phi, q


def _update(p, z, h, r, limit: float) -> Tuple[np.ndarray, np.ndarray]:
    """Change of the state and new covariance; a misclosure beyond ``limit`` standard deviations gets a smaller weight."""
    ph = p @ h.T
    s = h @ ph
    size = np.sqrt(float(z @ np.linalg.solve(s + r, z)) / z.size)
    if limit and size > limit:
        r = r * (size / limit) ** 2
    gain = np.linalg.solve(s + r, ph.T).T
    p = p - gain @ ph.T
    return gain @ z, 0.5 * (p + p.T)


class Motion:
    """What an engine needs to know about the motion of the rover.

    ``x``, ``p``: state and covariance of the engine; ``ride``: indices of the position and of the other states of the motion in
    them.  A subclass provides ``size``, ``begin``, ``running``, ``covers``, ``advance``, ``settle``, ``board``, ``remember``,
    ``smoothed`` and ``fill``.
    """

    #: the predicted positions of epochs without enough satellites are results as well
    bridges = True
    #: see :class:`MotionConfig` and the same options of the engine
    screen_sigma: float = 4.5
    hold_time: Optional[float] = None
    hold_sigma: float = 0.003

    now: Optional[float] = None
    _fixed_since: Optional[float] = None

    def __init__(self):
        self.count: Dict[str, int] = {}

    @property
    def running(self) -> bool:
        return self.now is not None

    def doubt(self, p) -> None:
        """The prediction was wrong: the position is no longer known well (in place)."""
        p[np.arange(3), np.arange(3)] += 1.0
        self._fixed_since = None

    def keep_integers(self, epoch, x, p, ride, result, ambiguities, total):
        """Go on with the integers of ``result`` once the ambiguities have been fixed for some time; a little noise lets the
        filter leave them again."""
        if result is None:
            self._fixed_since = None
            return x, p, total
        if self._fixed_since is None:
            self._fixed_since = self.now
        if not self.hold_time or self.now - self._fixed_since < self.hold_time:
            return x, p, total
        x, p = result.x.copy(), result.cov(np.arange(x.size))
        p = 0.5 * (p + p.T)
        p[ambiguities, ambiguities] += self.hold_sigma ** 2
        self.count["held"] = self.count.get("held", 0) + 1
        return x, p, total + self.hand_over(x, ride)

    def hand_over(self, x, ride) -> np.ndarray:
        """Take over the estimated states of the motion; returns how much they have changed since they were in ``total``."""
        raise NotImplementedError

    def screen(self, h, z, r, p, clocks: slice, n_code: int) -> Optional[np.ndarray]:
        """Observations that contradict the prediction and the other observations.

        ``h``, ``z``, ``r``: design matrix, misclosures and variances (first ``n_code`` codes, then phases), ``p``:
        predicted covariance, ``clocks``: columns of the receiver clocks, about which nothing is known.
        Returns a mask, or ``None`` if most phases contradict the prediction.  Each value is compared with what the prediction and all others say about it, in units of the
        standard deviation of this difference (w-test); the worst one is taken away until all are within the limit."""
        limit = self.screen_sigma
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


class SmoothMotion(Motion):
    """A vehicle whose acceleration changes gradually.

    Parameters
    ----------
    epochs : epochs of the engine
    position : somewhere near the rover, for the vertical direction
    config : options
    velocity : solution with ``extra["velocity"]`` and ``["velocity_sigma"]`` (Doppler), optional
    """

    bridges = False
    size = 6

    def __init__(self, epochs, position, config: Optional[MotionConfig] = None, velocity=None,
                 hold_time: Optional[float] = None, hold_sigma: float = 0.003):
        super().__init__()
        cfg = self.config = config or MotionConfig()
        self.screen_sigma, self.hold_time, self.hold_sigma = cfg.screen_sigma, hold_time, hold_sigma
        self._origin = epochs[0].astype("datetime64[ns]")
        self.begin = epochs[0]
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(np.asarray(position, dtype=float)))
        to_enu = enu_rotation(lat, lon)
        level, up = (float(v) for v in cfg.acceleration)
        self._q = to_enu.T @ np.diag([level ** 2, level ** 2, up ** 2]) @ to_enu      # covariance of the acceleration
        self._velocity: Dict[int, tuple] = {}
        if velocity is not None and cfg.use_velocity and "velocity" in velocity.extra:
            v, s = (np.asarray(velocity.extra[k], dtype=float) for k in ("velocity", "velocity_sigma"))
            for e, vi, si in zip(velocity.epochs.astype("datetime64[ns]").astype(np.int64), v, s):
                if np.isfinite(vi).all() and np.isfinite(si).all():
                    self._velocity[int(e)] = vi, np.hypot(si, cfg.velocity_floor)
        self._ahead = None
        self.track: List[tuple] = []

    def _seconds(self, epoch) -> float:
        return float((epoch.astype("datetime64[ns]") - self._origin).astype(np.int64)) / 1e9

    def _known(self, epoch) -> Optional[tuple]:
        return self._velocity.get(int(epoch.astype("datetime64[ns]").astype(np.int64)))

    def covers(self, epoch) -> bool:
        """Whether the prediction from the last epoch is of any use."""
        if self._seconds(epoch) - self.now <= self.config.max_gap:
            return True
        self.now = self._fixed_since = None
        return False

    def advance(self, epoch, x, p, ride) -> np.ndarray:
        """Time update of the motion states, in place; returns their transition matrix."""
        end = self._seconds(epoch)
        phi, q = singer(end - self.now, self.config.acceleration_time)
        link = np.kron(phi, np.eye(3))
        x[ride] = link @ x[ride]
        p[ride, :] = link @ p[ride, :]
        p[:, ride] = p[:, ride] @ link.T
        p[np.ix_(ride, ride)] += np.kron(q, self._q)
        self.now, self._ahead = end, (epoch, ride, x[ride[3:6]].copy())
        return link

    def _velocity_equation(self, known, velocity, ride, size):
        h = np.zeros((3, size))
        h[np.arange(3), ride[3:6]] = 1.0
        return known[0] - velocity, h, np.diag(known[1] ** 2)

    def screen(self, h, z, r, p, clocks: slice, n_code: int) -> Optional[np.ndarray]:
        epoch, ride, velocity = self._ahead
        known = self._known(epoch)
        if known is not None:                               # the velocity makes the prediction sharper
            zv, hv, rv = self._velocity_equation(known, velocity, ride, p.shape[0])
            dx, p = _update(p, zv, hv, rv, self.config.outlier_sigma)
            z = z - h @ dx
        return super().screen(h, z, r, p, clocks, n_code)

    def settle(self, epoch, x, p, ride):
        """After the observations: use the velocity.  Returns state, covariance and the states of the motion."""
        known = self._known(epoch)
        if known is not None:
            z, h, r = self._velocity_equation(known, x[ride[3:6]], ride, x.size)
            dx, p = _update(p, z, h, r, self.config.outlier_sigma)
            x = x + dx
            self.count["velocity"] = self.count.get("velocity", 0) + 1
        return x, p, x[ride[3:]].copy()

    def board(self, epoch, x, p, p_pred, ride) -> np.ndarray:
        """First epoch of the motion: its states and their covariances, in place; returns the states."""
        extra = ride[3:]
        known = self._known(epoch)
        velocity, sigma = known if known is not None else (np.zeros(3), np.full(3, 30.0))
        for m in (p, p_pred):
            m[extra, :], m[:, extra] = 0.0, 0.0
            m[extra[:3], extra[:3]] = sigma ** 2
            m[np.ix_(extra[3:], extra[3:])] = self._q
        x[extra[:3]], x[extra[3:]] = velocity, 0.0
        self.now, self._fixed_since = self._seconds(epoch), None
        return x[extra].copy()

    def hand_over(self, x, ride) -> np.ndarray:
        return np.zeros(self.size)

    def keep_integers(self, epoch, x, p, ride, result, ambiguities, total):
        x, p, _ = super().keep_integers(epoch, x, p, ride, result, ambiguities, total)
        return x, p, x[ride[3:]].copy()

    def remember(self, k: int, p: np.ndarray, total: np.ndarray) -> None:
        """Keep velocity and covariance of epoch number ``k``."""
        self.track.append((k, np.array(total[:3]), np.array(p[3:6, 3:6])))

    def smoothed(self, states: dict) -> None:
        """Replace what was kept by the smoothed states."""
        self.track = [(k, states[k][0][3:6].copy(), states[k][1][3:6, 3:6].copy()) if k in states else (k, v, p) for k, v, p in self.track]

    def fill(self, sol) -> None:
        """Velocities in ``extra`` of the solution."""
        n = sol.epochs.size
        for name in ("velocity", "velocity_sigma"):
            sol.extra[name] = np.full((n, 3), np.nan)
        for k, v, p in self.track:
            if np.isfinite(sol.xyz[k]).all():
                sol.extra["velocity"][k], sol.extra["velocity_sigma"][k] = v, np.sqrt(np.maximum(np.diag(p), 0.0))
        sol.info["motion_updates"] = self.count
