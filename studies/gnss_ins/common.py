"""Evaluation against a reference trajectory, used by texcup.py and ppc.py."""

from dataclasses import dataclass

import numpy as np

from pygnsslab.coords import geodetic_to_ecef
from pygnsslab.inertial.strapdown import advance, euler_to_matrix, increments, ned_rotation, skew


@dataclass
class Reference:
    """Reference trajectory: GPS time, antenna position (Earth-fixed), attitude [deg] with pitch positive nose up, velocity north, east,
    down [m/s] or ``None``, and the standard deviation of the position [m] or ``None``."""

    epochs: np.ndarray
    xyz: np.ndarray
    roll: np.ndarray
    pitch: np.ndarray
    heading: np.ndarray
    velocity: np.ndarray = None
    sigma: np.ndarray = None

    def __post_init__(self):
        self.to_ned = np.array([ned_rotation(x) for x in self.xyz])
        self.body = euler_to_matrix(*(np.radians(a) for a in (self.roll, self.pitch, self.heading))).transpose(2, 0, 1)

    @classmethod
    def from_geodetic(cls, epochs, lat, lon, height, roll, pitch, heading, **more):
        return cls(np.asarray(epochs).astype("datetime64[ns]"), geodetic_to_ecef(np.radians(lat), np.radians(lon), height),
                   np.asarray(roll), np.asarray(pitch), np.asarray(heading), **more)

    def moved(self, body=(0.0, 0.0, 0.0), ned=(0.0, 0.0, 0.0)):
        """The same trajectory for another point of the vehicle (forward, right, down) and with a constant shift of the frame."""
        d = np.einsum("nij,j->ni", self.body, np.asarray(body, dtype=float)) + np.asarray(ned, dtype=float)
        return Reference(self.epochs, self.xyz + np.einsum("nji,nj->ni", self.to_ned, d), self.roll, self.pitch, self.heading, self.velocity, self.sigma)

    def errors(self, epochs, xyz):
        """Errors north, east, down at the common epochs, and the indices into both."""
        _, i, j = np.intersect1d(np.asarray(epochs).astype("datetime64[ns]"), self.epochs, return_indices=True)
        return np.einsum("nij,nj->ni", self.to_ned[j], np.asarray(xyz)[i] - self.xyz[j]), i, j


def offsets(ref: Reference, sol) -> tuple:
    """Constant difference between solution and reference, from the fixed epochs: in the frame (north, east, down) and in the vehicle
    (forward, right, down), by robust least squares.  Tells to which point and frame the reference belongs."""
    e, i, j = ref.errors(sol.epochs, sol.xyz)
    ok = np.asarray(sol.extra["fixed"], dtype=bool)[i] & np.isfinite(e[:, 0])
    a = np.concatenate([np.tile(np.eye(3), (int(ok.sum()), 1, 1)), ref.body[j[ok]]], axis=2)
    y, w = e[ok], np.ones(int(ok.sum()))
    for _ in range(30):
        x, *_ = np.linalg.lstsq((a * w[:, None, None]).reshape(-1, 6), (y * w[:, None]).ravel(), rcond=None)
        w = 1.0 / np.maximum(np.linalg.norm(y - a @ x, axis=1), 0.01)
    return x[:3], x[3:]


def _pairs(ref: Reference, data) -> tuple:
    """Specific force and angular rate of the IMU between the epochs of the reference, and those that follow from the reference."""
    dt = float(np.median(np.diff(ref.epochs)).astype(np.int64)) / 1e9
    step = np.einsum("nji,njk->nik", ref.body[:-1], ref.body[1:])
    rate = np.stack([step[:, 2, 1] - step[:, 1, 2], step[:, 0, 2] - step[:, 2, 0], step[:, 1, 0] - step[:, 0, 1]], axis=1) / (2.0 * dt)
    force = np.einsum("nji,nj->ni", ref.body[:-1], np.diff(ref.velocity, axis=0) / dt - [0.0, 0.0, 9.798])
    first = np.searchsorted(data.epochs, ref.epochs)
    mean = [np.add.reduceat(x, first[:-1], axis=0)[:, :] / np.diff(first)[:, None] for x in (data.accel, data.gyro)]
    return mean[0], force, mean[1], rate


def axes(ref: Reference, data) -> tuple:
    """Matrices that turn specific force and angular rate of an IMU into those that follow from the reference (forward, right, down)."""
    f, force, w, rate = _pairs(ref, data)
    fit = lambda x, y: np.linalg.lstsq(np.column_stack([x, np.ones(len(x))]), y, rcond=None)[0][:3].T  # noqa: E731
    return fit(f, force), fit(w, rate)


def mounting(ref: Reference, data) -> np.ndarray:
    """Rotation from the axes of the IMU to those of the reference, which are never quite parallel: from the directions of gravity at rest
    and of the angular rates."""
    f, force, w, rate = _pairs(ref, data)
    still = np.linalg.norm(ref.velocity, axis=1)[:-1] < 0.02
    bias = np.median(w[still], axis=0) if still.any() else np.zeros(3)
    h = rate.T @ (w - bias)
    if still.any():
        down = lambda x: x.mean(axis=0) / np.linalg.norm(x.mean(axis=0))  # noqa: E731
        h += 100.0 * np.trace(h) * np.outer(down(force[still]), down(f[still]))
    u, _, vt = np.linalg.svd(h)
    return u @ np.diag([1.0, 1.0, np.linalg.det(u) * np.linalg.det(vt)]) @ vt


def lever_arm(ref: Reference, data, window: int = 20) -> tuple:
    """Point of the reference seen from the IMU (forward, right, down), from the swinging of this point when the vehicle turns, and its
    standard deviation.  The IMU is integrated over windows of 20 s; what is left of its errors is a polynomial of the time."""
    t = (data.epochs - data.epochs[0]).astype(np.int64) / 1e9
    tr = (ref.epochs - data.epochs[0]).astype(np.int64) / 1e9
    dt = float(np.median(np.diff(tr)))
    each, n = int(round(1.0 / dt)), int(round(window / dt))
    v = np.einsum("nji,nj->ni", ref.to_ned, ref.velocity)                        # Earth-fixed
    still = np.linalg.norm(v, axis=1) < 0.02
    bias = np.median([data.gyro[np.searchsorted(t, x):np.searchsorted(t, x) + 50].mean(axis=0) for x in tr[still][:: 5 * each]], axis=0) if still.any() else 0.0
    rate = lambda x: np.array([np.interp(x, t, data.gyro[:, k]) for k in range(3)]) - bias  # noqa: E731
    mount = mounting(ref, data)
    left, right = [], []
    for a in range(0, tr.size - n, n):
        if np.linalg.norm(v[a:a + n], axis=1).mean() < 1.0 or tr[a] < t[0] or tr[a + n] > t[-1]:
            continue
        edges = np.linspace(tr[a], tr[a + n], 20 * window + 1)
        phi, dv = increments(t, data.accel, data.gyro - bias, edges)
        c0 = ref.to_ned[a].T @ ref.body[a] @ mount
        r, u, c, w0, rows = ref.xyz[a], v[a], c0, rate(tr[a]), []
        for i in range(len(phi)):
            r, u, c, _ = advance(r, u, c, phi[i], dv[i], 0.05)
            if (i + 1) % 20 == 0:
                k = a + (i + 1) // 20 * each
                rows.append((c @ skew(rate(tr[k])) - c0 @ skew(w0), v[k] - u, (i + 1) / 20))
        s = np.array([x[2] for x in rows])
        shape = np.kron(np.column_stack([s, s ** 2]), np.eye(3))
        free = np.eye(3 * s.size) - shape @ np.linalg.pinv(shape)
        left.append(free @ np.vstack([x[0] for x in rows]))
        right.append(free @ np.concatenate([x[1] for x in rows]))
    a, y = np.vstack(left), np.concatenate(right)
    w = np.ones(y.size)
    for _ in range(15):
        x, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
        w = 1.0 / np.sqrt(np.maximum(np.abs(y - a @ x), 0.01))
    e = (y - a @ x) * w
    return x, np.sqrt(np.diag(np.linalg.inv((a * w[:, None]).T @ (a * w[:, None]))) * (e @ e) / (y.size - 3))


def between(ref: Reference, data, epochs, velocity) -> tuple:
    """Point whose Earth-fixed velocities are given minus the point to which the velocities of the reference belong (forward, right, down),
    from their difference when the vehicle turns, and its standard deviation."""
    _, i, j = np.intersect1d(np.asarray(epochs).astype("datetime64[ns]"), ref.epochs, return_indices=True)
    ok = np.isfinite(velocity[i, 0])
    i, j = i[ok], j[ok]
    t = (data.epochs - data.epochs[0]).astype(np.int64) / 1e9
    s = (ref.epochs[j] - data.epochs[0]).astype(np.int64) / 1e9
    rate = np.column_stack([np.interp(s, t, data.gyro[:, k]) for k in range(3)])
    d = np.einsum("nij,nj->ni", ref.to_ned[j], velocity[i]) - ref.velocity[j]
    y = np.einsum("nji,nj->ni", ref.body[j], d).ravel()
    a = np.array([skew(w) for w in rate]).reshape(-1, 3)
    w = np.ones(y.size)
    for _ in range(30):
        x, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
        w = 1.0 / np.sqrt(np.maximum(np.abs(y - a @ x), 0.01))
    e = (y - a @ x) * w
    return x, np.sqrt(np.diag(np.linalg.inv((a * w[:, None]).T @ (a * w[:, None]))) * (e @ e) / (y.size - 3))


def pooled_line(name: str, e: np.ndarray, fixed=None) -> str:
    """One line of the tables from errors north, east, down (NaN: no position); percentages of all epochs, also of those without a position."""
    n, ok = len(e), np.isfinite(e[:, 0])
    f = np.asarray(fixed, dtype=bool)[ok] if fixed is not None else None
    e = e[ok]
    h, d = np.hypot(e[:, 0], e[:, 1]), np.linalg.norm(e, axis=1)
    share = lambda x: f"{100.0 * np.count_nonzero(d < x) / n:5.1f}"  # noqa: E731
    out = f"{name:44s} {n - len(e):5d}   {share(0.05)} {share(0.10)} {share(0.50)} {share(1.0)}   " + " ".join(
        f"{v:7.3f}" for v in np.percentile(h, [50, 68, 95, 100])) + "   " + " ".join(f"{v:7.3f}" for v in np.percentile(np.abs(e[:, 2]), [50, 95]))
    if f is not None:
        out += f"   {100.0 * f.sum() / n:5.1f} {np.count_nonzero(f & (d > 0.2)):5d}"
    return out


def line(name: str, ref: Reference, epochs, xyz, fixed=None) -> str:
    """The same from a trajectory."""
    e, i, j = ref.errors(epochs, xyz)
    every, flag = np.full((ref.epochs.size, 3), np.nan), np.zeros(ref.epochs.size, dtype=bool)
    every[j] = e
    if fixed is not None:
        flag[j] = np.asarray(fixed, dtype=bool)[i]
    return pooled_line(name, every, flag if fixed is not None else None)


HEADER = (f"{'':44s} {'none':>5s}   {'<5cm':>5s} {'<10cm':>5s} {'<50cm':>5s} {'<1m':>5s}   {'horizontal error 50, 68, 95 %, max':>31s}   "
          f"{'height 50, 95 %':>15s}   {'fixed':>5s} {'>20cm':>5s}")


def attitude_line(name: str, ref: Reference, sol) -> str:
    """Errors of the attitude about their mean (the sensor and the reference are not mounted in parallel), and of the velocity."""
    _, i, j = ref.errors(sol.epochs, sol.xyz)
    ok = np.isfinite(sol.extra["heading"][i])
    i, j = i[ok], j[ok]
    parts = []
    for key, truth in (("roll", ref.roll), ("pitch", ref.pitch), ("heading", ref.heading)):
        d = (sol.extra[key][i] - truth[j] + 180.0) % 360.0 - 180.0
        m = np.median(d)
        parts.append(f"{key} {np.sqrt(np.mean((d - m) ** 2)):.3f} (mean {m:+.2f})")
    text = f"{name:44s} attitude, RMS [deg]: " + ", ".join(parts)
    if ref.velocity is not None:
        v = np.einsum("nij,nj->ni", ref.to_ned[j], sol.extra["velocity"][i]) - ref.velocity[j]
        text += "; velocity, RMS north, east, down [m/s]: " + " ".join(f"{x:.3f}" for x in np.sqrt(np.mean(v ** 2, axis=0)))
    return text


def usable(ref: Reference, epochs, xyz, start, length: int, limit: float = 0.12) -> bool:
    """Whether an interruption can be judged: the reference is good, and the solution ``xyz`` agrees with it to 0.3 m on both sides."""
    e, _, j = ref.errors(epochs, xyz)
    size = np.full(ref.epochs.size, np.nan)
    size[j] = np.linalg.norm(e, axis=1)
    k = int(np.searchsorted(ref.epochs, start))
    if k < 1 or k + length + 1 >= ref.epochs.size or (ref.sigma is not None and ref.sigma[k - 1:k + length + 2].max() > limit):
        return False
    return bool(size[k - 1] < 0.3 and size[k + length] < 0.3)


def interruptions(ref: Reference, epochs, xyz, starts, length: int):
    """Horizontal errors in interruptions of ``length`` seconds that begin at ``starts``: one row for each, from the last epoch before to the
    first one after it, and a text."""
    e, _, j = ref.errors(epochs, xyz)
    full = np.full((ref.epochs.size, 3), np.nan)
    full[j] = e
    first = [int(np.searchsorted(ref.epochs, s)) for s in starts]
    rows = np.array([np.hypot(full[k - 1:k + length + 1, 0], full[k - 1:k + length + 1, 1]) for k in first])
    after = np.array([np.linalg.norm(full[k + length]) for k in first])
    way = [np.linalg.norm(np.diff(ref.xyz[k:k + length], axis=0), axis=1).sum() for k in first]
    q = np.column_stack([rows[:, [10, 20, 30, length]], rows[:, 1:length + 1].max(axis=1), after])
    show = lambda p: " ".join(f"{v:6.2f}" for v in np.percentile(q, p, axis=0))  # noqa: E731
    return rows, f"{len(q):3d} interruptions, {np.median(way):4.0f} m   median {show(50)}   90 % {show(90)}"


__all__ = ["HEADER", "Reference", "attitude_line", "axes", "between", "interruptions", "lever_arm", "line", "mounting", "offsets", "pooled_line", "usable"]
