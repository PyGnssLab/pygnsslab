"""Evaluation against a reference trajectory, used by texcup.py and ppc.py."""

from dataclasses import dataclass

import numpy as np

from pygnsslab.coords import ecef_to_geodetic, geodetic_to_ecef
from pygnsslab.inertial.strapdown import euler_to_matrix, ned_rotation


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


def line(name: str, ref: Reference, epochs, xyz, fixed=None, total=None) -> str:
    """One line of the tables; percentages of all epochs of the reference (``total``), also of those without a position."""
    e, i, j = ref.errors(epochs, xyz)
    ok = np.isfinite(e[:, 0])
    e, i = e[ok], i[ok]
    n = total or ref.epochs.size
    h, d = np.hypot(e[:, 0], e[:, 1]), np.linalg.norm(e, axis=1)
    share = lambda x: f"{100.0 * np.count_nonzero(d < x) / n:5.1f}"  # noqa: E731
    out = f"{name:44s} {n - e.shape[0]:5d}   {share(0.05)} {share(0.10)} {share(0.50)} {share(1.0)}   " + " ".join(
        f"{v:7.3f}" for v in np.percentile(h, [50, 68, 95, 100])) + "   " + " ".join(f"{v:7.3f}" for v in np.percentile(np.abs(e[:, 2]), [50, 95]))
    if fixed is not None:
        f = np.asarray(fixed, dtype=bool)[i]
        out += f"   {100.0 * f.sum() / n:5.1f} {np.count_nonzero(f & (d > 0.2)):5d}"
    return out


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


def interruptions(ref: Reference, epochs, xyz, starts, length: int, limit: float = 0.12) -> str:
    """Horizontal errors in interruptions of ``length`` seconds that begin at ``starts``; only those where the reference is good."""
    e, i, j = ref.errors(epochs, xyz)
    at = {int(b): e[k] for k, b in enumerate(j)}
    rows, way = [], []
    for s in starts:
        k = int(np.searchsorted(ref.epochs, s))
        if k + length >= ref.epochs.size or k - 1 not in at or np.linalg.norm(at[k - 1]) > 0.3:
            continue
        if ref.sigma is not None and ref.sigma[k - 1:k + length + 2].max() > limit:
            continue
        h = [np.hypot(*at[k + m][:2]) for m in range(length)]
        rows.append([h[9], h[19], h[29], h[length - 1], max(h), np.linalg.norm(at[k + length])])
        way.append(np.sum(np.linalg.norm(np.diff(ref.xyz[k:k + length], axis=0), axis=1)))
    q = np.array(rows)
    show = lambda p: " ".join(f"{v:6.2f}" for v in np.percentile(q, p, axis=0))  # noqa: E731
    return f"{len(q):3d} interruptions, {np.median(way):4.0f} m   median {show(50)}   90 % {show(90)}"


__all__ = ["HEADER", "Reference", "attitude_line", "ecef_to_geodetic", "interruptions", "line", "offsets"]
