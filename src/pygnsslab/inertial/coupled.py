"""GNSS positions and velocities combined with an IMU (loose coupling).

The strapdown equations (:mod:`.strapdown`) carry position, velocity and attitude from
one epoch to the next.  A Kalman filter estimates their errors and the biases of the
sensors from the differences to GNSS; the estimated errors are removed from the
trajectory at once (closed loop).  Between the epochs, and where GNSS fails, the
trajectory goes on with the IMU alone, and its standard deviations grow accordingly.

What is known about the motion helps while GNSS is missing: a standing vehicle has no
velocity and does not turn, and a car moves neither sideways nor upwards (``vehicle=True``).

Error state (Earth-fixed axes, truth minus estimate): attitude 3, velocity 3, position 3,
biases of the gyroscopes 3 and accelerometers 3, and for vehicles two angles between
the IMU and the direction of motion.

A smoother (Rauch, Tung and Striebel) uses the later epochs as well.

References
----------
* Farrell and Barth (1999)
* Groves (2013)
* Rauch et al. (1965), doi:10.2514/3.3166
* Dissanayake et al. (2001), doi:10.1109/70.964672

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Optional, Sequence, Union

import numpy as np

from ..constants import GM_EARTH, OMEGA_EARTH
from ..io.imu import ImuData
from ..positioning.solution import PositionSolution
from .alignment import W_EARTH, AlignmentError, align, level, standing
from .sensors import ImuNoise, imu_noise
from .strapdown import advance, increments, matrix_to_euler, ned_rotation, orthonormal, rotation, skew

PSI, VEL, POS, GYR, ACC, MNT = slice(0, 3), slice(3, 6), slice(6, 9), slice(9, 12), slice(12, 15), slice(15, 17)


@dataclass
class InsConfig:
    """Options of :func:`gnss_ins`."""

    #: class of the IMU (:data:`~pygnsslab.inertial.sensors.GRADES`) or an ``ImuNoise``
    noise: Union[str, ImuNoise] = "industrial"
    #: antenna seen from the IMU: forward, right, down [m]
    lever_arm: Sequence[float] = (0.0, 0.0, 0.0)
    #: later epochs are used as well
    smoothing: bool = True
    #: the IMU is fixed to a car: no motion sideways and upwards
    vehicle: bool = False
    #: point of the car that does not slip sideways (middle of the rear axle) seen from the IMU: forward, right, down [m]
    rear_axle: Sequence[float] = (0.0, 0.0, 0.0)
    #: standard deviation of the motion sideways and upwards [m/s], and time between two uses [s]
    vehicle_sigma: float = 0.1
    vehicle_interval: float = 1.0
    #: a standing vehicle is recognised by the IMU
    zero_velocity: bool = True
    zero_velocity_sigma: float = 0.02
    #: standard deviations of GNSS are multiplied by the factor and not taken smaller than the floor
    position_scale: float = 1.0
    position_floor: float = 0.01
    velocity_scale: float = 1.0
    velocity_floor: float = 0.03
    use_velocity: bool = True
    #: differences to GNSS beyond this many standard deviations get a smaller weight
    outlier_sigma: float = 3.0
    #: length of the integration steps [s]
    step: float = 0.1
    #: heading at the beginning [deg], if the data do not show it
    heading: Optional[float] = None
    heading_sigma: float = 2.0
    #: positions per second; default: at the GNSS epochs
    output_rate: Optional[float] = None


@dataclass
class _Track:
    """Everything the smoother needs, one entry per step."""

    r: np.ndarray
    v: np.ndarray
    c: np.ndarray
    bias: np.ndarray
    mount: np.ndarray
    p: np.ndarray
    p_before: np.ndarray
    phi: np.ndarray
    dx: np.ndarray
    used: np.ndarray = field(default=None)


def _gnss(gnss: PositionSolution, cfg: InsConfig, t0):
    """Times [s], positions, velocities and covariances of the GNSS solution."""
    t = (gnss.reception_epochs() - t0).astype(np.int64) / 1e9
    ok = gnss.valid
    cov = np.array(gnss.cov)
    weak = ~np.isfinite(cov).all(axis=(1, 2))
    if weak.any():
        s = np.where(np.isfinite(gnss.sigma), gnss.sigma, 10.0)
        cov[weak] = np.einsum("ni,ij->nij", s[weak] ** 2, np.eye(3))
    cov = cfg.position_scale ** 2 * cov + cfg.position_floor ** 2 * np.eye(3)
    vel, sig = gnss.extra.get("velocity"), gnss.extra.get("velocity_sigma")
    own = vel is not None and np.isfinite(vel).any()
    if own:
        vel = np.array(vel)
        sig = np.sqrt(np.mean(np.asarray(sig) ** 2, axis=1))
    else:                                                   # only for the first attitude: from the positions
        vel, sig = np.full_like(gnss.xyz, np.nan), np.full(t.size, np.nan)
        s = np.sqrt(np.trace(cov, axis1=1, axis2=2) / 3.0)
        mid = np.arange(1, t.size - 1)
        mid = mid[ok[mid - 1] & ok[mid + 1] & (t[mid + 1] - t[mid - 1] < 5.0)]
        dt = t[mid + 1] - t[mid - 1]
        vel[mid] = (gnss.xyz[mid + 1] - gnss.xyz[mid - 1]) / dt[:, None]
        sig[mid] = np.hypot(s[mid + 1], s[mid - 1]) / dt + 0.1 * dt
    sig = np.sqrt((cfg.velocity_scale * sig) ** 2 + cfg.velocity_floor ** 2)
    return t, np.array(gnss.xyz), cov, ok, vel, sig, own


def _first_attitude(imu_t, imu, t, xyz, ok, vel, vsig, noise, cfg, still, lever):
    """Index of the first GNSS epoch, attitude there with covariance, bias of the gyroscopes with standard deviation."""
    _, _, _, _, gs, as_ = noise.si()
    use = np.where(ok & (t >= imu_t[0]) & (t <= imu_t[-1]))[0]
    if use.size < 2:
        raise ValueError("the GNSS solution and the IMU data have no common epochs")
    first = int(use[0])
    bias, bias_sigma = np.zeros(3), gs
    speed = np.linalg.norm(vel, axis=1)
    moving = use[np.isfinite(speed[use]) & (speed[use] > np.maximum(1.0, 5.0 * vsig[use]))]
    begin = int(moving[0]) if moving.size else int(use[-1])
    # bias of the gyroscopes while the vehicle stands at the beginning
    q = (imu_t >= t[first]) & (imu_t < t[begin] - 2.0)
    q &= np.interp(imu_t, still[0], still[1].astype(float)) > 0.99
    rest = q.sum() / imu.rate
    if rest > 5.0:
        bias = imu.gyro[q].mean(axis=0)
        bias_sigma = min(gs, float(np.sqrt(4.0 * noise.si()[0] ** 2 / rest + noise.si()[2] ** 2 + 1.5 * OMEGA_EARTH ** 2)))
    if cfg.heading is not None:
        near = (imu_t >= t[first]) & (imu_t < t[first] + max(1.0, min(rest, 30.0)))
        c = level(imu.accel[near].mean(axis=0), xyz[first], np.radians(cfg.heading))
        n = ned_rotation(xyz[first])
        tilt = max(np.radians(0.5), as_ / 9.8)
        return first, c, n.T @ np.diag([tilt, tilt, np.radians(cfg.heading_sigma)]) ** 2 @ n, bias, bias_sigma
    if not moving.size:
        raise AlignmentError("the vehicle does not move, so its heading cannot be determined; give it as InsConfig(heading=...)")
    # from a few seconds before the start on, as long as velocities follow each other without a long gap
    good = use[np.isfinite(speed[use])]
    good = good[good >= first]
    k0 = int(np.searchsorted(t[good], t[begin] - 5.0))
    c, cov = None, None
    while c is None:
        part = good[k0:]
        gap = np.where(np.diff(t[part]) > 5.0)[0]
        part = part[: gap[0] + 1] if gap.size else part
        part = part[t[part] <= t[part[0]] + 300.0]
        if part.size > 6:
            try:
                c, cov, _ = align(imu_t, imu.accel, imu.gyro - bias, t[part], xyz[part], vel[part], vsig[part], lever, as_, bias_sigma,
                                  np.radians(cfg.heading_sigma))
                break
            except AlignmentError:
                pass
        k0 += max(part.size - 1, 1)
        if k0 >= good.size - 6:
            raise AlignmentError("the heading cannot be determined: it needs changes of the velocity while GNSS is available; "
                                 "or give it as InsConfig(heading=...)")
    # back to the first epoch with the gyroscopes, if they are good enough for that
    a, b = t[first], t[good[k0]]
    if b > a + 1e-6:
        times = np.linspace(a, b, int(np.ceil((b - a) / 0.1)) + 1)
        moved = np.interp(0.5 * (times[1:] + times[:-1]), still[0], still[1].astype(float)) < 0.99
        blind = bias_sigma * 0.1 * moved.sum()              # a standing vehicle keeps its attitude
        if blind > np.radians(5.0):
            warnings.warn(f"the trajectory begins {b - a:.0f} s after the GNSS solution, where the heading becomes visible", stacklevel=3)
            return int(good[k0]), c, cov + np.radians(0.3) ** 2 * np.eye(3), bias, bias_sigma
        phi, _ = increments(imu_t, imu.accel, imu.gyro - bias, times)
        w = OMEGA_EARTH * (times[1] - times[0])
        back = np.array([[1.0, -w, 0.0], [w, 1.0, 0.0], [0.0, 0.0, 1.0]])
        for i in np.where(moved)[0][::-1]:
            c = orthonormal(back @ c @ rotation(-phi[i]))
        cov = cov + blind ** 2 * np.eye(3)
    return first, c, cov + np.radians(0.3) ** 2 * np.eye(3), bias, bias_sigma


def gnss_ins(imu: ImuData, gnss: PositionSolution, config: Optional[InsConfig] = None) -> PositionSolution:
    """Trajectory from an IMU and the GNSS solution of the same vehicle.

    Parameters
    ----------
    imu : measurements in the axes forward, right, down (see the argument ``axes`` of
        :func:`~pygnsslab.io.imu.read_imu`)
    gnss : solution of any engine; velocities (``extra["velocity"]``, from
        :func:`~pygnsslab.positioning.velocity.doppler_velocity`) are used if it has them
    config : processing options; ``lever_arm`` should always be given

    Returns
    -------
    solution of the antenna position at the GNSS epochs (or ``output_rate`` times a second) within
    the time of the IMU data.  ``extra`` contains ``velocity`` with ``velocity_sigma`` (Earth-fixed),
    ``speed``, ``roll``, ``pitch``, ``heading`` [deg] with ``roll_sigma`` ..., ``standing``, ``gnss_used`` (weight of the GNSS position at this epoch, 0
    to 1); ``info`` the estimated biases.
    """
    cfg = config or InsConfig()
    noise = imu_noise(cfg.noise)
    ng, na, gb, ab, _, as_ = noise.si()
    lever = np.asarray(cfg.lever_arm, dtype=float)
    if imu.n_epochs < 10:
        raise ValueError("the IMU data are empty")
    t0 = imu.epochs[0]
    imu_t = (imu.epochs - t0).astype(np.int64) / 1e9
    hole = float(np.diff(imu_t).max())
    if hole > 0.2:
        warnings.warn(f"the IMU data have gaps of up to {hole:.1f} s; the motion in between is interpolated", stacklevel=2)
    t, xyz, cov, ok, vel, vsig, own_velocity = _gnss(gnss, cfg, t0)
    span = (t >= imu_t[0]) & (t <= imu_t[-1])
    fine = np.arange(imu_t[0], imu_t[-1], 0.5)
    is_still, limits = np.zeros(fine.size, dtype=bool), None
    if cfg.zero_velocity:
        s = np.linalg.norm(vel, axis=1)
        if not own_velocity:                                # the difference of positions over two epochs
            s = np.where(s < 2.0 * vsig, 0.0, s)
        is_still, limits = standing(imu_t, imu.accel, imu.gyro, fine, t[span], s[span], np.minimum(vsig[span], 0.09) if not own_velocity else vsig[span])
    first, c, p_att, bias_g, bias_sigma = _first_attitude(imu_t, imu, t, xyz, ok, vel, vsig, noise, cfg, (fine, is_still), lever)

    # ---- steps --------------------------------------------------------------
    start = t[first]
    if cfg.output_rate:
        out_t = np.arange(np.ceil(start * cfg.output_rate), np.floor(imu_t[-1] * cfg.output_rate) + 1.0) / cfg.output_rate
    else:
        out_t = t[span & (t >= start)]
    marks = np.unique(np.concatenate([[start], t[span & (t >= start)], out_t]))
    grid = np.arange(start, imu_t[-1], cfg.step)
    near = np.minimum(np.searchsorted(marks, grid), marks.size - 1)
    away = np.minimum(np.abs(marks[near] - grid), np.abs(marks[np.maximum(near - 1, 0)] - grid)) > 1e-3
    edges = np.unique(np.concatenate([marks, grid[away & (grid < marks[-1])]]))
    phi, dv = increments(imu_t, imu.accel, imu.gyro, edges)
    m = edges.size
    dts = np.diff(edges)
    obs_at = np.full(m, -1)
    use = np.where(span & (t >= start))[0]
    obs_at[np.searchsorted(edges, t[use] - 1e-9)] = use
    rest_at = np.interp(edges, fine, is_still.astype(float)) > 0.99
    rate = np.column_stack([np.interp(edges, imu_t, imu.gyro[:, k]) for k in range(3)])

    n = 17 if cfg.vehicle else 15
    eye = np.eye(n)
    tr = _Track(*(np.zeros((m, 3)) for _ in range(2)), np.zeros((m, 3, 3)), np.zeros((m, 6)), np.zeros((m, 2)), np.zeros((m, n, n)),
                np.zeros((m, n, n)), np.zeros((m, n, n)), np.zeros((m, n)), np.zeros(m))
    bias_a, mount = np.zeros(3), np.zeros(2)
    v = vel[first] if np.isfinite(vel[first]).all() else np.zeros(3)
    r = xyz[first] - c @ lever
    p = np.zeros((n, n))
    p[PSI, PSI], p[VEL, VEL] = p_att, np.eye(3) * (4.0 * vsig[first] ** 2 if np.isfinite(vsig[first]) else 100.0)
    p[POS, POS] = 4.0 * cov[first]
    p[GYR, GYR], p[ACC, ACC] = np.eye(3) * bias_sigma ** 2, np.eye(3) * as_ ** 2
    if cfg.vehicle:
        p[MNT, MNT] = np.eye(2) * np.radians(5.0) ** 2
    axle = np.asarray(cfg.rear_axle, dtype=float)
    last_still, last_vehicle = -10.0, -10.0
    count = dict(position=0, weakened=0, velocity=0, standing=0, vehicle=0)

    def update(z, h, rr, limit):
        """Kalman update; returns the change of the state and the weight that was used."""
        nonlocal p
        ph = p @ h.T
        s = h @ ph + rr
        d2 = float(z @ np.linalg.solve(s, z)) / z.size
        weight = 1.0
        if d2 > limit ** 2:                                 # smaller weight, but never none
            weight = limit ** 2 / d2
            s = h @ ph + rr / weight ** 2
        k = np.linalg.solve(s, ph.T).T
        a = eye - k @ h
        p = a @ p @ a.T + k @ (rr / weight ** 2) @ k.T
        return k @ z, weight

    def apply(dx):
        nonlocal r, v, c, bias_g, bias_a, mount
        c = rotation(dx[PSI]) @ c
        v, r = v + dx[VEL], r + dx[POS]
        bias_g, bias_a = bias_g + dx[GYR], bias_a + dx[ACC]
        if cfg.vehicle:
            mount = mount + dx[MNT]

    decay_time = noise.correlation_time
    for i in range(m):
        if i:
            dt = float(dts[i - 1])
            turn, push = phi[i - 1], dv[i - 1]
            push = push - bias_a * dt - 0.5 * np.cross(turn, bias_a) * dt - 0.5 * np.cross(bias_g, push) * dt
            turn = turn - bias_g * dt
            c_old = c
            r, v, c, force = advance(r, v, c, turn, push, dt)
            if i % 100 == 0:
                c = orthonormal(c)
            f = np.eye(n)
            fx = skew(force)
            w = OMEGA_EARTH * dt
            f[0, 1], f[1, 0] = w, -w
            f[3, 4], f[4, 3] = 2.0 * w, -2.0 * w
            f[VEL, PSI] = -fx
            f[POS, PSI] = -0.5 * dt * fx
            f[POS, VEL] = dt * np.eye(3)
            rn = float(np.sqrt(r @ r))
            e = r / rn
            f[VEL, POS] = -GM_EARTH / rn ** 3 * dt * (np.eye(3) - 3.0 * np.outer(e, e))
            cd = c_old * dt
            f[PSI, GYR] = -cd
            f[VEL, GYR] = 0.5 * fx @ cd
            f[VEL, ACC] = -cd
            f[POS, ACC] = -0.5 * dt * cd
            keep = np.exp(-dt / decay_time)
            q = np.zeros(n)
            q[PSI], q[VEL] = ng ** 2 * dt, na ** 2 * dt
            q[GYR], q[ACC] = gb ** 2 * (1.0 - keep ** 2), ab ** 2 * (1.0 - keep ** 2)
            if cfg.vehicle:
                q[MNT] = np.radians(0.1) ** 2 * dt / 3600.0
            p = f @ p @ f.T
            p[np.arange(n), np.arange(n)] += q
            tr.phi[i] = f
        tr.p_before[i] = p
        total = np.zeros(n)
        k = int(obs_at[i])
        now = float(edges[i])
        rest = bool(rest_at[i])
        if k >= 0 and i:
            w_body = rate[i] - bias_g
            if ok[k]:
                arm = c @ lever
                h = np.zeros((3, n))
                h[:, PSI], h[:, POS] = -skew(arm), np.eye(3)
                dx, weight = update(xyz[k] - r - arm, h, cov[k], cfg.outlier_sigma)
                apply(dx)
                total += dx
                tr.used[i] = weight
                count["position"] += 1
                count["weakened"] += weight < 1.0
            if own_velocity and cfg.use_velocity and np.isfinite(vel[k]).all():
                swing = c @ np.cross(w_body, lever)
                h = np.zeros((3, n))
                h[:, PSI], h[:, VEL], h[:, GYR] = -skew(swing), np.eye(3), c @ skew(lever)
                dx, _ = update(vel[k] - v - swing + np.cross(W_EARTH, c @ lever), h, np.eye(3) * vsig[k] ** 2, cfg.outlier_sigma)
                apply(dx)
                total += dx
                count["velocity"] += 1
        if rest and now - last_still >= 0.5:
            h = np.zeros((6, n))
            h[:3, VEL], h[3:, GYR] = np.eye(3), np.eye(3)
            around = slice(np.searchsorted(imu_t, now - 0.5), np.searchsorted(imu_t, now + 0.5))
            z = np.concatenate([-v, imu.gyro[around].mean(axis=0) - bias_g - c.T @ W_EARTH])
            rr = np.diag([cfg.zero_velocity_sigma ** 2] * 3 + [ng ** 2 + (0.1 * gb) ** 2 + (0.2 * OMEGA_EARTH) ** 2] * 3)
            dx, _ = update(z, h, rr, 5.0)
            apply(dx)
            total += dx
            last_still = now
            count["standing"] += 1
        elif cfg.vehicle and not rest and now - last_vehicle >= cfg.vehicle_interval:
            vb = c.T @ v + np.cross(rate[i] - bias_g, axle)
            if vb[0] > 1.0:
                # velocity in the axes of the car: turned by the small angles about down and right
                h = np.zeros((2, n))
                a = np.array([[-mount[0], 1.0, 0.0], [mount[1], 0.0, 1.0]])
                h[:, VEL] = a @ c.T
                h[:, PSI] = a @ c.T @ skew(v)
                h[:, GYR] = a @ skew(axle)
                h[0, 15], h[1, 16] = -vb[0], vb[0]
                dx, _ = update(-(a @ vb), h, np.eye(2) * cfg.vehicle_sigma ** 2, cfg.outlier_sigma)
                apply(dx)
                total += dx
                last_vehicle = now
                count["vehicle"] += 1
        p = 0.5 * (p + p.T)
        tr.r[i], tr.v[i], tr.c[i], tr.p[i], tr.dx[i] = r, v, c, p, total
        tr.bias[i], tr.mount[i] = np.concatenate([bias_g, bias_a]), mount

    if cfg.smoothing:
        _smooth(tr, n)
    return _solution(tr, edges, out_t, gnss, t0, t, ok, lever, rate, rest_at, cfg, noise, imu, limits, count)


def _smooth(tr: _Track, n: int) -> None:
    """Rauch-Tung-Striebel smoother for the errors of the filtered trajectory."""
    e = np.zeros(n)                                         # smoothed minus filtered state
    ps = tr.p[-1]
    for i in range(tr.r.shape[0] - 2, -1, -1):
        pb = tr.p_before[i + 1]
        s = 1.0 / np.sqrt(np.diag(pb))
        a = np.linalg.solve(pb * s[:, None] * s, s[:, None] * (tr.phi[i + 1] @ tr.p[i])).T * s
        e = a @ (tr.dx[i + 1] + e)
        ps = tr.p[i] + a @ (ps - pb) @ a.T
        ps = 0.5 * (ps + ps.T)
        tr.c[i] = rotation(e[PSI]) @ tr.c[i]
        tr.v[i] += e[VEL]
        tr.r[i] += e[POS]
        tr.bias[i] += e[9:15]
        if n > 15:
            tr.mount[i] += e[MNT]
        tr.p[i] = ps


def _solution(tr, edges, out_t, gnss, t0, t, ok, lever, rate, rest_at, cfg, noise, imu, limits, count) -> PositionSolution:
    at = np.minimum(np.searchsorted(edges, out_t - 1e-6), edges.size - 1)
    if cfg.output_rate:
        epochs = t0 + np.rint(out_t * 1e9).astype(np.int64).astype("timedelta64[ns]")
    else:                                                   # the time tags of the GNSS solution
        epochs = gnss.epochs[np.searchsorted(t, out_t - 1e-6)]
    sol = PositionSolution(epochs, "gnss-ins")
    c, p = tr.c[at], tr.p[at]
    arm = c @ lever
    sol.xyz = tr.r[at] + arm
    h = np.zeros((at.size, 3, p.shape[1]))
    h[:, :, 0:3] = -np.array([skew(a) for a in arm])
    h[:, :, 6:9] = np.eye(3)
    sol.cov = h @ p @ h.transpose(0, 2, 1)
    sol.sigma = np.sqrt(np.einsum("nii->ni", sol.cov))
    w = rate[at] - tr.bias[at, :3]
    swing = np.einsum("nij,nj->ni", c, np.cross(w, lever)) - np.cross(W_EARTH, arm)
    vel = tr.v[at] + swing
    n = np.array([ned_rotation(x) for x in sol.xyz])
    roll, pitch, heading = matrix_to_euler(n @ c)
    att = np.einsum("nij,njk,nlk->nil", n, p[:, :3, :3], n)
    ned = np.einsum("nij,nj->ni", n, vel)
    ex = sol.extra
    ex["velocity"], ex["velocity_sigma"] = vel, np.sqrt(np.einsum("nii->ni", p[:, 3:6, 3:6]))
    ex["velocity_north"], ex["velocity_east"], ex["velocity_up"] = ned[:, 0], ned[:, 1], -ned[:, 2]
    ex["speed"] = np.hypot(ned[:, 0], ned[:, 1])
    ex["roll"], ex["pitch"], ex["heading"] = np.degrees(roll), np.degrees(pitch), np.degrees(heading)
    ch, sh = np.cos(heading), np.sin(heading)
    ex["roll_sigma"] = np.degrees(np.sqrt(np.maximum(ch ** 2 * att[:, 0, 0] + sh ** 2 * att[:, 1, 1] + 2.0 * sh * ch * att[:, 0, 1], 0.0)))
    ex["pitch_sigma"] = np.degrees(np.sqrt(np.maximum(sh ** 2 * att[:, 0, 0] + ch ** 2 * att[:, 1, 1] - 2.0 * sh * ch * att[:, 0, 1], 0.0)))
    ex["heading_sigma"] = np.degrees(np.sqrt(att[:, 2, 2]))
    ex["standing"], ex["gnss_used"] = rest_at[at], tr.used[at]
    _, i, j = np.intersect1d(sol.epochs, gnss.epochs, return_indices=True)
    sol.n_sat[i] = np.where(ok[j], gnss.n_sat[j], 0)
    sol.info.update(gnss=gnss.kind, imu=imu.name, lever_arm=[float(x) for x in lever], smoothed=bool(cfg.smoothing), updates=count, standing_limits=limits,
                    gyro_bias=np.degrees(tr.bias[-1, :3]) * 3600.0, accel_bias=tr.bias[-1, 3:] / 9.80665e-3)
    if cfg.vehicle:
        sol.info["mounting_angles"] = np.degrees(tr.mount[-1])
    return sol
