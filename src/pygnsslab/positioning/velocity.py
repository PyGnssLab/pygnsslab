"""Velocity of the receiver from Doppler observations.

The Doppler shift ``D`` [Hz] of a carrier is the rate of change of the distance
between satellite and receiver, plus the drift of both clocks::

    -lambda D = d/dt (rho) + c (d/dt dt_r - d/dt dt_s)

(RINEX: positive when the satellite approaches).  The part that is due to the
satellite, the rotation of the Earth and the satellite clock is known from the
ephemeris; with at least four satellites a least-squares adjustment gives the
velocity of the receiver and the drift of its clock at every epoch, without a
difference between epochs.

An error of the receiver position changes the velocity by less than 1 mm/s per
10 m, so the position of a single point solution is sufficient.

References
----------
* Kaplan and Hegarty (2017)
* Wieser (2007)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic, enu_rotation
from ..gnss import frequency
from ..io.rinex_obs import ObsData
from ..models.satellite import sagnac_rotate
from .solution import PositionSolution


@dataclass
class VelocityConfig:
    """Options of :func:`doppler_velocity`."""

    systems: str = "GEC"
    elevation_mask: float = 10.0
    #: standard deviation of a Doppler range rate at the zenith [m/s]
    sigma: float = 0.03
    #: observations whose residual exceeds this many standard deviations and
    #: ``outlier_floor`` [m/s] are left out, the worst one at a time
    outlier_sigma: float = 4.0
    outlier_floor: float = 0.10
    min_sats: int = 5


def _range_rates(ephemeris, sats, t, receiver, travel, step: float = 0.5):
    """Change of the computed pseudorange for a receiver at rest [m/s], and
    the position of the satellites rotated to the frame at reception."""
    out = []
    for dt in (-step, 0.0, step):
        tau = travel
        for _ in range(2):
            pos, clk = ephemeris.state(sats, t, dt - tau)
            prot = sagnac_rotate(pos, tau)
            rho = np.linalg.norm(prot - receiver, axis=1)
            tau = np.where(np.isfinite(rho), rho / C, travel)
        out.append((rho - C * clk, prot))
    return (out[2][0] - out[0][0]) / (2.0 * step), out[1][1]


def doppler_velocity(
    obs: ObsData,
    ephemeris,
    positions: PositionSolution,
    config: Optional[VelocityConfig] = None,
    glonass_channels: Optional[Dict[str, int]] = None,
) -> PositionSolution:
    """Add the velocity at every epoch to a solution.

    Parameters
    ----------
    obs : observations with Doppler (``D1C`` ...); all bands are used
    ephemeris : broadcast or precise ephemeris
    positions : solution of the same receiver (any engine); its epochs are used
    config : processing options
    glonass_channels : frequency channel numbers (default: observation header)

    The solution is returned with these additions to ``extra``: ``velocity``
    (n, 3) in the Earth-fixed frame and ``velocity_sigma`` (n, 3) [m/s],
    ``velocity_east``, ``velocity_north``, ``velocity_up`` and ``speed`` (of the
    horizontal motion) [m/s], ``course`` [deg from north, clockwise],
    ``clock_drift`` [m/s] and ``velocity_satellites``.
    """
    cfg = config or VelocityConfig()
    n = positions.epochs.size
    vel, sig = np.full((n, 3), np.nan), np.full((n, 3), np.nan)
    enu, drift, count = np.full((n, 3), np.nan), np.full(n, np.nan), np.zeros(n, dtype=np.int32)
    channels = glonass_channels if glonass_channels is not None else obs.header.glonass_slots
    # rows of all Doppler observations: epoch, satellite, range rate [m/s]
    ep, name, rate = [], [], []
    for system in cfg.systems:
        s = obs.systems.get(system)
        if s is None:
            continue
        for c, code in enumerate(s.codes):
            if code[0] != "D":
                continue
            lam = np.array([C / frequency(system, code[1], channels.get(str(sat)) if system == "R" else None) for sat in s.sats])
            v = -s.values[:, c] * lam[s.sat_idx]
            ok = np.isfinite(v) & (s.values[:, c] != 0.0)
            ep.append(s.epoch_idx[ok])
            name.append(np.asarray(s.sats)[s.sat_idx[ok]])
            rate.append(v[ok])
    if not rate:
        raise ValueError("the observation file contains no Doppler observations")
    ep, name, rate = np.concatenate(ep), np.concatenate(name).astype(str), np.concatenate(rate)
    order = np.argsort(ep, kind="stable")
    ep, name, rate = ep[order], name[order], rate[order]
    first = np.searchsorted(ep, np.arange(obs.n_epochs + 1))
    row_of = np.searchsorted(obs.epochs, positions.epochs)
    mask = np.radians(cfg.elevation_mask)
    for k in range(n):
        i, r = int(row_of[k]), positions.xyz[k]
        if i >= obs.n_epochs or obs.epochs[i] != positions.epochs[k] or not np.isfinite(r).all():
            continue
        rows = slice(first[i], first[i + 1])
        sats, which = np.unique(name[rows], return_inverse=True)
        if sats.size < cfg.min_sats:
            continue
        model, spos = _range_rates(ephemeris, sats.tolist(), positions.epochs[k], r, np.full(sats.size, 0.075))
        _, el = azimuth_elevation(r, np.nan_to_num(spos, nan=1.0))
        d = spos - r
        e = d / np.linalg.norm(d, axis=1)[:, None]
        good = (np.isfinite(model) & (el > mask))[which]
        z, a = rate[rows] - model[which], np.column_stack([-e[which], np.ones(which.size)])
        s = cfg.sigma / np.maximum(np.sin(el[which]), 0.1)
        x = None
        while np.unique(which[good]).size >= cfg.min_sats:
            w = 1.0 / s[good] ** 2
            normal = (a[good] * w[:, None]).T @ a[good]
            try:
                q = np.linalg.inv(normal)
            except np.linalg.LinAlgError:
                break
            x = q @ ((a[good] * w[:, None]).T @ z[good])
            v = z[good] - a[good] @ x
            worst = int(np.argmax(np.abs(v) / s[good]))
            if abs(v[worst]) <= max(cfg.outlier_sigma * s[good][worst], cfg.outlier_floor):
                break
            good[np.where(good)[0][worst]] = False
            x = None
        if x is None:
            continue
        dof = int(good.sum()) - 4
        # with enough observations the residuals tell how good the Doppler of this receiver is
        scale = float(np.sum(v ** 2 * w)) / dof if dof >= 6 else 1.0
        vel[k], drift[k], count[k] = x[:3], x[3], np.unique(which[good]).size
        sig[k] = np.sqrt(np.diag(q)[:3] * scale)
        lat, lon, _ = (float(u) for u in ecef_to_geodetic(r))
        enu[k] = enu_rotation(lat, lon) @ x[:3]
    out = positions.extra
    out["velocity"], out["velocity_sigma"] = vel, sig
    out["velocity_east"], out["velocity_north"], out["velocity_up"] = enu.T
    out["speed"] = np.hypot(enu[:, 0], enu[:, 1])
    out["course"] = np.degrees(np.arctan2(enu[:, 0], enu[:, 1])) % 360.0
    out["clock_drift"], out["velocity_satellites"] = drift, count
    return positions
