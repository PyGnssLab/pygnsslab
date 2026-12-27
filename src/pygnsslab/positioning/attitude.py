"""Heading and pitch from two antennas on one platform.

The vector between the antennas is an ordinary baseline whose base moves as well
(``RelativeConfig(moving_base=True)`` of :mod:`.relative`).  This module contains
what is special about it:

* the position of the base is needed only roughly: an error of 5 m changes a
  vector of 10 m by some micrometres.  It is taken from its code observations;
* two receivers measure when their own clocks show the time of the epoch.  If the
  clocks differ by 4 ms, a car at 20 m/s has moved by 8 cm in between
  (:func:`way_between`);
* the distance between the antennas is often known.  It is an equation without
  noise from the satellites, and tells the right integers from wrong ones
  (:func:`length_search`);
* the direction of the vector and its uncertainty (:func:`direction`).

One vector gives two angles, heading and pitch.  The rotation about the vector
itself needs a third antenna.

References
----------
* Teunissen (2006), doi:10.2478/v10018-007-0009-1
* Teunissen (2010), doi:10.1007/s00190-010-0380-8

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np

from ..constants import C
from ..coords import ecef_to_geodetic, enu_rotation
from ..io.rinex_obs import ObsData
from .ambiguity import FixResult, Resolver
from .lambda_ar import LambdaError, _search, decorrelate
from .solution import PositionSolution
from .spp import SPPConfig, spp
from .velocity import doppler_velocity


def track(obs: ObsData, ephemeris, systems: str, given: Optional[PositionSolution] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Position (n, 3) and receiver clock [s] at every epoch from the code
    observations; the positions of ``given`` replace those from the code."""
    own = spp(obs, ephemeris, config=SPPConfig(systems=systems))
    xyz = own.xyz
    if given is not None:
        if not isinstance(given, PositionSolution):
            raise ValueError("base_position of a moving base must be a PositionSolution")
        xyz = np.full_like(xyz, np.nan)
        _, i, j = np.intersect1d(obs.epochs, given.epochs, return_indices=True)
        xyz[i] = given.xyz[j]
    clock = np.full(xyz.shape[0], np.nan)
    for s in systems[::-1]:                                 # of the first constellation that has one
        if s in own.clock:
            clock = np.where(np.isfinite(own.clock[s]), own.clock[s], clock)
    return xyz, clock / C


def way_between(epochs: np.ndarray, position: np.ndarray, offset: np.ndarray, obs: ObsData, ephemeris) -> Tuple[np.ndarray, np.ndarray]:
    """Way (n, 3) [m] of the base while ``offset`` [s] passes.

    ``offset`` is the time by which the rover measured later than the base.  The
    velocity of the base comes from its Doppler observations, where there are none
    from its positions, if these are at most 5 s apart.  (If both antennas are on one
    vehicle, the velocity of the other one is used instead of none, see
    :func:`.relative.relative`.)  Returns the way and the mask of the epochs with a
    known velocity.
    """
    base = PositionSolution(epochs, "base")
    base.xyz = position
    try:
        velocity = doppler_velocity(obs, ephemeris, base).extra["velocity"]
    except ValueError:                                      # no Doppler observations
        velocity = np.full_like(position, np.nan)
    missing = ~np.isfinite(velocity[:, 0])
    if missing.any() and epochs.size > 2:
        t = (epochs - epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
        dt = t[2:] - t[:-2]
        change = np.full_like(position, np.nan)
        change[1:-1] = (position[2:] - position[:-2]) / dt[:, None]
        change[1:-1][dt > 10.0] = np.nan
        velocity[missing] = change[missing]
    known = np.isfinite(velocity[:, 0]) & np.isfinite(offset)
    return np.where(known[:, None], np.nan_to_num(velocity) * np.nan_to_num(offset)[:, None], 0.0), known


def direction(vector: np.ndarray, cov: np.ndarray, position: np.ndarray) -> Dict[str, np.ndarray]:
    """Components, heading and pitch of vectors between two antennas.

    Parameters
    ----------
    vector, cov : (n, 3) and (n, 3, 3), Earth-fixed [m]
    position : (n, 3) approximate position of the platform

    Returns
    -------
    ``baseline_east``, ``baseline_north``, ``baseline_up`` and ``baseline_length``
    [m], ``heading`` (from north, clockwise) and ``pitch`` (above the horizon) of the
    vector, ``heading_sigma`` and ``pitch_sigma`` [deg]
    """
    n = vector.shape[0]
    enu, q = np.full((n, 3), np.nan), np.full((n, 3, 3), np.nan)
    for k in np.where(np.isfinite(vector[:, 0]))[0]:
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(position[k]))
        r = enu_rotation(lat, lon)
        enu[k], q[k] = r @ vector[k], r @ cov[k] @ r.T
    e, nn, u = enu.T
    s = np.maximum(np.hypot(e, nn), 1e-6)
    length = np.linalg.norm(enu, axis=1)
    # derivatives of both angles with respect to east, north, up
    dh = np.stack([nn, -e, np.zeros(n)], axis=1) / s[:, None] ** 2
    dp = np.stack([-u * e / s, -u * nn / s, s], axis=1) / np.maximum(length, 1e-6)[:, None] ** 2
    sigma = [np.degrees(np.sqrt(np.maximum(np.einsum("ni,nij,nj->n", d, q, d), 0.0))) for d in (dh, dp)]
    return {
        "baseline_east": e, "baseline_north": nn, "baseline_up": u, "baseline_length": length,
        "heading": np.degrees(np.arctan2(e, nn)) % 360.0, "pitch": np.degrees(np.arctan2(u, np.hypot(e, nn))),
        "heading_sigma": sigma[0], "pitch_sigma": sigma[1],
    }


def length_search(
    resolver: Resolver,
    x: np.ndarray,
    p: np.ndarray,
    ia: np.ndarray,
    ids: np.ndarray,
    arcs: np.ndarray,
    group: np.ndarray,
    wavelength: np.ndarray,
    origin: np.ndarray,
    length: float,
    sigma: float,
    candidates: int = 60,
    max_cost: float = 2.0,
    max_loops: int = 20000,
) -> Optional[FixResult]:
    """Integers that fit the observations and the known distance of the antennas.

    The arguments up to ``wavelength`` are those of :meth:`.Resolver.fix_direct`.
    The integer vectors nearest to the float solution are taken in turn; each gives a
    fixed position, and its distance from ``origin`` is compared with ``length``.
    The best one minimises::

        (a - z)' Qa^-1 (a - z) + (|b(z)| - length)^2 / (sigma^2 + sigma_b(z)^2)

    It is accepted if the second best is worse by the factor of the ratio test,
    if no vector outside the searched ellipsoid can be better than that, and if the
    minimum itself is at most ``max_cost`` per ambiguity.  In the tests it was 0.05 to
    0.5 with the right distance and 12 or more if the distance was wrong by 20 cm: then
    other integers fit the wrong distance, but not the observations.
    """
    sd = resolver._differences(x, p, ia, ids, arcs, group, wavelength, None, np.ones(ia.size, dtype=bool))
    if sd is None:
        return None
    rows_i, rows_r, lam, _, _ = sd
    n = rows_i.size
    if n < 3 or n > 40:
        return None
    dm = np.zeros((n, ia.size))
    dm[np.arange(n), rows_i] = 1.0 / lam
    dm[np.arange(n), rows_r] = -1.0 / lam
    a = (x[ia][rows_i] - x[ia][rows_r]) / lam
    q = dm @ p[np.ix_(ia, ia)] @ dm.T
    pa = p[:3][:, ia] @ dm.T
    try:
        z, low, d = decorrelate(0.5 * (q + q.T))
        near = np.round(a)
        found, dist, complete = _search(low, d, z.T @ (a - near), candidates, max_loops=max_loops)
        if not complete or dist.size < 2:
            return None
        integers = np.rint(np.linalg.solve(z.T, found)).T + near
        gain = np.linalg.solve(0.5 * (q + q.T), pa.T).T
    except (LambdaError, np.linalg.LinAlgError):
        return None
    vectors = x[:3] - origin - (a - integers) @ gain.T
    cov = p[:3, :3] - gain @ pa.T
    size = np.linalg.norm(vectors, axis=1)
    u = vectors / np.maximum(size, 1e-6)[:, None]
    variance = sigma ** 2 + np.maximum(np.einsum("ni,ij,nj->n", u, cov, u), 0.0)
    cost = dist + (size - length) ** 2 / variance
    order = np.argsort(cost)
    best = float(cost[order[0]])
    ratio = min(float(cost[order[1]]), float(dist[-1]) if dist.size == candidates else np.inf) / max(best, 1e-9)
    need = resolver.cfg.ratio if isinstance(resolver.cfg.ratio, (int, float)) else resolver.cfg.weak_ratio
    if ratio < need or best > max_cost * n:
        return None
    return resolver._condition(x, p, ia, dm, (np.eye(n), integers[order[0]], min(ratio, 10.0), np.nan), check=False)
