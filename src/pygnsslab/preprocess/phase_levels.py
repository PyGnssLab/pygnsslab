"""Cycle slips from the ionosphere-free phase, with known orbits and satellite clocks.

The geometry-free phase shows a slip only if the ionosphere is calmer than a cycle.  During
geomagnetic storms and near the equator it changes by decimetres in 30 seconds: small slips
are hidden, and the ionosphere itself is taken for slips.  The ionosphere-free phase does not
have this problem, but it contains the distance and the clocks.  With the orbits and clocks
that PPP needs anyway the distance is known; what remains is the clock of the receiver and an
error of its position, and they are the same for all satellites.  :class:`PhaseLevels` removes both, so
that the phase of every satellite becomes a level that is constant within a centimetre or two
from epoch to epoch, and jumps by at least ten centimetres at nearly every slip.

:func:`ionosphere_free_detector` looks for jumps of this level.  Few combinations of slips
change it by less, for GPS for example 4 and 5 cycles on L1 and L2 (5 cm); they change the wide lane, whose
mean before and after is compared.

References
----------
* Blewitt (1990), doi:10.1029/GL017i003p00199
* Cai et al. (2013), doi:10.1007/s10291-012-0275-7

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np

from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic
from ..models import troposphere as tropo
from ..models.satellite import nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay
from ..orbits.sunmoon import sun_moon_ecef
from .cycle_slip import (
    SlipConfig, effective_max_gap, geometry_free, geometry_free_detector, melbourne_wubbena, time_difference_slips,
)

#: satellites below this elevation do not contribute to the clock and the displacement of the receiver [rad]
_LOWEST = np.radians(7.0)
#: below this elevation no level is given: errors of the troposphere model change it by decimetres from epoch to epoch [rad]
_NO_LEVEL = np.radians(5.0)
#: code of one epoch: standard deviation at the zenith [m], and the largest one of a usable position [m]
_CODE_SIGMA, _WORST_POSITION = 1.0, 50.0
#: zenith wet delay [m] of the computed distances
_ZWD = 0.10


def ionosphere_free(values: np.ndarray, freq: np.ndarray) -> np.ndarray:
    """Ionosphere-free combination; ``values`` (..., n_sats, 2), ``freq`` (n_sats, 2)."""
    a = freq[:, 0] ** 2 / (freq[:, 0] ** 2 - freq[:, 1] ** 2)
    return a * values[..., 0] + (1.0 - a) * values[..., 1]


class PhaseLevels:
    """Ionosphere-free phases without everything that all satellites have in common.

    From epoch to epoch the change of the receiver clock, and for a moving
    receiver its displacement, are estimated from the phases of all satellites
    that agree with each other
    (:func:`~pygnsslab.preprocess.cycle_slip.time_difference_slips`) and added
    up.  The code gives the position to which the sum belongs: an error of one
    metre would let the levels drift by some millimetres in 30 seconds.

    Parameters
    ----------
    epochs : (n_epochs,) time tags
    signals : selected signals, one entry per constellation
        (:class:`~pygnsslab.positioning.observables.SystemSignals`)
    ephemeris : orbits and satellite clocks (object with ``state``); those of the broadcast
        messages jump whenever a new message is used
    position : approximate position of the receiver [m]
    moving : the receiver moves
    config : slip settings
    troposphere : troposphere model; without it a standard atmosphere
    """

    def __init__(self, epochs: np.ndarray, signals: Sequence, ephemeris, position: np.ndarray, moving: bool = False,
                 config: Optional[SlipConfig] = None, troposphere=None):
        self.epochs, self.signals = epochs, list(signals)
        self.offset = np.cumsum([0] + [s.n_sats for s in self.signals])
        n_ep, n = epochs.size, int(self.offset[-1])
        self.computed = np.full((n_ep, n), np.nan)          # computed distance, delays and common part [m]
        self.windup = np.zeros((n_ep, n))                   # [cycles]
        #: (n_epochs,) number of the piece of the data; levels of different pieces cannot be compared
        self.piece = np.zeros(n_ep, dtype=int)
        self._run(config or SlipConfig(), ephemeris, np.array(position, dtype=float), moving, troposphere)

    def level(self, i: int, bands: Sequence[int] = (0, 1)) -> np.ndarray:
        """(n_epochs, n_sats) level [m] of constellation ``i`` from two bands; NaN where it is not known
        (no orbit, too few satellites) or below 5 degrees elevation."""
        s, cols, b = self.signals[i], slice(self.offset[i], self.offset[i + 1]), list(bands)
        freq = s.freq[:, b]
        return (ionosphere_free(s.phase[:, :, b], freq) - self.computed[:, cols]
                - ionosphere_free(C / freq, freq) * self.windup[:, cols])

    def _run(self, cfg, ephemeris, x, moving, troposphere):
        sats = np.concatenate([np.asarray(s.sats).astype(str) for s in self.signals])
        code = np.concatenate([ionosphere_free(s.code[:, :, :2], s.freq[:, :2]) for s in self.signals], axis=1)
        phase = np.concatenate([ionosphere_free(s.phase[:, :, :2], s.freq[:, :2]) for s in self.signals], axis=1)
        wave = np.concatenate([ionosphere_free(C / s.freq[:, :2], s.freq[:, :2]) for s in self.signals])
        group = np.concatenate([np.full(s.n_sats, i) for i, s in enumerate(self.signals)])
        n = sats.size
        known = np.array([ephemeris.has(s) if hasattr(ephemeris, "has") else True for s in sats])
        windup = np.full(n, np.nan)
        direction = np.full((n, 3), np.nan)                 # last one of every satellite in this piece
        turned = np.zeros(n)                                # sum of the changes of the direction times the error of x [m]
        before = np.full(n, np.nan)                         # phase minus distance, at the last epoch [m]
        scatter = np.full(n, 0.01 ** 2)
        clock = 0.0
        suspect = self._wide_lane_steps(cfg)
        # x: position, of a moving receiver the sum of its displacements; error, weight: running mean of its
        # difference to the position from the code
        error, weight = np.zeros(3), 0.0 if moving else 20.0
        t_last = None

        def satellites(k):
            j = np.where(known & np.isfinite(code[k]) & np.isfinite(phase[k]))[0]
            if j.size == 0:
                return j, np.zeros((0, 3)), np.zeros(0)
            names, t = sats[j].tolist(), self.epochs[k]
            _, c0 = ephemeris.state(names, t, -code[k, j] / C)
            pos, clk = ephemeris.state(names, t, -code[k, j] / C - np.nan_to_num(c0))[:2]
            good = np.isfinite(pos[:, 0]) & np.isfinite(clk)
            return j[good], pos[good], clk[good]

        if not moving:
            # the given position may be a rough one from the file header
            some = [(k, *satellites(k)) for k in np.unique(np.linspace(0, self.epochs.size - 1, 15).astype(int))]
            fixes = [f for f in (_code_position(x, pos, clk, code[k, j], group[j]) for k, j, pos, clk in some if j.size) if f is not None]
            if len(fixes) >= 3 and np.linalg.norm(np.median(fixes, axis=0) - x) > 10.0:
                x = np.median(fixes, axis=0)

        for k, t in enumerate(self.epochs):
            j, pos, clk = satellites(k)
            fix = _code_position(x, pos, clk, code[k, j], group[j]) if j.size else None
            if j.size == 0 or (moving and fix is None):
                self.piece[k:] += 1
                t_last = None
                continue
            if t_last is None and moving:
                x, error, weight = fix, np.zeros(3), 0.0

            step = None
            rot, e, el, delay = _geometry(x, pos, clk, t, troposphere)
            turn = _windup(x, rot, t, windup[j])
            if t_last is not None:
                dt = float((t - t_last).astype("timedelta64[ns]").astype(np.int64)) / 1e9
                now = phase[k, j] - delay - wave[j] * turn
                q = np.where(np.isfinite(before[j]) & (el > _LOWEST))[0]
                if q.size:
                    jq = j[q]
                    change = now[q] - before[jq] - (e[q] - direction[jq]) @ error
                    limit = np.maximum(0.05 + cfg.gf_rate * dt, 4.0 * np.sqrt(scatter[jq])) * np.where(el[q] < np.radians(15.0), 1.6, 1.0)
                    step = _common_change(change, e[q], limit, scatter[jq], moving, suspect[k, jq])
            if step is not None:
                common, misfit = step
                scatter[jq] += 0.05 * (np.minimum(np.abs(misfit), 0.1) ** 2 - scatter[jq])
                clock += common[0]
                if moving:
                    x = x + common[1:]
            elif k:
                self.piece[k:] += 1
                clock = 0.0
                direction[:] = np.nan
                if moving and t_last is not None:
                    x, error, weight = fix, np.zeros(3), 0.0

            if moving:                                      # with the new position
                rot, e, el, delay = _geometry(x, pos, clk, t, troposphere)
            windup[j] = np.where(np.isfinite(turn), turn, windup[j])
            before[:] = np.nan
            before[j] = phase[k, j] - delay - wave[j] * windup[j]
            # only the change of this term matters: the sum of the displacements may drift slowly, and its product
            # with the whole direction would pass the drift on to all satellites
            seen = np.isfinite(direction[j, 0])
            turned[j] = np.where(seen, turned[j] + (e - np.nan_to_num(direction[j])) @ error, 0.0)
            direction[j] = e
            self.computed[k, j] = np.where(el > _NO_LEVEL, delay + clock + turned[j], np.nan)
            self.windup[k, j] = windup[j]
            if fix is not None:
                weight = min(weight + 1.0, 100.0) if moving else weight + 1.0
                error = error + (x - fix - error) / weight
            t_last = t

    def _wide_lane_steps(self, cfg) -> np.ndarray:
        """Size [cycles] of a possible step of the wide lane at every observation, 0 where there is none, for
        the first two bands of all satellites.  A step is where its size is largest, or one observation beside it."""
        t = (self.epochs - self.epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
        out = np.zeros(self.computed.shape)
        for s, first in zip(self.signals, self.offset):
            mw = melbourne_wubbena(s.code[:, :, :2], s.phase[:, :, :2], s.freq[:, :2])
            for i in range(s.n_sats):
                k = np.where(np.isfinite(mw[:, i]))[0]
                if k.size < 7:
                    continue
                size = np.abs(_contrast(t[k], mw[k, i], 0, k.size, cfg.wide_lane_window))
                around = np.max([np.roll(size, m) for m in range(-3, 4)], axis=0)
                top = (size > cfg.wide_lane_min) & (size >= around)
                near = top | np.roll(top, 1) | np.roll(top, -1)
                out[k[near], first + i] = size[near]
        return out


def _geometry(x, pos, clk, t, troposphere):
    """Rotated satellite positions, directions, elevations [rad], and distance with satellite clock and delays [m]."""
    rot = sagnac_rotate(pos, np.linalg.norm(pos - x, axis=1) / C)
    d = rot - x
    rho = np.linalg.norm(d, axis=1)
    az, el = azimuth_elevation(x, rot)
    lat, lon, height = (float(v) for v in ecef_to_geodetic(x))
    trop = tropo.model_delay(troposphere, t, lat, lon, height, np.maximum(el, np.radians(3.0)), az)
    return rot, d / rho[:, None], el, rho + shapiro_delay(x, rot) - C * clk + trop.a_priori + trop.mw * _ZWD


def _windup(x, rot, t, before):
    sun, _ = sun_moon_ecef(t, 0.0)
    ex, ey, _ = nominal_attitude(rot, sun)
    return phase_windup(x, rot, ex, ey, before)


def _code_position(x, pos, clk, code, group) -> Optional[np.ndarray]:
    """Position from the codes of one epoch; ``None`` if they do not determine it."""
    clocks = (group[:, None] == np.unique(group)).astype(float)
    if group.size < 3 + clocks.shape[1]:
        return None
    x = x.copy()
    for _ in range(8):
        rot = sagnac_rotate(pos, np.linalg.norm(pos - x, axis=1) / C)
        d = rot - x
        rho = np.linalg.norm(d, axis=1)
        far = np.linalg.norm(x) < 6.0e6                     # start at the centre of the Earth: no elevation yet
        s = np.ones(rho.size) if far else np.sin(np.maximum(azimuth_elevation(x, rot)[1], np.radians(3.0)))
        h = np.hstack([-d / rho[:, None], clocks]) * (s / _CODE_SIGMA)[:, None]
        v = (code - rho + C * clk - (0.0 if far else 2.4 / s)) * s / _CODE_SIGMA
        try:
            cov = np.linalg.inv(h.T @ h)
        except np.linalg.LinAlgError:
            return None
        dx = (cov @ (h.T @ v))[:3]
        x = x + dx
        if not np.isfinite(x).all():
            return None
        if np.linalg.norm(dx) < 1.0:
            return x if np.sqrt(np.trace(cov[:3, :3])) < _WORST_POSITION else None
    return None


def _common_change(change, direction, limit, scatter, moving, suspect):
    """Change of the clock [m], and displacement [m] if the receiver moves, on which the satellites agree,
    and the misfits of all satellites; ``None`` if too few agree.

    With few satellites the phases do not tell which one jumped.  If not all agree, it is tried first whether the
    others agree without the ``suspect`` ones, whose wide lane has a step of this size [cycles]: without all
    of them, then without one of them."""
    n = change.size
    least = 5 if moving else 2                              # one more than the unknowns
    if n < least:
        return None

    def agreeing(tried):
        jumped, _ = time_difference_slips(change[tried], direction[tried], limit[tried], moving)
        out = np.zeros(n, dtype=bool)
        out[np.where(tried)[0][~jumped]] = True
        return out

    everyone = np.ones(n, dtype=bool)
    agree = agreeing(everyone)
    if not agree.all():
        which = np.where(suspect > 0.0)[0]
        groups = [suspect <= 0.0] if which.size else []
        if which.size > 1:
            groups += [np.arange(n) != i for i in which[np.argsort(-suspect[which])]]
        for tried in groups:
            some = agreeing(tried) if tried.sum() >= least else ~everyone
            if some.sum() >= least:
                agree = some
                break
    if agree.sum() < least:
        return None
    a = np.column_stack([np.ones(n), -direction]) if moving else np.ones((n, 1))
    w = np.where(agree, 1.0 / np.sqrt(scatter + 0.004 ** 2), 0.0)
    x = np.linalg.lstsq(a * w[:, None], change * w, rcond=None)[0]
    return x, change - a @ x


def ionosphere_free_detector(epochs, code, phase, lli, freq, cfg: SlipConfig, level=None, piece=None):
    """Jumps of the ionosphere-free phase and steps of the wide lane, gaps and
    loss-of-lock flags; arguments and results of
    :func:`~pygnsslab.preprocess.cycle_slip.detect_cycle_slips`, in addition
    ``level`` and ``piece`` of :class:`PhaseLevels`.

    Where no level is known (no orbit, too few satellites) the result of
    :func:`~pygnsslab.preprocess.cycle_slip.geometry_free_detector` counts.
    """
    if level is None:
        raise ValueError("the slip detector 'ionosphere-free' needs precise orbits and clocks: it can be used in PPP only")
    n_ep, n_sat = code.shape[:2]
    valid = np.isfinite(code).all(axis=2) & np.isfinite(phase).all(axis=2)
    # satellites with steps between two observations at which no change of the level is known
    seen = valid & np.isfinite(level)
    unknown = np.array([not seen[valid[:, s], s].all() for s in range(n_sat)], dtype=bool)
    if n_ep and piece[-1] != piece[0]:
        unknown[:] = True
    other = np.zeros((n_ep, n_sat), dtype=bool)
    if unknown.any():
        other[:, unknown], _ = geometry_free_detector(
            epochs, code[:, unknown], phase[:, unknown], lli[:, unknown], freq[unknown], cfg)
    gf, mw = geometry_free(phase), melbourne_wubbena(code, phase, freq)
    t = (epochs - epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9 if n_ep else np.zeros(0)
    max_gap = effective_max_gap(epochs, cfg)
    lost = ((lli & 1) != 0).any(axis=2) if cfg.use_lli else np.zeros((n_ep, n_sat), dtype=bool)
    slip, usable = np.zeros((n_ep, n_sat), dtype=bool), valid.copy()
    for s in range(n_sat):
        idx = np.where(valid[:, s])[0]
        if idx.size == 0:
            continue
        starts, outside = _arc_starts(t[idx], level[idx, s], piece[idx], mw[idx, s], gf[idx, s], freq[s], other[idx, s],
                                      lost[idx, s], max_gap, cfg)
        slip[idx[starts], s] = True
        usable[idx[outside], s] = False
        for a, b in zip(starts, starts[1:] + [idx.size]):
            if b - a < cfg.min_arc:
                usable[idx[a:b], s] = False
    return slip, usable


ionosphere_free_detector.needs_levels = True                 # the engine computes the levels


def _typical(v: np.ndarray) -> float:
    """Median of the absolute values that are not NaN; NaN for fewer than four."""
    v = np.abs(v[np.isfinite(v)])
    return float(np.median(v)) if v.size > 3 else np.nan


def _arc_starts(t, level, piece, mw, gf, freq, other, lost, max_gap, cfg) -> Tuple[List[int], List[int]]:
    """First observations of the arcs of one satellite, and observations that jump out and back again."""
    n = t.size
    forced = lost.copy()
    forced[0] = True
    forced[1:] |= np.diff(t) > max_gap
    ends = np.append(np.where(forced)[0], n)
    dl, dg = np.full(n, np.nan), np.full(n, np.nan)         # changes since the last observation
    dl[1:] = np.where(np.diff(piece) == 0, np.diff(level), np.nan)
    dg[1:] = np.diff(gf)
    dl[forced], dg[forced] = np.nan, np.nan
    known = np.isfinite(dl)

    # wide lane without regard to slips
    here = np.arange(n)
    piece_end = ends[np.searchsorted(ends, here, side="right")]
    contrast = _contrast(t, mw, np.maximum.accumulate(np.where(forced, here, 0)), piece_end, cfg.wide_lane_window)

    doubtful = forced | (~known & other) | (known & (np.abs(dl) > cfg.level_min)) | (known & (np.abs(contrast) > 0.7 * cfg.wide_lane_min))
    starts: List[int] = []
    outside: List[int] = []
    start, back = 0, -1
    level = level.copy()
    for i in np.where(doubtful)[0]:
        i = int(i)
        if i <= back:
            continue
        if not (forced[i] or not known[i]):
            end = int(piece_end[i])
            near = np.r_[max(start + 1, i - 20):i, i + 1:min(end, i + 21)]
            noise = _typical(dl[near])
            noise = max(0.004, noise) if np.isfinite(noise) else 0.02
            limit = min(max(cfg.level_min, cfg.level_sigma * noise), cfg.level_max)
            jump = dl[i]
            if abs(jump) > limit:
                a, b = max(start, i - 6), min(end, i + 4)
                around = np.where(piece[a:b] == piece[i], level[a:b], np.nan)
                usual = around[:i - a]
                usual = np.median(usual[np.isfinite(usual)][-3:])
                returns = np.where(np.abs(around[i - a:] - usual) <= limit)[0]
                if returns.size:                            # at most three observations beside the level
                    back = i + int(returns[0])
                    outside += range(i, back)
                    level[i:back] = np.nan
                    continue
            elif not _wide_lane_step(i, start, end, t, mw, dg, jump, limit, near, freq, cfg):
                continue
        starts.append(i)
        start = i
    return starts, outside


def _contrast(t, mw, start, end, window) -> np.ndarray:
    """Mean of ``mw`` in the time ``window`` after minus mean before every observation, within ``start`` and
    ``end`` (one value per observation); 0 with fewer than three observations on one side."""
    total, here = np.append(0.0, np.cumsum(mw)), np.arange(t.size)
    first = np.maximum(np.searchsorted(t, t - window, side="left"), start)
    last = np.minimum(np.searchsorted(t, t + window, side="left"), end)
    nb, na = here - first, last - here
    out = np.zeros(t.size)
    i = np.where((nb >= 3) & (na >= 3))[0]
    out[i] = (total[last[i]] - total[i]) / na[i] - (total[i] - total[first[i]]) / nb[i]
    return out


def _wide_lane_step(i, start, end, t, mw, dg, jump, limit, near, freq, cfg) -> bool:
    """A step of the wide lane at observation ``i`` that a slip explains which the ionosphere-free phase hardly shows."""
    def contrast(c):
        a = max(start, int(np.searchsorted(t, t[c] - cfg.wide_lane_window, side="left")))
        b = min(end, int(np.searchsorted(t, t[c] + cfg.wide_lane_window, side="left")))
        return mw[a:c], mw[c:b]

    before, after = contrast(i)
    if min(before.size, after.size) < 3:
        return False
    step = float(after.mean() - before.mean())
    # neighbouring values are correlated (multipath): a third of them counts
    sigma = max(0.05, float(before.std()), float(after.std())) * np.sqrt(3.0 / before.size + 3.0 / after.size)
    if abs(step) <= max(cfg.wide_lane_min, cfg.wide_lane_sigma * sigma):
        return False
    for c in range(max(start + 3, i - 2), min(end - 3, i + 2) + 1):         # not beside the step
        if c != i:
            u, v = contrast(c)
            if min(u.size, v.size) >= 3 and abs(v.mean() - u.mean()) > abs(step):
                return False
    # is there a pair of integers that explains the wide lane, the ionosphere-free and the geometry-free phase?
    around = dg[near]
    around = around[np.isfinite(around)]
    if around.size < 4:
        return True
    usual = float(np.median(around))
    scatter = 1.5 * float(np.median(np.abs(around - usual)))
    wave = C / freq
    a = freq[0] ** 2 / (freq[0] ** 2 - freq[1] ** 2)
    n1 = np.arange(-200, 201)
    n2 = n1 - int(np.rint(step))
    fits = (np.abs(a * wave[0] * n1 + (1.0 - a) * wave[1] * n2 - jump) <= limit) & (
        np.abs(wave[0] * n1 - wave[1] * n2 - (dg[i] - usual)) <= max(cfg.gf_threshold, 5.0 * scatter))
    return bool((fits & (n1 != n2)).any())
