"""Cycle slip detection on dual-frequency observations.

Combines four indicators per satellite: data gaps, the loss-of-lock
indicator of the RINEX file, jumps of the geometry-free phase combination
and jumps of the Melbourne-Wübbena combination (TurboEdit style).

Slips that change both carriers by nearly the same length (for GPS L1/L2
e.g. 4 and 3 or 5 and 4 cycles) are below the noise of both combinations at
usual sampling rates; they change the ionosphere-free phase by decimetres
and are caught by the residual test of the positioning filter instead.

References
----------
* Blewitt (1990), doi:10.1029/GL017i003p00199
* Melbourne (1985)
* Wübbena (1985)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable, Optional, Union

import numpy as np

from .. import extensions
from ..constants import C


@dataclass
class SlipConfig:
    """Thresholds of the cycle slip detector."""

    #: name of the detector, or an own function
    #: (:data:`pygnsslab.extensions.slip_detectors`); it gets this object.  ``"auto"``: in PPP
    #: with two or more frequencies and precise orbits and clocks ``"ionosphere-free"``, which also works in a
    #: disturbed ionosphere (``studies/cycle_slips``), everywhere else ``"geometry-free"``
    detector: Union[str, Callable] = "auto"

    #: look for slips in all epochs of the file before the engine thins the data to
    #: its ``interval`` (or to the epochs that rover and base have in common).  In data
    #: thinned to 5 minutes half of the slips of one cycle are not seen
    #: (``studies/cycle_slips``)
    full_rate: bool = False
    #: a gap longer than this starts a new arc [s]
    max_gap: float = 180.0
    #: use the RINEX loss-of-lock indicator (bit 0)
    use_lli: bool = True
    #: threshold on the epoch-to-epoch change of the geometry-free phase
    #: after removing the trend of the previous step [m]
    gf_threshold: float = 0.04
    #: additional allowance per second of data spacing [m/s]
    gf_rate: float = 0.0001
    #: the threshold is raised to this many times the running scatter of the
    #: detrended geometry-free changes of the arc (active ionosphere)
    gf_sigma: float = 4.0
    #: in data with a longer sampling interval than this [s] a jump of the
    #: geometry-free phase is a slip only if it also disagrees with the
    #: following step: over minutes the ionosphere changes its rate by more than
    #: the threshold, and the new rate goes on, whereas a slip happens once.  At
    #: short intervals this is not needed and would hide small slips
    #: (``studies/cycle_slips``)
    gf_look_ahead: float = 45.0
    #: Melbourne-Wübbena: number of sigmas of the running arc statistics
    mw_sigma: float = 4.0
    #: Melbourne-Wübbena: minimum jump considered a slip [wide-lane cycles]
    mw_min: float = 1.8
    #: detector "ionosphere-free": jump of the ionosphere-free phase that is a slip [m]: a
    #: multiple of its usual change from epoch to epoch, but not less than the first and not
    #: more than the second value (one cycle on one frequency changes it by 30 to 50 cm; a
    #: satellite that slips again and again must not pass for a noisy one)
    level_min: float = 0.07
    level_max: float = 0.15
    level_sigma: float = 5.0
    #: detector "ionosphere-free": smallest step of the mean wide lane [cycles], multiple of
    #: its standard deviation, and time before and after the step for the means [s]
    wide_lane_min: float = 0.6
    wide_lane_sigma: float = 5.0
    wide_lane_window: float = 450.0
    #: single-frequency data: largest misfit of the change of a phase between
    #: two epochs [m], additional allowance per second between them [m/s], and
    #: multiple of the running scatter of the satellite (active ionosphere)
    single_threshold: float = 0.07
    single_rate: float = 0.0005
    single_sigma: float = 4.0
    #: arcs shorter than this many epochs are flagged unusable
    min_arc: int = 3


def effective_max_gap(epochs: np.ndarray, config: Optional["SlipConfig"] = None) -> float:
    """Largest time step [s] over which an arc continues: ``max_gap``, but at
    least 2.5 sampling intervals, so that sparse data (e.g. one epoch every
    five minutes) are not cut into single epochs."""
    cfg = config or SlipConfig()
    return max(cfg.max_gap, 2.5 * _sampling_interval(epochs))


def _sampling_interval(epochs: np.ndarray) -> float:
    """Median time step [s]; 0 for less than three epochs."""
    if epochs.size < 3:
        return 0.0
    return float(np.median(np.diff(epochs).astype("timedelta64[ns]").astype(np.int64))) / 1e9


def geometry_free(phase: np.ndarray) -> np.ndarray:
    """Geometry-free phase combination L1 - L2 [m] (last axis = band)."""
    return phase[..., 0] - phase[..., 1]


def melbourne_wubbena(code: np.ndarray, phase: np.ndarray, freq: np.ndarray) -> np.ndarray:
    """Melbourne-Wübbena combination in wide-lane cycles.

    ``code`` and ``phase`` are in metres with shape (..., n_sats, 2); ``freq``
    has shape (n_sats, 2).
    """
    f1, f2 = freq[:, 0], freq[:, 1]
    wl = (f1 * phase[..., 0] - f2 * phase[..., 1]) / (f1 - f2)
    nl = (f1 * code[..., 0] + f2 * code[..., 1]) / (f1 + f2)
    return (wl - nl) / (C / (f1 - f2))


def detect_cycle_slips(
    epochs: np.ndarray,
    code: np.ndarray,
    phase: np.ndarray,
    lli: np.ndarray,
    freq: np.ndarray,
    config: Optional[SlipConfig] = None,
    level: Optional[np.ndarray] = None,
    piece: Optional[np.ndarray] = None,
):
    """Flag the epochs at which a new ambiguity arc starts, with the detector
    named in ``config`` (default: :func:`geometry_free_detector`, with ``level``
    :func:`~pygnsslab.preprocess.phase_levels.ionosphere_free_detector`).

    Parameters
    ----------
    epochs : (n_epochs,) time tags
    code, phase : (n_epochs, n_sats, 2) observations [m]
    lli : (n_epochs, n_sats, 2) loss-of-lock indicators
    freq : (n_sats, 2) carrier frequencies [Hz]
    level, piece : phases without distance and clocks
        (:class:`~pygnsslab.preprocess.phase_levels.PhaseLevels`), only for detectors with the attribute ``needs_levels``

    Returns
    -------
    slip : (n_epochs, n_sats) bool, True where an arc starts (first epoch of
        a satellite, gap, or detected slip)
    usable : (n_epochs, n_sats) bool, True where all four observations exist
        and the arc is long enough
    """
    cfg = config or SlipConfig()
    name = cfg.detector
    if is_auto(cfg):
        name = "geometry-free" if level is None else "ionosphere-free"
    detector = extensions.slip_detectors.resolve(name)
    if getattr(detector, "needs_levels", False):
        return detector(epochs, code, phase, lli, freq, cfg, level=level, piece=piece)
    return detector(epochs, code, phase, lli, freq, cfg)


def is_auto(config: SlipConfig) -> bool:
    """The software chooses the detector."""
    return isinstance(config.detector, str) and config.detector.strip().lower() == "auto"


def needs_levels(config: SlipConfig) -> bool:
    """The detector works with the phase levels that the PPP engines compute from orbits and clocks."""
    return is_auto(config) or bool(getattr(extensions.slip_detectors.resolve(config.detector), "needs_levels", False))


def geometry_free_detector(epochs, code, phase, lli, freq, cfg: SlipConfig):
    """Tests of the geometry-free and the Melbourne-Wübbena combination, gaps
    and loss-of-lock flags; arguments and results of :func:`detect_cycle_slips`."""
    n_ep, n_sat = code.shape[:2]
    valid = np.isfinite(code).all(axis=2) & np.isfinite(phase).all(axis=2)
    gf = geometry_free(phase)
    mw = melbourne_wubbena(code, phase, freq)
    t = (epochs - epochs[0]).astype(np.int64) / 1e9 if n_ep else np.zeros(0)
    max_gap = effective_max_gap(epochs, cfg)
    look_ahead = _sampling_interval(epochs) > cfg.gf_look_ahead
    lli_flag = ((lli & 1) != 0).any(axis=2) if cfg.use_lli else np.zeros((n_ep, n_sat), dtype=bool)
    slip = np.zeros((n_ep, n_sat), dtype=bool)
    usable = valid.copy()
    for s in range(n_sat):
        idx = np.where(valid[:, s])[0]
        if idx.size == 0:
            continue
        g = gf[idx, s]
        m = mw[idx, s]
        tt = t[idx]
        fl = lli_flag[idx, s]
        slip[idx[0], s] = True
        arc_start = 0
        mean = m[0]
        var = 0.25
        n = 1
        prev_dg = None
        prev_dt = None
        gf_var = 0.015 ** 2
        for i in range(1, idx.size):
            dt = tt[i] - tt[i - 1]
            dg = g[i] - g[i - 1]
            is_slip = False
            if dt > max_gap or fl[i]:
                is_slip = True
            else:
                thr = max(cfg.gf_threshold + cfg.gf_rate * dt, cfg.gf_sigma * np.sqrt(gf_var))
                # the rate of the next step, if there is one in the same arc
                goes_on = False
                if look_ahead and i + 1 < idx.size and not fl[i + 1] and tt[i + 1] - tt[i] <= max_gap:
                    goes_on = abs(dg - (g[i + 1] - g[i]) * dt / (tt[i + 1] - tt[i])) <= thr
                if prev_dg is not None and prev_dt and prev_dt > 0:
                    d2 = dg - prev_dg * dt / prev_dt
                    if abs(d2) > thr and not goes_on:
                        is_slip = True
                    else:
                        gf_var += 0.1 * (d2 * d2 - gf_var)
                elif abs(dg) > thr + 0.10 and not goes_on:
                    is_slip = True
                if not is_slip:
                    sig = np.sqrt(var)
                    if abs(m[i] - mean) > max(cfg.mw_sigma * sig, cfg.mw_min):
                        is_slip = True
            if is_slip:
                slip[idx[i], s] = True
                if i - arc_start < cfg.min_arc:
                    usable[idx[arc_start:i], s] = False
                arc_start = i
                mean, var, n = m[i], 0.25, 1
                prev_dg = None
                prev_dt = None
                gf_var = max(gf_var, 0.015 ** 2)
            else:
                n += 1
                d = m[i] - mean
                mean += d / n
                var += (d * d - var) / n
                prev_dg, prev_dt = dg, dt
        if idx.size - arc_start < cfg.min_arc:
            usable[idx[arc_start:], s] = False
    return slip, usable


def carry_slips(epochs: np.ndarray, slip: np.ndarray, usable: np.ndarray, kept: np.ndarray):
    """Slips and usable observations at some of the epochs.

    ``slip`` and ``usable`` (n_epochs, n_sats) belong to ``epochs``, ``kept`` are the
    epochs that remain.  A slip is passed on to the next remaining usable
    epoch of the satellite; its first usable epoch always starts an arc.
    """
    _, at, _ = np.intersect1d(epochs, kept, return_indices=True)
    if at.size != kept.size:
        raise ValueError("the remaining epochs must be epochs of the data")
    count = np.cumsum(slip, axis=0)[at]
    use = usable[at]
    out = np.zeros(use.shape, dtype=bool)
    for j in range(use.shape[1]):
        k = np.where(use[:, j])[0]
        if k.size:
            out[k[0], j] = True
            out[k[1:], j] = np.diff(count[k, j]) > 0
    return out, use


class FullRate:
    """Cycle slips found before the data are thinned (``SlipConfig.full_rate``).

    Parameters
    ----------
    obs : the observations before thinning
    signals : selected signals of the thinned data, one entry per constellation
        (:class:`~pygnsslab.positioning.observables.SystemSignals`)
    kept : the epochs that remain
    repair : repair millisecond clock jumps first
    """

    def __init__(self, obs, signals, kept: np.ndarray, repair: bool = True):
        from ..positioning.observables import same_signals

        self.epochs, self.kept = obs.epochs, kept
        self._signals = list(signals)
        self.freq = [s.freq for s in signals]
        self.data = [same_signals(obs, s) for s in signals]
        if repair and self.data:
            jumps = detect_clock_jumps(self.epochs, *(np.concatenate([d[i][:, :, 0] for d in self.data], axis=1) for i in (0, 1)))
            if np.count_nonzero(jumps):
                self.data = [(code, repair_clock_jumps(phase, jumps), lli) for code, phase, lli in self.data]

    def signals(self, i: int):
        """Entry ``i`` with the data of all epochs, clock jumps repaired."""
        return replace(self._signals[i], code=self.data[i][0], phase=self.data[i][1], lli=self.data[i][2], snr=None)

    def detect(self, i: int, bands, cfg: SlipConfig, levels=None):
        """``slip`` and ``usable`` at the remaining epochs for entry ``i`` and two bands (or one).

        ``levels``: :class:`~pygnsslab.preprocess.phase_levels.PhaseLevels` of all epochs, for detectors that need them."""
        code, phase, lli = (v[:, :, list(bands)] for v in self.data[i])
        if len(bands) == 1:
            slip, usable = detect_arcs_single(self.epochs, code[:, :, 0], phase[:, :, 0], lli[:, :, 0], cfg)
        else:
            known = {} if levels is None else {"level": levels.level(i, bands), "piece": levels.piece}
            slip, usable = detect_cycle_slips(self.epochs, code, phase, lli, self.freq[i][:, list(bands)], cfg, **known)
        return carry_slips(self.epochs, slip, usable, self.kept)


def detect_arcs_single(epochs: np.ndarray, code: np.ndarray, phase: np.ndarray, lli: np.ndarray, config: Optional[SlipConfig] = None):
    """Arcs of single-frequency observations.

    Without a second frequency there is no combination free of the geometry
    that shows single cycles.  This finds the start of the data of a satellite,
    gaps, loss-of-lock flags and jumps of code minus phase of many metres; the
    engine finds small slips from the change of the phases between two epochs
    (:func:`time_difference_slips`).

    ``code``, ``phase``, ``lli``: (n_epochs, n_sats) [m]; returns ``slip`` and
    ``usable`` as :func:`detect_cycle_slips`.
    """
    cfg = config or SlipConfig()
    usable = np.isfinite(code) & np.isfinite(phase)
    slip = np.zeros(usable.shape, dtype=bool)
    t = (epochs - epochs[0]).astype(np.int64) / 1e9 if epochs.size else np.zeros(0)
    max_gap = effective_max_gap(epochs, cfg)
    for s in range(usable.shape[1]):
        idx = np.where(usable[:, s])[0]
        if idx.size == 0:
            continue
        slip[idx[0], s] = True
        jump = np.abs(np.diff(code[idx, s] - phase[idx, s])) > 15.0
        lost = (lli[idx[1:], s] & 1) != 0 if cfg.use_lli else False
        slip[idx[1:], s] = (np.diff(t[idx]) > max_gap) | jump | lost
    return slip, usable


def time_difference_slips(change: np.ndarray, direction: np.ndarray, threshold: np.ndarray, moving: bool = True):
    """Satellites whose phase jumped between two epochs.

    ``change`` is the change of observed minus computed phase [m].  Without a
    slip it follows from the change of the receiver clock and, for a receiver
    in motion, from an error of the change of its position, which are common to
    all satellites; ``direction`` (n, 3) are the unit vectors to the satellites.
    If the satellites do not agree within their ``threshold`` (n,) [m], the
    smallest group is looked for without which the others do: every
    satellite, every pair, then larger groups step by step.  (Taking out the
    worst satellite again and again goes wrong with few satellites: a
    wrong choice leaves a small group that agrees by chance on a position far
    away.)  If fewer than half of the satellites agree, or so few that their
    agreement means nothing, all are taken to have jumped.

    Returns which satellites jumped, and the misfits of all [m].
    """
    n = change.size
    out = np.zeros(n, dtype=bool)
    a = np.column_stack([direction, np.ones(n)]) if moving else np.ones((n, 1))
    unknowns = a.shape[1]
    if n <= unknowns:
        return out, np.zeros(n)
    q, rr = np.linalg.qr(a)
    if np.min(np.abs(np.diag(rr))) < 1e-3:
        return out, np.zeros(n)
    m = np.eye(n) - q @ q.T                                 # residuals = m @ change
    r = m @ change

    def without(group):
        """Misfits if the satellites of ``group`` are left out: theirs against
        the others, and those of the others among themselves."""
        g = list(group)
        if not g:
            return r / np.sqrt(np.maximum(np.diag(m), 0.05))
        try:
            size = np.linalg.solve(m[np.ix_(g, g)], r[g])
        except np.linalg.LinAlgError:
            return None
        left = r - m[:, g] @ size
        red = np.diag(m) - np.einsum("ij,ji->i", m[:, g], np.linalg.solve(m[np.ix_(g, g)], m[g, :]))
        w = left / np.sqrt(np.maximum(red, 0.05))
        w[g] = size
        return w

    def cost(w, group):
        rest = np.ones(n, dtype=bool)
        rest[list(group)] = False
        v = np.abs(w[rest]) / threshold[rest]
        return float(v.max()), float(np.sum(v ** 2))

    misfit = without(())
    if cost(misfit, ())[0] <= 1.0:
        return out, misfit
    most = n - max(unknowns + 2, (n + 1) // 2)              # so many may be left out
    best: tuple = ()
    for size in range(1, most + 1):
        if size <= 2:
            groups = [(i,) for i in range(n)] if size == 1 else [(i, k) for i in range(n) for k in range(i + 1, n)]
        else:
            groups = [best + (i,) for i in range(n) if i not in best]
        found = []
        for group in groups:
            w = without(group)
            if w is not None:
                found.append((*cost(w, group), group, w))
        if not found:
            break
        fits = [f for f in found if f[0] <= 1.0]
        _, _, best, misfit = min(fits or found, key=lambda f: f[1])
        if fits:
            out[list(best)] = True
            return out, misfit
    out[:] = True
    return out, without(())


#: range equivalent of one millisecond [m]
_MS = C * 1.0e-3


def detect_clock_jumps(epochs: np.ndarray, code: np.ndarray, phase: np.ndarray, tolerance: float = 50.0) -> np.ndarray:
    """Find millisecond receiver clock jumps that affect code and phase
    differently.

    Some receivers keep their clock within a millisecond of system time by
    inserting jumps, and apply them to the pseudoranges only (or to the
    phases only).  Such a jump changes the code-minus-phase difference of
    *all* satellites by the same multiple of 299.79 km.

    Parameters
    ----------
    epochs : (n_epochs,) time tags
    code, phase : (n_epochs, n_sats) observations on one frequency [m];
        satellites of several constellations can be stacked along axis 1
    tolerance : allowed deviation from an integer number of milliseconds [m]

    Returns
    -------
    jumps : (n_epochs,) integer number of milliseconds by which code minus
        phase jumped *at* each epoch (0 where there is no jump)
    """
    n_ep = code.shape[0]
    jumps = np.zeros(n_ep, dtype=np.int64)
    if n_ep < 2:
        return jumps
    d = code - phase
    last = np.full(d.shape[1], np.nan)
    for k in range(n_ep):
        cur = d[k]
        both = np.isfinite(cur) & np.isfinite(last)
        if both.sum() >= 3:
            step = cur[both] - last[both]
            med = float(np.median(step))
            n = int(round(med / _MS))
            if n != 0 and abs(med - n * _MS) < tolerance:
                # all satellites must agree (a cycle slip affects only one)
                agree = np.abs(step - n * _MS) < tolerance
                if agree.sum() >= max(3, int(0.7 * step.size)):
                    jumps[k] = n
        ok = np.isfinite(cur)
        last = np.where(ok, cur, last)
    return jumps


def repair_clock_jumps(phase: np.ndarray, jumps: np.ndarray) -> np.ndarray:
    """Make the phases consistent with the codes after millisecond jumps.

    ``phase`` has the shape (n_epochs, ...) in metres; ``jumps`` is the
    result of :func:`detect_clock_jumps`.  Returns a corrected copy.
    """
    if not jumps.any():
        return phase
    shift = np.cumsum(jumps) * _MS
    return phase + shift.reshape((-1,) + (1,) * (phase.ndim - 1))
