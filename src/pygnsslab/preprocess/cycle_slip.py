"""Cycle slip detection on dual-frequency observations.

Combines four indicators per satellite: data gaps, the loss-of-lock
indicator of the RINEX file, jumps of the geometry-free phase combination
and jumps of the Melbourne-Wübbena combination (TurboEdit style).

Slips that change both carriers by nearly the same length (for GPS L1/L2
e.g. 4 and 3 or 5 and 4 cycles) are below the noise of both combinations at
usual sampling rates; they change the ionosphere-free phase by decimetres
and are caught by the residual test of the positioning filter instead.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from ..constants import C


@dataclass
class SlipConfig:
    """Thresholds of the cycle slip detector."""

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
    #: Melbourne-Wübbena: number of sigmas of the running arc statistics
    mw_sigma: float = 4.0
    #: Melbourne-Wübbena: minimum jump considered a slip [wide-lane cycles]
    mw_min: float = 1.8
    #: arcs shorter than this many epochs are flagged unusable
    min_arc: int = 3


def effective_max_gap(epochs: np.ndarray, config: Optional["SlipConfig"] = None) -> float:
    """Largest time step [s] over which an arc continues: ``max_gap``, but at
    least 2.5 sampling intervals, so that sparse data (e.g. one epoch every
    five minutes) are not cut into single epochs."""
    cfg = config or SlipConfig()
    if epochs.size < 3:
        return cfg.max_gap
    step = float(np.median(np.diff(epochs).astype("timedelta64[ns]").astype(np.int64))) / 1e9
    return max(cfg.max_gap, 2.5 * step)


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
):
    """Flag the epochs at which a new ambiguity arc starts.

    Parameters
    ----------
    epochs : (n_epochs,) time tags
    code, phase : (n_epochs, n_sats, 2) observations [m]
    lli : (n_epochs, n_sats, 2) loss-of-lock indicators
    freq : (n_sats, 2) carrier frequencies [Hz]

    Returns
    -------
    slip : (n_epochs, n_sats) bool, True where an arc starts (first epoch of
        a satellite, gap, or detected slip)
    usable : (n_epochs, n_sats) bool, True where all four observations exist
        and the arc is long enough
    """
    cfg = config or SlipConfig()
    n_ep, n_sat = code.shape[:2]
    valid = np.isfinite(code).all(axis=2) & np.isfinite(phase).all(axis=2)
    gf = geometry_free(phase)
    mw = melbourne_wubbena(code, phase, freq)
    t = (epochs - epochs[0]).astype(np.int64) / 1e9 if n_ep else np.zeros(0)
    max_gap = effective_max_gap(epochs, cfg)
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
                if prev_dg is not None and prev_dt and prev_dt > 0:
                    d2 = dg - prev_dg * dt / prev_dt
                    if abs(d2) > thr:
                        is_slip = True
                    else:
                        gf_var += 0.1 * (d2 * d2 - gf_var)
                elif abs(dg) > thr + 0.10:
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
