"""Observations of the base station at the epochs of a rover that measures more often.

A baseline needs both receivers at the same time.  If the rover records five epochs per second and
the base station one, four of five epochs of the rover would be lost.  What the base station would have
observed in between can be computed: its observation minus the distance to the satellite, the satellite clock and the
troposphere model changes slowly and almost linearly (receiver clock, ionosphere, errors of the orbits and
clocks, multipath), so this difference is

* interpolated between the two neighbouring epochs of the base station (``"interpolate"``), or
* taken from the last epoch of the base station (``"last"``), as in real time, where the next one is not known yet,

and the geometry of the wanted moment is added again.  The receiver clock is the same for all satellites and
disappears in the difference between satellites, also if it drifts or jumps between two epochs.

All computations between two epochs of the base station use the same navigation message: a new message changes
orbit and clock by decimetres.  Cycle slips are searched at the epochs of the base station.  An interpolation across
a slip would divide it into small steps that nobody can find; no observation is computed there.
"""

from __future__ import annotations

from dataclasses import replace
from typing import List, Sequence, Tuple

import numpy as np

from ..constants import C
from .observables import SystemSignals

METHODS = ("common", "interpolate", "last")


def covered(rover: np.ndarray, base: np.ndarray, method: str, max_age: float) -> np.ndarray:
    """Epochs of the rover (mask) for which the observations of the base station can be computed.

    ``max_age``: with ``"interpolate"`` the largest step between the two neighbouring epochs of the base station,
    with ``"last"`` the largest time since its last epoch [s].
    """
    if not base.size:
        return np.zeros(rover.size, dtype=bool)
    r, b = (e.astype("datetime64[ns]").astype(np.int64) for e in (rover, base))
    left = np.searchsorted(b, r, side="right") - 1
    known = left >= 0
    at = np.clip(left, 0, b.size - 1)
    same = known & (b[at] == r)
    limit = max_age * 1e9 + 1e3
    if method == "last":
        return same | (known & (r - b[at] <= limit))
    following = np.clip(left + 1, 0, b.size - 1)
    return same | (known & (left + 1 < b.size) & (b[following] - b[at] <= limit))


def sampling_step(epochs: np.ndarray) -> float:
    """Median step of the epochs [s]."""
    return float(np.median(np.diff(epochs.astype("datetime64[ns]").astype(np.int64)))) / 1e9 if epochs.size > 1 else 0.0


def carry_noise(epochs: np.ndarray, base_epochs: np.ndarray, method: str, rate: float) -> np.ndarray:
    """Standard deviation [m] of a phase at the zenith computed for ``epochs`` (all covered), without the noise of the receiver.

    ``rate`` [m/s]: how fast the taken-over difference becomes wrong with the time since the last epoch.  Between two
    epochs the error is largest in the middle; there it was a fifth of what the same step gives without the later epoch."""
    t, b = (e.astype("datetime64[ns]").astype(np.int64) / 1e9 for e in (epochs - base_epochs[0], base_epochs - base_epochs[0]))
    left = np.clip(np.searchsorted(b, t, side="right") - 1, 0, b.size - 1)
    age = t - b[left]
    if method == "last":
        return rate * age
    step = np.maximum(b[np.clip(left + 1, 0, b.size - 1)] - b[left], 1e-9)
    return rate * 0.8 * age * np.clip(1.0 - age / step, 0.0, 1.0)


def carry(
    base_epochs: np.ndarray,
    signals: Sequence[SystemSignals],
    slips: Sequence[Tuple[np.ndarray, np.ndarray]],
    epochs: np.ndarray,
    ephemeris,
    geometry,
    method: str = "interpolate",
    max_age: float = 60.0,
) -> List[Tuple[SystemSignals, np.ndarray, np.ndarray]]:
    """Signals of the base station at ``epochs``.

    Parameters
    ----------
    base_epochs, signals : epochs of the base station and its selected signals there, one entry per constellation
    slips : ``slip`` and ``usable`` of :func:`~pygnsslab.preprocess.cycle_slip.detect_cycle_slips` at these epochs
    epochs : wanted epochs
    geometry : function ``(satellite positions, time) -> delay [m]`` of distance and troposphere
    method, max_age : see :func:`covered`

    Returns the signals, ``slip`` and ``usable`` at ``epochs``, one entry per constellation.
    """
    if method not in ("interpolate", "last"):
        raise ValueError(f"unknown method {method!r}")
    b, t = (e.astype("datetime64[ns]").astype(np.int64) for e in (base_epochs, epochs))
    counts = [s.n_sats for s in signals]
    sats = np.concatenate([s.sats for s in signals]).astype(str)
    code, phase = (np.concatenate([getattr(s, k) for s in signals], axis=1) for k in ("code", "phase"))
    slip, usable = (np.concatenate([s[k] for s in slips], axis=1) for k in (0, 1))
    arc = np.cumsum(slip, axis=0)
    nb = code.shape[2]
    new = np.full((2, t.size, sats.size, nb), np.nan)
    there = np.zeros((t.size, sats.size), dtype=bool)
    number = np.zeros((t.size, sats.size), dtype=np.int64)
    left = np.searchsorted(b, t, side="right") - 1
    limit = max_age * 1e9 + 1e3

    def delay(names, k, dt, measured):
        """Distance, satellite clock and troposphere [m] at ``dt`` after base epoch ``k``, by the message of that epoch."""
        t0 = base_epochs[k]
        _, c0 = ephemeris.state(names, t0, dt - measured / C)
        pos, clk = ephemeris.state(names, t0, dt - measured / C - np.nan_to_num(c0))
        out = np.full(len(names), np.nan)
        good = np.isfinite(pos[:, 0]) & np.isfinite(clk)
        if good.any():
            out[good] = geometry(pos[good], t0) - C * clk[good]
        return out

    same = (left >= 0) & (b[np.clip(left, 0, None)] == t)
    new[0, same], new[1, same] = code[left[same]], phase[left[same]]
    there[same], number[same] = usable[left[same]], arc[left[same]]
    between = np.where((left >= 0) & ~same)[0]
    first = np.unique(left[between], return_index=True)
    for k, start, stop in zip(first[0], first[1], np.append(first[1][1:], between.size)):
        rows = between[start:stop]
        ok = usable[k].copy()
        if method == "interpolate":
            if k + 1 >= b.size or b[k + 1] - b[k] > limit:
                continue
            ok &= usable[k + 1] & ~slip[k + 1]
        else:
            rows = rows[t[rows] - b[k] <= limit]
        j = np.where(ok)[0]
        if not j.size or not rows.size:
            continue
        names, n = sats[j].tolist(), rows.size
        rest = np.stack([code[k, j], phase[k, j]]) - delay(names, k, 0.0, code[k, j, 0])[:, None]        # (2, satellites, bands)
        after = (t[rows] - b[k]) / 1e9
        guess = np.broadcast_to(code[k, j, 0], (n, j.size))
        rest = np.broadcast_to(rest[:, None], (2, n) + rest.shape[1:])
        if method == "interpolate":
            step = (b[k + 1] - b[k]) / 1e9
            end = np.stack([code[k + 1, j], phase[k + 1, j]]) - delay(names, k, step, code[k + 1, j, 0])[:, None]
            w = (after / step)[None, :, None, None]
            rest = (1.0 - w) * rest + w * end[:, None]
            guess = guess + (after / step)[:, None] * (code[k + 1, j, 0] - code[k, j, 0])
        dt, many = np.repeat(after, j.size), names * n
        for _ in range(2):                                 # the time of emission follows from the code that is being computed
            path = delay(many, k, dt, guess.ravel()).reshape(n, j.size)
            guess = rest[0, :, :, 0] + path
        values = rest + path[None, :, :, None]
        at = np.ix_(rows, j)
        new[0][at], new[1][at] = values[0], values[1]
        there[at], number[at] = np.isfinite(values).all(axis=(0, 3)), arc[k, j]

    begins = np.zeros_like(there)
    for s in range(sats.size):
        k = np.where(there[:, s])[0]
        if k.size:
            begins[k[0], s] = True
            begins[k[1:], s] = np.diff(number[k, s]) > 0
    out, i = [], 0
    for s, n in zip(signals, counts):
        part = slice(i, i + n)
        shape = (t.size, n, nb)
        out.append((replace(s, code=new[0][:, part], phase=new[1][:, part], lli=np.zeros(shape, dtype=s.lli.dtype),
                            snr=s.snr[np.clip(left, 0, b.size - 1)]), begins[:, part], there[:, part]))
        i += n
    return out
