"""How much does the ionosphere differ between two places?  Measured with the phases of a single receiver.

The integer ambiguities of a baseline of some kilometres depend on how large the difference of the ionospheric delays
of its two ends is assumed to be.  It is different from day to day: a few tenths of a millimetre per kilometre in a
quiet night, a hundred times more in a storm.  One receiver can measure it before any ambiguity is known.  The line of
sight to a satellite pierces the ionosphere at a point that moves by several ten metres per second.  The change of the delay
between two epochs, which the phases of two frequencies give to a few millimetres, divided by the way of that point is
the gradient ("time-step method").

What all satellites have in common does not disturb a baseline, or only as much as a position error does.  Therefore the parts that follow from
a smooth ionosphere above the station are estimated and removed in every window: the change with the elevation of the
satellite, a plane, and the change of the whole layer with time.  Changes with time that are different from satellite to satellite remain and make the
result larger than the gradient alone, which is the safe side.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Sequence

import numpy as np

from ..constants import EARTH_RADIUS
from ..coords import azimuth_elevation, ecef_to_geodetic
from ..models.ionosphere import pierce_point, slm_mapping
from ..positioning.observables import select_signals
from ..preprocess.cycle_slip import detect_cycle_slips

_SHELL = 450e3


@dataclass
class DelayGradient:
    """Gradient of the slant ionospheric delay on the first frequency."""

    epochs: np.ndarray            # middle of the windows
    ppm: np.ndarray               # RMS over satellites and epochs [mm/km], NaN: not enough data
    pairs: np.ndarray             # number of pairs of epochs

    def at(self, epochs, default: float = np.nan) -> np.ndarray:
        """Interpolated to ``epochs``; constant before the first and after the last window."""
        ok = np.isfinite(self.ppm)
        t = np.atleast_1d(epochs).astype("datetime64[ns]").astype(np.int64)
        if not ok.any():
            return np.full(t.size, float(default))
        origin = self.epochs[ok][0].astype("datetime64[ns]").astype(np.int64)
        known = (self.epochs[ok].astype("datetime64[ns]").astype(np.int64) - origin) / 1e9
        return np.interp((t - origin) / 1e9, known, self.ppm[ok])

    @property
    def median(self) -> float:
        return float(np.nanmedian(self.ppm)) if np.isfinite(self.ppm).any() else np.nan


def delay_gradient(obs, ephemeris, position=None, systems: str = "GE", bands: Optional[Dict[str, Sequence[str]]] = None,
                   distance: float = 20e3, window: float = 1800.0, interval: float = 30.0, elevation_mask: float = 20.0,
                   max_lag: float = 1500.0, min_pairs: int = 25) -> DelayGradient:
    """Gradient of the ionospheric delay from the observations of one station at rest.

    Parameters
    ----------
    obs : :class:`~pygnsslab.io.rinex_obs.ObsData` with two frequencies
    ephemeris : object with ``state`` (broadcast or precise)
    position : ECEF position [m] (default: the one of the header)
    distance : way of the pierce point over which the change is taken [m]
    window : length of the windows [s]; a new one starts every half window
    interval : the data are thinned to this sampling interval [s]
    max_lag : longest time for that way [s]
    """
    xyz = np.asarray(position if position is not None else obs.header.approx_position, dtype=float)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(xyz))
    obs = obs.select(interval=interval)
    t = obs.epochs
    seconds = (t - t[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9 if t.size else np.zeros(0)
    parts = []
    for system in systems if t.size > 2 else "":
        sig = select_signals(obs, system, (bands or {}).get(system), require_phase=True)
        if sig is None or len(sig.bands) < 2:
            continue
        f = sig.freq[:, :2]
        slip, use = detect_cycle_slips(t, sig.code[:, :, :2], sig.phase[:, :, :2], sig.lli[:, :, :2], f)
        delay = (sig.phase[:, :, 0] - sig.phase[:, :, 1]) / ((f[:, 0] / f[:, 1]) ** 2 - 1.0)
        delay = np.where(use, delay, np.nan)
        az, el = np.full(delay.shape, np.nan), np.full(delay.shape, np.nan)
        for k in range(t.size):
            pos = ephemeris.state(list(sig.sats), t[k], np.full(sig.n_sats, -0.075))[0]
            good = np.isfinite(pos[:, 0])
            az[k, good], el[k, good] = azimuth_elevation(xyz, pos[good])
        parts.append((delay, np.cumsum(slip, axis=0), az, el))
    half = window / 2.0
    count = max(1, int(np.ceil((seconds[-1] - half) / half))) if t.size > 1 else 0
    middle = (t[0] + (half * 1e9 * (1.0 + np.arange(count))).astype("timedelta64[ns]")) if count else t[:0]
    ppm, pairs = np.full(count, np.nan), np.zeros(count, dtype=int)
    if not parts:
        return DelayGradient(middle, ppm, pairs)
    delay, arc, az, el = (np.concatenate([p[i] for p in parts], axis=1) for i in range(4))
    delay[~(el > np.radians(elevation_mask))] = np.nan
    mapping = slm_mapping(el, _SHELL)
    plat, plon = pierce_point(lat, lon, az, el, _SHELL)
    north, east = (plat - lat) * (EARTH_RADIUS + _SHELL), (plon - lon) * (EARTH_RADIUS + _SHELL) * np.cos(lat)
    first, rows, change, way = [], [], [], []
    for k in range(0, t.size - 1, 2):
        last = np.searchsorted(seconds, seconds[k] + max_lag, side="right")
        moved = np.hypot(north[k + 1:last] - north[k], east[k + 1:last] - east[k])
        for j in np.where(np.isfinite(delay[k]))[0]:
            far = np.where(moved[:, j] >= distance)[0]
            if not far.size:
                continue
            m = k + 1 + far[0]
            if arc[m, j] != arc[k, j] or not np.isfinite(delay[m, j]):
                continue
            mean = 0.5 * (mapping[m, j] + mapping[k, j])
            rows.append((mapping[m, j] - mapping[k, j], mean * (north[m, j] - north[k, j]) / 1e5,
                         mean * (east[m, j] - east[k, j]) / 1e5, mean * (seconds[m] - seconds[k]) / 1e3))
            change.append(delay[m, j] - delay[k, j])
            way.append(moved[far[0], j])
            first.append(0.5 * (seconds[k] + seconds[m]))
    first, rows, change, way = np.array(first), np.array(rows), np.array(change), np.array(way)
    for w in range(count):
        inside = np.abs(first - half * (1.0 + w)) <= half if first.size else np.zeros(0, dtype=bool)
        pairs[w] = np.count_nonzero(inside)
        if pairs[w] < min_pairs:
            continue
        a, y = rows[inside], change[inside]
        rest = y - a @ np.linalg.lstsq(a, y, rcond=None)[0]
        ppm[w] = 1e6 * np.sqrt(np.sum((rest / way[inside]) ** 2) / max(1, pairs[w] - 4))
    return DelayGradient(middle, ppm, pairs)
