"""Quality analysis of observation files: data completeness, cycle slips,
code multipath and signal strength (in the spirit of the classic TEQC
summary).

References
----------
* Estey and Meertens (1999), doi:10.1007/PL00012778

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np

from .. import gtime
from ..constants import C
from ..gnss import SYSTEMS
from ..io.rinex_obs import ObsData
from ..positioning.observables import select_signals
from .cycle_slip import SlipConfig, detect_clock_jumps, detect_cycle_slips, effective_max_gap, repair_clock_jumps


def multipath_combinations(code: np.ndarray, phase: np.ndarray, freq: np.ndarray):
    """Code multipath combinations MP1 and MP2 in metres.

    ``code`` and ``phase`` have the shape (n_epochs, n_sats, 2) in metres,
    ``freq`` (n_sats, 2).  The combinations contain the code multipath and
    noise plus a constant (ambiguity) per arc.
    """
    alpha = (freq[:, 0] / freq[:, 1]) ** 2
    k = 2.0 / (alpha - 1.0)
    l1, l2 = phase[..., 0], phase[..., 1]
    mp1 = code[..., 0] - (1.0 + k) * l1 + k * l2
    mp2 = code[..., 1] - (alpha * k) * l1 + (alpha * k - 1.0) * l2
    return mp1, mp2


def _arc_rms(values: np.ndarray, slip: np.ndarray, min_arc: int = 10) -> np.ndarray:
    """RMS per satellite of a combination after removing the mean of each arc."""
    n_sat = values.shape[1]
    out = np.full(n_sat, np.nan)
    for s in range(n_sat):
        idx = np.where(np.isfinite(values[:, s]))[0]
        if idx.size < min_arc:
            continue
        starts = np.where(slip[idx, s])[0]
        if starts.size == 0 or starts[0] != 0:
            starts = np.concatenate([[0], starts])
        bounds = list(starts) + [idx.size]
        sq, n = 0.0, 0
        for a, b in zip(bounds[:-1], bounds[1:]):
            if b - a < min_arc:
                continue
            v = values[idx[a:b], s]
            v = v - v.mean()
            sq += float(v @ v)
            n += b - a
        if n:
            out[s] = np.sqrt(sq / n)
    return out


@dataclass
class SystemQuality:
    system: str
    bands: tuple
    codes: List[str]
    sats: np.ndarray
    n_obs: np.ndarray            # complete dual-frequency epochs per satellite
    n_slips: np.ndarray          # detected cycle slips per satellite (arc starts excluded)
    mp1: np.ndarray              # code multipath RMS on band 1 per satellite [m]
    mp2: np.ndarray
    snr1: np.ndarray             # mean signal strength per satellite [dB-Hz]
    snr2: np.ndarray

    @property
    def total_obs(self) -> int:
        return int(self.n_obs.sum())

    @property
    def total_slips(self) -> int:
        return int(self.n_slips.sum())

    @staticmethod
    def _pooled(rms: np.ndarray, n: np.ndarray) -> float:
        ok = np.isfinite(rms) & (n > 0)
        if not ok.any():
            return float("nan")
        return float(np.sqrt(np.sum(rms[ok] ** 2 * n[ok]) / np.sum(n[ok])))

    @property
    def mp1_rms(self) -> float:
        return self._pooled(self.mp1, self.n_obs)

    @property
    def mp2_rms(self) -> float:
        return self._pooled(self.mp2, self.n_obs)


@dataclass
class QualityReport:
    """Result of :func:`quality_check`."""

    station: str
    receiver: str
    antenna: str
    first: np.datetime64
    last: np.datetime64
    interval: float
    n_epochs: int
    n_expected: int
    clock_jumps: int
    systems: Dict[str, SystemQuality] = field(default_factory=dict)

    @property
    def completeness(self) -> float:
        """Fraction of the expected epochs that are present."""
        return self.n_epochs / self.n_expected if self.n_expected else float("nan")

    def summary(self) -> str:
        lines = [
            f"Quality check of {self.station}   receiver {self.receiver}   antenna {self.antenna}",
            f"  time span   {gtime.format_epoch(self.first, 0)} .. {gtime.format_epoch(self.last, 0)}"
            f"   interval {self.interval:g} s",
            f"  epochs      {self.n_epochs} of {self.n_expected} expected ({100.0 * self.completeness:.1f} %)",
            f"  clock jumps {self.clock_jumps} (millisecond jumps on code or phase only)",
            "",
            "  system    sats  observations  slips  obs/slip   MP1 [m]  MP2 [m]  SNR1  SNR2   signals",
        ]
        for key, q in self.systems.items():
            ratio = f"{q.total_obs / q.total_slips:8.0f}" if q.total_slips else "       -"
            snr1 = np.nanmean(q.snr1) if np.isfinite(q.snr1).any() else float("nan")
            snr2 = np.nanmean(q.snr2) if np.isfinite(q.snr2).any() else float("nan")
            lines.append(
                f"  {SYSTEMS.get(key, key):8s}  {q.sats.size:4d}  {q.total_obs:12d}  {q.total_slips:5d}  {ratio}"
                f"   {q.mp1_rms:7.3f}  {q.mp2_rms:7.3f}  {snr1:4.1f}  {snr2:4.1f}   {' '.join(q.codes)}"
            )
        return "\n".join(lines)

    def satellite_table(self) -> str:
        """Per-satellite statistics as text."""
        lines = ["  sat   obs  slips  MP1 [m]  MP2 [m]  SNR1  SNR2"]
        for q in self.systems.values():
            for j, sat in enumerate(q.sats):
                lines.append(
                    f"  {sat}  {int(q.n_obs[j]):5d}  {int(q.n_slips[j]):4d}  {q.mp1[j]:7.3f}  {q.mp2[j]:7.3f}"
                    f"  {q.snr1[j]:4.1f}  {q.snr2[j]:4.1f}"
                )
        return "\n".join(lines)

    def to_dict(self) -> dict:
        return {
            "station": self.station,
            "first": str(self.first),
            "last": str(self.last),
            "interval": self.interval,
            "epochs": self.n_epochs,
            "expected_epochs": self.n_expected,
            "clock_jumps": self.clock_jumps,
            "systems": {
                k: {
                    "bands": list(q.bands), "codes": q.codes, "satellites": int(q.sats.size),
                    "observations": q.total_obs, "slips": q.total_slips,
                    "mp1_rms": q.mp1_rms, "mp2_rms": q.mp2_rms,
                }
                for k, q in self.systems.items()
            },
        }


def quality_check(
    obs: ObsData, systems: Optional[str] = None, slip_config: Optional[SlipConfig] = None
) -> QualityReport:
    """Analyse the dual-frequency observations of a file.

    For every constellation with two usable frequencies the function counts
    complete observations and cycle slips and computes the RMS of the code
    multipath combinations MP1 / MP2 and the mean signal strength.

    Parameters
    ----------
    systems : constellation letters to analyse (default: all in the file)
    slip_config : thresholds of the cycle slip detector
    """
    h = obs.header
    n = obs.n_epochs
    interval = obs.interval
    if n and interval > 0:
        span = float((obs.epochs[-1] - obs.epochs[0]).astype(np.int64)) / 1e9
        expected = int(round(span / interval)) + 1
    else:
        expected = n
    nat = np.datetime64("NaT", "ns")
    report = QualityReport(
        station=h.station or h.marker_name, receiver=h.receiver_type, antenna=h.antenna_type.strip(),
        first=obs.epochs[0] if n else nat, last=obs.epochs[-1] if n else nat,
        interval=interval, n_epochs=n, n_expected=expected, clock_jumps=0,
    )
    signals = []
    for key in systems or "".join(obs.systems):
        sig = select_signals(obs, key, require_phase=True)
        if sig is not None and len(sig.bands) >= 2:
            signals.append(sig)
    if not signals:
        return report
    jumps = detect_clock_jumps(
        obs.epochs,
        np.concatenate([s.code[:, :, 0] for s in signals], axis=1),
        np.concatenate([s.phase[:, :, 0] for s in signals], axis=1),
    )
    report.clock_jumps = int(np.count_nonzero(jumps))
    for sig in signals:
        phase = repair_clock_jumps(sig.phase, jumps)
        slip, _ = detect_cycle_slips(obs.epochs, sig.code, phase, sig.lli, sig.freq, slip_config)
        valid = np.isfinite(sig.code).all(axis=2) & np.isfinite(phase).all(axis=2)
        mp1, mp2 = multipath_combinations(sig.code, phase, sig.freq)
        # the first epoch of each satellite and re-acquisitions after long
        # gaps are arc starts, not slips
        max_gap = effective_max_gap(obs.epochs, slip_config)
        t = (obs.epochs - obs.epochs[0]).astype(np.int64) / 1e9
        n_slips = np.zeros(sig.n_sats, dtype=int)
        for s in range(sig.n_sats):
            idx = np.where(valid[:, s])[0]
            if idx.size < 2:
                continue
            gap = np.diff(t[idx]) > max_gap
            flagged = slip[idx[1:], s]
            n_slips[s] = int(np.count_nonzero(flagged & ~gap))
        with np.errstate(invalid="ignore"):
            import warnings

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                snr1 = np.nanmean(sig.snr[:, :, 0], axis=0)
                snr2 = np.nanmean(sig.snr[:, :, 1], axis=0)
        codes = sorted({str(c).strip() for c in sig.code_names.ravel()} | {str(c).strip() for c in sig.phase_names.ravel()})
        codes = [c for c in codes if c]
        report.systems[sig.system] = SystemQuality(
            sig.system, sig.bands, codes, sig.sats, valid.sum(axis=0), n_slips,
            _arc_rms(mp1, slip), _arc_rms(mp2, slip), snr1, snr2,
        )
    return report
