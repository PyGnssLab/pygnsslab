"""Selection of the observables used by the positioning engines.

For each constellation one or two frequency bands are chosen and, for each
satellite, the tracking mode with the best data coverage (following the
attribute priorities of :mod:`pygnsslab.gnss`).  The result is a set of
``(epoch, satellite)`` grids in metres.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from ..constants import C
from ..gnss import ATTRIBUTE_PRIORITY, DEFAULT_BAND_PAIRS, frequency
from ..io.rinex_obs import ObsData

from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    from ..io.bias import BiasData


@dataclass
class SystemSignals:
    """Selected observables of one constellation.

    Arrays have the shape ``(n_epochs, n_sats, n_bands)`` unless noted.
    """

    system: str
    sats: np.ndarray                 # (n_sats,)
    bands: Tuple[str, ...]           # RINEX band digits
    freq: np.ndarray                 # (n_sats, n_bands) carrier frequencies [Hz]
    code_names: np.ndarray           # (n_sats, n_bands) observation codes used
    phase_names: np.ndarray          # (n_sats, n_bands)
    code: np.ndarray                 # pseudoranges [m]
    phase: np.ndarray                # carrier phases [m]
    lli: np.ndarray                  # loss-of-lock indicators of the phases
    snr: np.ndarray                  # signal strength [dB-Hz] (NaN if absent)

    @property
    def n_sats(self) -> int:
        return int(self.sats.size)

    @property
    def wavelength(self) -> np.ndarray:
        return C / self.freq


def _attr_order(system: str, band: str, available: Sequence[str]) -> List[str]:
    order = list(ATTRIBUTE_PRIORITY.get(system, {}).get(band, ""))
    for code in available:
        if len(code) == 3 and code[1] == band and code[2] not in order:
            order.append(code[2])
    return order


def select_signals(
    obs: ObsData,
    system: str,
    bands: Optional[Sequence[str]] = None,
    glonass_channels: Optional[Dict[str, int]] = None,
    priority: Optional[Dict[str, str]] = None,
    require_phase: bool = False,
) -> Optional[SystemSignals]:
    """Build the observable grids of one constellation.

    Parameters
    ----------
    bands : band digits to use.  If omitted, the first default dual-frequency
        pair of the constellation that has data is taken.
    glonass_channels : frequency channel numbers; defaults to the table in
        the observation file header.
    priority : optional attribute priority per band, e.g. ``{"1": "CW"}``.
    require_phase : choose the tracking mode by joint code and phase coverage.

    Returns ``None`` if the constellation has no usable data.
    """
    if system not in obs.systems:
        return None
    s = obs.systems[system]
    codes = s.codes
    have = {c for j, c in enumerate(codes) if np.isfinite(s.values[:, j]).any()}

    def band_has_data(b: str) -> bool:
        return any(c[0] == "C" and c[1] == b for c in have if len(c) == 3)

    if bands is None:
        chosen = None
        for pair in DEFAULT_BAND_PAIRS.get(system, []):
            if all(band_has_data(b) for b in pair):
                chosen = pair
                break
        if chosen is None:
            single = [b for b in ATTRIBUTE_PRIORITY.get(system, {}) if band_has_data(b)]
            if not single:
                return None
            chosen = (single[0],)
        bands = chosen
    bands = tuple(str(b) for b in bands)
    if not all(band_has_data(b) for b in bands):
        return None

    n_ep, n_sat, n_band = obs.n_epochs, s.sats.size, len(bands)
    code = np.full((n_ep, n_sat, n_band), np.nan)
    phase = np.full((n_ep, n_sat, n_band), np.nan)
    lli = np.zeros((n_ep, n_sat, n_band), dtype=np.int8)
    snr = np.full((n_ep, n_sat, n_band), np.nan)
    code_names = np.full((n_sat, n_band), "", dtype="U3")
    phase_names = np.full((n_sat, n_band), "", dtype="U3")
    freq = np.full((n_sat, n_band), np.nan)

    channels = glonass_channels if glonass_channels is not None else obs.header.glonass_slots
    col = {c: j for j, c in enumerate(codes)}
    for ib, b in enumerate(bands):
        order = _attr_order(system, b, codes)
        if priority and b in priority:
            order = list(priority[b]) + [a for a in order if a not in priority[b]]
        attrs = [a for a in order if f"C{b}{a}" in have]
        if not attrs:
            continue

        def coverage(prefix: str, names: List[str]) -> np.ndarray:
            cov = np.zeros((len(names), n_sat))
            for ia, a in enumerate(names):
                ok = np.isfinite(s.values[:, col[f"{prefix}{b}{a}"]])
                cov[ia] = np.bincount(s.sat_idx[ok], minlength=n_sat)
            return cov

        def choose(cov: np.ndarray) -> np.ndarray:
            """Index of the first entry (priority order) with at least 80 %
            of the best coverage of each satellite; -1 if there is no data."""
            best = cov.max(axis=0)
            good = cov >= np.maximum(0.8 * best, 1.0)[None, :]
            return np.where(good.any(axis=0), good.argmax(axis=0), -1)

        # the code and the phase are chosen independently: many receivers
        # report e.g. C1W together with L1C only
        pick = choose(coverage("C", attrs))
        pattrs = [a for a in order if f"L{b}{a}" in have]
        ppick = choose(coverage("L", pattrs)) if pattrs else np.full(n_sat, -1)
        if pattrs:
            pcov = coverage("L", pattrs)
            for k in range(n_sat):
                # prefer the phase of the same tracking mode as the code
                if pick[k] >= 0 and attrs[pick[k]] in pattrs:
                    j = pattrs.index(attrs[pick[k]])
                    if pcov[j, k] >= max(0.8 * pcov[:, k].max(), 1.0):
                        ppick[k] = j
        for ia, a in enumerate(attrs):
            sel = np.where(pick == ia)[0]
            if sel.size == 0:
                continue
            rows = np.isin(s.sat_idx, sel)
            e, k = s.epoch_idx[rows], s.sat_idx[rows]
            code[e, k, ib] = s.values[rows, col[f"C{b}{a}"]]
            code_names[sel, ib] = f"C{b}{a}"
            # signal strength of the same tracking mode, else of any on the band
            snames = [f"S{b}{a}"] + sorted(c for c in col if len(c) == 3 and c[0] == "S" and c[1] == b)
            for sname in snames:
                if sname in col and np.isfinite(s.values[rows, col[sname]]).any():
                    snr[e, k, ib] = s.values[rows, col[sname]]
                    break
        for ia, a in enumerate(pattrs):
            sel = np.where(ppick == ia)[0]
            if sel.size == 0:
                continue
            rows = np.isin(s.sat_idx, sel)
            e, k = s.epoch_idx[rows], s.sat_idx[rows]
            lname = f"L{b}{a}"
            phase[e, k, ib] = s.values[rows, col[lname]]
            lli[e, k, ib] = s.lli[rows, col[lname]]
            phase_names[sel, ib] = lname
        for k, sat in enumerate(s.sats):
            ch = channels.get(str(sat)) if system == "R" else None
            freq[k, ib] = frequency(system, b, ch)
    # phases from cycles to metres; zero phases are missing data
    phase[phase == 0.0] = np.nan
    code[code == 0.0] = np.nan
    with np.errstate(invalid="ignore"):
        phase = phase * (C / freq)[None, :, :]
    keep = np.isfinite(freq).all(axis=1) & np.isfinite(code).any(axis=(0, 2))
    if not keep.any():
        return None
    return SystemSignals(
        system, s.sats[keep], bands, freq[keep], code_names[keep], phase_names[keep],
        code[:, keep], phase[:, keep], lli[:, keep], snr[:, keep],
    )


def same_signals(obs: ObsData, sig: SystemSignals) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Code [m], phase [m] and loss-of-lock indicators of the satellites and signals of
    ``sig`` at all epochs of other observations of the same receiver (e.g.
    before they were thinned), each (n_epochs, n_sats, n_bands)."""
    shape = (obs.n_epochs, sig.n_sats, len(sig.bands))
    code, phase, lli = np.full(shape, np.nan), np.full(shape, np.nan), np.zeros(shape, dtype=np.int8)
    s = obs.systems.get(sig.system)
    if s is None:
        return code, phase, lli
    column = {c: j for j, c in enumerate(s.codes)}
    where = {str(sat): j for j, sat in enumerate(sig.sats)}
    target = np.array([where.get(str(sat), -1) for sat in s.sats])[s.sat_idx]
    for b in range(len(sig.bands)):
        for names, out in ((sig.code_names, code), (sig.phase_names, phase)):
            for name in np.unique(names[:, b]):
                if name not in column:
                    continue
                rows = (target >= 0) & (names[np.maximum(target, 0), b] == name)
                out[s.epoch_idx[rows], target[rows], b] = s.values[rows, column[name]]
                if out is phase:
                    lli[s.epoch_idx[rows], target[rows], b] = s.lli[rows, column[name]]
    code[code == 0.0] = np.nan
    phase[phase == 0.0] = np.nan
    return code, phase * (C / sig.freq)[None, :, :], lli


def bias_priority(bias: "Optional[BiasData]", system: str, matching: str = "lenient") -> Optional[Dict[str, str]]:
    """Tracking-mode priority of one constellation that prefers the signals
    the bias product can correct (``priority`` of :func:`select_signals`).

    Many receivers track several modes on one band (GPS ``C1C`` and ``C1W``,
    Galileo ``C1C`` and ``C1X`` ...).  The default choice follows
    :data:`pygnsslab.gnss.ATTRIBUTE_PRIORITY`, which may pick a mode the
    analysis centre publishes no code OSB for; the satellite then gets no
    ambiguity resolution although an equally good mode with biases was
    tracked.  With ``matching="lenient"`` the modes with (exact or
    substitutable) code OSBs come first; ``None`` (default priority) for
    strict matching or without a product.
    """
    if bias is None or matching != "lenient":
        return None
    return bias.signal_priority(system, ATTRIBUTE_PRIORITY.get(system, {}).keys(), matching) or None


class SubstitutionLog:
    """Collects which observation code's bias was applied to which observed
    signal, for the solution report (``info["bias_substitutions"]``)."""

    def __init__(self):
        self._sats: Dict[Tuple[str, str, str], set] = {}

    def add(self, sat: str, observed: str, used: Optional[str]) -> None:
        if used and used != observed:
            self._sats.setdefault((sat[:1], observed, used), set()).add(sat)

    def summary(self) -> Dict[str, List[Tuple[str, str, int]]]:
        """``{system: [(observed, used, n_satellites), ...]}``; empty if every
        bias matched exactly."""
        out: Dict[str, List[Tuple[str, str, int]]] = {}
        for (sys_, observed, used), sats in sorted(self._sats.items()):
            out.setdefault(sys_, []).append((observed, used, len(sats)))
        return out
