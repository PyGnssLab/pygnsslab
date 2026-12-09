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
        # coverage per satellite and attribute
        cover = np.zeros((len(attrs), n_sat))
        for ia, a in enumerate(attrs):
            ok = np.isfinite(s.values[:, col[f"C{b}{a}"]])
            if f"L{b}{a}" in col and (require_phase or True):
                okl = np.isfinite(s.values[:, col[f"L{b}{a}"]])
                ok = ok & okl if require_phase else ok
            cover[ia] = np.bincount(s.sat_idx[ok], minlength=n_sat)
        best = cover.max(axis=0)
        # first attribute (in priority order) with at least 80 % of the best coverage
        good = cover >= np.maximum(0.8 * best, 1.0)[None, :]
        pick = np.where(good.any(axis=0), good.argmax(axis=0), -1)
        for ia, a in enumerate(attrs):
            sel = np.where(pick == ia)[0]
            if sel.size == 0:
                continue
            rows = np.isin(s.sat_idx, sel)
            e, k = s.epoch_idx[rows], s.sat_idx[rows]
            code[e, k, ib] = s.values[rows, col[f"C{b}{a}"]]
            code_names[sel, ib] = f"C{b}{a}"
            lname = f"L{b}{a}"
            if lname in col:
                phase[e, k, ib] = s.values[rows, col[lname]]
                lli[e, k, ib] = s.lli[rows, col[lname]]
                phase_names[sel, ib] = lname
            sname = f"S{b}{a}"
            if sname in col:
                snr[e, k, ib] = s.values[rows, col[sname]]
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
