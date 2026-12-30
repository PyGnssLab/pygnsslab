"""Ionosphere above a receiver: rate of TEC index (ROTI) and calibrated total
electron content (TEC).

*ROTI* describes how disturbed the ionosphere is: the standard deviation over
five minutes of the rate of change of the TEC (Pi et al. 1997).  It needs only
dual-frequency phase observations, no products and no calibration.

*TEC* is the number of electrons along the signal path (1 TECU = 1e16 per
square metre, 16 cm of delay on GPS L1).  The slant delays are those estimated
by uncombined PPP (:mod:`pygnsslab.positioning.ppp_uc`), whose precision is that
of the carrier phase once the ambiguities are fixed.  They still contain one
receiver bias per constellation, which is separated from the ionosphere here,
either with a model of the vertical TEC around the station or with a global map.

References
----------
* Pi et al. (1997), doi:10.1029/97GL02273
* Schaer (1999)
* Dach et al. (2015), doi:10.7892/boris.72297
* Hernández-Pajares et al. (2009), doi:10.1007/s00190-008-0266-1

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional, Sequence, Union

import numpy as np

from .. import gtime
from ..constants import C, K_IONO
from ..coords import azimuth_elevation, ecef_to_geodetic
from ..io.ionex import Ionex
from ..models.ionosphere import pierce_point
from ..positioning.observables import select_signals
from ..preprocess.cycle_slip import SlipConfig, detect_cycle_slips

#: metres of delay per TECU, times the squared frequency
_K_TECU = K_IONO * 1e16

#: conventions of the CODE maps: spherical shell of the pierce points, and
#: height and scale of the modified single-layer mapping function
_SHELL_HEIGHT = 450e3
_MSLM_HEIGHT = 506.7e3
_MSLM_ALPHA = 0.9782
_RADIUS = 6371e3


def slant_factor(elevation) -> np.ndarray:
    """Slant over vertical TEC, modified single-layer model of CODE."""
    z = np.pi / 2.0 - np.asarray(elevation, dtype=float)
    return 1.0 / np.sqrt(1.0 - (_RADIUS / (_RADIUS + _MSLM_HEIGHT) * np.sin(_MSLM_ALPHA * z)) ** 2)


# ---------------------------------------------------------------------------
# ROTI
# ---------------------------------------------------------------------------

@dataclass
class Roti:
    """Rate of TEC index.

    ``roti`` has the shape (windows, satellites) in TECU per minute;
    ``epochs`` are the centres of the windows, ``elevation`` [rad] the mean
    elevations (NaN without an ephemeris).
    """

    epochs: np.ndarray
    satellites: np.ndarray
    roti: np.ndarray
    elevation: np.ndarray
    window: float = 300.0
    info: Dict[str, object] = field(default_factory=dict)

    def summary(self) -> str:
        v = self.roti[np.isfinite(self.roti)]
        if not v.size:
            return "no ROTI values"
        s = self.station()
        text = (f"ROTI {self.info.get('station') or ''}: median {np.median(v):.3f} TECU/min, "
                f"{100.0 * np.mean(v > 0.5):.1f} % of {v.size} values above 0.5 (irregularities)")
        if np.isfinite(s).any():
            i = int(np.nanargmax(s))
            text += f"\n  most disturbed: {gtime.format_epoch(self.epochs[i], 0)}, mean of the satellites {s[i]:.2f} TECU/min"
        return text

    def station(self, statistic=np.mean, min_sats: int = 4) -> np.ndarray:
        """One value per window from all satellites (default: their mean)."""
        out = np.full(self.epochs.size, np.nan)
        for i, r in enumerate(self.roti):
            v = r[np.isfinite(r)]
            if v.size >= min_sats:
                out[i] = statistic(v)
        return out

    def write_csv(self, path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("epoch,satellite,roti_tecu_per_min,elevation_deg\n")
            for i, j in zip(*np.where(np.isfinite(self.roti))):
                fh.write(f"{gtime.format_epoch(self.epochs[i], 0).replace(' ', 'T')},{self.satellites[j]},"
                         f"{self.roti[i, j]:.3f},{np.degrees(self.elevation[i, j]):.1f}\n")


def roti(
    obs,
    ephemeris=None,
    position=None,
    systems: str = "GE",
    window: float = 300.0,
    elevation_mask: float = 30.0,
    bands: Optional[Dict[str, Sequence[str]]] = None,
    max_rate: float = 10.0,
) -> Roti:
    """Rate of TEC index from the geometry-free phase of an observation file.

    Parameters
    ----------
    obs : :class:`~pygnsslab.io.rinex_obs.ObsData`
    ephemeris : satellite positions for the elevation mask (broadcast or
        precise, any object with ``state``); without it all data are used
    position : ECEF receiver position [m] (default: the one of the header)
    window : length of the windows [s]
    elevation_mask : degrees
    max_rate : a larger change [TECU/min] is taken for a cycle slip.  Smaller
        slips cannot be told from the ionosphere, unless the receiver flags
        them: one cycle on both frequencies is 1 TECU/min at 30 s, one cycle on
        a single frequency 3 to 5 TECU/min, which gives a ROTI of 1.1 to
        1.4 in that window of that satellite.
    """
    xyz = np.asarray(position if position is not None else obs.header.approx_position, dtype=float)
    t = (obs.epochs - obs.epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
    step = float(np.median(np.diff(t)))
    if step > window / 5.0:
        raise ValueError(f"ROTI over {window:.0f} s needs a sampling interval of {window / 5.0:.0f} s or less")
    first = int(obs.epochs[0].astype("datetime64[ns]").astype(np.int64) // int(window * 1e9))
    bins = obs.epochs.astype("datetime64[ns]").astype(np.int64) // int(window * 1e9) - first
    n_win = int(bins[-1]) + 1
    sats, values, elevs = [], [], []
    for system in systems:
        sig = select_signals(obs, system, (bands or {}).get(system), require_phase=True)
        if sig is None or len(sig.bands) < 2:
            continue
        f = sig.freq[:, :2]
        scale = _K_TECU * (1.0 / f[:, 1] ** 2 - 1.0 / f[:, 0] ** 2)          # [m] of L1 - L2 per TECU
        limit = max_rate * step / 60.0 * float(np.nanmedian(scale))
        slip, use = detect_cycle_slips(
            obs.epochs, sig.code[:, :, :2], sig.phase[:, :, :2], sig.lli[:, :, :2], f,
            SlipConfig(gf_threshold=limit, gf_rate=0.0, max_gap=1.5 * step))
        tec = (sig.phase[:, :, 0] - sig.phase[:, :, 1]) / scale
        rot = np.full(tec.shape, np.nan)
        rot[1:] = np.diff(tec, axis=0) / np.diff(t)[:, None] * 60.0
        ok = use & ~slip
        ok[1:] &= use[:-1] & (np.diff(t)[:, None] < 1.5 * step)
        ok[0] = False
        rot[~ok | (np.abs(rot) > max_rate)] = np.nan
        el = np.full((n_win, sig.n_sats), np.nan)
        if ephemeris is not None:
            for w in range(n_win):
                k = np.where(bins == w)[0]
                if k.size:
                    pos = ephemeris.state(list(sig.sats), obs.epochs[k[k.size // 2]], np.full(sig.n_sats, 0.075))[0]
                    el[w] = azimuth_elevation(xyz, pos)[1]
        out = np.full((n_win, sig.n_sats), np.nan)
        need = max(4, int(0.6 * window / step))
        for w in range(n_win):
            r = rot[bins == w]
            n = np.isfinite(r).sum(axis=0) if r.size else np.zeros(sig.n_sats)
            j = np.where(n >= need)[0]
            if j.size:
                out[w, j] = np.nanstd(r[:, j], axis=0)
        if ephemeris is not None:
            out[~(el >= np.radians(elevation_mask))] = np.nan
        sats.append(sig.sats)
        values.append(out)
        elevs.append(el)
    if not sats:
        raise ValueError("no dual-frequency phase observations")
    epochs = ((np.arange(n_win) + first) * int(window * 1e9) + int(window * 5e8)).astype("datetime64[ns]")
    return Roti(epochs, np.concatenate(sats), np.hstack(values), np.hstack(elevs), window,
                {"station": obs.header.station})


# ---------------------------------------------------------------------------
# TEC
# ---------------------------------------------------------------------------

@dataclass
class TotalElectronContent:
    """Calibrated TEC above a receiver.

    Attributes
    ----------
    epochs, satellites : axes of the slant values
    slant : slant TEC (epochs, satellites) [TECU], receiver bias removed
    vertical : the same mapped to the vertical at the pierce points [TECU]
    elevation : [rad]
    latitude, longitude : pierce points [rad], geocentric, 450 km above the ground
    vtec : vertical TEC at the station (epochs,) [TECU]
    bias : receiver bias per constellation [TECU]; ``info["bias_ns"]``: the
        same as difference of the two codes ``info["codes"]`` [ns]
    """

    epochs: np.ndarray
    satellites: np.ndarray
    slant: np.ndarray
    vertical: np.ndarray
    elevation: np.ndarray
    latitude: np.ndarray
    longitude: np.ndarray
    vtec: np.ndarray
    bias: Dict[str, float]
    info: Dict[str, object] = field(default_factory=dict)

    def write_csv(self, path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("epoch,satellite,stec_tecu,vtec_tecu,elevation_deg,ipp_lat_deg,ipp_lon_deg,station_vtec_tecu\n")
            for i, j in zip(*np.where(np.isfinite(self.slant))):
                fh.write(f"{gtime.format_epoch(self.epochs[i], 0).replace(' ', 'T')},{self.satellites[j]},{self.slant[i, j]:.2f},"
                         f"{self.vertical[i, j]:.2f},{np.degrees(self.elevation[i, j]):.1f},{np.degrees(self.latitude[i, j]):.2f},"
                         f"{np.degrees(self.longitude[i, j]):.2f},{self.vtec[i]:.2f}\n")

    def summary(self) -> str:
        v = self.vtec[np.isfinite(self.vtec)]
        lines = [f"vertical TEC at {self.info.get('station') or 'the station'}: mean {v.mean():.1f} TECU, "
                 f"range {v.min():.1f} - {v.max():.1f} TECU" if v.size else "no TEC"]
        for s, b in self.bias.items():
            codes = self.info.get("codes", {}).get(s, "")
            lines.append(f"  receiver bias {s} {codes}: {b:.1f} TECU ({self.info['bias_ns'][s]:+.2f} ns), {self.info['calibration']}")
        return "\n".join(lines)


def total_electron_content(
    solution,
    calibration: Union[str, Ionex] = "local",
    elevation_mask: float = 20.0,
    max_sigma: float = 1.0,
    node_interval: float = 1800.0,
    mapping=None,
) -> TotalElectronContent:
    """TEC from the slant delays of an uncombined PPP solution.

    Parameters
    ----------
    solution : result of :func:`~pygnsslab.positioning.ppp_uc.ppp_uc`,
        processed without an ionosphere map
    calibration : ``"local"``: the receiver biases are estimated together with
        a model of the vertical TEC around the station (quadratic in latitude
        and solar longitude of the pierce points, piecewise linear in time);
        or a global map (:class:`~pygnsslab.io.ionex.Ionex`, or any object with
        ``vtec(t, latitude, longitude)``) that the slant values are fitted to with one bias per constellation
    elevation_mask : degrees, for the calibration and the results
    max_sigma : largest formal standard deviation of a slant value [TECU];
        leaves out the first minutes, before the ambiguities are known
    node_interval : spacing of the time nodes of the local model [s]
    mapping : own mapping function (elevation [rad]) -> slant over vertical
        TEC; default: :func:`slant_factor`
    """
    slant_over_vertical = mapping or slant_factor
    rec = solution.residuals or {}
    if "ionosphere" not in rec:
        raise ValueError("the solution has no slant ionospheric delays (only uncombined PPP solutions do)")
    sats = np.asarray(rec["satellites"])
    freq = solution.info["carrier_frequencies"]
    systems = np.array([str(s)[0] for s in sats])
    scale = np.array([freq[s][0] ** 2 / _K_TECU for s in systems])
    stec = rec["ionosphere"] * scale
    el, az = rec["elevation"], rec["azimuth"]
    ok = np.isfinite(stec) & (rec["ionosphere_sigma"] * scale <= max_sigma) & (el >= np.radians(elevation_mask))
    if not ok.any():
        raise ValueError("no slant delays above the elevation mask")
    stec = np.where(ok, stec, np.nan)
    lon = float(ecef_to_geodetic(solution.position)[1])
    lat = float(np.arcsin(solution.position[2] / np.linalg.norm(solution.position)))       # geocentric, as in the maps
    plat, plon = pierce_point(lat, lon, np.nan_to_num(az), np.where(ok, el, np.pi / 2.0), _SHELL_HEIGHT, _RADIUS)
    mf = slant_over_vertical(np.where(ok, el, np.pi / 2.0))
    ns = solution.epochs.astype("datetime64[ns]").astype(np.int64)
    t = (ns - ns[0]) / 1e9
    k, j = np.where(ok)
    names = [s for s in dict.fromkeys(systems) if (systems[j] == s).any()]
    column = np.array([names.index(s) if s in names else -1 for s in systems])
    if hasattr(calibration, "vtec"):
        model = np.empty(k.size)
        for e in np.unique(k):
            m = k == e
            model[m] = calibration.vtec(solution.epochs[e], plat[e, j[m]], plon[e, j[m]]) * mf[e, j[m]]
        diff = stec[k, j] - model
        bias = np.array([np.median(diff[column[j] == i]) for i in range(len(names))])
        vtec = np.array([float(calibration.vtec(e, lat, lon)) for e in solution.epochs])
        label = "from the global map"
    else:
        bias, vtec = _local_calibration(t, k, j, stec, mf, plat - lat, plon - lon, el, column, len(names), node_interval)
        label = "local model"
    slant = stec - np.where(column >= 0, bias[np.maximum(column, 0)], np.nan)
    ns_per_tecu = {s: -_K_TECU * (1.0 / freq[s][1] ** 2 - 1.0 / freq[s][0] ** 2) / C * 1e9 for s in names}
    codes = solution.info.get("code_signals") or {}
    info = {"station": solution.info.get("station"), "calibration": label,
            "codes": {s: " - ".join(codes[s][0][:2]) for s in names if s in codes},
            "bias_ns": {s: float(bias[i] * ns_per_tecu[s]) for i, s in enumerate(names)}}
    nan = np.where(ok, 1.0, np.nan)
    return TotalElectronContent(
        solution.epochs, sats, slant, slant / mf, el * nan, plat * nan, plon * nan, vtec,
        {s: float(bias[i]) for i, s in enumerate(names)}, info)


def _local_calibration(t, k, j, stec, mf, dlat, dlon, el, column, n_bias, interval):
    """Receiver biases and vertical TEC at the station by least squares.

    Every time node has a constant, two gradients and three second-order
    coefficients of latitude and longitude differences (the ionosphere moves
    with the Sun: the time dependence at the station and the longitude
    dependence are both free).  Weak constraints between neighbouring nodes
    keep the coefficients smooth where the data do not determine them.
    """
    # five-minute sampling is enough for the calibration
    pick = np.unique(np.searchsorted(t, np.arange(t[0], t[-1] + 1.0, 300.0)))
    use = np.isin(k, pick)
    kk, jj = k[use], j[use]
    m, a, b = mf[kk, jj], np.degrees(dlat[kk, jj]) / 10.0, np.degrees(dlon[kk, jj]) / 10.0
    basis = np.column_stack([np.ones_like(a), a, b, a * a, a * b, b * b])
    n_nodes = int(np.ceil(t[-1] / interval)) + 1
    pos = t[kk] / interval
    i0 = np.minimum(pos.astype(int), n_nodes - 2)
    w1 = pos - i0
    nb = basis.shape[1]
    n = n_nodes * nb + n_bias
    h = np.zeros((kk.size, n))
    rows = np.arange(kk.size)
    for q in range(nb):
        h[rows, i0 * nb + q] = basis[:, q] * m * (1.0 - w1)
        h[rows, (i0 + 1) * nb + q] = basis[:, q] * m * w1
    h[rows, n_nodes * nb + column[jj]] = 1.0
    y = stec[kk, jj]
    # model errors grow with the slant factor
    weight = 1.0 / m
    smooth = np.array([1.0 / 8.0, 1.0 / 4.0, 1.0 / 4.0, 1.0 / 2.0, 1.0 / 2.0, 1.0 / 2.0])      # 1 / allowed change per node
    size = np.array([0.0, 1.0 / 30.0, 1.0 / 30.0, 1.0 / 15.0, 1.0 / 15.0, 1.0 / 15.0])          # 1 / expected size
    reg = np.zeros((n, n))
    for i in range(n_nodes):
        for q in range(nb):
            c = i * nb + q
            reg[c, c] += size[q] ** 2
            if i + 1 < n_nodes:
                d = c + nb
                s2 = smooth[q] ** 2
                reg[c, c] += s2
                reg[d, d] += s2
                reg[c, d] -= s2
                reg[d, c] -= s2
    x = np.zeros(n)
    for _ in range(4):
        hw = h * weight[:, None]
        x = np.linalg.solve(hw.T @ hw + reg, hw.T @ (y * weight))
        r = (y - h @ x) / m
        s = 1.4826 * np.median(np.abs(r)) + 1e-6
        weight = 1.0 / m * np.sqrt(np.minimum(1.0, 2.5 * s / np.maximum(np.abs(r), 1e-9)))
    vtec = np.interp(t, np.arange(n_nodes) * interval, x[: n_nodes * nb: nb])
    return x[n_nodes * nb:], vtec
