"""Precise Point Positioning (ionosphere-free combination).

Undifferenced dual-frequency code and phase observations are processed
epoch by epoch in an extended Kalman filter.  Estimated parameters:

* receiver position (constant in static mode, re-initialised every epoch
  or random walk in kinematic mode),
* receiver clock (white noise) and one inter-system bias per additional
  constellation (random walk); BeiDou-2, when used, gets an inter-system
  bias of its own (``beidou2_isb``, see :mod:`..models.beidou`),
* zenith wet delay (random walk) and optionally horizontal gradients,
* one float ambiguity per satellite arc.

Modelled effects: precise orbits and clocks, satellite and receiver antenna
phase centre offsets and variations, phase wind-up, relativistic clock and
Shapiro corrections, Sagnac effect, hydrostatic troposphere, solid Earth
tides, pole tide, ocean tide loading and satellite code and phase biases.

The a priori troposphere comes from any model of
:mod:`pygnsslab.models.troposphere`: VMF3 (grid- or site-wise, with the GRAD
a priori gradients), GPT3 + VMF3, GPT2w + VMF1, or, when none is supplied, a
standard atmosphere with the Niell mapping functions.  The wet zenith delay
(and in static mode two gradient corrections) are estimated on top of it.

Optionally a Rauch-Tung-Striebel smoother is run over the filter states,
and the integer ambiguities are resolved (:mod:`.ambiguity`): the fixed
solution of an epoch is derived from the float (filtered or smoothed) state
of that epoch without feeding anything back into the filter.

References
----------
* Zumberge et al. (1997), doi:10.1029/96JB03860
* Kouba and Héroux (2001), doi:10.1007/PL00012883
* Kalman (1960), doi:10.1115/1.3662552
* Rauch et al. (1965), doi:10.2514/3.3166

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Union

import numpy as np

from .. import extensions, gtime
from .._renamed import renamed_arguments, renamed_fields
from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic, enu_to_ecef
from ..gnss import SYSTEMS
from ..io.antex import Antex, receiver_calibration, warn_uncalibrated
from ..io.bias import MATCHING_MODES, BiasData
from ..io.erp import ERP
from ..io.rinex_obs import ObsData
from ..models import beidou
from ..models import tides
from ..models import troposphere as tropo
from ..models.ionosphere import SecondOrderIonosphere
from ..models.satellite import (
    in_eclipse, nadir_angle, nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay,
)
from ..orbits.broadcast import BroadcastEphemeris
from ..orbits.sunmoon import sun_moon_ecef
from ..preprocess.cycle_slip import (
    FullRate, SlipConfig, detect_clock_jumps, detect_cycle_slips, effective_max_gap, is_auto, needs_levels,
    repair_clock_jumps,
)
from ..preprocess.phase_levels import PhaseLevels
from . import glonass as glo
from .ambiguity import ARConfig, Resolver, WidelaneArcs
from .observables import SubstitutionLog, SystemSignals, bias_priority, select_signals
from .realistic import realistic_covariance
from .solution import PositionSolution
from .spp import start_positions
from .user_models import corrections, displacement, functions
from .weighting import code_minus_carrier, make_code_weights

#: code observables the clock products of each constellation refer to
_REFERENCE_CODES = {
    "G": {"1": "C1W", "2": "C2W", "5": "C5Q"},
    "R": {"1": "C1P", "2": "C2P"},
    "E": {"1": "C1C", "5": "C5Q", "7": "C7Q"},
    "C": {"2": "C2I", "6": "C6I", "7": "C7I"},
    "J": {"1": "C1C", "2": "C2L", "5": "C5Q"},
}


@renamed_fields(beidou2_ambiguity_resolution="beidou2_ar")
@dataclass
class PPPConfig:
    """Options of the PPP engine."""

    #: constellations to process (letters); those without data, orbits or
    #: two usable frequencies are skipped
    systems: str = "G"
    #: ``"static"`` or ``"kinematic"``
    mode: str = "static"
    #: elevation cut-off angle [deg]
    elevation_mask: float = 7.0
    #: process only epochs whose seconds of day are a multiple of this [s]
    interval: Optional[float] = None
    #: band digits per constellation, overriding the default pairs
    bands: Dict[str, Sequence[str]] = field(default_factory=dict)
    #: satellites not to use (e.g. ``("C05", "G18")``)
    exclude_satellites: Sequence[str] = ()
    #: use the BeiDou-2 satellites.  Off by default: their orbits and clocks
    #: are less accurate than those of BeiDou-3, and the clocks of some
    #: products have a different code datum (see ``beidou2_isb``).  The
    #: generation of a satellite is taken from the ANTEX file
    #: (:mod:`pygnsslab.models.beidou`), see ``docs/beidou.md``
    beidou2: bool = False
    #: with ``beidou2``: estimate a separate inter-system bias for BeiDou-2,
    #: i.e. treat BeiDou-2 and BeiDou-3 as two constellations for the
    #: receiver clock (needed with the Wuhan ``WUM`` products, whose
    #: BeiDou-2 clocks are ~15 m off in the code datum)
    beidou2_isb: bool = True
    #: with ``beidou2``: correct the satellite-induced code variations of
    #: the BeiDou-2 IGSO and MEO satellites (Wanninger and Beer 2015)
    beidou2_code_correction: bool = True
    #: with ``beidou2`` and ``ambiguity_resolution``: also fix the BeiDou-2
    #: ambiguities.  Off by default: BeiDou-2 then improves the float
    #: solution only, which on the test data gave the higher fix rate
    beidou2_ar: bool = False
    #: do not use geostationary satellites (BeiDou-2 and BeiDou-3 GEO); their
    #: orbits are the least accurate and their multipath does not average
    #: out because the geometry hardly changes
    exclude_geo: bool = False

    # ---- stochastic model -------------------------------------------------
    #: standard deviation of an undifferenced code / phase observation [m];
    #: scaled by the ionosphere-free factor and the elevation
    code_sigma: float = 0.30
    phase_sigma: float = 0.003
    #: additional factors per constellation
    code_factor: Dict[str, float] = field(default_factory=lambda: {"R": 5.0, "C": 1.5})
    phase_factor: Dict[str, float] = field(default_factory=lambda: {"R": 1.5, "C": 1.5})
    #: relative weights of the code observations
    #: (:class:`.weighting.CodeWeights`): ``"elevation"``, ``"signal"``
    #: (also the usual quality of each signal), ``"snr"`` or ``"adaptive"``
    #: (also the code errors observed in the code-minus-carrier combination)
    #: or an own class (:data:`pygnsslab.extensions.code_weights`)
    code_weighting: Union[str, Callable] = "elevation"
    #: increase of the errors towards the horizon: ``"sine"``
    #: (``sqrt(1 + 1 / sin(el)^2)``), or an own function of the elevation
    #: (:data:`pygnsslab.extensions.elevation_weights`)
    elevation_weighting: Union[str, Callable] = "sine"

    # ---- process noise ----------------------------------------------------
    #: initial standard deviation of the position [m]
    position_sigma: float = 100.0
    #: kinematic mode: random-walk noise of the position [m/sqrt(s)]; ``None``
    #: re-initialises the position at every epoch (no dynamics assumed)
    kinematic_noise: Optional[float] = None
    clock_sigma: float = 100.0
    isb_sigma: float = 100.0
    isb_noise: float = 1e-3          # m/sqrt(s)
    zwd_sigma: float = 0.30
    zwd_noise: float = 1e-4          # m/sqrt(s)
    #: estimate horizontal troposphere gradients; ``None`` = in static mode only
    estimate_gradients: Optional[bool] = None
    gradient_noise: float = 1e-5     # m/sqrt(s)
    ambiguity_sigma: float = 60.0

    # ---- models -----------------------------------------------------------
    solid_tides: bool = True
    pole_tide: bool = True
    ocean_loading: bool = True
    windup: bool = True
    satellite_antenna: bool = True
    receiver_antenna: bool = True
    #: own corrections of the observations and own displacements of the
    #: station: names or functions (:data:`pygnsslab.extensions.corrections`,
    #: :data:`pygnsslab.extensions.displacements`)
    corrections: Sequence[Union[str, Callable]] = ()
    displacements: Sequence[Union[str, Callable]] = ()
    #: exclude satellites while they are in the Earth's shadow
    exclude_eclipsed: bool = False
    #: apply a Rauch-Tung-Striebel smoother after the forward filter, so that
    #: every epoch solution benefits from the whole data set (removes the
    #: convergence period); ``None`` = in kinematic mode only
    smoothing: Optional[bool] = None
    #: skip the smoother if it would need more than this much memory [bytes]
    smoothing_memory_limit: float = 2.0e9

    # ---- ambiguity resolution ---------------------------------------------
    #: resolve the integer ambiguities (PPP-AR); needs satellite phase biases
    #: that are consistent with the clock product (e.g. CODE OSB files)
    ambiguity_resolution: bool = False
    ar: ARConfig = field(default_factory=ARConfig)
    #: static mode with ambiguity resolution: keep every ambiguity arc
    #: (GLONASS included) and return, in ``extra["arcs"]``, its float value,
    #: its value conditioned on the integers fixed at the end of the session
    #: and its Melbourne-Wuebbena statistics; the input of the estimation of
    #: GLONASS satellite phase biases (:mod:`.glonass_bias`)
    record_arcs: bool = False
    #: with ``ambiguity_resolution``: also fix the GLONASS ambiguities when
    #: the satellite biases include GLONASS phase biases (the analysis
    #: centres publish none; :mod:`.glonass_bias` estimates them from a
    #: network).  GLONASS is fixed after GPS/Galileo/BeiDou, with the
    #: receiver's channel-dependent wide-lane and narrow-lane biases
    #: estimated from the data, and the joint solution is only accepted if
    #: it agrees with the one without GLONASS (``glonass_consistency``)
    glonass_ar: bool = True
    #: receiver wide-lane bias rate of GLONASS [wide-lane cycles per
    #: channel]; ``None`` = estimated (:func:`.glonass.widelane_rate`)
    glonass_wl_rate: Optional[float] = None
    #: receiver narrow-lane (ionosphere-free) inter-frequency bias rate
    #: [m per channel], relative to the reference receivers of the network
    #: biases (Septentrio: about zero, Leica: about +22 mm); ``None`` =
    #: estimated (:class:`.glonass.IFBCalibrator`).  A given rate is used
    #: from the first epoch, and replaced by the estimate if that differs by
    #: more than 3 mm per channel once accepted
    glonass_ifb_rate: Optional[float] = None
    #: GLONASS ambiguity differences used for the rate estimation must be
    #: known to this standard deviation [m] once the other systems are fixed
    glonass_calibration_sigma: float = 0.02
    #: largest normalised distance between the fixed positions with and
    #: without GLONASS for the former to be accepted
    glonass_consistency: float = 4.0
    #: how the observed signals are matched to the satellite biases of the
    #: product (:mod:`pygnsslab.io.bias`): ``"lenient"`` prefers the tracking
    #: modes the product has biases for and falls back to the phase bias of
    #: another tracking mode of the same band, or to the code bias of another
    #: component of the same signal, when the exact one is missing;
    #: ``"strict"`` uses exact observation codes only (version 0.3)
    osb_matching: str = "lenient"

    # ---- quality control --------------------------------------------------
    #: repair millisecond receiver clock jumps that affect code and phase differently
    repair_clock_jumps: bool = True
    slip: SlipConfig = field(default_factory=SlipConfig)
    #: normalised post-fit residual above which an observation is rejected
    outlier_sigma: float = 4.0
    #: absolute floors of that test [m]
    phase_floor: float = 0.03
    code_floor: float = 3.0
    max_rejections: int = 8
    min_sats: int = 4


class _Sys:
    """Per-constellation working data."""

    def __init__(self, sig: SystemSignals, offset: int):
        self.sig = sig
        self.system = sig.system
        self.offset = offset                      # index of its first satellite
        f1, f2 = sig.freq[:, 0], sig.freq[:, 1]
        g = f1 * f1 - f2 * f2
        self.a = f1 * f1 / g
        self.b = -f2 * f2 / g
        self.scale = np.sqrt(self.a ** 2 + self.b ** 2)
        self.lam_windup = self.a * C / f1 + self.b * C / f2
        self.slip = None
        self.usable = None
        # wide-lane / narrow-lane quantities
        self.lam_wl = C / (f1 - f2)
        self.lam_nl = C / (f1 + f2)
        self.beta = C * f2 / g                            # factor of N_WL in the IF ambiguity [m]
        self.k_mw = 2.0 * f1 * f2 / g                     # effect of (d1 - d2) on the MW combination
        self.code_bias = np.zeros(sig.code.shape[1:])     # (n_sats, 2) [m]
        self.phase_bias = np.zeros(sig.code.shape[1:])    # (n_sats, 2) [m]
        self.phase_bias_t: Optional[np.ndarray] = None    # (n_epochs, n_sats, 2) if time-dependent
        self.ar_ok = np.zeros(sig.n_sats, dtype=bool)     # all biases for integer ambiguities known
        self.sat_pco = np.zeros((sig.n_sats, 2, 3))       # body-frame PCO per frequency
        self.sat_ant: List[Optional[object]] = [None] * sig.n_sats
        self.rcv_pco_enu = np.zeros((2, 3))               # receiver PCO per frequency (E, N, U)
        self.freq_codes = tuple(f"{sig.system}{int(b):02d}" for b in sig.bands)
        # BeiDou-2 satellites: own clock group (inter-system bias) and orbit
        # type for the satellite-induced code variations ("I", "M" or "")
        self.bds2 = np.zeros(sig.n_sats, dtype=bool)
        self.wb_orbit = np.full(sig.n_sats, "", dtype="<U1")


def _beidou_wanted(b, use_bds2: bool, exclude_geo: bool) -> bool:
    """Whether a satellite passes the BeiDou-2 and GEO selection."""
    if b is None:
        return True
    if b.generation == 2 and not use_bds2:
        return False
    return not (exclude_geo and b.is_geo)


def _clock_groups(systems, separate_bds2: bool):
    """Receiver clock groups: one per constellation, plus BeiDou-2.

    Returns the group names (``"G"``, ``"E"``, ``"C"``, ``"C2"`` ...) and the
    group of every satellite (global satellite index).  Group 0 carries the
    receiver clock, the others an inter-system bias relative to it.
    """
    names = [sy.system for sy in systems]
    n_sat = sum(sy.sig.n_sats for sy in systems)
    grp = np.zeros(n_sat, dtype=int)
    for isys, sy in enumerate(systems):
        grp[sy.offset: sy.offset + sy.sig.n_sats] = isys
        if separate_bds2 and sy.bds2.any():
            if sy.bds2.all():
                names[isys] = sy.system + "2"
            else:
                names.append(sy.system + "2")
                grp[sy.offset + np.where(sy.bds2)[0]] = len(names) - 1
    return names, grp


def _arc_records(systems, all_sats, gi, arcs, ia, x, res, wl_arcs, amb_lam, amb_beta) -> dict:
    """Ambiguity arcs of a static session (``PPPConfig.record_arcs``)."""
    mean, sigma, span = wl_arcs.lookup(gi, arcs)
    freq = np.concatenate([sy.sig.freq[:, :2] for sy in systems])[gi]
    sig = [(str(sy.sig.code_names[j, 0]), str(sy.sig.phase_names[j, 0]), str(sy.sig.code_names[j, 1]),
            str(sy.sig.phase_names[j, 1])) for sy in systems for j in range(sy.sig.n_sats)]
    out = {
        "satellite": all_sats[gi].astype(str), "slot": gi, "arc": arcs, "float": x[ia],
        "fixed": res.x[ia] if res is not None else np.full(gi.size, np.nan),
        "mw_mean": mean, "mw_sigma": sigma, "mw_span": span, "freq": freq,
        "signals": [sig[g] for g in gi],
        "ar_fixed": res is not None,
        "time": np.array([wl_arcs.times.get((int(i), int(a)), (0, 0)) for i, a in zip(gi, arcs)],
                         dtype=np.int64).reshape(-1, 2),
    }
    # covariance of the GLONASS arcs, conditioned on the fixed integers
    r = np.array([s.startswith("R") for s in out["satellite"]])
    out["glonass_cov"] = res.cov(ia[r]) if res is not None and r.any() else None
    out["glonass_index"] = np.where(r)[0]
    return out


class _GlonassAR:
    """GLONASS part of PPP ambiguity resolution (``PPPConfig.glonass_ar``).

    Needs satellite phase biases of GLONASS (:mod:`.glonass_bias`).  The
    GPS/Galileo/BeiDou ambiguities are fixed first (with known receiver
    rates GLONASS may also be fixed before that, then the joint solution
    stands on its own ratio test); then, per GLONASS ambiguity group (same
    signals):

    1. the receiver's wide-lane bias ``offset + rate * k`` is estimated from
       the Melbourne-Wuebbena means of all arcs seen so far
       (:func:`.glonass.widelane_rate`) and kept once accepted; it gives the
       wide-lane integers;
    2. the narrow-lane inter-frequency bias rate is estimated from the
       GLONASS ambiguities conditioned on the fixed CDMA integers
       (:class:`.glonass.IFBCalibrator`, as in the baseline engine), with a
       datum integer per arc;
    3. all ambiguities are fixed together; the result replaces the CDMA-only
       one if it fixes more and its position agrees with it
       (:func:`.glonass.consistent`).
    """

    def __init__(self, cfg: "PPPConfig", amb_group, amb_k, amb_lam, amb_beta, wl_arcs: WidelaneArcs,
                 group_names: List[str], n_ep: int):
        self.cfg = cfg
        self.amb_group, self.amb_k, self.amb_lam, self.amb_beta = amb_group, amb_k, amb_lam, amb_beta
        self.wl_arcs = wl_arcs
        self.is_fdma = np.isfinite(amb_k)
        self.groups = sorted({int(g) for g in amb_group[self.is_fdma & (amb_group >= 0)]})
        self.names = {g: group_names[g] for g in self.groups}
        self.wl: Dict[int, Optional[glo.WidelaneRate]] = {g: None for g in self.groups}
        self.wl_last: Dict[int, Optional[glo.WidelaneRate]] = {g: None for g in self.groups}
        given = cfg.glonass_ifb_rate
        self.rate = {g: (float(given) if given is not None else np.nan) for g in self.groups}
        self.source = {g: ("given" if given is not None else "estimate") for g in self.groups}
        # the rate is estimated also when one is given: a given rate that
        # the data clearly contradict (another bias file datum, a firmware
        # change) is replaced by the estimate
        self.cal = {g: glo.IFBCalibrator(float(np.median(amb_lam[amb_group == g]))) for g in self.groups}
        self.n0: Dict[tuple, float] = {}
        self.resolver = Resolver(cfg.ar, static=cfg.mode == "static", ppp=True)
        self.fixed_epochs = np.zeros(n_ep, dtype=bool)
        self.final_fixed = False
        self.rejected = 0

    def _qualifies(self, sigma, duration) -> np.ndarray:
        ar = self.cfg.ar
        return (np.asarray(sigma) <= ar.wl_max_sigma) & (np.asarray(duration) >= ar.min_arc_time)

    def _widelane(self, g: int, gi, arcs, stats) -> Optional[glo.WidelaneRate]:
        """Receiver wide-lane bias of group ``g`` (kept once accepted)."""
        if self.wl[g] is not None:
            return self.wl[g]
        mean, sig, ks = [], [], []
        seen = set()
        for (slot, a), (mu, sg, span) in self.wl_arcs.finished.items():
            if self.amb_group[slot] == g and np.isfinite(mu) and self._qualifies(sg, span):
                mean.append(mu)
                sig.append(sg)
                ks.append(self.amb_k[slot])
                seen.add((slot, a))
        m = np.where(self.amb_group[gi] == g)[0]
        q = self._qualifies(stats[1][m], stats[2][m]) & np.isfinite(stats[0][m])
        for i in m[q]:
            if (int(gi[i]), int(arcs[i])) not in seen:
                mean.append(stats[0][i])
                sig.append(stats[1][i])
                ks.append(self.amb_k[gi[i]])
        est = glo.widelane_rate(np.array(mean), np.array(sig), np.array(ks), rate=self.cfg.glonass_wl_rate)
        self.wl_last[g] = est
        if est is not None and est.accepted and est.arcs >= 8:
            self.wl[g] = est
        return est if est is not None and est.accepted else None

    def _calibrate(self, res, ia, gi, sel, v, n0, t_ns: int) -> None:
        cfg = self.cfg
        for g, cal in self.cal.items():
            m = np.where(sel & (self.amb_group[gi] == g))[0]
            if m.size < 3:
                continue
            q = res.cov(ia[m])
            d = np.diag(q)
            dv = d[:, None] + d[None, :] - 2.0 * q
            r = int(np.argmin(np.median(dv, axis=1)))
            keep = np.sqrt(np.maximum(dv[r], 0.0)) <= cfg.glonass_calibration_sigma
            keep[r] = True
            r = int(np.sum(keep[:r]))
            m = m[keep]
            if m.size < 3:
                continue
            others = np.arange(m.size) != r
            i_o, i_r = m[others], m[r]
            lam_i, lam_r = self.amb_lam[gi[i_o]], self.amb_lam[gi[i_r]]
            a0 = ((v[i_o] - lam_i * n0[i_o]) - (v[i_r] - lam_r * n0[i_r])) / lam_i
            cal.add(a0, self.amb_k[gi[i_o]] - self.amb_k[gi[i_r]], lam_i, t_ns)
            est = cal.estimate()
            if est is not None and est.accepted:
                if self.source[g] == "estimate":
                    self.rate[g] = round(est.rate, 4)
                elif abs(est.rate - self.rate[g]) > 0.003:
                    self.rate[g] = round(est.rate, 4)
                    self.source[g] = "given, replaced by the estimate"

    def fix(self, k, xk, pk, res, ia, gi, arcs, stats, t_ns):
        """Fixed solution with GLONASS, or ``res`` (CDMA only) if GLONASS
        cannot be fixed or disagrees.  ``k`` is None for the final static
        solution (no calibration)."""
        cfg = self.cfg
        grp = self.amb_group[gi]
        f = self.is_fdma[gi] & (grp >= 0)
        if not f.any():
            return res
        if res is None and not any(np.isfinite(self.rate[g]) and self.wl[g] is not None for g in self.groups):
            return None
        nwl = np.full(gi.size, np.nan)
        ok_stats = self._qualifies(stats[1], stats[2]) & np.isfinite(stats[0])
        for g in self.groups:
            m = f & (grp == g) & ok_stats
            if not m.any():
                continue
            wl = self._widelane(g, gi, arcs, stats)
            if wl is not None:
                nwl[m] = wl.integers(stats[0][m], self.amb_k[gi[m]], cfg.ar.wl_tolerance)
        sel = f & np.isfinite(nwl)
        if sel.sum() < 2:
            return res
        v = np.full(gi.size, np.nan)
        xs = res.x if res is not None else xk
        v[sel] = xs[ia[sel]] - self.amb_beta[gi[sel]] * nwl[sel]
        n0 = np.full(gi.size, np.nan)
        for i in np.where(sel)[0]:
            key = (int(gi[i]), int(arcs[i]), int(nwl[i]))
            if key not in self.n0:
                self.n0[key] = float(np.round(v[i] / self.amb_lam[gi[i]]))
            n0[i] = self.n0[key]
        if k is not None and self.cal and res is not None:
            self._calibrate(res, ia, gi, sel, v, n0, t_ns)
        rate = np.array([self.rate.get(int(g), np.nan) for g in grp])
        use = ((grp >= 0) & ~f) | (sel & np.isfinite(rate))
        if (use & f).sum() < 2:
            return res
        channel = np.where(f, self.amb_k[gi], np.nan)
        u = np.where(use)[0]
        res_all = self.resolver.fix(
            xk, pk, ia[u], gi[u], arcs[u], grp[u], stats[0][u], stats[1][u], stats[2][u],
            self.amb_lam[gi[u]], self.amb_beta[gi[u]], fdma=(channel[u], nwl[u], n0[u], rate[u]),
        )
        if res_all is None:
            return res
        if res is not None and res_all.n_fixed <= res.n_fixed:
            return res
        # without a CDMA-only solution (too few GPS/Galileo/BeiDou integers
        # yet) the joint one stands on its own validation (ratio test)
        if res is not None and not glo.consistent(res_all, res, cfg.glonass_consistency):
            if k is not None:
                self.rejected += 1
            return res
        if k is not None:
            self.fixed_epochs[k] = True
        else:
            self.final_fixed = True
        return res_all

    def report(self) -> Dict[str, dict]:
        """Receiver biases found, per GLONASS ambiguity group."""
        out = {}
        for g in self.groups:
            wl = self.wl[g] or self.wl_last[g]
            d = {
                "wl_rate": wl.rate if wl is not None else None,
                "wl_offset": wl.offset if wl is not None else None,
                "wl_rms": wl.rms if wl is not None else None,
                "wl_contrast": wl.contrast if wl is not None else None,
                "wl_arcs": wl.arcs if wl is not None else 0,
                "wl_accepted": self.wl[g] is not None,
                "rate": None if not np.isfinite(self.rate[g]) else float(self.rate[g]),
                "source": self.source[g],
                "final_fixed": self.final_fixed,
            }
            if g in self.cal:
                est = self.cal[g].estimate()
                if est is not None:
                    d.update(estimate=float(est.rate), rms=float(est.rms), contrast=float(est.contrast),
                             epochs=int(est.epochs), span=float(est.span), accepted=bool(est.accepted))
            out[self.names[g]] = d
        return out


def _append_copy(x: np.ndarray, p: np.ndarray, i: int):
    """State vector and covariance extended by a copy of state ``i``."""
    n = x.size
    x2 = np.empty(n + 1)
    x2[:n] = x
    x2[n] = x[i]
    p2 = np.empty((n + 1, n + 1))
    p2[:n, :n] = p
    p2[n, :n] = p[i, :]
    p2[:n, n] = p[:, i]
    p2[n, n] = p[i, i]
    return x2, p2


def _reset(x: np.ndarray, p: np.ndarray, i: int, value: float, var: float) -> None:
    x[i] = value
    p[i, :] = 0.0
    p[:, i] = 0.0
    p[i, i] = var


@renamed_arguments(gpt="troposphere")
def ppp(
    obs: ObsData,
    ephemeris,
    antex: Optional[Antex] = None,
    bias: Optional[BiasData] = None,
    erp: Optional[ERP] = None,
    blq=None,
    config: Optional[PPPConfig] = None,
    initial_position: Optional[np.ndarray] = None,
    troposphere=None,
    attitude=None,
    second_order=None,
    motion=None,
) -> PositionSolution:
    """Precise Point Positioning of one receiver.

    Parameters
    ----------
    obs : observation data (dual-frequency code and phase)
    ephemeris : :class:`~pygnsslab.orbits.precise.PreciseEphemeris`
    antex : antenna calibrations (satellites and receiver); strongly
        recommended, without it the solution is biased by decimetres
    bias : satellite code biases (SINEX-BIAS OSB or DSB) and, for ambiguity
        resolution, phase biases (OSB); how the observed signals are matched
        to them is set by ``config.osb_matching``, the substitutions made
        are listed in ``info["bias_substitutions"]``
    erp : Earth rotation parameters (pole tide, UT1)
    blq : ocean loading coefficients of the station, a mapping with the keys
        ``"amplitude"`` and ``"phase"`` (arrays 3 x 11) as returned by
        :func:`pygnsslab.io.blq.read_blq`
    config : processing options
    initial_position : a priori ECEF position of the marker; by default it
        is computed by single point positioning
    troposphere : model for the a priori delays and mapping functions:
        :class:`~pygnsslab.models.vmf3.VMF3Grid`,
        :class:`~pygnsslab.models.vmf3.VMF3Sites`,
        :class:`~pygnsslab.models.gpt.GPT3` or
        :class:`~pygnsslab.models.gpt.GPT2w`; without it a standard
        atmosphere and the Niell mapping functions are used
    attitude : satellite attitude quaternions
        (:class:`~pygnsslab.io.orbex.Orbex`) of the product line; without
        them the nominal yaw-steering attitude is used, which is wrong for
        some satellites while they cross the Earth's shadow
    second_order : global TEC maps (:class:`~pygnsslab.io.ionex.Ionex`) for the
        correction of the second-order effect of the ionosphere
        (:class:`~pygnsslab.models.ionosphere.SecondOrderIonosphere`); without
        them it is not corrected
    motion : :class:`~pygnsslab.inertial.tight.InertialMotion`: the position is predicted from epoch to epoch with an
        inertial measurement unit (kinematic mode); :func:`pygnsslab.pipeline.ins_files` prepares it

    Returns
    -------
    :class:`~pygnsslab.positioning.solution.PositionSolution` with the
    epoch-wise estimates; in static mode ``final_xyz`` holds the estimate
    after the last epoch.
    """
    cfg = config or PPPConfig()
    if cfg.mode not in ("static", "kinematic"):
        raise ValueError("mode must be 'static' or 'kinematic'")
    if motion is not None and (cfg.mode != "kinematic" or cfg.kinematic_noise is not None):
        raise ValueError("a motion model needs mode='kinematic' and no kinematic_noise")
    gradients = cfg.estimate_gradients if cfg.estimate_gradients is not None else cfg.mode == "static"
    every = obs
    if cfg.interval:
        obs = obs.select(interval=cfg.interval)
    n_ep = obs.n_epochs
    sol = PositionSolution(obs.epochs, "ppp-" + cfg.mode)
    sol.info["header"] = obs.header
    sol.info["mode"] = cfg.mode
    sol.info["systems"] = ""
    sol.info["troposphere"] = tropo.model_name(troposphere)
    sol.info["attitude"] = "product quaternions" if attitude is not None else "nominal yaw steering"
    sol.info["osb_matching"] = cfg.osb_matching
    if n_ep == 0:
        return sol
    t_first = obs.epochs[0]

    # ---- observables --------------------------------------------------------
    systems: List[_Sys] = []
    left_out: Dict[str, str] = {}
    offset = 0
    if cfg.osb_matching not in MATCHING_MODES:
        raise ValueError(f"osb_matching must be one of {MATCHING_MODES}")
    for system in cfg.systems:
        sig = select_signals(obs, system, cfg.bands.get(system), require_phase=True,
                             priority=bias_priority(bias, system, cfg.osb_matching))
        if sig is None or len(sig.bands) < 2:
            if obs.systems.get(system) is not None:
                left_out[system] = ("no frequency channels in the observation file, a navigation file has them"
                                    if system == "R" and not obs.header.glonass_slots else "no code and phase on two frequencies")
            continue
        bds = [beidou.classify(str(s_), antex, t_first) if system == "C" else None for s_ in sig.sats]
        keep = np.array([
            ephemeris.has(str(s)) and str(s) not in cfg.exclude_satellites
            and _beidou_wanted(b, cfg.beidou2, cfg.exclude_geo)
            for s, b in zip(sig.sats, bds)
        ])
        if not keep.any():
            left_out[system] = "no orbits or clocks of its satellites"
            continue
        if not keep.all():
            sig = SystemSignals(
                sig.system, sig.sats[keep], sig.bands, sig.freq[keep], sig.code_names[keep],
                sig.phase_names[keep], sig.code[:, keep], sig.phase[:, keep], sig.lli[:, keep], sig.snr[:, keep],
            )
        sy = _Sys(sig, offset)
        if system == "C":
            for j, b in enumerate(b_ for b_, k_ in zip(bds, keep) if k_):
                sy.bds2[j] = b.generation == 2
                if sy.bds2[j] and cfg.beidou2_code_correction and b.orbit in ("I", "M"):
                    sy.wb_orbit[j] = b.orbit
        systems.append(sy)
        offset += sig.n_sats
    # millisecond clock jumps applied to the codes or the phases only: found
    # from all satellites together, repaired on the phases
    n_jumps = 0
    if systems and cfg.repair_clock_jumps:
        jumps = detect_clock_jumps(
            obs.epochs,
            np.concatenate([s_.sig.code[:, :, 0] for s_ in systems], axis=1),
            np.concatenate([s_.sig.phase[:, :, 0] for s_ in systems], axis=1),
        )
        n_jumps = int(np.count_nonzero(jumps))
        if n_jumps:
            for sy in systems:
                sy.sig.phase = repair_clock_jumps(sy.sig.phase, jumps)
    n_sat_total = offset
    sol.info["systems"] = "".join(s.system for s in systems)
    sol.info["clock_jumps"] = n_jumps
    sol.info["signals"] = {
        s.system: sorted({(str(a), str(b)) for a, b in s.sig.code_names}) for s in systems
    }
    if not systems:
        warnings.warn("no constellation with usable observations and orbits: the solution is empty")
        return sol
    if left_out:
        warnings.warn("not used: " + "; ".join(f"{SYSTEMS.get(s, s)} ({why})" for s, why in left_out.items()), stacklevel=2)
    # ---- a priori position --------------------------------------------------
    if initial_position is not None and np.linalg.norm(initial_position) > 1e6:
        x0 = np.asarray(initial_position, dtype=float).copy()
    else:
        keep = np.zeros(n_ep, dtype=bool)
        keep[:: max(1, n_ep // 60)] = True
        s0 = start_positions(_thin(obs, keep), ephemeris, "".join(s.system for s in systems))
        x0 = s0.mean_position()
        if not np.isfinite(x0).all():
            x0 = obs.header.approx_position.astype(float).copy()
    if np.linalg.norm(x0) < 1e6:
        raise ValueError("no a priori position available (SPP failed and the RINEX header has none)")

    # ---- cycle slips ---------------------------------------------------------
    full = None
    if cfg.slip.full_rate and every.n_epochs > n_ep:
        full = FullRate(every, [s_.sig for s_ in systems], obs.epochs, cfg.repair_clock_jumps)
    levels = None
    if needs_levels(cfg.slip) and not (is_auto(cfg.slip) and isinstance(ephemeris, BroadcastEphemeris)):
        levels = _phase_levels(obs.epochs, [s_.sig for s_ in systems], full, ephemeris, x0, cfg, troposphere)
    sol.info["slip_detector"] = _detector_name(cfg.slip, levels)
    for i, sy in enumerate(systems):
        sig = sy.sig
        if full is not None:
            sy.slip, sy.usable = full.detect(i, (0, 1), cfg.slip, levels)
            continue
        known = {} if levels is None else {"level": levels.level(i), "piece": levels.piece}
        sy.slip, sy.usable = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq, cfg.slip, **known)

    all_sats = np.concatenate([s.sig.sats for s in systems])
    sol.info["satellites"] = all_sats

    # ---- satellite code and phase biases -----------------------------------
    if bias is not None:
        subst = SubstitutionLog()
        varying = []
        for sy in systems:
            ref = _REFERENCE_CODES.get(sy.system, {})
            for j, sat in enumerate(sy.sig.sats):
                n_osb = 0
                for ib, band in enumerate(sy.sig.bands):
                    pname = str(sy.sig.phase_names[j, ib])
                    posb, pused = bias.find_phase_osb(str(sat), pname, t_first, cfg.osb_matching) if pname else (None, None)
                    if posb is not None:
                        sy.phase_bias[j, ib] = posb
                        n_osb += 1
                        subst.add(str(sat), pname, pused)
                        # biases that change during the day: GLONASS ones of a network
                        # estimate (:mod:`.glonass_bias`), L5 of GPS Block IIF
                        series = bias.phase_osb_series(str(sat), pused, obs.epochs)
                        if series is not None:
                            varying.append((sy, j, ib, series))
                    name = str(sy.sig.code_names[j, ib])
                    if not name:
                        continue
                    osb, cused = bias.find_code_osb(str(sat), name, t_first, cfg.osb_matching)
                    if osb is not None:
                        subst.add(str(sat), name, cused)
                        sy.code_bias[j, ib] = osb
                        n_osb += 1
                        continue
                    target = ref.get(band)
                    if target and target != name:
                        d = bias.code_dsb(str(sat), name, target, t_first)
                        if d is not None:
                            sy.code_bias[j, ib] = d
                # "no phase bias, no ambiguity resolution"
                sy.ar_ok[j] = n_osb == 4 and (cfg.beidou2_ar or not sy.bds2[j])
        for sy, j, ib, series in varying:
            if sy.phase_bias_t is None:
                sy.phase_bias_t = np.repeat(sy.phase_bias[None], n_ep, axis=0)
            sy.phase_bias_t[:, j, ib] = series
        sol.info["bias_substitutions"] = subst.summary()

    # ---- antennas -----------------------------------------------------------
    rcv_ant = None
    if antex is not None and cfg.receiver_antenna:
        rcv_ant = receiver_calibration(antex, obs.header)
        sol.info["receiver_antenna"] = rcv_ant.type if rcv_ant is not None else None
    if antex is not None:
        if cfg.satellite_antenna:
            warn_uncalibrated([str(s) for sy in systems for s in sy.sig.sats if antex.satellite(str(s), t_first) is None and ephemeris.has(str(s))])
        for sy in systems:
            for j, sat in enumerate(sy.sig.sats):
                if cfg.satellite_antenna:
                    ant = antex.satellite(str(sat), t_first)
                    sy.sat_ant[j] = ant
                    if ant is not None:
                        sy.sat_pco[j, 0] = ant.pco(sy.freq_codes[0])
                        sy.sat_pco[j, 1] = ant.pco(sy.freq_codes[1])
            if rcv_ant is not None:
                for f in (0, 1):
                    neu = rcv_ant.pco(sy.freq_codes[f])
                    sy.rcv_pco_enu[f] = (neu[1], neu[0], neu[2])
    delta = obs.header.antenna_delta          # height, east, north
    delta_enu = np.array([delta[1], delta[2], delta[0]])

    # ---- state vector -------------------------------------------------------
    # receiver clock groups: the constellations, BeiDou-2 separately if asked
    grp_names, sat_grp = _clock_groups(systems, cfg.beidou2 and cfg.beidou2_isb)
    ngrp = len(grp_names)
    sol.info["clock_groups"] = grp_names
    i_clk = 3
    i_isb = 4                       # ngrp - 1 inter-system biases
    i_zwd = 4 + (ngrp - 1)
    i_grad = i_zwd + 1
    n_fixed = i_grad + (2 if gradients else 0)
    n_state = n_fixed + n_sat_total
    # states of the motion model: the position and what the model adds
    ride = np.concatenate([np.arange(3), np.arange(n_state, n_state + (motion.size if motion is not None else 0))])
    extra = ride[3:]
    n_state += extra.size
    x = np.zeros(n_state)
    p = np.zeros((n_state, n_state))
    x[:3] = x0
    p[0, 0] = p[1, 1] = p[2, 2] = cfg.position_sigma ** 2
    sol.info["a_priori_sigma"] = cfg.position_sigma
    sol.info["antenna"] = rcv_ant
    x[i_zwd] = 0.10
    zwd_set = False
    p[i_zwd, i_zwd] = cfg.zwd_sigma ** 2
    if gradients:
        p[i_grad, i_grad] = p[i_grad + 1, i_grad + 1] = 0.01 ** 2
    isb_init = np.zeros(ngrp, dtype=bool)
    isb_col = np.array([-1] + [i_isb + i for i in range(ngrp - 1)])
    amb_init = np.zeros(n_sat_total, dtype=bool)
    pending = np.ones(n_sat_total, dtype=bool)      # ambiguity must be (re)initialised
    windup_prev = np.full(n_sat_total, np.nan)

    # ---- bookkeeping for the smoother --------------------------------------
    smoothing = cfg.smoothing if cfg.smoothing is not None else cfg.mode == "kinematic"
    reset_now: set = set()                       # states re-initialised since the last stored epoch
    last_used = np.full(n_sat_total, np.iinfo(np.int64).min, dtype=np.int64)
    gap_ns = int(effective_max_gap(obs.epochs, cfg.slip) * 1e9)
    fixed_idx = np.arange(n_fixed)
    store: List[tuple] = []
    store_bytes = 0.0
    zhd_ep = np.full(n_ep, np.nan)

    def reset(i: int, value: float, var: float) -> None:
        _reset(x, p, i, value, var)
        reset_now.add(int(i))

    # ---- ambiguity resolution ----------------------------------------------
    # satellites of one group share the receiver biases: same constellation
    # and the same code and phase signals
    amb_group = np.full(n_sat_total, -1)
    amb_lam = np.zeros(n_sat_total)
    amb_beta = np.zeros(n_sat_total)
    amb_k = np.full(n_sat_total, np.nan)            # GLONASS channel number (FDMA candidates)
    group_names: List[str] = []
    for sy in systems:
        keys: Dict[tuple, int] = {}
        if sy.system == "R" and not (cfg.glonass_ar and all(glo.is_fdma("R", b) for b in sy.sig.bands[:2])):
            continue
        for j in np.where(sy.ar_ok)[0]:
            # BeiDou-2 with its own clock group: also its own AR group
            gname = grp_names[sat_grp[sy.offset + j]]
            key = (gname,) + tuple(sy.sig.code_names[j]) + tuple(sy.sig.phase_names[j])
            if key not in keys:
                keys[key] = len(group_names)
                group_names.append(gname + ":" + "/".join(key[1:]))
            amb_group[sy.offset + j] = keys[key]
            amb_lam[sy.offset + j] = sy.lam_nl[j]
            amb_beta[sy.offset + j] = sy.beta[j]
            if sy.system == "R":
                amb_k[sy.offset + j] = glo.channel_numbers(sy.sig.freq[j, 0], sy.sig.bands[0])
    is_fdma = np.isfinite(amb_k)
    # GLONASS is fixed only after the CDMA systems: those decide whether AR runs
    ar_on = bool(cfg.ambiguity_resolution and ((amb_group >= 0) & ~is_fdma).sum() >= cfg.ar.min_fixed + 1)
    wl_arcs = WidelaneArcs(n_sat_total, cfg.ar)
    el_scale = extensions.elevation_weights.resolve(cfg.elevation_weighting)
    weights = make_code_weights(cfg.code_weighting, n_sat_total, 2, el_scale)
    own_corrections = functions(extensions.corrections, cfg.corrections)
    own_displacements = functions(extensions.displacements, cfg.displacements)
    for sy in systems:
        weights.set_signals(slice(sy.offset, sy.offset + sy.sig.n_sats), [f"{sy.system}{b}" for b in sy.sig.bands[:2]])
    resolver = Resolver(cfg.ar, static=cfg.mode == "static", ppp=True)
    glonass = _GlonassAR(cfg, amb_group, amb_k, amb_lam, amb_beta, wl_arcs, group_names, n_ep) if (
        ar_on and is_fdma.any()) else None
    fix_xyz = np.full((n_ep, 3), np.nan)
    fix_cov = np.full((n_ep, 3, 3), np.nan)
    fix_ztd = np.full(n_ep, np.nan)
    fix_clk = np.full(n_ep, np.nan)                  # change of the receiver clock [m]
    ar_n = np.zeros(n_ep, dtype=np.int16)
    ar_held = np.zeros(n_ep, dtype=bool)
    ar_misfit = np.full(n_ep, np.nan)
    ar_ratio = np.full(n_ep, np.nan)
    fix_last: Optional[tuple] = None
    # static mode: the ambiguity of a finished arc stays in the filter as a
    # constant (appended to the state vector), so that at the end of the
    # session all arcs are fixed together, not just the current ones
    keep_arcs = ar_on and cfg.mode == "static" and not smoothing
    done_gi: List[int] = []                           # satellite slot of each finished arc
    done_arc: List[int] = []                          # its arc number

    def worth_keeping(gi: int) -> bool:
        if not keep_arcs or len(done_gi) >= cfg.ar.max_finished_arcs:
            return False
        if amb_group[gi] < 0 and not (cfg.record_arcs and all_sats[gi].startswith("R")):
            return False
        _, sig, span = wl_arcs.current(np.array([gi]))
        return bool(span[0] >= cfg.ar.min_arc_time and sig[0] <= cfg.ar.wl_max_sigma)

    def resolve(k, xk, pk, ia, gi, arcs, stats, zhd):
        """Fixed solution of epoch ``k`` from the float state ``xk, pk``."""
        m = (amb_group[gi] >= 0) & ~is_fdma[gi]
        res = resolver.fix(
            xk, pk, ia[m], gi[m], arcs[m], amb_group[gi[m]],
            stats[0][m], stats[1][m], stats[2][m], amb_lam[gi[m]], amb_beta[gi[m]],
        ) if m.sum() > cfg.ar.min_fixed else None
        ar_held[k] = res is not None and resolver.held
        if glonass is not None:
            t_ns = int(obs.epochs[k].astype("datetime64[ns]").astype(np.int64))
            res = glonass.fix(k, xk, pk, res, ia, gi, arcs, stats, t_ns)
        if res is None:
            return None
        fix_xyz[k] = res.x[:3]
        fix_cov[k] = res.cov_position
        fix_ztd[k] = zhd + res.x[i_zwd]
        fix_clk[k] = res.x[i_clk] - xk[i_clk]
        ar_n[k] = res.n_fixed
        ar_ratio[k] = res.ratio
        ar_misfit[k] = res.misfit
        return res

    res_code = np.full((n_ep, n_sat_total), np.nan)
    res_phase = np.full((n_ep, n_sat_total), np.nan)
    elev = np.full((n_ep, n_sat_total), np.nan)
    azim = np.full((n_ep, n_sat_total), np.nan)
    ztd = np.full(n_ep, np.nan)
    sol.clock = {name: np.full(n_ep, np.nan) for name in grp_names}
    n_reject = 0
    n_reset = 0

    el_mask = np.radians(cfg.elevation_mask)
    t_prev = None
    blq_amp = blq_pha = None
    if blq is not None and cfg.ocean_loading:
        blq_amp, blq_pha = np.asarray(blq["amplitude"]), np.asarray(blq["phase"])
    sol.info["ocean_loading"] = blq_amp is not None
    second = SecondOrderIonosphere(second_order, obs.epochs) if second_order is not None else None
    sol.info["second_order_ionosphere"] = second is not None

    def keep_epoch(k, x, p, x_pred, p_pred, arcs_of, total=None) -> None:
        """Store the states of the epoch for the smoother."""
        nonlocal store_bytes, smoothing
        # states that matter from here on: the fixed ones and the
        # ambiguities of the satellites tracked recently
        act = np.concatenate([fixed_idx, n_fixed + arcs_of, extra if riding else extra[:0]]).astype(int)
        carried = np.array([int(i) not in reset_now for i in act])
        ix = np.ix_(act, act)
        xs = x.copy()
        if total is not None:
            xs[extra] = total
        entry = (k, act, xs[act], p[ix].copy(), x_pred[act].copy(), p_pred[ix].copy(), carried, wl_arcs.arc[arcs_of].copy())
        store.append(entry + ((np.ones(act.size), (ride, link)) if link is not None else ()))
        store_bytes += 16.0 * act.size * act.size
        if store_bytes > cfg.smoothing_memory_limit:
            smoothing = False
            store.clear()
            sol.info["smoothing_skipped"] = "memory limit exceeded"

    def without_observations(k) -> None:
        """An epoch without enough satellites: the position of the motion model."""
        nonlocal x, p
        if not riding:
            return
        x_pred, p_pred = x.copy(), p.copy()
        x, p, total = motion.settle(obs.epochs[k], x, p, ride)
        sol.xyz[k], sol.cov[k] = x[:3], p[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p[:3, :3]), 0.0))
        motion.remember(k, p[np.ix_(ride, ride)], total)
        if smoothing:
            now = int(obs.epochs[k].astype("datetime64[ns]").astype(np.int64))
            keep_epoch(k, x, p, x_pred, p_pred, np.where(last_used >= now - gap_ns)[0], total)
        reset_now.clear()

    riding, link = False, None
    for k in range(n_ep):
        t = obs.epochs[k]
        # ---- motion of the receiver since the last epoch ---------------------
        began, riding = riding, motion is not None and motion.running and motion.covers(t)
        link = motion.advance(t, x, p, ride) if riding else None
        if began and not riding:                           # the data of the model end here
            for i in extra:
                _reset(x, p, int(i), 0.0, 0.0)
        white = cfg.mode == "kinematic" and cfg.kinematic_noise is None and not riding      # the epoch has a new position
        min_sats = 2 if riding else cfg.min_sats
        # ---- collect the observations of the epoch -------------------------
        g_idx, p_if, l_if, isys_l, mwc_l = [], [], [], [], []
        for isys, sy in enumerate(systems):
            # remember slips also for epochs where the satellite is not usable
            sl = sy.slip[k]
            if sl.any():
                pending[sy.offset + np.where(sl)[0]] = True
            ok = np.where(sy.usable[k])[0]
            if ok.size == 0:
                continue
            code = sy.sig.code[k, ok] - sy.code_bias[ok]
            phase = sy.sig.phase[k, ok] - (sy.phase_bias[ok] if sy.phase_bias_t is None else sy.phase_bias_t[k, ok])
            p_if.append(sy.a[ok] * code[:, 0] + sy.b[ok] * code[:, 1])
            l_if.append(sy.a[ok] * phase[:, 0] + sy.b[ok] * phase[:, 1])
            if ar_on:
                # Melbourne-Wuebbena combination [m]
                f1, f2 = sy.sig.freq[ok, 0], sy.sig.freq[ok, 1]
                mwc_l.append(
                    (f1 * phase[:, 0] - f2 * phase[:, 1]) / (f1 - f2)
                    - (f1 * code[:, 0] + f2 * code[:, 1]) / (f1 + f2)
                )
            g_idx.append(sy.offset + ok)
            isys_l.append(np.full(ok.size, isys))
        if not g_idx:
            without_observations(k)
            continue
        g_idx = np.concatenate(g_idx)
        p_if = np.concatenate(p_if)
        l_if = np.concatenate(l_if)
        isys_a = np.concatenate(isys_l)
        mwc = np.concatenate(mwc_l) if ar_on else None
        sats = all_sats[g_idx].tolist()
        loc = g_idx - np.array([systems[i].offset for i in isys_a])   # index within the system
        grp_a = sat_grp[g_idx]                                         # receiver clock group

        # ---- satellite states at emission time -----------------------------
        _, clk0 = ephemeris.state(sats, t, -p_if / C)
        spos, sclk, svel = ephemeris.state(sats, t, -p_if / C - np.nan_to_num(clk0), velocity=True)
        good = np.isfinite(spos[:, 0]) & np.isfinite(sclk)
        if good.sum() < min_sats:
            without_observations(k)
            continue

        # ---- station position at the epoch ---------------------------------
        if cfg.mode == "kinematic" and t_prev is not None and cfg.kinematic_noise is not None:
            dtk = float((t - t_prev).astype(np.int64)) / 1e9
            q = cfg.kinematic_noise ** 2 * dtk
            p[0, 0] += q
            p[1, 1] += q
            p[2, 2] += q
        xr = x[:3].copy()
        lat, lon, hgt = (float(v) for v in ecef_to_geodetic(xr))
        ut1 = 0.0
        xp = yp = None
        if erp is not None:
            xp, yp, ut1, _ = erp.at(t)
        sun, moon = sun_moon_ecef(t, ut1)
        disp = np.zeros(3)
        if cfg.solid_tides:
            disp += tides.solid_earth_tide(xr, sun, moon, float(gtime.gmst(t, ut1)), t=t)
        if cfg.pole_tide and xp is not None:
            disp += tides.pole_tide(xr, t, xp, yp)
        if blq_amp is not None:
            disp += tides.ocean_loading(xr, t, blq_amp, blq_pha)
        if own_displacements:
            disp += displacement(own_displacements, t, xr)
        arp_off = disp + enu_to_ecef(delta_enu, lat, lon)

        def geometry(xm):
            arp = xm + arp_off
            d = spos - arp
            tau = np.linalg.norm(d, axis=1) / C
            prot = sagnac_rotate(spos, tau)
            d = prot - arp
            rho = np.linalg.norm(d, axis=1)
            return arp, prot, rho, d / rho[:, None]

        arp, prot, rho, e = geometry(xr)
        az, el = azimuth_elevation(arp, prot)
        use = good & (el >= el_mask)
        if cfg.exclude_eclipsed:
            use &= ~in_eclipse(prot, sun)
        if use.sum() < min_sats:
            without_observations(k)
            continue

        if second is not None:
            s2 = second(t, arp, e)
            fa = np.array([systems[i].sig.freq[l, :2] for i, l in zip(isys_a, loc)])
            fa, fb = fa[:, 0], fa[:, 1]
            s_if = s2 * (fa ** -1.0 - fb ** -1.0) / (fa ** 2 - fb ** 2)
            p_if -= 2.0 * s_if
            l_if += s_if
            if ar_on:
                mwc += s2 * ((fa ** -2.0 - fb ** -2.0) / (fa - fb) + 2.0 * (fa ** -2.0 + fb ** -2.0) / (fa + fb))

        if own_corrections:
            fq = np.array([systems[i].sig.freq[l, :2] for i, l in zip(isys_a, loc)])
            cc, cp = corrections(own_corrections, t, sats, az, el, fq)
            fa, fb = fq[:, 0], fq[:, 1]
            wa, wb = fa ** 2 / (fa ** 2 - fb ** 2), -fb ** 2 / (fa ** 2 - fb ** 2)
            p_if -= wa * cc[:, 0] + wb * cc[:, 1]
            l_if -= wa * cp[:, 0] + wb * cp[:, 1]
            if ar_on:
                mwc -= (fa * cp[:, 0] - fb * cp[:, 1]) / (fa - fb) - (fa * cc[:, 0] + fb * cc[:, 1]) / (fa + fb)

        # ---- range corrections ---------------------------------------------
        corr = shapiro_delay(arp, prot) - C * sclk
        ex, ey, ez = nominal_attitude(prot, sun)
        if attitude is not None:
            qx, qy, qz = attitude.axes(sats, t)
            m = np.isfinite(qx[:, 0]) & np.isfinite(qz[:, 0])
            ex[m], ey[m], ez[m] = qx[m], qy[m], qz[m]
        e_enu = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
        zen = np.pi / 2.0 - el
        nad = nadir_angle(arp, prot)
        lam_w = np.empty(len(sats))
        code_sig = np.empty(len(sats))
        phase_sig = np.empty(len(sats))
        for isys, sy in enumerate(systems):
            m = isys_a == isys
            if not m.any():
                continue
            j = loc[m]
            # antenna phase centre corrections of the two frequencies
            dant = np.zeros((j.size, 2))
            if cfg.satellite_antenna:
                for f in (0, 1):
                    pco = sy.sat_pco[j, f]
                    dvec = pco[:, 0:1] * ex[m] + pco[:, 1:2] * ey[m] + pco[:, 2:3] * ez[m]
                    dant[:, f] += np.sum(e[m] * dvec, axis=1)
                nad_m = nad[m]
                for ii, jj in enumerate(j):
                    ant = sy.sat_ant[jj]
                    if ant is not None:
                        dant[ii, 0] += ant.pcv(sy.freq_codes[0], nad_m[ii])
                        dant[ii, 1] += ant.pcv(sy.freq_codes[1], nad_m[ii])
            if rcv_ant is not None:
                for f in (0, 1):
                    dant[:, f] -= e_enu[m] @ sy.rcv_pco_enu[f]
                    dant[:, f] += rcv_ant.pcv(sy.freq_codes[f], zen[m], az[m])
            corr[m] += sy.a[j] * dant[:, 0] + sy.b[j] * dant[:, 1]
            wb = sy.wb_orbit[j] != ""
            if wb.any():
                # BeiDou-2 satellite-induced code variations (Wanninger and
                # Beer 2015), added to the code observations of both bands
                mi = np.where(m)[0][wb]
                el_w = el[mi]
                d1 = np.array([beidou.code_variation_correction(o, sy.sig.bands[0], v)
                               for o, v in zip(sy.wb_orbit[j[wb]], el_w)])
                d2 = np.array([beidou.code_variation_correction(o, sy.sig.bands[1], v)
                               for o, v in zip(sy.wb_orbit[j[wb]], el_w)])
                p_if[mi] += sy.a[j[wb]] * d1 + sy.b[j[wb]] * d2
                if ar_on:
                    f1, f2 = sy.sig.freq[j[wb], 0], sy.sig.freq[j[wb], 1]
                    mwc[mi] -= (f1 * d1 + f2 * d2) / (f1 + f2)
            if ar_on:
                # the antenna corrections do not cancel in the Melbourne-
                # Wuebbena combination; wide-lane cycles from here on
                mwc[m] = (mwc[m] - sy.k_mw[j] * (dant[:, 0] - dant[:, 1])) / sy.lam_wl[j]
            lam_w[m] = sy.lam_windup[j]
            gm = g_idx[m]
            weights.restart(gm[pending[gm]])
            sc = weights.scale(
                gm, el[m], sy.sig.snr[k, j, :2],
                code_minus_carrier(sy.sig.code[k, j, :2], sy.sig.phase[k, j, :2], (sy.sig.freq[j, :1] / sy.sig.freq[j, :2]) ** 2),
            )
            if cfg.code_weighting == "elevation":
                sc = sy.scale[j] * el_scale(el[m])                 # the same for both signals
            else:
                sc = np.sqrt((sy.a[j] * sc[:, 0]) ** 2 + (sy.b[j] * sc[:, 1]) ** 2)
            code_sig[m] = cfg.code_sigma * cfg.code_factor.get(sy.system, 1.0) * sc
            phase_sig[m] = cfg.phase_sigma * cfg.phase_factor.get(sy.system, 1.0) * sy.scale[j] * el_scale(el[m])
        if cfg.windup:
            phw = phase_windup(arp, prot, ex, ey, windup_prev[g_idx])
            windup_prev[g_idx] = phw
        else:
            phw = np.zeros(len(sats))
        trop = tropo.model_delay(troposphere, t, lat, lon, hgt, el, az)
        zhd, mw = trop.zhd, trop.mw
        if not zwd_set and getattr(troposphere, "zwd_is_informative", False):
            x[i_zwd] = trop.zwd
            zwd_set = True
        corr = corr + trop.a_priori
        mg = tropo.gradient_mapping(el) if gradients else None

        idx = np.where(use)[0]
        if white and not _code_position_sigma(e, idx, grp_a, code_sig) <= cfg.position_sigma:
            continue

        # ---- time update ----------------------------------------------------
        if t_prev is not None:
            dtk = float((t - t_prev).astype(np.int64)) / 1e9
            p[i_zwd, i_zwd] += cfg.zwd_noise ** 2 * dtk
            for i in range(ngrp - 1):
                p[i_isb + i, i_isb + i] += cfg.isb_noise ** 2 * dtk
            if gradients:
                p[i_grad, i_grad] += cfg.gradient_noise ** 2 * dtk
                p[i_grad + 1, i_grad + 1] += cfg.gradient_noise ** 2 * dtk
        t_prev = t

        base = rho + corr + mw * x[i_zwd]
        if mg is not None:
            base = base + mg * (x[i_grad] * np.cos(az) + x[i_grad + 1] * np.sin(az))
        # receiver clock and inter-system biases from the code observations
        pre_code = p_if - base
        # (clock groups: constellations, BeiDou-2 separately if requested)
        present = np.unique(grp_a[idx])
        ref_sys = int(present[0])

        def code_median(i):
            return float(np.median(pre_code[idx][grp_a[idx] == i]))

        if white:
            # position from a code-only least squares around the previous value
            xr = _code_position(xr, code_median(ref_sys), pre_code, e, idx, grp_a, code_sig)
            reset(0, xr[0], cfg.position_sigma ** 2)
            reset(1, xr[1], cfg.position_sigma ** 2)
            reset(2, xr[2], cfg.position_sigma ** 2)
            arp, prot, rho, e = geometry(xr)
            base = rho + corr + mw * x[i_zwd]
            if mg is not None:
                base = base + mg * (x[i_grad] * np.cos(az) + x[i_grad + 1] * np.sin(az))
            pre_code = p_if - base
        # the clock state belongs to the first constellation; the others
        # carry an inter-system bias relative to it
        if ref_sys == 0:
            clk = code_median(0)
        else:
            c = isb_col[ref_sys]
            if not isb_init[ref_sys]:
                reset(c, 0.0, cfg.isb_sigma ** 2)
                isb_init[ref_sys] = True
            clk = code_median(ref_sys) - x[c]
        reset(i_clk, clk, cfg.clock_sigma ** 2)
        for isys in present:
            if isys != 0 and not isb_init[isys]:
                reset(isb_col[isys], code_median(isys) - clk, cfg.isb_sigma ** 2)
                isb_init[isys] = True
        cols_all = isb_col[grp_a]
        clk_all = x[i_clk] + np.where(cols_all >= 0, x[np.maximum(cols_all, 0)], 0.0)

        # ambiguity (re)initialisation
        pre_phase = l_if - base - lam_w * phw - clk_all
        for ii in idx:
            gi = g_idx[ii]
            if pending[gi] or not amb_init[gi]:
                if amb_init[gi] and worth_keeping(gi):
                    x, p = _append_copy(x, p, n_fixed + gi)
                    done_gi.append(int(gi))
                    done_arc.append(int(wl_arcs.arc[gi]))
                reset(n_fixed + gi, pre_phase[ii], cfg.ambiguity_sigma ** 2)
                pending[gi] = False
                amb_init[gi] = True
                wl_arcs.restart(gi)

        # ---- measurement update with outlier rejection ----------------------
        use_code = np.ones(idx.size, dtype=bool)
        use_phase = np.ones(idx.size, dtype=bool)

        def equations(x, rows_c, rows_p):
            """Design matrix, misclosures and variances of the codes and phases that are used, and their satellites."""
            m_obs = rows_c.size + rows_p.size
            h = np.zeros((m_obs, x.size))
            z = np.empty(m_obs)
            r = np.empty(m_obs)
            sel = np.concatenate([idx[rows_c], idx[rows_p]])
            h[:, 0:3] = -e[sel]
            h[:, i_clk] = 1.0
            cols = isb_col[grp_a[sel]]
            has = cols >= 0
            h[np.where(has)[0], cols[has]] = 1.0
            h[:, i_zwd] = mw[sel]
            if mg is not None:
                h[:, i_grad] = mg[sel] * np.cos(az[sel])
                h[:, i_grad + 1] = mg[sel] * np.sin(az[sel])
            nc = rows_c.size
            h[np.arange(nc, m_obs), n_fixed + g_idx[idx[rows_p]]] = 1.0
            ck = x[i_clk] + np.where(cols >= 0, x[np.maximum(cols, 0)], 0.0)
            pred = base[sel] + ck
            z[:nc] = p_if[sel[:nc]] - pred[:nc]
            z[nc:] = l_if[sel[nc:]] - pred[nc:] - lam_w[sel[nc:]] * phw[sel[nc:]] - x[n_fixed + g_idx[sel[nc:]]]
            r[:nc] = code_sig[sel[:nc]] ** 2
            r[nc:] = phase_sig[sel[nc:]] ** 2
            return h, z, r, sel

        if riding:
            # the motion model knows the position: observations that disagree are found before they do harm
            every_one = np.arange(idx.size)
            h, z, r, sel = equations(x, every_one, every_one)
            wrong = motion.screen(h, z, r, p, slice(i_clk, i_clk + 1), idx.size)
            slipped = every_one
            if wrong is None:
                # most phases contradict the prediction: it is wrong, perhaps because of wrong integers that were held
                motion.doubt(p)
                resolver.reset()
            else:
                use_code[wrong[:idx.size]] = False
                slipped = np.where(wrong[idx.size:])[0]
                n_reject += int(wrong.sum())
            for i in slipped:
                gi = g_idx[idx[i]]
                reset(n_fixed + gi, pre_phase[idx[i]], cfg.ambiguity_sigma ** 2)
                wl_arcs.restart(gi)
                n_reset += 1
        x_pred, p_pred = x.copy(), p.copy()
        updated = False
        for attempt in range(cfg.max_rejections + 1):
            x, p = x_pred.copy(), p_pred.copy()
            rows_c = np.where(use_code)[0]
            rows_p = np.where(use_phase)[0]
            m_obs = rows_c.size + rows_p.size
            if rows_p.size < min_sats:
                break
            h, z, r, sel = equations(x, rows_c, rows_p)
            nc = rows_c.size
            ph = p @ h.T
            s = h @ ph
            s[np.diag_indices_from(s)] += r
            try:
                kgain = np.linalg.solve(s, ph.T).T
            except np.linalg.LinAlgError:
                break
            dx = kgain @ z
            x = x + dx
            p = p - kgain @ ph.T
            p = 0.5 * (p + p.T)
            post = z - h @ dx
            updated = True
            norm = np.abs(post) / np.sqrt(r)
            floor = np.concatenate([np.full(nc, cfg.code_floor), np.full(m_obs - nc, cfg.phase_floor)])
            bad = (norm > cfg.outlier_sigma) & (np.abs(post) > floor)
            if not bad.any() or attempt == cfg.max_rejections:
                break
            w = int(np.argmax(np.where(bad, norm, 0.0)))
            n_reject += 1
            if w < nc:
                use_code[rows_c[w]] = False
            else:
                # treat as an undetected cycle slip: restart the ambiguity
                ii = idx[rows_p[w - nc]]
                gi = g_idx[ii]
                if worth_keeping(gi):
                    x_pred, p_pred = _append_copy(x_pred, p_pred, n_fixed + gi)
                    done_gi.append(int(gi))
                    done_arc.append(int(wl_arcs.arc[gi]))
                _reset(x_pred, p_pred, n_fixed + gi, pre_phase[ii], cfg.ambiguity_sigma ** 2)
                reset_now.add(int(n_fixed + gi))
                wl_arcs.restart(gi)
                n_reset += 1
        if not updated:
            x, p = x_pred, p_pred
            without_observations(k)
            continue
        total = None
        if riding:
            x, p, total = motion.settle(t, x, p, ride)
        elif motion is not None and not motion.running and t >= motion.begin:
            total, x_pred[extra], riding = motion.board(t, x, p, p_pred, ride), 0.0, True
            reset_now.update(int(i) for i in extra)

        # ---- store -----------------------------------------------------------
        sol.xyz[k] = x[:3]
        sol.cov[k] = p[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p[:3, :3]), 0.0))
        sol.n_sat[k] = rows_p.size
        sol.rms[k] = float(np.sqrt(np.mean(post[nc:] ** 2))) if m_obs > nc else np.nan
        ztd[k] = zhd + x[i_zwd]
        zhd_ep[k] = zhd
        tk_ns = int(t.astype("datetime64[ns]").astype(np.int64))
        used = g_idx[idx[rows_p]]
        last_used[used] = tk_ns
        if ar_on:
            wl_arcs.add(used, mwc[idx[rows_p]], tk_ns, el[idx[rows_p]])
        if riding:
            if ar_on:
                gi = np.sort(used)
                res = resolve(k, x, p, n_fixed + gi, gi, wl_arcs.arc[gi], wl_arcs.current(gi), zhd)
                fix_last = (res.x[:3].copy(), res.cov_position.copy()) if res is not None else None
                x, p, total = motion.keep_integers(t, x, p, ride, res, n_fixed + gi, total)
            motion.remember(k, p[np.ix_(ride, ride)], total)
        if smoothing:
            keep_epoch(k, x, p, x_pred, p_pred, np.where(last_used >= tk_ns - gap_ns)[0], total)
        elif ar_on and not riding:
            # fixed solution from the float state; in static mode the
            # ambiguities of satellites that have set still carry
            # information, an epoch-wise position only depends on those of
            # the satellites tracked at the epoch
            gi = np.where(amb_init & ~pending)[0] if cfg.mode == "static" else np.sort(used)
            res = resolve(k, x, p, n_fixed + gi, gi, wl_arcs.arc[gi], wl_arcs.current(gi), zhd)
            fix_last = (res.x[:3].copy(), res.cov_position.copy()) if res is not None else None
        reset_now.clear()
        for ig in present:
            c = isb_col[ig]
            sol.clock[grp_names[ig]][k] = x[i_clk] + (x[c] if c >= 0 else 0.0)
        res_code[k, g_idx[sel[:nc]]] = post[:nc]
        res_phase[k, g_idx[sel[nc:]]] = post[nc:]
        elev[k, g_idx[idx]] = el[idx]
        azim[k, g_idx[idx]] = az[idx]
        try:
            hh = np.hstack([-e[idx], np.ones((idx.size, 1))])
            dop = float(np.trace(np.linalg.inv(hh.T @ hh)[:3, :3])) if idx.size > 3 else -1.0
            sol.pdop[k] = np.sqrt(dop) if dop >= 0.0 else np.nan
        except np.linalg.LinAlgError:
            pass

    forward_final = (x[:3].copy(), p[:3, :3].copy()) if sol.valid.any() else None
    if keep_arcs and done_gi and sol.valid.any():
        # final position: the ambiguities of all arcs of the session together
        wl_arcs.close()
        cur = np.where(amb_init)[0]
        gi = np.concatenate([cur, np.array(done_gi, dtype=int)])
        arcs = np.concatenate([wl_arcs.arc[cur], np.array(done_arc, dtype=int)])
        ia = np.concatenate([n_fixed + cur, n_state + np.arange(len(done_gi))])
        if cfg.ar.hold:
            resolver.reset()                 # all arcs are searched together, nothing is held
        m = (amb_group[gi] >= 0) & ~is_fdma[gi]
        res = resolver.fix(
            x, p, ia[m], gi[m], arcs[m], amb_group[gi[m]], *wl_arcs.lookup(gi[m], arcs[m]),
            amb_lam[gi[m]], amb_beta[gi[m]],
        ) if m.sum() > cfg.ar.min_fixed else None
        if glonass is not None:
            res = glonass.fix(None, x, p, res, ia, gi, arcs, wl_arcs.lookup(gi, arcs), None)
        if res is not None:
            fix_last = (res.x[:3].copy(), res.cov_position.copy())
            sol.info["final_ambiguities"] = {"fixed": res.n_fixed, "candidates": res.n_candidates, "ratio": res.ratio}
        if cfg.record_arcs:
            sol.extra["arcs"] = _arc_records(systems, all_sats, gi, arcs, ia, x, res, wl_arcs, amb_lam, amb_beta)
    smoothed = bool(smoothing and len(store) > 1)
    if smoothed:
        sol.info["forward_xyz"] = sol.xyz.copy()
        wl_arcs.close()
        if cfg.ar.hold:
            resolver.reset()
        names = grp_names
        ridden = {}
        if motion is not None and ar_on:
            sol.info["forward_fixed"] = np.isfinite(fix_xyz[:, 0])
            for a in (fix_xyz, fix_cov, fix_ztd, fix_clk, ar_ratio, ar_misfit):
                a[:] = np.nan
            ar_n[:], ar_held[:] = 0, False
        for k, act, xs, ps, arcs in _rts_smooth(store):
            own = act.size
            if extra.size and act[-1] == extra[-1]:
                m = np.concatenate([np.arange(3), np.arange(act.size - extra.size, act.size)])
                ridden[k] = xs[m], ps[np.ix_(m, m)]
                own -= extra.size
            sol.xyz[k] = xs[:3]
            sol.cov[k] = ps[:3, :3]
            sol.sigma[k] = np.sqrt(np.maximum(np.diag(ps[:3, :3]), 0.0))
            ztd[k] = zhd_ep[k] + xs[i_zwd]
            for isys, name in enumerate(names):
                if np.isfinite(sol.clock[name][k]):
                    c = isb_col[isys]
                    sol.clock[name][k] = xs[i_clk] + (xs[c] if c >= 0 else 0.0)
            if ar_on:
                # fixed solution from the smoothed state, with the wide lanes
                # of the complete arcs
                gi = act[n_fixed:own] - n_fixed
                ia = np.arange(n_fixed, own)
                if cfg.mode != "static":
                    m = np.isfinite(res_phase[k, gi])        # tracked at this epoch
                    gi, ia, arcs = gi[m], ia[m], arcs[m]
                resolve(k, xs, ps, ia, gi, arcs, wl_arcs.lookup(gi, arcs), zhd_ep[k])
    if motion is not None:
        if smoothed:
            motion.smoothed(ridden)
        motion.fill(sol)
    sol.info["smoothed"] = smoothed
    if ar_on:
        fixed = np.isfinite(fix_xyz[:, 0]) & sol.valid
        sol.info["float_xyz"] = sol.xyz.copy()
        sol.info["float_sigma"] = sol.sigma.copy()
        sol.xyz[fixed] = fix_xyz[fixed]
        sol.cov[fixed] = fix_cov[fixed]
        sol.sigma[fixed] = np.sqrt(np.maximum(np.diagonal(fix_cov[fixed], axis1=1, axis2=2), 0.0))
        ztd[fixed] = fix_ztd[fixed]
        for name in sol.clock:
            sol.clock[name][fixed] += fix_clk[fixed]
        sol.extra["fixed"] = fixed
        sol.extra["n_fixed"] = ar_n
        sol.extra["held"] = ar_held & fixed
        sol.extra["ratio"] = ar_ratio
        sol.extra["misfit"] = ar_misfit
        n_valid = int(sol.valid.sum())
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": int(fixed.sum()),
            "fix_rate": float(fixed.sum() / n_valid) if n_valid else 0.0,
            "groups": group_names,
            "held_epochs": int((ar_held & fixed).sum()),
            "searches": resolver.n_searches + (glonass.resolver.n_searches if glonass is not None else 0),
        }
        if glonass is not None:
            sol.info["glonass"] = glonass.report()
            sol.info["glonass_rejected_epochs"] = glonass.rejected
            sol.extra["glonass_fixed"] = glonass.fixed_epochs & fixed
    elif cfg.ambiguity_resolution:
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": 0, "fix_rate": 0.0, "groups": group_names,
            "note": "no satellite phase biases for the signals used",
        }
    sol.extra["ztd"] = ztd
    sol.info["gradients"] = bool(gradients)
    sol.residuals = {
        "satellites": all_sats, "code": res_code, "phase": res_phase,
        "elevation": elev, "azimuth": azim,
    }
    sol.info["rejected_observations"] = n_reject
    sol.info["ambiguity_resets"] = n_reset
    sol.info["a_priori"] = x0
    if cfg.mode == "static" and forward_final is not None:
        sol.final_xyz, sol.final_cov = forward_final
        if ar_on:
            sol.info["float_final_xyz"], sol.info["float_final_cov"] = forward_final
            sol.info["final_fixed"] = fix_last is not None
            if fix_last is not None:
                sol.final_xyz, sol.final_cov = fix_last
        used = sol.epochs[sol.valid]
        if used.size > 1 and not isinstance(ephemeris, BroadcastEphemeris):       # the model is made for precise products
            seconds = (used - used[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
            sol.realistic_cov = realistic_covariance(sol.final_cov, sol.final_xyz, float(seconds[-1]), float(np.median(np.diff(seconds))))
    return sol


def _rts_smooth(store):
    """Rauch-Tung-Striebel smoother over the stored filter states.

    Each entry of ``store`` holds, for one epoch, the indices of the states
    kept, the filtered state and covariance, the predicted state and
    covariance (after all re-initialisations), a mask of the states that
    were carried over from the previous epoch and the arc numbers of the
    ambiguities.  States that were re-initialised (receiver clock, kinematic
    position, new ambiguities) receive no information from their own past,
    only through their correlation with the carried ones.  A ninth element
    holds the factors by which the states decayed since the epoch before
    (Gauss-Markov processes); without it they are 1.  A tenth element describes states that
    depend on each other (motion of the rover): their indices and the transition matrix from the epoch before.

    Yields ``(epoch index, state indices, state, covariance, arc numbers)``
    from the last epoch to the first.
    """
    k_next, act_next, xs, ps, xp_next, pp_next, carried_next, arcs = store[-1][:8]
    decay_next = store[-1][8] if len(store[-1]) > 8 else None
    link_next = store[-1][9] if len(store[-1]) > 9 else None
    yield k_next, act_next, xs, ps, arcs
    for n in range(len(store) - 2, -1, -1):
        k, act, xf, pf, xp, pp, carried, arcs = store[n][:8]
        # states present at both epochs and carried over into the later one
        pos_next = {int(i): j for j, i in enumerate(act_next)}
        a, b = [], []
        for j, i in enumerate(act):
            jn = pos_next.get(int(i))
            if jn is not None and carried_next[jn]:
                a.append(j)
                b.append(jn)
        if a:
            # the re-initialised states of the later epoch are independent of
            # the earlier one, so only the block of the carried states enters
            # (inverting the full matrix with its huge prior variances would
            # ruin the covariance of the ambiguities after many steps)
            bb = np.ix_(b, b)
            pb = pp_next[bb]
            cross = pf[:, a] if decay_next is None else pf[:, a] * decay_next[b]
            if link_next is not None:
                # states of the motion: a full transition matrix, and units of very different size
                states, phi = link_next
                here = {int(i): j for j, i in enumerate(act)}
                m = [b.index(pos_next[int(i)]) for i in states]
                cross = cross.copy()
                cross[:, m] = pf[:, [here[int(i)] for i in states]] @ phi.T
                s = 1.0 / np.sqrt(np.diag(pb))
                pb_, cross_ = pb * s[:, None] * s, cross * s
            else:
                s, pb_, cross_ = 1.0, pb, cross
            try:
                gain = np.linalg.solve(pb_, cross_.T).T * s
            except np.linalg.LinAlgError:
                gain = cross_ @ np.linalg.pinv(pb_) * s
            x_new = xf + gain @ (xs[b] - xp_next[b])
            p_new = pf + gain @ (ps[bb] - pb) @ gain.T
            p_new = 0.5 * (p_new + p_new.T)
        else:
            x_new, p_new = xf, pf
        yield k, act, x_new, p_new, arcs
        k_next, act_next, xs, ps, xp_next, pp_next, carried_next = k, act, x_new, p_new, xp, pp, carried
        decay_next = store[n][8] if len(store[n]) > 8 else None
        link_next = store[n][9] if len(store[n]) > 9 else None


def _thin(obs: ObsData, keep: np.ndarray) -> ObsData:
    """Subset of epochs given by a boolean mask."""
    from ..io.rinex_obs import SystemObs

    new_index = np.cumsum(keep) - 1
    out = {}
    for key, s in obs.systems.items():
        m = keep[s.epoch_idx]
        if not m.any():
            continue
        sats, inv = np.unique(s.sats[s.sat_idx[m]], return_inverse=True)
        out[key] = SystemObs(
            key, list(s.codes), sats, new_index[s.epoch_idx[m]].astype(np.int32), inv.astype(np.int16),
            s.values[m], s.lli[m], s.ssi[m],
        )
    return ObsData(obs.header, obs.epochs[keep], obs.epoch_flags[keep], obs.clock_offsets[keep], out, [], obs.path)


def _phase_levels(epochs, signals, full, ephemeris, position, cfg, troposphere) -> PhaseLevels:
    """Phase levels for the cycle slip detection, at all epochs of the file if ``full`` is given."""
    if full is not None:
        epochs, signals = full.epochs, [full.signals(i) for i in range(len(signals))]
    return PhaseLevels(epochs, signals, ephemeris, position, cfg.mode == "kinematic", cfg.slip, troposphere)


def _detector_name(slip, levels) -> str:
    if is_auto(slip):
        return "geometry-free" if levels is None else "ionosphere-free"
    return slip.detector if isinstance(slip.detector, str) else getattr(slip.detector, "__name__", "own function")


def _code_position_sigma(e, idx, group, code_sig) -> float:
    """Standard deviation [m] of a position from the code of one epoch, with one clock per group.

    In kinematic mode every epoch starts at that position and the filter takes it as known to
    ``position_sigma``.  If the satellites do not determine it that well (four of them with a PDOP
    of hundreds), the start can be wrong by kilometres; the phases, linearised there, would
    then falsify the troposphere and the ambiguities.  Such epochs are left out.
    """
    clocks = (np.asarray(group)[idx][:, None] == np.unique(np.asarray(group)[idx])).astype(float)
    h = np.hstack([-e[idx], clocks]) / np.asarray(code_sig)[idx][:, None]
    try:
        variance = float(np.trace(np.linalg.inv(h.T @ h)[:3, :3]))
    except (np.linalg.LinAlgError, FloatingPointError):
        return float("inf")
    return float(np.sqrt(variance)) if variance >= 0.0 else float("inf")     # negative: singular but for rounding


def _code_position(xr, clk, pre_code, e, idx, isys_a, code_sig):
    """One weighted least-squares step on the code residuals (kinematic a priori)."""
    present = np.unique(isys_a[idx])
    h = np.zeros((idx.size, 3 + present.size))
    h[:, :3] = -e[idx]
    colmap = {s: j for j, s in enumerate(present)}
    h[np.arange(idx.size), 3 + np.array([colmap[s] for s in isys_a[idx]])] = 1.0
    v = pre_code[idx] - clk
    w = 1.0 / code_sig[idx] ** 2
    try:
        dx = np.linalg.solve((h * w[:, None]).T @ h, (h * w[:, None]).T @ v)
    except np.linalg.LinAlgError:
        return xr
    if not np.isfinite(dx).all() or np.linalg.norm(dx[:3]) > 1e4:
        return xr
    return xr + dx[:3]
