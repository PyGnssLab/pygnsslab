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

The troposphere is modelled with the GPT2w empirical model and the Vienna
Mapping Function 1 when a GPT2w grid is supplied, otherwise with a standard
atmosphere and the Niell mapping functions.

Optionally a Rauch-Tung-Striebel smoother is run over the filter states,
and the integer ambiguities are resolved (:mod:`.ambiguity`): the fixed
solution of an epoch is derived from the float (filtered or smoothed) state
of that epoch without feeding anything back into the filter.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic, enu_to_ecef
from ..io.antex import Antex
from ..io.bias import MATCHING_MODES, BiasData
from ..io.erp import ERP
from ..io.rinex_obs import ObsData
from ..models import beidou
from ..models import tides
from ..models import troposphere as tropo
from ..models.gpt import GPT2w, askne_nordius_zwd, vmf1_mapping
from ..models.satellite import (
    in_eclipse, nadir_angle, nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay,
)
from ..orbits.sunmoon import sun_moon_ecef
from ..preprocess.cycle_slip import (
    SlipConfig, detect_clock_jumps, detect_cycle_slips, effective_max_gap, repair_clock_jumps,
)
from .ambiguity import ARConfig, Resolver, WidelaneArcs
from .observables import SubstitutionLog, SystemSignals, bias_priority, select_signals
from .solution import PositionSolution
from .spp import SPPConfig, spp

#: code observables the clock products of each constellation refer to
_REFERENCE_CODES = {
    "G": {"1": "C1W", "2": "C2W", "5": "C5Q"},
    "R": {"1": "C1P", "2": "C2P"},
    "E": {"1": "C1C", "5": "C5Q", "7": "C7Q"},
    "C": {"2": "C2I", "6": "C6I", "7": "C7I"},
    "J": {"1": "C1C", "2": "C2L", "5": "C5Q"},
}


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
    beidou2_ambiguity_resolution: bool = False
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


def ppp(
    obs: ObsData,
    ephemeris,
    antex: Optional[Antex] = None,
    bias: Optional[BiasData] = None,
    erp: Optional[ERP] = None,
    blq=None,
    config: Optional[PPPConfig] = None,
    initial_position: Optional[np.ndarray] = None,
    gpt: Optional[GPT2w] = None,
    attitude=None,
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
    gpt : GPT2w model for the a priori hydrostatic delay and the VMF1
        mapping function; without it a standard atmosphere and the Niell
        mapping functions are used
    attitude : satellite attitude quaternions
        (:class:`~pygnsslab.io.orbex.Orbex`) of the product line; without
        them the nominal yaw-steering attitude is used, which is wrong for
        some satellites while they cross the Earth's shadow

    Returns
    -------
    :class:`~pygnsslab.positioning.solution.PositionSolution` with the
    epoch-wise estimates; in static mode ``final_xyz`` holds the estimate
    after the last epoch.
    """
    cfg = config or PPPConfig()
    if cfg.mode not in ("static", "kinematic"):
        raise ValueError("mode must be 'static' or 'kinematic'")
    gradients = cfg.estimate_gradients if cfg.estimate_gradients is not None else cfg.mode == "static"
    if cfg.interval:
        obs = obs.select(interval=cfg.interval)
    n_ep = obs.n_epochs
    sol = PositionSolution(obs.epochs, "ppp-" + cfg.mode)
    sol.info["mode"] = cfg.mode
    sol.info["systems"] = ""
    sol.info["troposphere"] = "GPT2w + VMF1" if gpt is not None else "standard atmosphere + Niell"
    sol.info["attitude"] = "product quaternions" if attitude is not None else "nominal yaw steering"
    sol.info["osb_matching"] = cfg.osb_matching
    if n_ep == 0:
        return sol
    t_first = obs.epochs[0]

    # ---- observables --------------------------------------------------------
    systems: List[_Sys] = []
    offset = 0
    if cfg.osb_matching not in MATCHING_MODES:
        raise ValueError(f"osb_matching must be one of {MATCHING_MODES}")
    for system in cfg.systems:
        sig = select_signals(obs, system, cfg.bands.get(system), require_phase=True,
                             priority=bias_priority(bias, system, cfg.osb_matching))
        if sig is None or len(sig.bands) < 2:
            continue
        bds = [beidou.classify(str(s_), antex, t_first) if system == "C" else None for s_ in sig.sats]
        keep = np.array([
            ephemeris.has(str(s)) and str(s) not in cfg.exclude_satellites
            and _beidou_wanted(b, cfg.beidou2, cfg.exclude_geo)
            for s, b in zip(sig.sats, bds)
        ])
        if not keep.any():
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
    for sy in systems:
        sig = sy.sig
        sy.slip, sy.usable = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq, cfg.slip)
    n_sat_total = offset
    sol.info["systems"] = "".join(s.system for s in systems)
    sol.info["clock_jumps"] = n_jumps
    sol.info["signals"] = {
        s.system: sorted({(str(a), str(b)) for a, b in s.sig.code_names}) for s in systems
    }
    if not systems:
        return sol
    all_sats = np.concatenate([s.sig.sats for s in systems])
    sol.info["satellites"] = all_sats

    # ---- satellite code and phase biases -----------------------------------
    if bias is not None:
        subst = SubstitutionLog()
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
                sy.ar_ok[j] = n_osb == 4 and (cfg.beidou2_ambiguity_resolution or not sy.bds2[j])
        sol.info["bias_substitutions"] = subst.summary()

    # ---- antennas -----------------------------------------------------------
    rcv_ant = None
    if antex is not None and cfg.receiver_antenna:
        rcv_ant = antex.receiver(obs.header.antenna_type)
        sol.info["receiver_antenna"] = rcv_ant.type if rcv_ant is not None else None
    if antex is not None:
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

    # ---- a priori position --------------------------------------------------
    if initial_position is not None and np.linalg.norm(initial_position) > 1e6:
        x0 = np.asarray(initial_position, dtype=float).copy()
    else:
        keep = np.zeros(n_ep, dtype=bool)
        keep[:: max(1, n_ep // 60)] = True
        s0 = spp(_thin(obs, keep), ephemeris, config=SPPConfig(systems="".join(s.system for s in systems)))
        x0 = s0.mean_position()
        if not np.isfinite(x0).all():
            x0 = obs.header.approx_position.astype(float).copy()
    if np.linalg.norm(x0) < 1e6:
        raise ValueError("no a priori position available (SPP failed and the RINEX header has none)")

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
    x = np.zeros(n_state)
    p = np.zeros((n_state, n_state))
    x[:3] = x0
    p[0, 0] = p[1, 1] = p[2, 2] = cfg.position_sigma ** 2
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
    group_names: List[str] = []
    for sy in systems:
        keys: Dict[tuple, int] = {}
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
    ar_on = bool(cfg.ambiguity_resolution and (amb_group >= 0).sum() >= cfg.ar.min_fixed + 1)
    wl_arcs = WidelaneArcs(n_sat_total, cfg.ar)
    resolver = Resolver(cfg.ar, static=cfg.mode == "static")
    fix_xyz = np.full((n_ep, 3), np.nan)
    fix_cov = np.full((n_ep, 3, 3), np.nan)
    fix_ztd = np.full(n_ep, np.nan)
    fix_clk = np.full(n_ep, np.nan)                  # change of the receiver clock [m]
    ar_n = np.zeros(n_ep, dtype=np.int16)
    ar_ratio = np.full(n_ep, np.nan)
    fix_last: Optional[tuple] = None
    # static mode: the ambiguity of a finished arc stays in the filter as a
    # constant (appended to the state vector), so that at the end of the
    # session all arcs are fixed together, not just the current ones
    keep_arcs = ar_on and cfg.mode == "static" and not smoothing
    done_gi: List[int] = []                           # satellite slot of each finished arc
    done_arc: List[int] = []                          # its arc number

    def worth_keeping(gi: int) -> bool:
        if not keep_arcs or amb_group[gi] < 0 or len(done_gi) >= cfg.ar.max_finished_arcs:
            return False
        _, sig, span = wl_arcs.current(np.array([gi]))
        return bool(span[0] >= cfg.ar.min_arc_time and sig[0] <= cfg.ar.wl_max_sigma)

    def resolve(k, xk, pk, ia, gi, arcs, stats, zhd):
        """Fixed solution of epoch ``k`` from the float state ``xk, pk``."""
        m = amb_group[gi] >= 0
        if m.sum() <= cfg.ar.min_fixed:
            return None
        res = resolver.fix(
            xk, pk, ia[m], gi[m], arcs[m], amb_group[gi[m]],
            stats[0][m], stats[1][m], stats[2][m], amb_lam[gi[m]], amb_beta[gi[m]],
        )
        if res is None:
            return None
        fix_xyz[k] = res.x[:3]
        fix_cov[k] = res.cov_position
        fix_ztd[k] = zhd + res.x[i_zwd]
        fix_clk[k] = res.x[i_clk] - xk[i_clk]
        ar_n[k] = res.n_fixed
        ar_ratio[k] = res.ratio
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

    for k in range(n_ep):
        t = obs.epochs[k]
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
            phase = sy.sig.phase[k, ok] - sy.phase_bias[ok]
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
        if good.sum() < cfg.min_sats:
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
            disp += tides.solid_earth_tide(xr, sun, moon, float(gtime.gmst(t, ut1)))
        if cfg.pole_tide and xp is not None:
            disp += tides.pole_tide(xr, t, xp, yp)
        if blq_amp is not None:
            disp += tides.ocean_loading(xr, t, blq_amp, blq_pha)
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
        if use.sum() < cfg.min_sats:
            continue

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
            sc = sy.scale[j] * np.sqrt(1.0 + 1.0 / np.maximum(np.sin(el[m]), 0.05) ** 2)
            code_sig[m] = cfg.code_sigma * cfg.code_factor.get(sy.system, 1.0) * sc
            phase_sig[m] = cfg.phase_sigma * cfg.phase_factor.get(sy.system, 1.0) * sc
        if cfg.windup:
            phw = phase_windup(arp, prot, ex, ey, windup_prev[g_idx])
            windup_prev[g_idx] = phw
        else:
            phw = np.zeros(len(sats))
        if gpt is not None:
            met = gpt.at(t, lat, lon, hgt)
            zhd = float(tropo.saastamoinen_zhd(met.pressure, lat, hgt))
            mh, mw = vmf1_mapping(el, met.ah, met.aw, t, lat, hgt)
            if not zwd_set:
                x[i_zwd] = askne_nordius_zwd(met.e, met.tm, met.la)
                zwd_set = True
        else:
            zhd, _ = tropo.zenith_delays(lat, hgt)
            doy = float(gtime.year_doy(t)[1]) + float(gtime.seconds_of_day(t)) / 86400.0
            mh, mw = tropo.niell_mapping(el, lat, hgt, doy)
        corr = corr + mh * zhd
        mg = tropo.gradient_mapping(el) if gradients else None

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

        idx = np.where(use)[0]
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

        if cfg.mode == "kinematic" and cfg.kinematic_noise is None:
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
        x_pred, p_pred = x.copy(), p.copy()
        use_code = np.ones(idx.size, dtype=bool)
        use_phase = np.ones(idx.size, dtype=bool)
        updated = False
        for attempt in range(cfg.max_rejections + 1):
            x, p = x_pred.copy(), p_pred.copy()
            n = idx.size
            rows_c = np.where(use_code)[0]
            rows_p = np.where(use_phase)[0]
            m_obs = rows_c.size + rows_p.size
            if rows_p.size < cfg.min_sats:
                break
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
            continue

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
            wl_arcs.add(used, mwc[idx[rows_p]], tk_ns)
        if smoothing:
            # states that matter from here on: the fixed ones and the
            # ambiguities of the satellites tracked recently
            recent = np.where(last_used >= tk_ns - gap_ns)[0]
            act = np.concatenate([fixed_idx, n_fixed + recent])
            carried = np.array([int(i) not in reset_now for i in act])
            ix = np.ix_(act, act)
            store.append((
                k, act, x[act].copy(), p[ix].copy(), x_pred[act].copy(), p_pred[ix].copy(), carried,
                wl_arcs.arc[recent].copy(),
            ))
            store_bytes += 16.0 * act.size * act.size
            if store_bytes > cfg.smoothing_memory_limit:
                smoothing = False
                store.clear()
                sol.info["smoothing_skipped"] = "memory limit exceeded"
        elif ar_on:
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
            qg = np.linalg.inv(hh.T @ hh)
            sol.pdop[k] = float(np.sqrt(np.trace(qg[:3, :3])))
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
        m = amb_group[gi] >= 0
        res = resolver.fix(
            x, p, ia[m], gi[m], arcs[m], amb_group[gi[m]], *wl_arcs.lookup(gi[m], arcs[m]),
            amb_lam[gi[m]], amb_beta[gi[m]],
        ) if m.sum() > cfg.ar.min_fixed else None
        if res is not None:
            fix_last = (res.x[:3].copy(), res.cov_position.copy())
            sol.info["final_ambiguities"] = {"fixed": res.n_fixed, "candidates": res.n_candidates, "ratio": res.ratio}
    smoothed = bool(smoothing and len(store) > 1)
    if smoothed:
        sol.info["forward_xyz"] = sol.xyz.copy()
        wl_arcs.close()
        names = grp_names
        for k, act, xs, ps, arcs in _rts_smooth(store):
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
                gi = act[n_fixed:] - n_fixed
                ia = np.arange(n_fixed, act.size)
                if cfg.mode != "static":
                    m = np.isfinite(res_phase[k, gi])        # tracked at this epoch
                    gi, ia, arcs = gi[m], ia[m], arcs[m]
                resolve(k, xs, ps, ia, gi, arcs, wl_arcs.lookup(gi, arcs), zhd_ep[k])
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
        sol.extra["ratio"] = ar_ratio
        n_valid = int(sol.valid.sum())
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": int(fixed.sum()),
            "fix_rate": float(fixed.sum() / n_valid) if n_valid else 0.0,
            "groups": group_names,
            "searches": resolver.n_searches,
        }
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
            sol.info["float_final_xyz"] = forward_final[0]
            sol.info["final_fixed"] = fix_last is not None
            if fix_last is not None:
                sol.final_xyz, sol.final_cov = fix_last
    return sol


def _rts_smooth(store):
    """Rauch-Tung-Striebel smoother over the stored filter states.

    Each entry of ``store`` holds, for one epoch, the indices of the states
    kept, the filtered state and covariance, the predicted state and
    covariance (after all re-initialisations), a mask of the states that
    were carried over from the previous epoch and the arc numbers of the
    ambiguities.  States that were re-initialised (receiver clock, kinematic
    position, new ambiguities) receive no information from their own past,
    only through their correlation with the carried ones.

    Yields ``(epoch index, state indices, state, covariance, arc numbers)``
    from the last epoch to the first.
    """
    k_next, act_next, xs, ps, xp_next, pp_next, carried_next, arcs = store[-1]
    yield k_next, act_next, xs, ps, arcs
    for n in range(len(store) - 2, -1, -1):
        k, act, xf, pf, xp, pp, carried, arcs = store[n]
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
            try:
                gain = np.linalg.solve(pb, pf[:, a].T).T
            except np.linalg.LinAlgError:
                gain = pf[:, a] @ np.linalg.pinv(pb)
            x_new = xf + gain @ (xs[b] - xp_next[b])
            p_new = pf + gain @ (ps[bb] - pb) @ gain.T
            p_new = 0.5 * (p_new + p_new.T)
        else:
            x_new, p_new = xf, pf
        yield k, act, x_new, p_new, arcs
        k_next, act_next, xs, ps, xp_next, pp_next, carried_next = k, act, x_new, p_new, xp, pp, carried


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
