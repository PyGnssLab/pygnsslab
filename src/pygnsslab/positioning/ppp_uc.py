"""Uncombined multi-frequency Precise Point Positioning with ambiguity
resolution and an optional ionosphere constraint.

Unlike :mod:`.ppp`, which processes the ionosphere-free combination of two
frequencies, the code and phase observations of up to three frequencies
are used as they are.  The slant ionospheric delay of every satellite is a
state of the filter, which allows

* a third frequency (GPS L5, Galileo E5b, BeiDou B2a ...) whose
  extra-wide-lane combination is resolved almost at once,
* external information on the ionosphere: here the global ionosphere maps
  (IONEX) as pseudo-observations of the slant delays when they are set up.

Estimated parameters:

* receiver position (constant in static mode, re-initialised every epoch
  from the code or random walk in kinematic mode),
* receiver clock (white noise), inter-system biases (random walk; with
  BeiDou-2 an own one for BeiDou-2 by default, see :mod:`..models.beidou`),
* zenith wet delay (random walk),
* per constellation the receiver code bias of the third frequency and,
  with a ionosphere map, the receiver bias that the slant delays absorb
  (differential code bias), both constant,
* the slant ionospheric delay of each satellite on the first frequency
  (random walk),
* one ambiguity per satellite and frequency [m].

The satellite code and phase biases (observable-specific biases, OSB, of
an all-frequency product such as the Wuhan ``WUM0MGXRAP`` files) are
applied, so that between two satellites of the same constellation and
tracking mode the ambiguities are integers.  They are resolved epoch by
epoch on the original frequencies with LAMBDA and partial fixing
(:class:`.ambiguity.Resolver`); the fixed solution is derived from the
float state without feedback, as in the other engines.

Model of the observations of satellite ``s`` on frequency ``f``
(``mu_f = (f_1 / f_f)^2``)::

    P_f = rho + dt + isb + T + mu_f * I + ifb_f + e
    L_f = rho + dt + isb + T - mu_f * I + lambda_f * w + A_f + e

with the receiver clock ``dt`` defined by the first two frequencies (the
ionosphere-free code combination), ``ifb_f`` the receiver code bias of the
third frequency, ``w`` the phase wind-up [cycles] and ``A_f`` the
ambiguity including the receiver phase bias.

References
----------
* Schönemann et al. (2011), doi:10.2478/v10156-010-0023-2
* Odijk et al. (2016), doi:10.1007/s00190-015-0854-9
* Geng and Bock (2013), doi:10.1007/s00190-013-0619-2
* Geng et al. (2022a), doi:10.1186/s43020-022-00084-0
* Geng et al. (2022b), doi:10.1007/s00190-022-01602-3
* Montenbruck et al. (2012), doi:10.1007/s10291-011-0232-x
* Yunck (1993), doi:10.1029/GM073p0001
* Yunck (1996), doi:10.2514/5.9781600866395.0559.0592
* Shi et al. (2012), doi:10.1016/j.asr.2012.03.016

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Union

import numpy as np

from .. import extensions, gtime
from .._renamed import renamed_arguments
from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic, enu_to_ecef
from ..gnss import SYSTEMS
from ..io.antex import receiver_calibration, warn_uncalibrated
from ..io.rinex_obs import ObsData
from ..models import beidou
from ..models import tides
from ..models import troposphere as tropo
from ..models.ionosphere import SecondOrderIonosphere, pierce_point, slm_mapping
from ..models.satellite import nadir_angle, nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay
from ..orbits.broadcast import BroadcastEphemeris
from ..orbits.sunmoon import sun_moon_ecef
from ..preprocess.cycle_slip import (
    FullRate, SlipConfig, detect_arcs_single, detect_clock_jumps, detect_cycle_slips, effective_max_gap, is_auto,
    needs_levels, repair_clock_jumps, time_difference_slips,
)
from .ambiguity import ARConfig, Resolver
from ..io.bias import MATCHING_MODES
from .observables import SubstitutionLog, SystemSignals, bias_priority, select_signals
from .ppp import _beidou_wanted, _clock_groups, _code_position, _code_position_sigma, _detector_name, _phase_levels, _reset, _thin
from .solution import PositionSolution
from .spp import START_TEST, SPPConfig, spp
from .user_models import corrections, displacement, functions
from .weighting import code_minus_carrier, make_code_weights

#: TEC unit -> metres of delay on frequency f: K / f^2 with K = 40.3e16
_K_TECU = 40.308193e16

#: default frequency bands: first two define the clock; the third is optional
DEFAULT_BANDS = {"G": ("1", "2", "5"), "E": ("1", "5", "7"), "C": ("2", "6", "5"), "J": ("1", "2", "5")}


@dataclass
class UCPPPConfig:
    """Options of the uncombined PPP engine.

    :meth:`fast` returns the settings for an earlier first fix.
    """

    systems: str = "GE"
    mode: str = "kinematic"
    elevation_mask: float = 7.0
    interval: Optional[float] = None
    #: bands per constellation (two or three); default :data:`DEFAULT_BANDS`
    bands: Dict[str, Sequence[str]] = field(default_factory=dict)
    #: number of frequencies to use: 3, 2 or 1 (single-frequency receivers;
    #: see :meth:`single` for suitable settings)
    frequencies: int = 3
    exclude_satellites: Sequence[str] = ()
    #: BeiDou-2 options, as in :class:`.ppp.PPPConfig`: use BeiDou-2, with
    #: its own inter-system bias and the Wanninger and Beer correction of
    #: its code observations; leave out the GEO satellites
    beidou2: bool = False
    beidou2_isb: bool = True
    beidou2_code_correction: bool = True
    exclude_geo: bool = False

    # ---- stochastic model -------------------------------------------------
    code_sigma: float = 0.30
    phase_sigma: float = 0.003
    code_factor: Dict[str, float] = field(default_factory=lambda: {"C": 1.5})
    phase_factor: Dict[str, float] = field(default_factory=lambda: {"C": 1.5})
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
    position_sigma: float = 100.0
    kinematic_noise: Optional[float] = None
    clock_sigma: float = 100.0
    isb_sigma: float = 100.0
    isb_noise: float = 1e-3
    zwd_sigma: float = 0.30
    zwd_noise: float = 1e-4
    #: estimate horizontal troposphere gradients on top of the a priori ones
    #: as :class:`.ppp.PPPConfig` does in static mode, and their random walk [m/sqrt(s)]
    estimate_gradients: bool = False
    gradient_noise: float = 1e-5
    #: initial standard deviation of the gradients [m]: the accuracy of the a
    #: priori ones.  A larger value delays the first fix of short sessions
    gradient_sigma: float = 5e-4
    ambiguity_sigma: float = 60.0
    #: initial standard deviation of a slant delay without a map [m]
    iono_sigma: float = 30.0
    #: random walk of a slant delay [m/sqrt(s)].  Too small a value (4e-3 until
    #: 0.4.0) forces the change of the delays into height and troposphere
    iono_noise: float = 2e-2
    #: scale that noise with the mapping function of the ionosphere (the
    #: value above then refers to the zenith)
    iono_noise_mapping: bool = False
    #: L5 phase of the GPS Block IIF satellites, whose bias against the
    #: L1/L2 clocks varies by up to more than 10 cm within hours
    #: (inter-frequency clock bias, IFCB).  The Wuhan products contain it as a
    #: phase bias every 15 minutes, which is applied (at most 2 cm remain); for
    #: products with one value per day: ``"ignore"`` (default), ``"exclude"``
    #: (do not use these observations) or
    #: ``"estimate"`` (random walk of the L5 ambiguity, which is then not
    #: fixed)
    ifcb: str = "ignore"
    #: random walk of that bias [m/sqrt(s)]
    ifcb_noise: float = 3e-4
    #: initial standard deviation of the receiver code biases [m]
    rcv_bias_sigma: float = 30.0

    # ---- ionosphere constraint ----------------------------------------------
    #: standard deviation of the vertical TEC of the map [TECU]; the slant
    #: delays are constrained when they are set up (pseudo-observations)
    map_sigma_tecu: float = 3.0
    #: scale the standard deviation by the RMS map of the IONEX file when
    #: it has one (``map_sigma_tecu`` is then the lower limit)
    use_map_rms: bool = True
    #: also constrain the delays at every later epoch (with the same
    #: standard deviation); otherwise only when they are set up
    map_every_epoch: bool = False

    #: one frequency only: the slant delay follows the changes of the map; its
    #: difference to the map is a random process with the standard deviation
    #: of the map and this correlation time [s]
    map_correlation_time: float = 3600.0
    #: one frequency only: standard deviation of an offset of the vertical TEC
    #: of the map above the station [TECU], estimated as a random walk with
    #: ``map_offset_noise`` [TECU/sqrt(h)]; 0: no offset
    map_offset_sigma: float = 3.0
    map_offset_noise: float = 0.5

    # ---- models -----------------------------------------------------------
    solid_tides: bool = True
    pole_tide: bool = True
    #: ocean tide loading, applied if coefficients are given (``blq``)
    ocean_loading: bool = True
    windup: bool = True
    satellite_antenna: bool = True
    receiver_antenna: bool = True
    #: own corrections of the observations and own displacements of the
    #: station: names or functions (:data:`pygnsslab.extensions.corrections`,
    #: :data:`pygnsslab.extensions.displacements`)
    corrections: Sequence[Union[str, Callable]] = ()
    displacements: Sequence[Union[str, Callable]] = ()

    # ---- ambiguity resolution ---------------------------------------------
    ambiguity_resolution: bool = True
    ar: ARConfig = field(default_factory=lambda: ARConfig(min_arc_time=120.0))
    #: static mode: resolve the ambiguities of all satellites together at the
    #: end and give the fixed position as the final one (else the float state
    #: of the last epoch)
    fix_final: bool = False
    #: matching of the observed signals to the satellite biases, as
    #: :attr:`pygnsslab.positioning.ppp.PPPConfig.osb_matching`
    osb_matching: str = "lenient"

    # ---- quality control --------------------------------------------------
    repair_clock_jumps: bool = True
    slip: SlipConfig = field(default_factory=SlipConfig)
    outlier_sigma: float = 4.0
    phase_floor: float = 0.03
    code_floor: float = 3.0
    max_rejections: int = 8
    min_sats: int = 4

    @classmethod
    def fast(cls, **changes) -> "UCPPPConfig":
        """Settings for an earlier first fix, not the default:
        :meth:`.ambiguity.ARConfig.fast`, BeiDou-3 in addition to GPS and
        Galileo and a fixed final static position.  ``changes`` are applied
        to these settings."""
        settings = dict(systems="GEC", ar=ARConfig.fast(min_arc_time=120.0), fix_final=True)
        return cls(**{**settings, **changes})

    @classmethod
    def single(cls, **changes) -> "UCPPPConfig":
        """Settings for single-frequency receivers.

        The ionosphere is not observed directly but taken from the map
        (``ionex``) and corrected by the difference between code and phase.
        The wet delay cannot be separated from its errors and stays close to
        the troposphere model.  Ambiguities are not resolved."""
        settings = dict(frequencies=1, ambiguity_resolution=False, zwd_sigma=0.02, zwd_noise=5e-6)
        return cls(**{**settings, **changes})


def _n_bands(cfg: UCPPPConfig) -> int:
    """Bands to look for: one, or at least two."""
    return 1 if cfg.frequencies == 1 else max(2, cfg.frequencies)


def _block_iif(sats, antex, t) -> np.ndarray:
    """Which satellites are GPS Block IIF, from the satellite antenna file."""
    out = np.zeros(len(sats), dtype=bool)
    if antex is not None:
        for i, sat in enumerate(sats):
            if str(sat).startswith("G"):
                ant = antex.satellite(str(sat), t)
                out[i] = ant is not None and str(ant.type).upper().startswith("BLOCK IIF")
    return out


class _USys:
    def __init__(self, sig: SystemSignals, offset: int):
        self.sig = sig
        self.system = sig.system
        self.offset = offset
        self.nb = len(sig.bands)
        self.lam = C / sig.freq                                     # (n_sats, nb)
        self.mu = (sig.freq[:, :1] / sig.freq) ** 2                 # (n_sats, nb)
        if self.nb > 1:
            f1, f2 = sig.freq[:, 0], sig.freq[:, 1]
            g = f1 * f1 - f2 * f2
            self.a, self.b = f1 * f1 / g, -f2 * f2 / g
        else:
            self.a, self.b = np.ones(sig.n_sats), np.zeros(sig.n_sats)
        self.freq_codes = tuple(f"{sig.system}{int(b):02d}" for b in sig.bands)
        self.code_ok = np.zeros((sig.n_sats, self.nb), dtype=bool)
        self.phase_ok = np.zeros((sig.n_sats, self.nb), dtype=bool)
        self.code_bias = np.zeros((sig.n_sats, self.nb))
        self.phase_osb_name = np.full((sig.n_sats, self.nb), "", dtype="U3")   # code of the phase OSB used
        self.sat_pco = np.zeros((sig.n_sats, self.nb, 3))
        self.sat_ant: List[Optional[object]] = [None] * sig.n_sats
        self.rcv_pco_enu = np.zeros((self.nb, 3))
        self.slip = None
        self.usable = None                  # (n_ep, n_sats, nb)
        self.bds2 = np.zeros(sig.n_sats, dtype=bool)
        self.wb_orbit = np.full(sig.n_sats, "", dtype="<U1")


def _select(obs: ObsData, system: str, bands: Sequence[str], priority=None) -> Optional[SystemSignals]:
    """Signals of up to three bands; bands without data are dropped (the
    first two are required)."""
    use = [b for b in bands if select_signals(obs, system, (b,), require_phase=True) is not None]
    need = min(2, len(bands))
    if tuple(use[:need]) != tuple(bands[:need]):
        return None
    return select_signals(obs, system, tuple(use), require_phase=True, priority=priority)


@renamed_arguments(gpt="troposphere")
def ppp_uc(
    obs: ObsData,
    ephemeris,
    antex=None,
    bias=None,
    erp=None,
    config: Optional[UCPPPConfig] = None,
    initial_position: Optional[np.ndarray] = None,
    troposphere=None,
    attitude=None,
    ionex=None,
    blq=None,
    second_order=None,
) -> PositionSolution:
    """Uncombined PPP(-AR) of one receiver.

    Parameters are those of :func:`.ppp.ppp` (``blq``: ocean loading
    coefficients of the station, ``second_order``: TEC maps for the second-order
    effect of the ionosphere); ``ionex`` is a global
    ionosphere map (:class:`~pygnsslab.io.ionex.Ionex`) used to constrain
    the slant delays.  ``bias`` must hold observable-specific code and
    phase biases of all frequencies used; missing tracking modes are
    substituted as set by ``config.osb_matching`` (``info["bias_substitutions"]``).

    Returns a :class:`~pygnsslab.positioning.solution.PositionSolution`;
    with ambiguity resolution ``extra["fixed"]`` marks the fixed epochs and
    ``info["float_xyz"]`` holds the float solution.
    """
    cfg = config or UCPPPConfig()
    if cfg.mode not in ("static", "kinematic"):
        raise ValueError("mode must be 'static' or 'kinematic'")
    if cfg.osb_matching not in MATCHING_MODES:
        raise ValueError(f"osb_matching must be one of {MATCHING_MODES}")
    if cfg.ifcb not in ("ignore", "exclude", "estimate"):
        raise ValueError("ifcb must be 'ignore', 'exclude' or 'estimate'")
    every = obs
    if cfg.interval:
        obs = obs.select(interval=cfg.interval)
    n_ep = obs.n_epochs
    sol = PositionSolution(obs.epochs, "ppp-uc-" + cfg.mode)
    sol.info.update({"header": obs.header, "mode": cfg.mode, "systems": "", "ionosphere_map": ionex is not None,
                     "osb_matching": cfg.osb_matching})
    if n_ep == 0:
        return sol
    t_first = obs.epochs[0]

    # ---- observables --------------------------------------------------------
    systems: List[_USys] = []
    offset = 0
    for system in cfg.systems:
        bands = tuple(cfg.bands.get(system, DEFAULT_BANDS.get(system, ())))[: _n_bands(cfg)]
        if len(bands) < min(2, _n_bands(cfg)):
            warnings.warn(f"{SYSTEMS.get(system, system)} is not processed by the uncombined engine"
                          + (" (use the ionosphere-free one, ppp)" if system == "R" else ": no frequencies given (bands)"))
            continue
        sig = _select(obs, system, bands, bias_priority(bias, system, cfg.osb_matching))
        if sig is None:
            continue
        bds = [beidou.classify(str(s_), antex, t_first) if system == "C" else None for s_ in sig.sats]
        keep = np.array([
            ephemeris.has(str(s)) and str(s) not in cfg.exclude_satellites
            and _beidou_wanted(b, cfg.beidou2, cfg.exclude_geo)
            for s, b in zip(sig.sats, bds)
        ])
        if not keep.any():
            continue
        sig = SystemSignals(sig.system, sig.sats[keep], sig.bands, sig.freq[keep], sig.code_names[keep],
                            sig.phase_names[keep], sig.code[:, keep], sig.phase[:, keep], sig.lli[:, keep], sig.snr[:, keep])
        sy = _USys(sig, offset)
        if system == "C":
            for j, b in enumerate(b_ for b_, k_ in zip(bds, keep) if k_):
                sy.bds2[j] = b.generation == 2
                if sy.bds2[j] and cfg.beidou2_code_correction and b.orbit in ("I", "M"):
                    sy.wb_orbit[j] = b.orbit
        systems.append(sy)
        offset += sig.n_sats
    if not systems:
        warnings.warn("no constellation with usable observations and orbits: the solution is empty")
        return sol
    n_sat_total = offset
    if cfg.repair_clock_jumps:
        jumps = detect_clock_jumps(
            obs.epochs,
            np.concatenate([s.sig.code[:, :, 0] for s in systems], axis=1),
            np.concatenate([s.sig.phase[:, :, 0] for s in systems], axis=1),
        )
        if np.count_nonzero(jumps):
            for sy in systems:
                sy.sig.phase = repair_clock_jumps(sy.sig.phase, jumps)
    single = _n_bands(cfg) == 1
    # ---- a priori position ----------------------------------------------------
    if initial_position is not None and np.linalg.norm(initial_position) > 1e6:
        x0 = np.asarray(initial_position, dtype=float).copy()
    else:
        keep = np.zeros(n_ep, dtype=bool)
        keep[:: max(1, n_ep // 60)] = True
        scfg = SPPConfig(systems="".join(s.system for s in systems), outlier_test=START_TEST)
        if single:
            scfg.bands = {s.system: s.sig.bands for s in systems}
            scfg.ionosphere = "ionex" if ionex is not None else "none"
        s0 = spp(_thin(obs, keep), ephemeris, config=scfg, ionex=ionex)
        x0 = s0.mean_position()
        if not np.isfinite(x0).all():
            x0 = obs.header.approx_position.astype(float).copy()
    if np.linalg.norm(x0) < 1e6:
        raise ValueError("no a priori position available")

    # ---- cycle slips -----------------------------------------------------------
    full = None
    if cfg.slip.full_rate and every.n_epochs > n_ep:
        full = FullRate(every, [s.sig for s in systems], obs.epochs, cfg.repair_clock_jumps)
    levels = None
    if not single and needs_levels(cfg.slip) and not (is_auto(cfg.slip) and isinstance(ephemeris, BroadcastEphemeris)):
        levels = _phase_levels(obs.epochs, [s.sig for s in systems], full, ephemeris, x0, cfg, troposphere)
    sol.info["slip_detector"] = "single frequency" if single else _detector_name(cfg.slip, levels)

    def slips(i, sg, bands):
        if full is not None:
            return full.detect(i, bands, cfg.slip, levels)
        if len(bands) == 1:
            return detect_arcs_single(obs.epochs, sg.code[:, :, 0], sg.phase[:, :, 0], sg.lli[:, :, 0], cfg.slip)
        b = list(bands)
        known = {} if levels is None else {"level": levels.level(i, bands), "piece": levels.piece}
        return detect_cycle_slips(obs.epochs, sg.code[:, :, b], sg.phase[:, :, b], sg.lli[:, :, b], sg.freq[:, b], cfg.slip, **known)

    for i, sy in enumerate(systems):
        sg = sy.sig
        if single:
            sy.slip, use0 = slips(i, sg, (0,))
            sy.usable = use0[:, :, None]
            sy.slip3 = np.zeros_like(sy.slip)
            continue
        slip, use01 = slips(i, sg, (0, 1))
        sy.slip = slip
        sy.usable = np.zeros(sg.code.shape, dtype=bool)
        sy.usable[:, :, 0] = use01
        sy.usable[:, :, 1] = use01
        if sy.nb > 2:
            sl3, use3 = slips(i, sg, (0, 2))
            sy.slip3 = sl3
            sy.usable[:, :, 2] = use3 & use01
        else:
            sy.slip3 = np.zeros_like(slip)
    all_sats = np.concatenate([s.sig.sats for s in systems])
    sol.info["systems"] = "".join(s.system for s in systems)
    sol.info["troposphere"] = tropo.model_name(troposphere)
    sol.info["satellites"] = all_sats
    sol.info["signals"] = {s.system: sorted({tuple(str(v) for v in row) for row in s.sig.phase_names}) for s in systems}

    # ---- satellite biases ------------------------------------------------------
    subst = SubstitutionLog()
    for sy in systems:
        for j, sat in enumerate(sy.sig.sats):
            for b in range(sy.nb):
                cname = str(sy.sig.code_names[j, b])
                pname = str(sy.sig.phase_names[j, b])
                if bias is None:
                    sy.code_ok[j, b] = bool(cname)
                    continue
                cb, cused = bias.find_code_osb(str(sat), cname, t_first, cfg.osb_matching) if cname else (None, None)
                if cb is not None:
                    sy.code_bias[j, b] = cb
                    sy.code_ok[j, b] = True
                    subst.add(str(sat), cname, cused)
                pb, pused = bias.find_phase_osb(str(sat), pname, t_first, cfg.osb_matching) if pname else (None, None)
                if pb is not None:
                    sy.phase_ok[j, b] = True
                    sy.phase_osb_name[j, b] = pused
                    subst.add(str(sat), pname, pused)
    if bias is not None:
        sol.info["bias_substitutions"] = subst.summary()

    def phase_biases(sy: _USys, j: np.ndarray, t) -> np.ndarray:
        out = np.zeros((j.size, sy.nb))
        if bias is None:
            return out
        for ii, jj in enumerate(j):
            for b in range(sy.nb):
                if sy.phase_ok[jj, b]:
                    # the code resolved once at the start (exact or substitute)
                    v = bias.phase_osb(str(sy.sig.sats[jj]), str(sy.phase_osb_name[jj, b]), t)
                    out[ii, b] = v if v is not None else 0.0
        return out

    # ---- L5 of the GPS Block IIF satellites -----------------------------------
    iif = _block_iif(all_sats, antex, t_first) if cfg.ifcb != "ignore" else np.zeros(n_sat_total, dtype=bool)
    if cfg.ifcb == "exclude":
        for sy in systems:
            j = np.where(iif[sy.offset: sy.offset + sy.sig.n_sats])[0]
            if j.size and sy.nb > 2:
                sy.sig.phase[:, j, 2] = np.nan
                sy.phase_ok[j, 2] = False
    sol.info["ifcb"] = {"mode": cfg.ifcb, "satellites": [str(s) for s in all_sats[iif]]}

    # ---- antennas -------------------------------------------------------------
    rcv_ant = receiver_calibration(antex, obs.header) if (antex is not None and cfg.receiver_antenna) else None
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
                        for b in range(sy.nb):
                            sy.sat_pco[j, b] = ant.pco(sy.freq_codes[b])
            if rcv_ant is not None:
                for b in range(sy.nb):
                    neu = rcv_ant.pco(sy.freq_codes[b])
                    sy.rcv_pco_enu[b] = (neu[1], neu[0], neu[2])
    delta = obs.header.antenna_delta
    delta_enu = np.array([delta[1], delta[2], delta[0]])

    # ---- state vector ---------------------------------------------------------
    nsys = len(systems)
    # receiver clock groups: the constellations, BeiDou-2 separately if asked
    grp_names, sat_grp = _clock_groups(systems, cfg.beidou2 and cfg.beidou2_isb)
    ngrp = len(grp_names)
    sol.info["clock_groups"] = grp_names
    i_clk, i_isb = 3, 4
    i_zwd = 4 + (ngrp - 1)
    gradients = bool(cfg.estimate_gradients)
    i_grad = i_zwd + 1                        # north and east gradient
    i_ifb = i_grad + (2 if gradients else 0)                       # third-frequency code bias per constellation
    i_dcb = i_ifb + nsys                      # map datum per constellation
    i_ion = i_dcb + nsys                      # slant delay of satellite g
    i_amb = i_ion + n_sat_total               # ambiguity of satellite g, band b: i_amb + 3 g + b
    n_state = i_amb + 3 * n_sat_total
    x = np.zeros(n_state)
    p = np.zeros((n_state, n_state))
    x[:3] = x0
    p[0, 0] = p[1, 1] = p[2, 2] = cfg.position_sigma ** 2
    sol.info["a_priori_sigma"] = cfg.position_sigma
    sol.info["antenna"] = rcv_ant
    x[i_zwd] = 0.10
    loading = None
    if blq is not None and cfg.ocean_loading:
        loading = np.asarray(blq["amplitude"]), np.asarray(blq["phase"])
    sol.info["ocean_loading"] = loading is not None
    second = SecondOrderIonosphere(second_order, obs.epochs) if second_order is not None else None
    sol.info["second_order_ionosphere"] = second is not None
    p[i_zwd, i_zwd] = cfg.zwd_sigma ** 2
    if gradients:
        p[i_grad, i_grad] = p[i_grad + 1, i_grad + 1] = cfg.gradient_sigma ** 2
    zwd_set = False
    isb_init = np.zeros(ngrp, dtype=bool)
    ifb_init = np.zeros(nsys, dtype=bool)
    dcb_init = np.zeros(nsys, dtype=bool)
    isb_col = np.array([-1] + [i_isb + i for i in range(ngrp - 1)])
    ion_init = np.zeros(n_sat_total, dtype=bool)
    amb_init = np.zeros(3 * n_sat_total, dtype=bool)
    amb_t0 = np.zeros(3 * n_sat_total, dtype=np.int64)          # set-up time of the ambiguity [ns]
    amb_len = np.zeros(3 * n_sat_total, dtype=np.int64)         # its age when last used [ns]
    arc = np.zeros(3 * n_sat_total, dtype=np.int64)
    pending = np.ones(n_sat_total, dtype=bool)
    pending3 = np.ones(n_sat_total, dtype=bool)
    last_epoch_ns = np.full(n_sat_total, np.iinfo(np.int64).min // 2, dtype=np.int64)
    windup_prev = np.full(n_sat_total, np.nan)
    el_scale = extensions.elevation_weights.resolve(cfg.elevation_weighting)
    weights = make_code_weights(cfg.code_weighting, n_sat_total, 3, el_scale)
    own_corrections = functions(extensions.corrections, cfg.corrections)
    own_displacements = functions(extensions.displacements, cfg.displacements)
    for sy in systems:
        weights.set_signals(slice(sy.offset, sy.offset + sy.sig.n_sats), [f"{sy.system}{b}" for b in sy.sig.bands])
    ion_map = np.ones(n_sat_total)            # scale of the ionospheric process noise

    # ambiguity groups: constellation, band, phase signal
    amb_group = np.full(3 * n_sat_total, -1)
    amb_lam = np.zeros(3 * n_sat_total)
    group_names: List[str] = []
    for sy in systems:
        keys: Dict[tuple, int] = {}
        for j in range(sy.sig.n_sats):
            for b in range(sy.nb):
                if not sy.phase_ok[j, b]:
                    continue
                gname = grp_names[sat_grp[sy.offset + j]]
                key = (gname, b, str(sy.sig.phase_names[j, b]))
                if key not in keys:
                    keys[key] = len(group_names)
                    group_names.append(f"{gname}:{key[2]}")
                slot = 3 * (sy.offset + j) + b
                amb_group[slot] = keys[key]
                amb_lam[slot] = sy.lam[j, b]
    # ambiguities that absorb the variable bias are not integers
    ifcb_slots = 3 * np.where(iif)[0] + 2 if cfg.ifcb == "estimate" else np.zeros(0, dtype=int)
    amb_group[ifcb_slots] = -1
    ar_on = bool(cfg.ambiguity_resolution and not single and (amb_group >= 0).sum() > cfg.ar.min_fixed)
    resolver = Resolver(cfg.ar, static=cfg.mode == "static", ppp=True)
    fix_xyz = np.full((n_ep, 3), np.nan)
    fix_cov = np.full((n_ep, 3, 3), np.nan)
    ar_n = np.zeros(n_ep, dtype=np.int16)
    ar_held = np.zeros(n_ep, dtype=bool)
    ar_ratio = np.full(n_ep, np.nan)
    ar_misfit = np.full(n_ep, np.nan)
    ztd = np.full(n_ep, np.nan)
    grad = np.full((n_ep, 2), np.nan)
    res_phase = np.full((n_ep, n_sat_total), np.nan)
    res_code = np.full((n_ep, n_sat_total), np.nan)
    elev = np.full((n_ep, n_sat_total), np.nan)
    azim = np.full((n_ep, n_sat_total), np.nan)
    iono = np.full((n_ep, n_sat_total), np.nan)
    iono_sig = np.full((n_ep, n_sat_total), np.nan)
    n_reject = n_reset = n_slips = 0
    moving = cfg.mode == "kinematic"
    td_prev = np.full(n_sat_total, np.nan)            # one frequency: observed minus computed phase
    td_pos, td_dir = np.zeros((n_sat_total, 3)), np.zeros((n_sat_total, 3))       # computed there, direction
    td_var = np.zeros(n_sat_total)                    # running variance of its change between epochs
    ion_last_map = np.zeros(n_sat_total)
    tecu_last = np.zeros(n_sat_total)
    if single and ionex is not None:
        p[i_dcb, i_dcb] = cfg.map_offset_sigma ** 2
    slip_gap = effective_max_gap(obs.epochs, cfg.slip)
    el_mask = np.radians(cfg.elevation_mask)
    t_prev = None
    min_arc_ns = int(cfg.ar.min_arc_time * 1e9)
    ion_gap_ns = int(600e9)

    def map_delay(t, lat, lon, az, el, f1):
        """Slant delay of the map on the first frequency [m] and its sigma."""
        plat, plon = pierce_point(lat, lon, az, el, ionex.height, ionex.base_radius)
        v = ionex.vtec(t, plat, plon)
        mf = slm_mapping(el, ionex.height, ionex.base_radius)
        sig = np.full(np.shape(el), cfg.map_sigma_tecu)
        if cfg.use_map_rms and getattr(ionex, "rms", None) is not None:
            try:
                saved = ionex.tec
                ionex.tec = ionex.rms
                r = ionex.vtec(t, plat, plon)
                ionex.tec = saved
                sig = np.maximum(sig, np.asarray(r, dtype=float))
            except Exception:  # noqa: BLE001 - RMS maps of another grid
                ionex.tec = saved
        k = _K_TECU / f1 ** 2
        return k * v * mf, k * sig * mf

    white = cfg.mode == "kinematic" and cfg.kinematic_noise is None       # every epoch has a new position
    for k in range(n_ep):
        t = obs.epochs[k]
        tk_ns = int(t.astype("datetime64[ns]").astype(np.int64))
        g_l, sys_l = [], []
        for isys, sy in enumerate(systems):
            sl = sy.slip[k]
            if sl.any():
                pending[sy.offset + np.where(sl)[0]] = True
            sl3 = sy.slip3[k]
            if sl3.any():
                pending3[sy.offset + np.where(sl3)[0]] = True
            ok = np.where(sy.usable[k, :, 0] & sy.code_ok[:, :2].all(axis=1))[0]
            if ok.size:
                g_l.append(sy.offset + ok)
                sys_l.append(np.full(ok.size, isys))
        if not g_l:
            continue
        g_idx = np.concatenate(g_l)
        isys_a = np.concatenate(sys_l)
        loc = g_idx - np.array([systems[i].offset for i in isys_a])
        grp_a = sat_grp[g_idx]                         # receiver clock group
        n = g_idx.size
        sats = all_sats[g_idx].tolist()
        code = np.full((n, 3), np.nan)
        phase = np.full((n, 3), np.nan)
        lam = np.full((n, 3), np.nan)
        mu = np.full((n, 3), np.nan)
        freq3 = np.full((n, 3), np.nan)                # cubes of the frequencies
        f1 = np.empty(n)
        for isys, sy in enumerate(systems):
            m = isys_a == isys
            if not m.any():
                continue
            j = loc[m]
            nb = sy.nb
            c = sy.sig.code[k, j] - sy.code_bias[j]
            ph = sy.sig.phase[k, j] - phase_biases(sy, j, t)
            use_b = sy.usable[k, j] & sy.code_ok[j]
            c[~use_b] = np.nan
            ph[~(sy.usable[k, j])] = np.nan
            code[m, :nb] = c
            phase[m, :nb] = ph
            lam[m, :nb] = sy.lam[j]
            mu[m, :nb] = sy.mu[j]
            f1[m] = sy.sig.freq[j, 0]
            freq3[m, :nb] = sy.sig.freq[j, :nb] ** 3
        a_if = np.array([systems[i].a[l] for i, l in zip(isys_a, loc)])
        b_if = np.array([systems[i].b[l] for i, l in zip(isys_a, loc)])
        p_if = code[:, 0] if single else a_if * code[:, 0] + b_if * code[:, 1]

        _, clk0 = ephemeris.state(sats, t, -p_if / C)
        spos, sclk = ephemeris.state(sats, t, -p_if / C - np.nan_to_num(clk0))
        good = np.isfinite(spos[:, 0]) & np.isfinite(sclk)
        if good.sum() < cfg.min_sats:
            continue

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
        if loading is not None:
            disp += tides.ocean_loading(xr, t, *loading)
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
        if use.sum() < cfg.min_sats:
            continue

        if second is not None:
            s2 = second(t, arp, e)[:, None] / freq3
            code -= 2.0 * s2
            phase += s2

        if own_corrections:
            fq = np.full((n, 3), np.nan)
            for ii, (i, l) in enumerate(zip(isys_a, loc)):
                fq[ii, :systems[i].nb] = systems[i].sig.freq[l, :systems[i].nb]
            cc, cp = corrections(own_corrections, t, sats, az, el, fq)
            code -= cc
            phase -= cp

        # ---- corrections per band (common part + antenna) -------------------
        corr = shapiro_delay(arp, prot) - C * sclk
        ex, ey, ez = nominal_attitude(prot, sun)
        if attitude is not None:
            qx, qy, qz = attitude.axes(sats, t)
            mm = np.isfinite(qx[:, 0]) & np.isfinite(qz[:, 0])
            ex[mm], ey[mm], ez[mm] = qx[mm], qy[mm], qz[mm]
        e_enu = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
        zen = np.pi / 2.0 - el
        nad = nadir_angle(arp, prot)
        dant = np.zeros((n, 3))
        code_sig = np.empty((n, 3))
        phase_sig = np.empty(n)
        for isys, sy in enumerate(systems):
            m = isys_a == isys
            if not m.any():
                continue
            j = loc[m]
            for b in range(sy.nb):
                if cfg.satellite_antenna:
                    pco = sy.sat_pco[j, b]
                    dvec = pco[:, 0:1] * ex[m] + pco[:, 1:2] * ey[m] + pco[:, 2:3] * ez[m]
                    dant[m, b] += np.sum(e[m] * dvec, axis=1)
                    for ii, jj in zip(np.where(m)[0], j):
                        ant = sy.sat_ant[jj]
                        if ant is not None:
                            dant[ii, b] += float(ant.pcv(sy.freq_codes[b], nad[ii]))
                if rcv_ant is not None:
                    dant[m, b] -= e_enu[m] @ sy.rcv_pco_enu[b]
                    dant[m, b] += rcv_ant.pcv(sy.freq_codes[b], zen[m], az[m])
            wb = sy.wb_orbit[j] != ""
            if wb.any():
                # BeiDou-2 satellite-induced code variations (Wanninger and Beer)
                mi = np.where(m)[0][wb]
                for b in range(sy.nb):
                    code[mi, b] += [beidou.code_variation_correction(o, sy.sig.bands[b], v)
                                    for o, v in zip(sy.wb_orbit[j[wb]], el[mi])]
            gm = g_idx[m]
            weights.restart(gm[pending[gm]])
            snr = np.full((j.size, 3), np.nan)
            snr[:, :sy.nb] = sy.sig.snr[k, j]
            sc = weights.scale(gm, el[m], snr, code_minus_carrier(code[m], phase[m], mu[m]))
            code_sig[m] = cfg.code_sigma * cfg.code_factor.get(sy.system, 1.0) * sc
            phase_sig[m] = cfg.phase_sigma * cfg.phase_factor.get(sy.system, 1.0) * el_scale(el[m])
        if cfg.windup:
            phw = phase_windup(arp, prot, ex, ey, windup_prev[g_idx])
            windup_prev[g_idx] = phw
        else:
            phw = np.zeros(n)
        if single:
            # approximate slant delays: map, or the mean of a quiet day
            if ionex is not None:
                ion_now_map, ion_map_sig = map_delay(t, lat, lon, az, el, f1)
            else:
                ion_now_map = _K_TECU / f1 ** 2 * 10.0 * slm_mapping(el)
                ion_map_sig = ion_now_map.copy()
            # delay of one TECU above the station; an offset of the map is state i_dcb
            tecu = _K_TECU / f1 ** 2 * slm_mapping(el)
            p_if = code[:, 0] - ion_now_map
        else:
            p_if = a_if * code[:, 0] + b_if * code[:, 1]      # with the code corrections
        trop = tropo.model_delay(troposphere, t, lat, lon, hgt, el, az)
        zhd, mw = trop.zhd, trop.mw
        if not zwd_set and getattr(troposphere, "zwd_is_informative", False):
            x[i_zwd] = trop.zwd
            zwd_set = True
        corr = corr + trop.a_priori
        if gradients:
            mg = tropo.gradient_mapping(el)
            grad_n, grad_e = mg * np.cos(az), mg * np.sin(az)
            corr = corr + grad_n * x[i_grad] + grad_e * x[i_grad + 1]

        if single:
            # small cycle slips: change of the phases since the last epoch.  Estimated values must not
            # enter, because they jump when the filter learns: no zenith delay and gradients, and
            # the last epoch is referred to the position of this one
            now = phase[:, 0] - rho - corr - dant[:, 0] - lam[:, 0] * phw + ion_now_map
            if gradients:
                now = now + grad_n * x[i_grad] + grad_e * x[i_grad + 1]
            before = td_prev[g_idx] + np.einsum("ij,ij->i", td_dir[g_idx], xr - td_pos[g_idx])
            since = (tk_ns - last_epoch_ns[g_idx]) / 1e9
            both = use & ~pending[g_idx] & (since <= slip_gap) & np.isfinite(now) & np.isfinite(before)
            if both.sum() >= (5 if moving else 3):
                q = np.where(both)[0]
                limit = cfg.slip.single_threshold + cfg.slip.single_rate * float(since[q].max())
                gq = g_idx[q]
                jumped, misfit = time_difference_slips(now[q] - before[q], e[q],
                                                       np.maximum(limit, cfg.slip.single_sigma * np.sqrt(td_var[gq])), moving)
                pending[gq[jumped]] = True
                n_slips += int(jumped.sum())
                # the scatter also learns from the jumps, but slowly
                seen = np.where(jumped, np.minimum(np.abs(misfit), 2.0 * limit), misfit)
                td_var[gq] += 0.1 * (seen ** 2 - td_var[gq])
            td_prev[g_idx[use]], td_pos[g_idx[use]], td_dir[g_idx[use]] = now[use], xr, e[use]

        idx = np.where(use)[0]
        if white:
            # noise of the code that gives the position at the start of the epoch
            if cfg.code_weighting == "elevation":
                sig_if = code_sig[:, 0] * 3.0
            else:
                sig_if = np.hypot(a_if * code_sig[:, 0], b_if * code_sig[:, 1])
            if not _code_position_sigma(e, idx, grp_a, sig_if) <= cfg.position_sigma:
                continue

        # ---- time update ------------------------------------------------------
        if t_prev is not None:
            dtk = float((t - t_prev).astype(np.int64)) / 1e9
            p[i_zwd, i_zwd] += cfg.zwd_noise ** 2 * dtk
            if gradients:
                p[i_grad, i_grad] += cfg.gradient_noise ** 2 * dtk
                p[i_grad + 1, i_grad + 1] += cfg.gradient_noise ** 2 * dtk
            for i in range(ngrp - 1):
                p[i_isb + i, i_isb + i] += cfg.isb_noise ** 2 * dtk
            if single and ionex is not None:
                # the delay follows the map, its difference to the map fades
                for q in np.where(use & ion_init[g_idx])[0]:
                    g, col = g_idx[q], i_ion + g_idx[q]
                    phi = float(np.exp(-(tk_ns - last_epoch_ns[g]) / 1e9 / cfg.map_correlation_time))
                    couple = tecu[q] - phi * tecu_last[g]
                    x[col] = ion_now_map[q] + phi * (x[col] - ion_last_map[g]) + couple * x[i_dcb]
                    p[col, :] = phi * p[col, :] + couple * p[i_dcb, :]
                    p[:, col] = phi * p[:, col] + couple * p[:, i_dcb]
                    p[col, col] += (1.0 - phi ** 2) * ion_map_sig[q] ** 2
                p[i_dcb, i_dcb] += cfg.map_offset_noise ** 2 * dtk / 3600.0 if cfg.map_offset_sigma > 0.0 else 0.0
            else:
                ii = i_ion + np.where(ion_init)[0]
                p[ii, ii] += (cfg.iono_noise * ion_map[ion_init]) ** 2 * dtk
            ii = i_amb + ifcb_slots
            p[ii, ii] += cfg.ifcb_noise ** 2 * dtk
            if cfg.mode == "kinematic" and cfg.kinematic_noise is not None:
                for i in range(3):
                    p[i, i] += cfg.kinematic_noise ** 2 * dtk
        t_prev = t

        if cfg.iono_noise_mapping:
            ion_map[g_idx[idx]] = slm_mapping(el[idx])
        geo = rho + corr + mw * x[i_zwd]
        # ionosphere-free code: receiver clock, ISB, kinematic position
        pre_if = p_if - geo - (a_if * dant[:, 0] + b_if * dant[:, 1])
        present = np.unique(grp_a[idx])
        ref_sys = int(present[0])

        def code_median(i):
            return float(np.median(pre_if[idx][grp_a[idx] == i]))

        if white:
            xr = _code_position(xr, code_median(ref_sys), pre_if, e, idx, grp_a, sig_if)
            for i in range(3):
                _reset(x, p, i, xr[i], cfg.position_sigma ** 2)
            arp, prot, rho, e = geometry(xr)
            geo = rho + corr + mw * x[i_zwd]
            pre_if = p_if - geo - (a_if * dant[:, 0] + b_if * dant[:, 1])
        if ref_sys == 0:
            clk = code_median(0)
        else:
            c = isb_col[ref_sys]
            if not isb_init[ref_sys]:
                _reset(x, p, c, 0.0, cfg.isb_sigma ** 2)
                isb_init[ref_sys] = True
            clk = code_median(ref_sys) - x[c]
        _reset(x, p, i_clk, clk, cfg.clock_sigma ** 2)
        for ig in present:
            if ig != 0 and not isb_init[ig]:
                _reset(x, p, isb_col[ig], code_median(ig) - clk, cfg.isb_sigma ** 2)
                isb_init[ig] = True
        for isys in np.unique(isys_a[idx]):
            if not ifb_init[isys]:
                _reset(x, p, i_ifb + isys, 0.0, cfg.rcv_bias_sigma ** 2)
                ifb_init[isys] = True
            if ionex is not None and not single and not dcb_init[isys]:
                _reset(x, p, i_dcb + isys, 0.0, cfg.rcv_bias_sigma ** 2)
                dcb_init[isys] = True
        cols = isb_col[grp_a]
        clk_all = x[i_clk] + np.where(cols >= 0, x[np.maximum(cols, 0)], 0.0)

        # ---- slant delays: new ones from the code, constrained by the map -------
        new_ion = []
        for ii in idx:
            gi = g_idx[ii]
            if not ion_init[gi] or tk_ns - last_epoch_ns[gi] > ion_gap_ns:
                if single:
                    col = i_ion + gi
                    _reset(x, p, col, ion_now_map[ii] + tecu[ii] * x[i_dcb], 0.0)
                    p[col, :] = tecu[ii] * p[i_dcb, :]
                    p[:, col] = tecu[ii] * p[:, i_dcb]
                    p[col, col] = tecu[ii] ** 2 * p[i_dcb, i_dcb] + ion_map_sig[ii] ** 2
                    ion_init[gi] = True
                    continue
                gf = (code[ii, 1] - code[ii, 0]) / (mu[ii, 1] - 1.0)
                _reset(x, p, i_ion + gi, gf if np.isfinite(gf) else 0.0, cfg.iono_sigma ** 2)
                ion_init[gi] = True
                new_ion.append(ii)
        pseudo = []
        if single:
            ion_last_map[g_idx[idx]] = ion_now_map[idx]
            tecu_last[g_idx[idx]] = tecu[idx]
        elif ionex is not None and cfg.map_every_epoch:
            new_ion = list(idx)
        if ionex is not None and new_ion:
            ni = np.array(new_ion)
            val, sig = map_delay(t, lat, lon, az[ni], el[ni], f1[ni])
            for ii, v, s in zip(ni, val, sig):
                pseudo.append((ii, float(v), float(s)))

        # ---- ambiguities ------------------------------------------------------
        ion_now = x[i_ion + g_idx]
        for ii in idx:
            gi = g_idx[ii]
            for b in range(3):
                if not np.isfinite(phase[ii, b]):
                    continue
                slot = 3 * gi + b
                restart = (pending[gi] if b < 2 else (pending3[gi] or pending[gi])) or not amb_init[slot]
                if restart:
                    v = phase[ii, b] - geo[ii] - dant[ii, b] - clk_all[ii] + mu[ii, b] * ion_now[ii] - lam[ii, b] * phw[ii]
                    _reset(x, p, i_amb + slot, v, cfg.ambiguity_sigma ** 2)
                    amb_init[slot] = True
                    amb_t0[slot] = tk_ns
                    arc[slot] += 1
            pending[gi] = False
            pending3[gi] = False

        # ---- measurement update -----------------------------------------------
        x_pred, p_pred = x.copy(), p.copy()
        obs_rows = []          # (sat row ii, band, kind 0 code / 1 phase)
        for ii in idx:
            for b in range(3):
                if np.isfinite(code[ii, b]):
                    obs_rows.append((ii, b, 0))
                if np.isfinite(phase[ii, b]):
                    obs_rows.append((ii, b, 1))
        obs_rows = np.array(obs_rows, dtype=int).reshape(-1, 3)
        active = np.ones(len(obs_rows), dtype=bool)
        updated = False
        post = np.zeros(0)
        for attempt in range(cfg.max_rejections + 1):
            x, p = x_pred.copy(), p_pred.copy()
            rows = obs_rows[active]
            m_obs = rows.shape[0] + len(pseudo)
            if (rows[:, 2] == 1).sum() < cfg.min_sats:
                break
            h = np.zeros((m_obs, x.size))
            z = np.empty(m_obs)
            r = np.empty(m_obs)
            ii_, bb, kind = rows[:, 0], rows[:, 1], rows[:, 2]
            gi_ = g_idx[ii_]
            nr = rows.shape[0]
            ar_ = np.arange(nr)
            h[:nr, 0:3] = -e[ii_]
            h[:nr, i_clk] = 1.0
            cc = isb_col[grp_a[ii_]]
            hasc = cc >= 0
            h[ar_[hasc], cc[hasc]] = 1.0
            h[:nr, i_zwd] = mw[ii_]
            if gradients:
                h[:nr, i_grad], h[:nr, i_grad + 1] = grad_n[ii_], grad_e[ii_]
            sgn = np.where(kind == 0, 1.0, -1.0)
            h[ar_, i_ion + gi_] = sgn * mu[ii_, bb]
            third = (kind == 0) & (bb == 2)
            h[ar_[third], i_ifb + isys_a[ii_[third]]] = 1.0
            ph_rows = kind == 1
            h[ar_[ph_rows], i_amb + 3 * gi_[ph_rows] + bb[ph_rows]] = 1.0
            pred = (geo[ii_] + dant[ii_, bb] + x[i_clk] + np.where(hasc, x[np.maximum(cc, 0)], 0.0)
                    + sgn * mu[ii_, bb] * x[i_ion + gi_])
            pred = pred + np.where(third, x[i_ifb + isys_a[ii_]], 0.0)
            pred_ph = pred + lam[ii_, bb] * phw[ii_] + x[i_amb + 3 * gi_ + bb]
            obsv = np.where(kind == 0, code[ii_, bb], phase[ii_, bb])
            z[:nr] = obsv - np.where(kind == 0, pred, pred_ph)
            r[:nr] = np.where(kind == 0, code_sig[ii_, bb], phase_sig[ii_]) ** 2
            # pseudo-observations of the map: I - dcb = I_map
            for q, (ii, v, s) in enumerate(pseudo):
                row = nr + q
                gi = g_idx[ii]
                h[row, i_ion + gi] = 1.0
                h[row, i_dcb + isys_a[ii]] = -1.0
                z[row] = v - (x[i_ion + gi] - x[i_dcb + isys_a[ii]])
                r[row] = s * s
            ph_ = p @ h.T
            s_ = h @ ph_
            s_[np.diag_indices_from(s_)] += r
            try:
                gain = np.linalg.solve(s_, ph_.T).T
            except np.linalg.LinAlgError:
                break
            dx = gain @ z
            x = x + dx
            p = p - gain @ ph_.T
            p = 0.5 * (p + p.T)
            post = z - h @ dx
            updated = True
            norm = np.abs(post[:nr]) / np.sqrt(r[:nr])
            floor = np.where(kind == 0, cfg.code_floor, cfg.phase_floor)
            bad = (norm > cfg.outlier_sigma) & (np.abs(post[:nr]) > floor)
            if not bad.any() or attempt == cfg.max_rejections:
                break
            w = int(np.argmax(np.where(bad, norm, 0.0)))
            n_reject += 1
            act_idx = np.where(active)[0]
            ii, b, kd = obs_rows[act_idx[w]]
            if kd == 0:
                active[act_idx[w]] = False
            else:
                # undetected slip: restart this ambiguity
                slot = 3 * g_idx[ii] + b
                _reset(x_pred, p_pred, i_amb + slot, x_pred[i_amb + slot], cfg.ambiguity_sigma ** 2)
                amb_t0[slot] = tk_ns
                arc[slot] += 1
                n_reset += 1
        if not updated:
            x, p = x_pred, p_pred
            continue

        # ---- store -----------------------------------------------------------
        sol.xyz[k] = x[:3]
        sol.cov[k] = p[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p[:3, :3]), 0.0))
        used_rows = obs_rows[active]
        used = np.unique(g_idx[used_rows[used_rows[:, 2] == 1, 0]])
        sol.n_sat[k] = used.size
        pr = post[: used_rows.shape[0]]
        sel = (used_rows[:, 2] == 1) & (used_rows[:, 1] == 0)
        res_phase[k, g_idx[used_rows[sel, 0]]] = pr[sel]
        sel = (used_rows[:, 2] == 0) & (used_rows[:, 1] == 0)
        res_code[k, g_idx[used_rows[sel, 0]]] = pr[sel]
        sol.rms[k] = float(np.sqrt(np.mean(pr[used_rows[:, 2] == 1] ** 2))) if (used_rows[:, 2] == 1).any() else np.nan
        elev[k, g_idx[idx]] = el[idx]
        azim[k, g_idx[idx]] = az[idx]
        iono[k, used] = x[i_ion + used]
        iono_sig[k, used] = np.sqrt(np.maximum(p[i_ion + used, i_ion + used], 0.0))
        last_epoch_ns[g_idx[idx]] = tk_ns
        ztd[k] = zhd + x[i_zwd]
        if gradients:
            grad[k] = x[i_grad: i_grad + 2]
        try:
            hh = np.hstack([-e[idx], np.ones((idx.size, 1))])
            sol.pdop[k] = float(np.sqrt(np.trace(np.linalg.inv(hh.T @ hh)[:3, :3])))
        except np.linalg.LinAlgError:
            pass
        if ar_on:
            slots = np.array(sorted({3 * int(g_idx[i]) + int(b) for i, b, kd in used_rows if kd == 1}), dtype=int)
            amb_len[slots] = tk_ns - amb_t0[slots]
            slots = slots[(amb_group[slots] >= 0) & (tk_ns - amb_t0[slots] >= min_arc_ns)] if slots.size else slots
            if slots.size > cfg.ar.min_fixed:
                res = resolver.fix_direct(x, p, i_amb + slots, slots, arc[slots], amb_group[slots], amb_lam[slots])
                if res is not None:
                    fix_xyz[k] = res.x[:3]
                    fix_cov[k] = res.cov_position
                    iono[k, used] = res.x[i_ion + used]
                    iono_sig[k, used] = np.sqrt(np.maximum(np.diag(res.cov(i_ion + used)), 0.0))
                    ar_n[k] = res.n_fixed
                    ar_held[k] = resolver.held
                    ar_ratio[k] = res.ratio
                    ar_misfit[k] = res.misfit

    valid = sol.valid
    sol.extra["ztd"] = ztd
    sol.info["gradients"] = gradients
    if gradients:
        sol.extra["gradient_north"], sol.extra["gradient_east"] = grad.T
    sol.residuals = {
        "satellites": all_sats, "code": res_code, "phase": res_phase, "elevation": elev, "azimuth": azim,
        # slant delays on the first frequency [m], with the receiver bias of the constellation
        "ionosphere": iono, "ionosphere_sigma": iono_sig,
    }
    sol.info["rejected_observations"] = n_reject
    sol.info["ambiguity_resets"] = n_reset
    if single:
        sol.info["cycle_slips"] = n_slips
    sol.info["a_priori"] = x0
    sol.info["frequencies"] = {s.system: tuple(s.sig.bands) for s in systems}
    sol.info["code_signals"] = {s.system: sorted({tuple(str(v) for v in row) for row in s.sig.code_names}) for s in systems}
    sol.info["carrier_frequencies"] = {s.system: tuple(float(f) for f in s.sig.freq[0]) for s in systems}
    if ar_on:
        fixed = np.isfinite(fix_xyz[:, 0]) & valid
        sol.info["float_xyz"] = sol.xyz.copy()
        sol.info["float_sigma"] = sol.sigma.copy()
        sol.xyz[fixed] = fix_xyz[fixed]
        sol.cov[fixed] = fix_cov[fixed]
        sol.sigma[fixed] = np.sqrt(np.maximum(np.diagonal(fix_cov[fixed], axis1=1, axis2=2), 0.0))
        sol.extra["fixed"] = fixed
        sol.extra["n_fixed"] = ar_n
        sol.extra["held"] = ar_held & fixed
        sol.extra["ratio"] = ar_ratio
        sol.extra["misfit"] = ar_misfit
        n_valid = int(valid.sum())
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": int(fixed.sum()),
            "fix_rate": float(fixed.sum() / n_valid) if n_valid else 0.0,
            "groups": group_names,
            "searches": resolver.n_searches,
            "held_epochs": int((ar_held & fixed).sum()),
        }
    if cfg.mode == "static" and valid.any():
        sol.final_xyz, sol.final_cov = x[:3].copy(), p[:3, :3].copy()
        if ar_on:
            sol.info["final_fixed"] = False
        if ar_on and cfg.fix_final:
            # the ambiguities of all satellites, also of those that have set,
            # are still in the state vector and are resolved together
            sol.info["float_final_xyz"] = sol.final_xyz
            slots = np.where(amb_init & (amb_group >= 0) & (amb_len >= min_arc_ns))[0]
            resolver.reset()
            res = resolver.fix_direct(
                x, p, i_amb + slots, slots, arc[slots], amb_group[slots], amb_lam[slots],
            ) if slots.size > cfg.ar.min_fixed else None
            last = np.where(valid)[0][-1]
            if res is not None:
                sol.final_xyz, sol.final_cov = res.x[:3].copy(), res.cov_position.copy()
                sol.info["final_ambiguities"] = {"fixed": res.n_fixed, "candidates": res.n_candidates, "ratio": res.ratio}
            elif fixed[last]:
                sol.final_xyz, sol.final_cov = fix_xyz[last].copy(), fix_cov[last].copy()
            sol.info["final_fixed"] = bool(res is not None or fixed[last])
    return sol
