"""Precise Point Positioning (float ambiguities, ionosphere-free combination).

Undifferenced dual-frequency code and phase observations are processed
epoch by epoch in an extended Kalman filter.  Estimated parameters:

* receiver position (constant in static mode, re-initialised every epoch
  or random walk in kinematic mode),
* receiver clock (white noise) and one inter-system bias per additional
  constellation (random walk),
* zenith wet delay (random walk) and optionally horizontal gradients,
* one float ambiguity per satellite arc.

Modelled effects: precise orbits and clocks, satellite and receiver antenna
phase centre offsets and variations, phase wind-up, relativistic clock and
Shapiro corrections, Sagnac effect, hydrostatic troposphere, solid Earth
tides, pole tide, ocean tide loading and satellite code biases.

The troposphere is modelled with the GPT2w empirical model and the Vienna
Mapping Function 1 when a GPT2w grid is supplied, otherwise with a standard
atmosphere and the Niell mapping functions.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic, enu_to_ecef
from ..io.antex import Antex
from ..io.bias import BiasData
from ..io.erp import ERP
from ..io.rinex_obs import ObsData
from ..models import tides
from ..models import troposphere as tropo
from ..models.gpt import GPT2w, askne_nordius_zwd, vmf1_mapping
from ..models.satellite import (
    in_eclipse, nadir_angle, nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay,
)
from ..orbits.sunmoon import sun_moon_ecef
from ..preprocess.cycle_slip import SlipConfig, detect_clock_jumps, detect_cycle_slips, repair_clock_jumps
from .observables import SystemSignals, select_signals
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
        self.code_bias = np.zeros(sig.code.shape[1:])     # (n_sats, 2) [m]
        self.sat_pco = np.zeros((sig.n_sats, 3))          # IF body-frame PCO
        self.sat_ant: List[Optional[object]] = [None] * sig.n_sats
        self.rcv_pco_enu = np.zeros((sig.n_sats, 3))      # IF receiver PCO (E, N, U)
        self.freq_codes = tuple(f"{sig.system}{int(b):02d}" for b in sig.bands)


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
) -> PositionSolution:
    """Precise Point Positioning of one receiver.

    Parameters
    ----------
    obs : observation data (dual-frequency code and phase)
    ephemeris : :class:`~pygnsslab.orbits.precise.PreciseEphemeris`
    antex : antenna calibrations (satellites and receiver); strongly
        recommended, without it the solution is biased by decimetres
    bias : satellite code biases (SINEX-BIAS OSB or DSB)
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
    sol.info["troposphere"] = "GPT2w + VMF1" if gpt is not None else "standard atmosphere + Niell"
    if n_ep == 0:
        return sol
    t_first = obs.epochs[0]

    # ---- observables --------------------------------------------------------
    systems: List[_Sys] = []
    offset = 0
    for system in cfg.systems:
        sig = select_signals(obs, system, cfg.bands.get(system), require_phase=True)
        if sig is None or len(sig.bands) < 2:
            continue
        keep = np.array([ephemeris.has(str(s)) for s in sig.sats])
        if not keep.any():
            continue
        if not keep.all():
            sig = SystemSignals(
                sig.system, sig.sats[keep], sig.bands, sig.freq[keep], sig.code_names[keep],
                sig.phase_names[keep], sig.code[:, keep], sig.phase[:, keep], sig.lli[:, keep], sig.snr[:, keep],
            )
        systems.append(_Sys(sig, offset))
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

    # ---- satellite code biases ---------------------------------------------
    if bias is not None:
        for sy in systems:
            ref = _REFERENCE_CODES.get(sy.system, {})
            for j, sat in enumerate(sy.sig.sats):
                for ib, band in enumerate(sy.sig.bands):
                    name = str(sy.sig.code_names[j, ib])
                    if not name:
                        continue
                    osb = bias.code_osb(str(sat), name, t_first)
                    if osb is not None:
                        sy.code_bias[j, ib] = osb
                        continue
                    target = ref.get(band)
                    if target and target != name:
                        d = bias.code_dsb(str(sat), name, target, t_first)
                        if d is not None:
                            sy.code_bias[j, ib] = d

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
                        sy.sat_pco[j] = sy.a[j] * ant.pco(sy.freq_codes[0]) + sy.b[j] * ant.pco(sy.freq_codes[1])
                if rcv_ant is not None:
                    p1, p2 = rcv_ant.pco(sy.freq_codes[0]), rcv_ant.pco(sy.freq_codes[1])
                    neu = sy.a[j] * p1 + sy.b[j] * p2
                    sy.rcv_pco_enu[j] = (neu[1], neu[0], neu[2])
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
    nsys = len(systems)
    i_clk = 3
    i_isb = 4                       # nsys - 1 inter-system biases
    i_zwd = 4 + (nsys - 1)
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
    isb_init = np.zeros(nsys, dtype=bool)
    isb_col = np.array([-1] + [i_isb + i for i in range(nsys - 1)])
    amb_init = np.zeros(n_sat_total, dtype=bool)
    pending = np.ones(n_sat_total, dtype=bool)      # ambiguity must be (re)initialised
    windup_prev = np.full(n_sat_total, np.nan)

    # ---- bookkeeping for the smoother --------------------------------------
    smoothing = cfg.smoothing if cfg.smoothing is not None else cfg.mode == "kinematic"
    reset_now: set = set()                       # states re-initialised since the last stored epoch
    last_used = np.full(n_sat_total, np.iinfo(np.int64).min, dtype=np.int64)
    gap_ns = int(cfg.slip.max_gap * 1e9)
    fixed_idx = np.arange(n_fixed)
    store: List[tuple] = []
    store_bytes = 0.0
    zhd_ep = np.full(n_ep, np.nan)

    def reset(i: int, value: float, var: float) -> None:
        _reset(x, p, i, value, var)
        reset_now.add(int(i))

    res_code = np.full((n_ep, n_sat_total), np.nan)
    res_phase = np.full((n_ep, n_sat_total), np.nan)
    elev = np.full((n_ep, n_sat_total), np.nan)
    azim = np.full((n_ep, n_sat_total), np.nan)
    ztd = np.full(n_ep, np.nan)
    sol.clock = {s.system: np.full(n_ep, np.nan) for s in systems}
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
        g_idx, p_if, l_if, isys_l = [], [], [], []
        for isys, sy in enumerate(systems):
            # remember slips also for epochs where the satellite is not usable
            sl = sy.slip[k]
            if sl.any():
                pending[sy.offset + np.where(sl)[0]] = True
            ok = np.where(sy.usable[k])[0]
            if ok.size == 0:
                continue
            code = sy.sig.code[k, ok] - sy.code_bias[ok]
            phase = sy.sig.phase[k, ok]
            p_if.append(sy.a[ok] * code[:, 0] + sy.b[ok] * code[:, 1])
            l_if.append(sy.a[ok] * phase[:, 0] + sy.b[ok] * phase[:, 1])
            g_idx.append(sy.offset + ok)
            isys_l.append(np.full(ok.size, isys))
        if not g_idx:
            continue
        g_idx = np.concatenate(g_idx)
        p_if = np.concatenate(p_if)
        l_if = np.concatenate(l_if)
        isys_a = np.concatenate(isys_l)
        sats = all_sats[g_idx].tolist()
        loc = g_idx - np.array([systems[i].offset for i in isys_a])   # index within the system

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
            if cfg.satellite_antenna:
                pco = sy.sat_pco[j]
                dvec = pco[:, 0:1] * ex[m] + pco[:, 1:2] * ey[m] + pco[:, 2:3] * ez[m]
                corr[m] += np.sum(e[m] * dvec, axis=1)
                pcv = np.zeros(j.size)
                for ii, jj in enumerate(j):
                    ant = sy.sat_ant[jj]
                    if ant is not None:
                        n_ang = nad[m][ii]
                        pcv[ii] = sy.a[jj] * ant.pcv(sy.freq_codes[0], n_ang) + sy.b[jj] * ant.pcv(sy.freq_codes[1], n_ang)
                corr[m] += pcv
            if rcv_ant is not None:
                corr[m] -= np.sum(e_enu[m] * sy.rcv_pco_enu[j], axis=1)
                v1 = rcv_ant.pcv(sy.freq_codes[0], zen[m], az[m])
                v2 = rcv_ant.pcv(sy.freq_codes[1], zen[m], az[m])
                corr[m] += sy.a[j] * v1 + sy.b[j] * v2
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
            for i in range(nsys - 1):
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
        present = np.unique(isys_a[idx])
        ref_sys = int(present[0])

        def code_median(i):
            return float(np.median(pre_code[idx][isys_a[idx] == i]))

        if cfg.mode == "kinematic" and cfg.kinematic_noise is None:
            # position from a code-only least squares around the previous value
            xr = _code_position(xr, code_median(ref_sys), pre_code, e, idx, isys_a, code_sig)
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
        cols_all = isb_col[isys_a]
        clk_all = x[i_clk] + np.where(cols_all >= 0, x[np.maximum(cols_all, 0)], 0.0)

        # ambiguity (re)initialisation
        pre_phase = l_if - base - lam_w * phw - clk_all
        for ii in idx:
            gi = g_idx[ii]
            if pending[gi] or not amb_init[gi]:
                reset(n_fixed + gi, pre_phase[ii], cfg.ambiguity_sigma ** 2)
                pending[gi] = False
                amb_init[gi] = True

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
            h = np.zeros((m_obs, n_state))
            z = np.empty(m_obs)
            r = np.empty(m_obs)
            sel = np.concatenate([idx[rows_c], idx[rows_p]])
            h[:, 0:3] = -e[sel]
            h[:, i_clk] = 1.0
            cols = isb_col[isys_a[sel]]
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
                _reset(x_pred, p_pred, n_fixed + gi, pre_phase[ii], cfg.ambiguity_sigma ** 2)
                reset_now.add(int(n_fixed + gi))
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
        if smoothing:
            # states that matter from here on: the fixed ones and the
            # ambiguities of the satellites tracked recently
            tk_ns = int(t.astype("datetime64[ns]").astype(np.int64))
            last_used[g_idx[idx[rows_p]]] = tk_ns
            act = np.concatenate([fixed_idx, n_fixed + np.where(last_used >= tk_ns - gap_ns)[0]])
            carried = np.array([int(i) not in reset_now for i in act])
            ix = np.ix_(act, act)
            store.append((k, act, x[act].copy(), p[ix].copy(), x_pred[act].copy(), p_pred[ix].copy(), carried))
            store_bytes += 16.0 * act.size * act.size
            if store_bytes > cfg.smoothing_memory_limit:
                smoothing = False
                store.clear()
                sol.info["smoothing_skipped"] = "memory limit exceeded"
        reset_now.clear()
        for isys, sy in enumerate(systems):
            if (isys_a[idx] == isys).any():
                c = isb_col[isys]
                sol.clock[sy.system][k] = x[i_clk] + (x[c] if c >= 0 else 0.0)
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
    if smoothing and len(store) > 1:
        sol.info["forward_xyz"] = sol.xyz.copy()
        _rts_smooth(store, sol, ztd, zhd_ep, i_clk, isb_col, i_zwd, [s_.system for s_ in systems])
    sol.info["smoothed"] = bool(smoothing and len(store) > 1)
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
    return sol


def _rts_smooth(store, sol, ztd, zhd_ep, i_clk, isb_col, i_zwd, system_names) -> None:
    """Rauch-Tung-Striebel smoother over the stored filter states.

    Each entry of ``store`` holds, for one epoch, the indices of the states
    kept, the filtered state and covariance, the predicted state and
    covariance (after all re-initialisations) and a mask of the states that
    were carried over from the previous epoch.  States that were
    re-initialised (receiver clock, kinematic position, new ambiguities)
    receive no information from their own past, only through their
    correlation with the carried ones.
    """
    k_next, act_next, xs, ps, xp_next, pp_next, carried_next = store[-1]
    for n in range(len(store) - 2, -1, -1):
        k, act, xf, pf, xp, pp, carried = store[n]
        # states present at both epochs and carried over into the later one
        pos_next = {int(i): j for j, i in enumerate(act_next)}
        a, b = [], []
        for j, i in enumerate(act):
            jn = pos_next.get(int(i))
            if jn is not None and carried_next[jn]:
                a.append(j)
                b.append(jn)
        if a:
            try:
                inv = np.linalg.inv(pp_next)
            except np.linalg.LinAlgError:
                inv = np.linalg.pinv(pp_next)
            gain = pf[:, a] @ inv[b, :]
            x_new = xf + gain @ (xs - xp_next)
            p_new = pf + gain @ (ps - pp_next) @ gain.T
            p_new = 0.5 * (p_new + p_new.T)
        else:
            x_new, p_new = xf, pf
        sol.xyz[k] = x_new[:3]
        sol.cov[k] = p_new[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p_new[:3, :3]), 0.0))
        ztd[k] = zhd_ep[k] + x_new[i_zwd]
        for isys, name in enumerate(system_names):
            if np.isfinite(sol.clock[name][k]):
                c = isb_col[isys]
                sol.clock[name][k] = x_new[i_clk] + (x_new[c] if c >= 0 else 0.0)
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
