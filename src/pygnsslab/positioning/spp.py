"""Single point positioning (code-only, epoch-wise least squares).

References
----------
* IS-GPS-200, https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf
* Øvstedal (2002), doi:10.1007/PL00012910
* Baarda (1968), doi:10.54419/t8w4sg (test for outliers)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import warnings

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Union

import numpy as np

from .. import extensions, gtime
from ..constants import C
from ..coords import azimuth_elevation, ecef_to_geodetic
from ..gnss import iono_free_coefficients
from ..io.rinex_nav import NavData
from ..io.rinex_obs import ObsData
from ..models import ionosphere as iono_model
from ..models import troposphere as tropo_model
from ..models.satellite import nominal_attitude, sagnac_rotate, satellite_pco_ecef
from ..orbits.sunmoon import sun_moon_ecef
from .observables import SystemSignals, select_signals
from .solution import PositionSolution
from .user_models import corrections, functions


@dataclass
class SPPConfig:
    """Options of the single point positioning engine."""

    #: constellations to use (letters); those without data or orbits are skipped
    systems: str = "GREC"
    #: elevation cut-off angle [deg]
    elevation_mask: float = 10.0
    #: ``"iono-free"`` (dual-frequency), ``"klobuchar"`` (single-frequency
    #: with the broadcast model), ``"ionex"`` (single-frequency with a
    #: global ionosphere map), ``"none"`` or ``"auto"`` (dual-frequency
    #: where two bands are available, otherwise Klobuchar).  Also an own
    #: model for single-frequency data: its name, or an object with ``delay``
    #: (:data:`pygnsslab.extensions.ionosphere`)
    ionosphere: Union[str, object] = "auto"
    #: ``"saastamoinen"``, ``"none"`` or a model with ``delay``, e.g. from
    #: :func:`pygnsslab.pipeline.troposphere_model`
    troposphere: Union[str, object] = "saastamoinen"
    #: a priori standard deviation of a zenith pseudorange [m]
    code_sigma: float = 0.5
    #: additional factor on the code standard deviation per constellation
    system_weight: Dict[str, float] = field(default_factory=lambda: {"R": 2.0, "C": 1.5})
    max_iterations: int = 12
    #: residuals larger than this many sigma are removed (one per iteration)
    outlier_sigma: float = 5.0
    #: absolute residual threshold [m] below which nothing is rejected
    outlier_floor: float = 8.0
    #: what is compared with the two limits.  ``"redundancy"``: the residual divided by its own standard deviation, and
    #: the error of the observation that it stands for; if a second satellite explains the misfit as well and the position
    #: without it is another one, none is removed, and ``extra["unresolved_outlier"]`` marks the epoch.  ``"residual"``: the residual and its ratio to the standard
    #: deviation of the observation, the test of the versions before 0.9.0; with few satellites it often removes a good one
    outlier_test: str = "redundancy"
    min_sats: int = 4
    #: epochs with a position dilution of precision above this are not solved
    max_pdop: float = 20.0
    #: band digits per constellation, overriding the automatic choice
    bands: Dict[str, Sequence[str]] = field(default_factory=dict)
    #: own corrections of the code: names or functions
    #: (:data:`pygnsslab.extensions.corrections`)
    corrections: Sequence[Union[str, Callable]] = ()


#: start of the warning that the broadcast model of the ionosphere has no coefficients
NO_COEFFICIENTS = "no coefficients of the Klobuchar model"

#: a satellite is the bad one if without it the sum of (residual / sigma)^2 is smaller by this than without any other,
_SEPARATION = 1.0
#: or if the position without it and without the others that explain as much is the same to this [m]
_AGREEMENT = 1.0

#: :attr:`SPPConfig.outlier_test` for the start positions of the other engines
START_TEST = "residual"

#: built-in values of :attr:`SPPConfig.ionosphere`
IONOSPHERE_OPTIONS = ("auto", "iono-free", "klobuchar", "ionex", "none")


def _lsq(h: np.ndarray, v: np.ndarray, w: np.ndarray):
    hw = h * w[:, None]
    n = hw.T @ h
    b = hw.T @ v
    try:
        q = np.linalg.inv(n)
    except np.linalg.LinAlgError:
        return None, None
    return q @ b, q


class _EpochData:
    __slots__ = ("sats", "p", "sys_idx", "f1", "bands", "combo", "sigma_scale", "freq_ref")


def _standardised(v: np.ndarray, sgm: np.ndarray, h: np.ndarray, q: np.ndarray):
    """Residuals divided by their own standard deviations, and the errors of the single observations that would explain them [m].

    With the redundancy number r = 1 - (H Q H' W)_ii a residual has the standard deviation sigma sqrt(r), and an
    error e of this observation alone leaves a residual r e.  An observation without redundancy cannot be tested (zeros)."""
    r = 1.0 - np.einsum("ij,jk,ik->i", h, q, h) / (sgm * sgm)
    tested = r > 1e-6
    r = np.where(tested, r, 1.0)
    return np.where(tested, np.abs(v) / (sgm * np.sqrt(r)), 0.0), np.where(tested, v / r, 0.0)


def _undecided(worst: int, norm: np.ndarray, error: np.ndarray, w: np.ndarray, h: np.ndarray, q: np.ndarray) -> bool:
    """Whether another satellite explains the misfit as well as ``worst`` and leads to another position.

    Without satellite i the sum of (residual / sigma)^2 is smaller by norm[i]^2, and the unknowns change by
    -Q h_i w_i error_i.  Of two satellites of a constellation with its own clock either may go: the position is the same."""
    rivals = np.flatnonzero(norm[worst] ** 2 - norm ** 2 < _SEPARATION)
    if rivals.size < 2:
        return False
    change = (h[rivals] * (w * error)[rivals, None]) @ q[:, :3]
    return bool(np.linalg.norm(change - change[rivals == worst], axis=1).max() > _AGREEMENT)


def _satellite_antennas(antex, sig: SystemSignals, epoch) -> np.ndarray:
    """Offsets of the antenna from the centre of mass [m], body-fixed, (n_sats, first and last band, 3); NaN if not known."""
    out = np.full((sig.n_sats, 2, 3), np.nan)
    for j, sat in enumerate(sig.sats):
        antenna = antex.satellite(str(sat), epoch)
        for i, band in enumerate((sig.bands[0], sig.bands[-1])):
            code = f"{sig.system}{int(band):02d}"
            if antenna is not None and antenna.resolve(code) is not None:
                out[j, i] = antenna.pco(code)
    return out


def spp(
    obs: ObsData,
    ephemeris,
    nav: Optional[NavData] = None,
    config: Optional[SPPConfig] = None,
    initial_position: Optional[np.ndarray] = None,
    ionex=None,
    bias=None,
    antex=None,
) -> PositionSolution:
    """Compute a code-based position for every epoch of an observation file.

    Parameters
    ----------
    obs : observation data
    ephemeris : orbit/clock provider (:class:`~pygnsslab.orbits.broadcast.BroadcastEphemeris`
        or :class:`~pygnsslab.orbits.precise.PreciseEphemeris`)
    nav : navigation data providing the Klobuchar coefficients and GLONASS
        channel numbers (optional)
    config : processing options
    initial_position : a priori ECEF position; defaults to the RINEX header value
    ionex : :class:`~pygnsslab.io.ionex.Ionex` maps, needed for
        ``ionosphere="ionex"``
    bias : :class:`~pygnsslab.io.bias.BiasData` with the satellite code biases
        that belong to precise clocks.  Without them a position from
        precise products is one to several metres worse.  Broadcast clocks
        do not need them, their group delays are applied
    antex : :class:`~pygnsslab.io.antex.Antex`, antenna calibrations.  Precise
        orbits belong to the centre of mass of the satellites; with this
        argument the offsets of their antennas are applied (satellites without
        a calibration are then not used).  Broadcast orbits belong to the
        antenna already: no effect
    """
    cfg = config or SPPConfig()
    own_iono = None
    if not (isinstance(cfg.ionosphere, str) and cfg.ionosphere in IONOSPHERE_OPTIONS):
        try:
            own_iono = extensions.ionosphere.resolve(cfg.ionosphere)
        except ValueError:
            known = ", ".join(IONOSPHERE_OPTIONS + tuple(extensions.ionosphere.names()))
            raise ValueError(f"unknown ionosphere option {cfg.ionosphere!r}; available: {known}") from None
    if isinstance(cfg.troposphere, str) and cfg.troposphere not in ("saastamoinen", "none"):
        raise ValueError(f"unknown troposphere option {cfg.troposphere!r}: 'saastamoinen', 'none' or a model")
    if cfg.outlier_test not in ("residual", "redundancy"):
        raise ValueError(f"unknown outlier test {cfg.outlier_test!r}: 'residual' or 'redundancy'")
    own_corrections = functions(extensions.corrections, cfg.corrections)
    if cfg.ionosphere == "ionex" and ionex is None:
        raise ValueError("ionosphere='ionex' needs the ionex argument")
    channels = dict(obs.header.glonass_slots)
    if nav is not None:
        for k, v in nav.glonass_channels().items():
            channels.setdefault(k, v)

    # ---- observables per constellation -----------------------------------
    signals: List[SystemSignals] = []
    modes: List[str] = []
    corrected: List[str] = []
    for system in cfg.systems:
        if system not in obs.systems:
            continue
        bands = cfg.bands.get(system)
        want_if = cfg.ionosphere in ("iono-free", "auto")
        sig = None
        if want_if:
            sig = select_signals(obs, system, bands, channels)
            if sig is not None and len(sig.bands) < 2:
                sig = None if cfg.ionosphere == "iono-free" else sig
        if sig is None and cfg.ionosphere != "iono-free":
            sig = select_signals(obs, system, bands[:1] if bands else None, channels)
            if sig is not None and len(sig.bands) > 1:
                # keep only the first band
                sig = SystemSignals(
                    sig.system, sig.sats, sig.bands[:1], sig.freq[:, :1], sig.code_names[:, :1],
                    sig.phase_names[:, :1], sig.code[:, :, :1], sig.phase[:, :, :1], sig.lli[:, :, :1],
                    sig.snr[:, :, :1],
                )
        if sig is None:
            continue
        has_orbit = np.array([ephemeris.has(str(s)) for s in sig.sats])
        if not has_orbit.any():
            continue
        if bias is not None and obs.n_epochs:
            osb = np.full((sig.n_sats, len(sig.bands)), np.nan)
            for j, sat in enumerate(sig.sats):
                for b in range(len(sig.bands)):
                    if sig.code_names[j, b]:
                        value = bias.code_osb(str(sat), str(sig.code_names[j, b]), obs.epochs[0], "lenient")
                        osb[j, b] = np.nan if value is None else value
            if np.isfinite(osb).any():
                sig.code = sig.code - osb[None]             # satellites without a bias are not used
                corrected.append(system)
        signals.append(sig)
        if len(sig.bands) >= 2 and cfg.ionosphere in ("iono-free", "auto"):
            modes.append("if")
        elif own_iono is not None:
            modes.append("model")
        elif cfg.ionosphere == "ionex":
            modes.append("ionex")
        elif cfg.ionosphere in ("klobuchar", "auto"):
            modes.append("klobuchar")
        else:
            modes.append("none")

    is_broadcast = getattr(ephemeris, "name", "") == "broadcast"
    use_unknown = False
    if is_broadcast and signals and obs.n_epochs:
        signals, modes, use_unknown = _with_known_delays(signals, modes, ephemeris, obs.epochs[obs.n_epochs // 2])
    sol = PositionSolution(obs.epochs, "spp")
    sol.info["systems"] = "".join(s.system for s in signals)
    if bias is not None:
        sol.info["code_biases"] = "".join(corrected)
    klob = nav.klobuchar("G") if nav is not None else None
    if "klobuchar" in modes and (klob is None or not np.any(klob)):
        which = ", ".join(f"{s.system} {s.bands[0]}" for s, m in zip(signals, modes) if m == "klobuchar")
        why = "nav is not given" if nav is None else "the navigation data have none" if klob is None else "all are zero in the navigation data"
        done = "is not corrected" if klob is None else "is corrected by a constant only"
        warnings.warn(f"{NO_COEFFICIENTS} ({why}): the ionosphere {done} for {which}, and the positions can be wrong by about ten metres, "
                      "mostly in height (use navigation data of another source, ionosphere='ionex' or two frequencies)", stacklevel=2)
        if klob is None:
            modes = ["none" if m == "klobuchar" else m for m in modes]
    sol.info["signals"] = {s.system: (s.bands, m) for s, m in zip(signals, modes)}
    for s in signals:
        sol.clock[s.system] = np.full(obs.n_epochs, np.nan)
    if not signals:
        return sol

    offsets = None
    if antex is not None and not is_broadcast and obs.n_epochs:
        offsets = [_satellite_antennas(antex, sig, obs.epochs[0]) for sig in signals]
        known = [bool(np.isfinite(o).any()) for o in offsets]
        offsets = [o if k else np.zeros_like(o) for o, k in zip(offsets, known)]
        sol.info["satellite_antennas"] = "".join(s.system for s, k in zip(signals, known) if k)

    x = np.zeros(3)
    if initial_position is not None and np.linalg.norm(initial_position) > 1e6:
        x = np.asarray(initial_position, dtype=float).copy()
    elif np.linalg.norm(obs.header.approx_position) > 1e6:
        x = obs.header.approx_position.astype(float).copy()

    unresolved = np.zeros(obs.n_epochs, dtype=bool)
    if cfg.outlier_test == "redundancy":
        sol.extra["unresolved_outlier"] = unresolved
    el_mask = np.radians(cfg.elevation_mask)
    for k in range(obs.n_epochs):
        t = obs.epochs[k]
        sats: List[str] = []
        p_list, sys_list, f_list, scale_list, gd_a, gd_b, band_list = [], [], [], [], [], [], []
        names: List[np.ndarray] = []
        offset_list: List[np.ndarray] = []
        for isys, (sig, mode) in enumerate(zip(signals, modes)):
            code = sig.code[k]
            if mode == "if":
                ok = np.isfinite(code[:, 0]) & np.isfinite(code[:, 1])
                if not ok.any():
                    continue
                f1, f2 = sig.freq[ok, 0], sig.freq[ok, 1]
                g = f1 * f1 - f2 * f2
                a, b = f1 * f1 / g, -f2 * f2 / g
                p = a * code[ok, 0] + b * code[ok, 1]
                scale = np.sqrt(a * a + b * b)
                gd_a.append(a)
                gd_b.append(b)
            else:
                ok = np.isfinite(code[:, 0])
                if not ok.any():
                    continue
                f1 = sig.freq[ok, 0]
                p = code[ok, 0]
                scale = np.ones(p.size)
                gd_a.append(np.ones(p.size))
                gd_b.append(np.zeros(p.size))
            sats.extend(sig.sats[ok].tolist())
            names.append(sig.code_names[ok][:, [0, -1]])
            if offsets is not None:
                offset_list.append(offsets[isys][ok])
            p_list.append(p)
            sys_list.append(np.full(p.size, isys))
            f_list.append(np.stack([sig.freq[ok, 0], sig.freq[ok, -1]], axis=1))
            scale_list.append(scale * cfg.system_weight.get(sig.system, 1.0))
            band_list.append(np.full(p.size, {"klobuchar": 1, "ionex": 2, "model": 3}.get(mode, 0)))
        if len(sats) < cfg.min_sats:
            continue
        p = np.concatenate(p_list)
        sys_idx = np.concatenate(sys_list)
        freqs = np.concatenate(f_list)
        scale = np.concatenate(scale_list)
        ca, cb = np.concatenate(gd_a), np.concatenate(gd_b)
        iono_mode = np.concatenate(band_list)

        # ---- satellite states at the emission time -------------------------
        _, clk0 = ephemeris.state(sats, t, -p / C)
        pos, clk = ephemeris.state(sats, t, -p / C - np.nan_to_num(clk0))
        if offsets is not None:
            o = np.concatenate(offset_list)
            body = nominal_attitude(pos, sun_moon_ecef(t)[0])
            pos = pos + satellite_pco_ecef(ca[:, None] * o[:, 0] + cb[:, None] * o[:, 1], *body)
        if is_broadcast:
            codes = np.concatenate(names)
            for j, factor in enumerate((ca, cb)):
                if np.any(factor != 0.0):
                    gd = ephemeris.group_delays(sats, t, freqs[:, j], codes[:, j])
                    if use_unknown:
                        gd = np.nan_to_num(gd)                               # otherwise the satellite is not used
                    clk = clk - np.where(factor != 0.0, factor * gd, 0.0)
        good = np.isfinite(pos[:, 0]) & np.isfinite(clk) & np.isfinite(p)
        if good.sum() < cfg.min_sats:
            continue

        # ---- iterative least squares --------------------------------------
        active = good.copy()
        nsys = len(signals)
        clock = np.zeros(nsys)
        xk = x.copy()
        solved = False
        q = None
        v = None
        for _ in range(8):  # outlier rejection passes
            converged = False
            for it in range(cfg.max_iterations):
                idx = np.where(active)[0]
                present = np.unique(sys_idx[idx])
                if idx.size < 3 + present.size:
                    break
                d = pos[idx] - xk
                tau = np.linalg.norm(d, axis=1) / C
                prot = sagnac_rotate(pos[idx], tau)
                d = prot - xk
                rho = np.linalg.norm(d, axis=1)
                e = d / rho[:, None]
                have_pos = np.linalg.norm(xk) > 6.0e6
                if have_pos:
                    az, el = azimuth_elevation(xk, prot)
                    lat, lon, hgt = ecef_to_geodetic(xk)
                    lat, lon, hgt = float(lat), float(lon), float(hgt)
                else:
                    az = np.zeros(idx.size)
                    el = np.full(idx.size, np.pi / 2)
                    lat = lon = hgt = 0.0
                if have_pos and it >= 1:
                    low = el < el_mask
                    if low.any() and (idx.size - low.sum()) >= 3 + present.size:
                        active[idx[low]] = False
                        continue
                trop = np.zeros(idx.size)
                ion = np.zeros(idx.size)
                if have_pos and -1000.0 < hgt < 20000.0:
                    if cfg.troposphere == "saastamoinen":
                        zhd, zwd = tropo_model.zenith_delays(lat, hgt)
                        trop = (zhd + zwd) * tropo_model.simple_mapping(el)
                    elif cfg.troposphere != "none":
                        trop = tropo_model.model_delay(cfg.troposphere, t, lat, lon, hgt, el, az).total
                    kl = iono_mode[idx] == 1
                    if kl.any() and klob is not None:
                        ion[kl] = iono_model.klobuchar(t, lat, lon, az[kl], el[kl], klob[0], klob[1], freqs[idx[kl], 0])
                    gm = iono_mode[idx] == 2
                    if gm.any():
                        ion[gm] = ionex.slant_delay(t, lat, lon, az[gm], el[gm], freqs[idx[gm], 0])
                    om = iono_mode[idx] == 3
                    if om.any():
                        ion[om] = own_iono.delay(t, lat, lon, az[om], el[om], freqs[idx[om], 0])
                model = rho + clock[sys_idx[idx]] - C * clk[idx] + trop + ion
                if own_corrections and have_pos:
                    cc = corrections(own_corrections, t, [sats[i] for i in idx], az, el, freqs[idx])[0]
                    model = model + ca[idx] * cc[:, 0] + cb[idx] * cc[:, 1]
                v = p[idx] - model
                sgm = cfg.code_sigma * scale[idx] / np.maximum(np.sin(el), 0.1)
                w = 1.0 / (sgm * sgm)
                h = np.zeros((idx.size, 3 + present.size))
                h[:, :3] = -e
                colmap = {s: j for j, s in enumerate(present)}
                h[np.arange(idx.size), 3 + np.array([colmap[s] for s in sys_idx[idx]])] = 1.0
                dx, q = _lsq(h, v, w)
                if dx is None:
                    break
                xk = xk + dx[:3]
                clock[present] += dx[3:]
                if np.linalg.norm(dx[:3]) < 1e-4:
                    converged = True
                    # residuals after the last update
                    v = v - h @ dx
                    break
            if not converged:
                break
            # ---- outlier test ----------------------------------------------
            idx = np.where(active)[0]
            dof = idx.size - (3 + present.size)
            if cfg.outlier_test == "residual":
                norm, error = np.abs(v) / sgm, v
            else:
                norm, error = _standardised(v, sgm, h, q)
            worst = int(np.argmax(norm))
            if dof > 0 and norm[worst] > cfg.outlier_sigma and abs(error[worst]) > cfg.outlier_floor:
                if cfg.outlier_test == "redundancy" and _undecided(worst, norm, error, w, h, q):
                    unresolved[k] = True
                else:
                    active[idx[worst]] = False
                    continue
            solved = True
            break
        if not solved or q is None:
            continue
        idx = np.where(active)[0]
        dof = idx.size - (3 + present.size)
        # PDOP from the unweighted geometry
        pdop = np.nan
        try:
            g = np.linalg.inv(h.T @ h)
            pdop = float(np.sqrt(np.trace(g[:3, :3])))
        except np.linalg.LinAlgError:
            pass
        if not np.isfinite(pdop) or pdop > cfg.max_pdop:
            continue
        x = xk
        sol.xyz[k] = xk
        sol.n_sat[k] = idx.size
        sol.pdop[k] = pdop
        sol.rms[k] = float(np.sqrt(np.mean(v * v)))
        s0 = float(np.sum(v * v / (sgm * sgm)) / dof) if dof > 0 else 1.0
        cov = q[:3, :3] * max(s0, 1.0)
        sol.cov[k] = cov
        sol.sigma[k] = np.sqrt(np.diag(cov))
        for j, s in enumerate(present):
            sol.clock[signals[s].system][k] = clock[s]
    return sol


def start_positions(obs: ObsData, ephemeris, systems: str) -> PositionSolution:
    """:func:`spp` for the other engines, which need an approximate position only.

    Some metres from the ionosphere do no harm there, so there is no warning about it.  With the simple test for outliers: precise
    clocks are used here without the code biases, and in some products the clocks of BeiDou-2 and BeiDou-3 differ by 80 m.
    Many satellites are wrong then, not one, and the simple test does less harm (studies/single_point)."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=NO_COEFFICIENTS)
        return spp(obs, ephemeris, config=SPPConfig(systems=systems, outlier_test=START_TEST))


def _with_known_delays(signals, modes, ephemeris, t):
    """Constellations whose group delays the navigation data contain.

    Those of GPS L5 and BeiDou B1C, B2a and B2b are in RINEX 4 files only.  A
    constellation without them is left out if there is another one; if not, it is
    used with delays of zero (last element of the result: true).
    """
    unknown = []
    for sig in signals:
        sats = [str(s) for s in sig.sats]
        delays = sum(ephemeris.group_delays(sats, t, sig.freq[:, b], sig.code_names[:, b]) for b in {0, len(sig.bands) - 1})
        # satellites with a valid message that send all signals
        now = np.isfinite(ephemeris.state(sats, t)[1]) & (sig.code_names != "").all(axis=1)
        unknown.append(bool(now.any()) and not np.isfinite(delays[now]).any())
    if not any(unknown):
        return signals, modes, False
    text = ", ".join(f"{s.system} {'/'.join(s.bands)}" for s, u in zip(signals, unknown) if u)
    what = f"the navigation file has no group delays for {text} (RINEX 4 files have them: Downloader.nav(date, version=4), --nav-version 4)"
    if all(unknown):
        warnings.warn(what + "; the positions can be wrong by 5 to 25 m", stacklevel=3)
        return signals, modes, True
    warnings.warn(what + "; not used", stacklevel=3)
    return [s for s, u in zip(signals, unknown) if not u], [m for m, u in zip(modes, unknown) if not u], False
