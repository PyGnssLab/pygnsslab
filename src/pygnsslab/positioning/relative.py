"""Relative (baseline) positioning of a rover with respect to a base station.

The code and phase observations of the two receivers are differenced for
each satellite and frequency.  Satellite clocks and biases cancel, orbit
errors and the atmosphere nearly do for short baselines, so broadcast
orbits are sufficient.  The between-receiver differences are processed in a
Kalman filter with the states

* rover position (constant in static mode, re-initialised every epoch or
  random walk in kinematic mode),
* one receiver clock difference per constellation and frequency (white
  noise),
* optionally a relative zenith wet delay (random walk),
* optionally one between-receiver ionospheric delay per satellite (random
  walk), constrained in proportion to the baseline length,
* one ambiguity per satellite and frequency [m].

Differences of these ambiguities between satellites (the double
differences) are integer multiples of the wavelength.  They are resolved
at every epoch (:mod:`.ambiguity`), and the fixed solution is derived from
the float state without feedback into the filter.  With dual-frequency
data the ambiguities of a short baseline can usually be fixed from the
first epoch on.

The original frequencies are used.  On very short baselines the
ionosphere cancels; otherwise its difference between the receivers is
estimated per satellite as a first-order Gauss-Markov process whose
variance follows the current baseline length (ionosphere-weighted model),
so the solution changes gradually from the short-baseline case to an
ionosphere-free one - also within one kinematic session in which the rover
approaches or leaves the base - and the ambiguities need the longer to be
fixed the longer the baseline is.
With one frequency (:meth:`RelativeConfig.single`) the ionosphere cannot be
separated from the distance: its difference between the stations can be taken
from maps, and what remains is described by the same process.  Cycle slips are
then found from the change of the phase differences between two epochs over all
satellites.

Further models: troposphere (GPT2w/VMF1 or standard atmosphere/Niell) at
both ends, receiver antenna offsets and variations, solid Earth tides.

References
----------
* Teunissen (1995), doi:10.1007/BF00863419
* Schaffrin and Bock (1988), doi:10.1007/BF02519222
* Odijk and Teunissen (2008), doi:10.1007/s00190-007-0197-2
* Odolinski and Teunissen (2017), doi:10.1007/s10291-017-0613-x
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
from ..gnss import DEFAULT_BAND_PAIRS
from ..io.antex import receiver_calibration
from ..io.rinex_obs import ObsData
from ..models import tides
from ..models import troposphere as tropo
from ..models.satellite import sagnac_rotate
from ..orbits.sunmoon import sun_moon_ecef
from ..preprocess.cycle_slip import (
    FullRate, SlipConfig, detect_arcs_single, detect_clock_jumps, detect_cycle_slips, effective_max_gap, repair_clock_jumps,
    time_difference_slips,
)
from . import attitude, base_epochs
from . import glonass as glo
from .ambiguity import ARConfig, Resolver
from .motion import MotionConfig, SmoothMotion
from .observables import SystemSignals, select_signals
from .ppp import _append_copy, _code_position_sigma, _reset, _rts_smooth, _thin
from .solution import PositionSolution
from .user_models import corrections, displacement, functions
from .spp import start_positions


@renamed_fields(troposphere="correct_troposphere")
@dataclass
class RelativeConfig:
    """Options of the baseline engine."""

    #: constellations to process (letters)
    systems: str = "G"
    #: motion of the rover: ``"static"`` or ``"kinematic"``
    mode: str = "static"
    #: the base moves too (kinematic mode only), e.g. two antennas on one vehicle:
    #: its position is computed at every epoch from its own code observations, or
    #: given as ``base_position`` of :func:`relative`.  The result is the vector
    #: between the antennas with its heading and pitch
    moving_base: bool = False
    #: known distance between the antennas [m] and its standard deviation (measuring tape,
    #: antenna phase centres, bending): the integers must agree with it, and with
    #: few satellites it helps to find them (moving base only)
    baseline_length: Optional[float] = None
    baseline_length_sigma: float = 0.01
    #: elevation cut-off angle [deg]
    elevation_mask: float = 10.0
    #: process only epochs whose seconds of day are a multiple of this [s]
    interval: Optional[float] = None
    #: move the epochs of both receivers to full seconds (or multiples of the
    #: sampling interval) if they are up to 50 ms off, see
    #: :meth:`~pygnsslab.io.rinex_obs.ObsData.align_epochs`
    align_epochs: bool = False
    #: epochs of the rover at which the base station did not measure (a rover with five epochs per second and a base
    #: station with one, or receivers that measure at different moments), see :mod:`.base_epochs`:
    #:
    #: * ``"common"``: only the epochs that both have are used
    #: * ``"interpolate"``: the observations of the base station are interpolated between its two neighbouring epochs
    #: * ``"last"``: those of its last epoch are used, as in real time
    base_epochs: str = "common"
    #: ``"interpolate"``: largest step between two epochs of the base station that is bridged, ``"last"``: largest age of
    #: its observations [s]; ``None`` = 1.5 sampling intervals of the base station
    base_max_age: Optional[float] = None
    #: growth of the error of a phase at the zenith with the age of the observations of the base station [m/s]
    base_age_noise: float = 1e-3
    #: number of frequencies: 2, or 1 for receivers that observe L1 and E1
    #: only (see :meth:`single` for suitable settings)
    frequencies: int = 2
    #: band digits per constellation, overriding the default pairs
    bands: Dict[str, Sequence[str]] = field(default_factory=dict)

    # ---- stochastic model -------------------------------------------------
    #: standard deviation of an undifferenced code / phase observation at
    #: the zenith [m].  ``None`` for the code: 0.3 m in static mode and 1 m
    #: in kinematic mode, where multipath and signal diffraction make the
    #: code errors of a moving antenna larger and correlated in time (with
    #: 0.3 m the float solution becomes over-optimistic and wrong integers
    #: are accepted)
    code_sigma: Optional[float] = None
    #: the errors of code and phase (reflected and diffracted signals) stay nearly the same from one epoch to the next, but the filter
    #: takes them as independent.  With a car in a city the correlation of the code was 0.9 after one second and 0.4 after five.
    #: Epochs that follow each other faster than this time [s] therefore share the weight of one epoch per
    #: ``error_correlation_time``: the variances grow by its ratio to the sampling interval.  0: every epoch has the full weight
    error_correlation_time: float = 0.0
    phase_sigma: float = 0.003
    #: additional factors per constellation
    code_factor: Dict[str, float] = field(default_factory=lambda: {"R": 3.0})
    phase_factor: Dict[str, float] = field(default_factory=dict)
    #: increase of the errors towards the horizon: ``"sine"``
    #: (``sqrt(1 + 1 / sin(el)^2)``), or an own function of the elevation
    #: (:data:`pygnsslab.extensions.elevation_weights`)
    elevation_weighting: Union[str, Callable] = "sine"
    position_sigma: float = 100.0
    #: kinematic mode: random-walk noise of the position [m/sqrt(s)]; ``None``
    #: re-initialises the position at every epoch (no dynamics assumed)
    kinematic_noise: Optional[float] = None
    clock_sigma: float = 1000.0
    ambiguity_sigma: float = 60.0
    #: estimate a relative zenith wet delay; ``None`` = for baselines longer
    #: than 5 km or with more than 200 m height difference
    estimate_troposphere: Optional[bool] = None
    #: its standard deviation at the beginning [m]; ``None``: from the distance and the height difference
    #: (:func:`zenith_delay_sigma`).  Between stations 5 to 15 km apart the difference that the models leave is 5 to 8 mm (RMS)
    zwd_sigma: Optional[float] = 0.10
    zwd_noise: float = 1e-4          # m/sqrt(s)
    #: estimate the between-receiver ionospheric delay of each satellite;
    #: ``None`` = if the baseline is longer than 500 m at some time
    estimate_ionosphere: Optional[bool] = None
    #: standard deviation of that delay (on the first frequency) in parts
    #: per million of the current baseline length, and its correlation
    #: time [s] (first-order Gauss-Markov process)
    #: ``"auto"``: measured with the phases of the base station
    #: (:func:`~pygnsslab.atmosphere.gradients.delay_gradient`) times ``iono_auto_factor``, not outside ``iono_auto_range``;
    #: 3 where that is not possible (one frequency, moving base station, short data)
    iono_sigma_ppm: Union[float, str] = 3.0
    iono_auto_factor: float = 2.0
    iono_auto_range: Sequence[float] = (0.3, 9.0)
    iono_correlation_time: float = 300.0
    #: kinematic mode: once all epochs of this time [s] (and at least ``hold_epochs``) had fixed ambiguities, the filter goes
    #: on with the integers instead of the float values ("fix and hold").  ``None``: never.  Integers survive better where the
    #: data are bad for a moment, but wrong ones survive as well.  With an IMU: ``InsConfig.hold_time``
    hold_time: Optional[float] = None
    hold_epochs: int = 5
    #: standard deviation added to the ambiguities at every epoch then [m]: lets the filter leave the integers again
    hold_sigma: float = 0.003
    #: kinematic mode without an IMU: the acceleration of the rover changes gradually, so that every position is predicted from the
    #: one before (:class:`~pygnsslab.positioning.motion.SmoothMotion`; options in ``motion``).  Off: the rover may be anywhere at every epoch
    smooth_motion: bool = False
    motion: MotionConfig = field(default_factory=MotionConfig)
    #: learn the size of that delay from the epochs with fixed ambiguities, starting with ``iono_sigma_ppm``: it becomes
    #: smaller in a quiet ionosphere
    iono_adaptive: bool = False
    #: limits of what is learned, multiples of ``iono_sigma_ppm``.  With an upper limit above 1 the reflections in a city
    #: are taken for ionosphere: fewer integers on the drive through Austin (``studies/city_integers``)
    iono_adaptive_range: Sequence[float] = (0.1, 1.0)
    #: time over which it is learned [s]
    iono_learning_time: float = 120.0
    #: lower limit of that standard deviation [m]; with corrections of a
    #: reference station network (:mod:`.network`) the remaining delay does
    #: not depend on the distance to the (virtual) base, so a value of a few
    #: centimetres with ``iono_sigma_ppm=0`` describes it
    iono_sigma_floor: float = 1e-4

    # ---- smoothing ----------------------------------------------------------
    #: kinematic mode: run a Rauch-Tung-Striebel smoother after the forward
    #: filter, so that every epoch uses the data of the whole session, and
    #: resolve the ambiguities from the smoothed states (for post-processing)
    smoothing: bool = False
    #: do without the smoother if it needs more than this much memory [bytes]
    smoothing_memory_limit: float = 2.0e9
    #: an epoch of the smoothed solution counts as fixed only if its position is
    #: determined at least this well (3-D standard deviation, m).  The
    #: ambiguities are known from later epochs even where too few satellites
    #: are tracked for a position, e.g. at the end of a tunnel
    smoothing_fix_sigma: float = 0.10

    # ---- models -----------------------------------------------------------
    correct_troposphere: bool = True
    solid_tides: bool = True
    receiver_antenna: bool = True
    #: own corrections of the observations and own displacements of the
    #: stations: names or functions (:data:`pygnsslab.extensions.corrections`,
    #: :data:`pygnsslab.extensions.displacements`)
    corrections: Sequence[Union[str, Callable]] = ()
    displacements: Sequence[Union[str, Callable]] = ()

    # ---- ambiguity resolution ---------------------------------------------
    ambiguity_resolution: bool = True
    ar: ARConfig = field(default_factory=ARConfig)
    #: resolve the GLONASS ambiguities too (frequency division: per
    #: satellite wavelengths and inter-frequency phase biases, see
    #: :mod:`.glonass` and ``docs/glonass.md``)
    glonass_ar: bool = True
    #: how the GLONASS inter-frequency phase bias rate between the two
    #: receivers is obtained:
    #:
    #: * ``"auto"``: from the ``GLONASS COD/PHS/BIS`` header records of the
    #:   two receivers (zero for two receivers of the same make without
    #:   records), so that GLONASS is fixed from the first epoch on, and
    #:   replaced by the estimate from the data once that is accepted;
    #:   without header values and of different makes: estimated only
    #: * ``"estimate"``: from the data only, once the other constellations
    #:   are fixed (GLONASS helps from then on)
    #: * ``"header"``: from the header records only (estimated if a
    #:   receiver has none)
    #: * ``"zero"``: receivers of the same make and firmware
    glonass_ifb: str = "auto"
    #: known rate [m per channel number, rover minus base], one value for
    #: both bands or one per band; overrides ``glonass_ifb``.  The rate of
    #: a receiver pair is stable, the estimate of an earlier session
    #: (``info["glonass"]``) can be used
    glonass_ifb_rate: Optional[object] = None
    #: largest standard deviation [m] of a GLONASS single-difference
    #: ambiguity, conditioned on the fixed integers of the other
    #: constellations, for it to be used in the estimation of the rate
    glonass_calibration_sigma: float = 0.02
    #: the solution with the GLONASS integers is accepted only if its
    #: position agrees with the one of the other constellations alone (when
    #: those are fixed): largest normalised distance (square root of the
    #: chi-square value with the covariance of the latter) - a wrong
    #: inter-frequency bias rate shifts the position by centimetres
    glonass_consistency: float = 4.0
    #: keep, for every epoch, the observed minus computed phase differences
    #: and the fixed ambiguities (``extra["phase_omc"]``,
    #: ``extra["ambiguities"]``); used to derive the corrections of a
    #: reference station network
    record_ambiguities: bool = False

    # ---- quality control --------------------------------------------------
    repair_clock_jumps: bool = True
    slip: SlipConfig = field(default_factory=SlipConfig)
    outlier_sigma: float = 4.0
    phase_floor: float = 0.02
    code_floor: float = 3.0
    max_rejections: int = 8
    min_sats: int = 4

    @classmethod
    def single(cls, **changes) -> "RelativeConfig":
        """Settings for receivers with one frequency, or for one such receiver
        and a base station with two.  ``changes`` are applied to these settings.

        GPS and Galileo together, because the ambiguities are found much later
        with GPS alone.  The assumed size of the ionospheric delay is
        what remains if ionosphere maps are used (``ionex`` of :func:`relative`)."""
        settings = dict(frequencies=1, systems="GE", iono_sigma_ppm=1.5)
        return cls(**{**settings, **changes})


class _Pair:
    """Common observables of the two receivers for one constellation."""

    def __init__(self, system: str, rov: SystemSignals, bas: SystemSignals, offset: int):
        self.system = system
        self.offset = offset                       # index of its first satellite
        self.rov = rov
        self.bas = bas
        self.sats = rov.sats
        self.bands = rov.bands
        self.freq = rov.freq                       # (n_sats, n_bands)
        self.lam = C / rov.freq
        self.slip = None
        self.usable = None
        self.freq_codes = tuple(f"{system}{int(b):02d}" for b in rov.bands)
        self.pco_rov = np.zeros((len(rov.bands), 3))            # receiver PCO per frequency (E, N, U)
        self.pco_bas = np.zeros((len(rov.bands), 3))

    @property
    def n_sats(self) -> int:
        return int(self.sats.size)


def _subset(sig: SystemSignals, keep: np.ndarray) -> SystemSignals:
    return SystemSignals(
        sig.system, sig.sats[keep], sig.bands, sig.freq[keep], sig.code_names[keep], sig.phase_names[keep],
        sig.code[:, keep], sig.phase[:, keep], sig.lli[:, keep], sig.snr[:, keep],
    )


def _common_signals(rover: ObsData, base: ObsData, system: str, bands, ephemeris, nb: int = 2) -> Optional[tuple]:
    """Signals of one constellation on ``nb`` bands both receivers track."""
    trials = [tuple(bands)] if bands else [tuple(p) for p in DEFAULT_BAND_PAIRS.get(system, [])]
    trials = list(dict.fromkeys(p[:nb] for p in trials))
    # GLONASS channel numbers: the headers may list only some satellites
    channels = glo.channel_table(rover.header, base.header, ephemeris) if system == "R" else None
    for pair in trials:
        a = select_signals(rover, system, pair, require_phase=True, glonass_channels=channels)
        b = select_signals(base, system, pair, require_phase=True, glonass_channels=channels)
        if a is None or b is None or len(a.bands) < nb or len(b.bands) < nb:
            continue
        common = np.array([s for s in a.sats if s in set(b.sats) and ephemeris.has(str(s))])
        if common.size == 0:
            continue
        return _subset(a, np.isin(a.sats, common)), _subset(b, np.isin(b.sats, common))
    return None


def _epoch_mismatch(rover: np.ndarray, base: np.ndarray, aligned: bool = False) -> Optional[str]:
    """Why epochs of the two receivers have no counterpart, or ``None``.

    Gaps and different sampling intervals are normal: then the epoch missing in
    one file is at least one interval away from its neighbours.  If it is nearer,
    the two receivers use different times.
    """
    if rover.size == 0 or base.size == 0:
        return "no observations of the " + ("rover" if rover.size == 0 else "base")
    start, end = max(rover[0], base[0]), min(rover[-1], base[-1])
    half = np.timedelta64(500, "ms")
    span = lambda e: f"{str(e[0])[:19]} to {str(e[-1])[:19]}"  # noqa: E731
    if start > end + half:
        return f"the observations of rover ({span(rover)}) and base ({span(base)}) do not overlap in time"
    a, b = (e[(e >= start - half) & (e <= end + half)].astype("datetime64[ns]").astype(np.int64) for e in (rover, base))
    few, many = (a, b) if a.size <= b.size else (b, a)
    if few.size == 0 or many.size < 2:
        return None
    k = np.clip(np.searchsorted(many, few), 1, many.size - 1)
    off = np.minimum(np.abs(few - many[k - 1]), np.abs(few - many[k]))
    wrong = (off > 0) & (off <= 0.501 * np.median(np.diff(many)))
    if wrong.sum() <= 0.01 * few.size:
        return None
    worst = float(off[wrong].max()) / 1e6
    text = (f"rover and base are not time-aligned: {int(wrong.sum())} of {few.size} epochs have no counterpart at the "
            f"same time and are not used (difference up to {f'{worst:.4g} ms' if worst < 1000 else f'{worst / 1e3:.4g} s'})")
    if worst > 50.0:
        return text + "; the receivers did not measure at the same times"
    return text if aligned else text + "; RelativeConfig(align_epochs=True) or --align-epochs aligns them"


class _Station:
    """Geometry and corrections of one receiver at one epoch."""

    def __init__(self, obs: ObsData, antex, cfg: RelativeConfig):
        self.header = obs.header
        d = obs.header.antenna_delta               # height, east, north
        self.delta_enu = np.array([d[1], d[2], d[0]])
        self.antenna = None
        if antex is not None and cfg.receiver_antenna:
            self.antenna = receiver_calibration(antex, obs.header)

    def geometry(self, marker: np.ndarray, spos: np.ndarray, disp: np.ndarray):
        lat, lon, hgt = (float(v) for v in ecef_to_geodetic(marker))
        arp = marker + disp + enu_to_ecef(self.delta_enu, lat, lon)
        d = spos - arp
        tau = np.linalg.norm(d, axis=1) / C
        prot = sagnac_rotate(spos, tau)
        d = prot - arp
        rho = np.linalg.norm(d, axis=1)
        az, el = azimuth_elevation(arp, prot)
        return rho, d / rho[:, None], az, el, (lat, lon, hgt)


def _smooth_motion(rover, ephemeris, position, cfg) -> SmoothMotion:
    """The motion model, with the velocities if the rover has Doppler observations."""
    velocity = None
    if cfg.motion.use_velocity and any(c.startswith("D") for s in cfg.systems if s in rover.systems for c in rover.systems[s].codes):
        from .velocity import VelocityConfig, doppler_velocity

        velocity = start_positions(rover, ephemeris, cfg.systems)
        channels = glo.channel_table(rover.header, None, ephemeris) if "R" in cfg.systems else None
        doppler_velocity(rover, ephemeris, velocity, VelocityConfig(systems=cfg.systems), channels)
    return SmoothMotion(rover.epochs, position, cfg.motion, velocity, cfg.hold_time, cfg.hold_sigma)


def zenith_delay_sigma(length: float, height: float = 0.0) -> float:
    """Standard deviation [m] of the difference of the zenith delays of two stations that the troposphere models leave.

    ``length``, ``height``: distance and height difference [m].  Measured with the final troposphere of CODE on eight days of 2024 and 2025
    (``studies/city_integers``): 3 mm below 1 km, 5 mm at 1 to 5 km, 5 to 8 mm at 5 to 15 km, 10 to 21 mm at 15 to 30 km, 17 to 23 mm at 60 to 100 km.
    The function gives 3, 5, 10, 19 and 59 mm in the middle of these ranges: about the measured values, and more for
    long baselines, where there is time to estimate it."""
    return min(0.10, 0.003 + 0.7e-6 * length + 0.03e-3 * abs(height))


def _troposphere(model, t, llh, el, az=None):
    """Slant delay of the troposphere model and the wet mapping function.

    ``model`` is any troposphere model of :mod:`pygnsslab.models.troposphere`
    (GPT2w, GPT3, VMF3Grid, VMF3Sites) or ``None`` (standard atmosphere +
    Niell); the azimuth is needed for a priori gradients only.
    """
    lat, lon, hgt = llh
    trop = tropo.model_delay(model, t, lat, lon, hgt, el, az)
    return trop.total, trop.mw


@renamed_arguments(gpt="troposphere")
def relative(
    rover: ObsData,
    base: ObsData,
    ephemeris,
    base_position: Optional[np.ndarray] = None,
    antex=None,
    config: Optional[RelativeConfig] = None,
    troposphere=None,
    initial_position: Optional[np.ndarray] = None,
    ionex=None,
    motion=None,
) -> PositionSolution:
    """Position of a rover relative to a base station.

    Parameters
    ----------
    rover, base : observation data (code and phase on two frequencies, or on
        one with :meth:`RelativeConfig.single`) with common epochs; a warning
        tells if their times do not match (see ``config.align_epochs``)
    ephemeris : broadcast or precise ephemeris
        (:class:`~pygnsslab.orbits.broadcast.BroadcastEphemeris` or
        :class:`~pygnsslab.orbits.precise.PreciseEphemeris`)
    base_position : ECEF coordinates of the base marker [m]; they are held
        fixed, so the rover coordinates are as good as these plus the
        baseline.  Default: the approximate position of the RINEX header.
        With ``config.moving_base`` a solution of the base (e.g. from PPP),
        whose epochs are used; default: single point positions, which are
        sufficient for the vector between the antennas
    antex : antenna calibrations; needed if the two antennas differ
    config : processing options
    motion : :class:`~pygnsslab.inertial.tight.InertialMotion`: the position is predicted from epoch to epoch with an
        inertial measurement unit (kinematic mode); :func:`pygnsslab.pipeline.ins_files` prepares it
    troposphere : model (GPT2w, GPT3, VMF3Grid, VMF3Sites, see
        :mod:`pygnsslab.models.troposphere`); default: standard atmosphere
        and Niell mapping
    initial_position : a priori rover position (default: single point
        positioning)
    ionex : ionosphere maps (:class:`~pygnsslab.io.ionex.Ionex` or an object
        with the same ``slant_delay``).  The difference of the delay between
        the stations is taken from them, and only what remains is estimated

    Returns
    -------
    :class:`~pygnsslab.positioning.solution.PositionSolution` of the rover
    marker.  ``info["baseline"]`` is the final baseline vector (rover minus
    base), ``extra["fixed"]`` tells which epochs have fixed ambiguities and
    ``info["float_xyz"]`` holds the float solution.

    With ``config.moving_base`` ``extra`` contains the vector from the base to the
    rover at every epoch, ``baseline`` (n, 3) in the Earth-fixed frame, and all values of
    :func:`~pygnsslab.positioning.attitude.direction`: ``heading``, ``pitch``, their standard
    deviations, components and length.  The vector refers to the moment at which the rover
    measured; ``time_offset`` [s] tells how much later than the base that was.
    The positions ``xyz`` are only as good as those of the base.
    """
    cfg = config or RelativeConfig()
    if cfg.mode not in ("static", "kinematic"):
        raise ValueError("mode must be 'static' or 'kinematic'")
    moving = bool(cfg.moving_base)
    if (motion is not None or cfg.smooth_motion) and (cfg.mode != "kinematic" or moving or cfg.kinematic_noise is not None):
        raise ValueError("a motion model needs mode='kinematic', a fixed base and no kinematic_noise")
    if moving and cfg.mode != "kinematic":
        raise ValueError("a moving base needs mode='kinematic'")
    if cfg.frequencies not in (1, 2):
        raise ValueError("frequencies must be 1 or 2")
    if cfg.base_epochs not in base_epochs.METHODS:
        raise ValueError(f"base_epochs must be one of {', '.join(base_epochs.METHODS)}")
    if isinstance(cfg.iono_sigma_ppm, str) and cfg.iono_sigma_ppm != "auto":
        raise ValueError("iono_sigma_ppm must be a number or 'auto'")
    carried = cfg.base_epochs != "common"
    if carried and moving:
        raise ValueError("base_epochs is for a base station at rest, not for a moving base")
    nb = cfg.frequencies
    single = nb == 1
    all_bands = tuple(range(nb))
    if cfg.align_epochs:
        channels = glo.channel_table(rover.header, base.header, ephemeris) if "R" in cfg.systems else None
        rover, base = (o.align_epochs(glonass_channels=channels) for o in (rover, base))
    every = rover, base
    if cfg.interval:
        rover = rover.select(interval=cfg.interval)
        base = base.select(interval=cfg.interval)
    if carried:                                          # the base station keeps its own epochs for now
        max_age = cfg.base_max_age or 1.5 * base_epochs.sampling_step(base.epochs)
        rover = _thin(rover, base_epochs.covered(rover.epochs, base.epochs, cfg.base_epochs, max_age))
        common = rover.epochs
    else:                                                # common epochs
        problem = _epoch_mismatch(rover.epochs, base.epochs, cfg.align_epochs)
        if problem:
            warnings.warn(problem, stacklevel=2)
        common, ir, ib = np.intersect1d(rover.epochs, base.epochs, return_indices=True)
        keep_r = np.zeros(rover.n_epochs, dtype=bool)
        keep_r[ir] = True
        keep_b = np.zeros(base.n_epochs, dtype=bool)
        keep_b[ib] = True
        rover, base = _thin(rover, keep_r), _thin(base, keep_b)
    n_ep = common.size
    sol = PositionSolution(common, "relative-" + cfg.mode)
    sol.info.update({"mode": cfg.mode, "base_station": base.header.station, "station": rover.header.station,
                     "header": rover.header, "base_header": base.header})
    if n_ep == 0:
        return sol
    t_first = common[0]

    # ---- observables --------------------------------------------------------
    pairs: List[_Pair] = []
    offset = 0
    for system in cfg.systems:
        sig = _common_signals(rover, base, system, cfg.bands.get(system), ephemeris, nb)
        if sig is None:
            continue
        pairs.append(_Pair(system, sig[0], sig[1], offset))
        offset += pairs[-1].n_sats
    n_sat_total = offset
    sol.info["systems"] = "".join(p.system for p in pairs)
    sol.info["signals"] = {
        p.system: sorted({tuple(str(v) for v in row) for row in np.concatenate([p.rov.phase_names, p.bas.phase_names], axis=1)})
        for p in pairs
    }
    if not pairs:
        if not single:
            one = [s for s in cfg.systems if _common_signals(rover, base, s, cfg.bands.get(s), ephemeris, 1)]
            if one:
                warnings.warn("rover and base have only one frequency in common; RelativeConfig.single() or "
                              "--frequencies 1 computes the baseline with it", stacklevel=2)
        return sol
    n_jumps = 0
    own_epochs = {"rov": common, "bas": base.epochs}
    if cfg.repair_clock_jumps:
        for which in ("rov", "bas"):
            jumps = detect_clock_jumps(
                own_epochs[which],
                np.concatenate([getattr(p, which).code[:, :, 0] for p in pairs], axis=1),
                np.concatenate([getattr(p, which).phase[:, :, 0] for p in pairs], axis=1),
            )
            if np.count_nonzero(jumps):
                n_jumps += int(np.count_nonzero(jumps))
                for p in pairs:
                    getattr(p, which).phase = repair_clock_jumps(getattr(p, which).phase, jumps)
    sol.info["clock_jumps"] = n_jumps
    full = [FullRate(o, [getattr(p, which) for p in pairs], own_epochs[which], cfg.repair_clock_jumps)
            if cfg.slip.full_rate and o.n_epochs > own_epochs[which].size else None for o, which in zip(every, ("rov", "bas"))]
    found = {}
    for i, p in enumerate(pairs):
        for f, which in zip(full, ("rov", "bas")):
            o, at = getattr(p, which), own_epochs[which]
            if f is not None:
                found[which] = f.detect(i, all_bands, cfg.slip)
            elif single:                          # small slips are found in the loop over the epochs
                found[which] = detect_arcs_single(at, o.code[:, :, 0], o.phase[:, :, 0], o.lli[:, :, 0], cfg.slip)
            else:
                found[which] = detect_cycle_slips(at, o.code, o.phase, o.lli, p.freq, cfg.slip)
        p.slip_rov, p.usable_rov = found["rov"]
        p.slip_bas, p.usable_bas = found["bas"]
    all_sats = np.concatenate([p.sats for p in pairs])
    sol.info["satellites"] = all_sats

    # ---- stations -----------------------------------------------------------
    st_rov, st_bas = _Station(rover, antex, cfg), _Station(base, antex, cfg)
    sol.info["antenna"], sol.info["base_antenna"] = st_rov.antenna, st_bas.antenna
    el_scale = None if cfg.elevation_weighting == "sine" else extensions.elevation_weights.resolve(cfg.elevation_weighting)
    own_corrections = functions(extensions.corrections, cfg.corrections)
    own_displacements = functions(extensions.displacements, cfg.displacements)
    sol.info["antennas"] = {
        "rover": st_rov.antenna.type if st_rov.antenna is not None else None,
        "base": st_bas.antenna.type if st_bas.antenna is not None else None,
    }
    for p in pairs:
        for st, pco in ((st_rov, p.pco_rov), (st_bas, p.pco_bas)):
            if st.antenna is not None:
                for f in all_bands:
                    neu = st.antenna.pco(p.freq_codes[f])
                    pco[f] = (neu[1], neu[0], neu[2])
    if moving:
        track_b, clock_b = attitude.track(base, ephemeris, "".join(p.system for p in pairs), base_position)
        known = np.isfinite(track_b[:, 0])
        if not known.any():
            raise ValueError("no positions of the moving base")
        xb = track_b[known][0]
    elif base_position is not None and np.linalg.norm(base_position) > 1e6:
        xb = np.asarray(base_position, dtype=float).copy()
    else:
        xb = base.header.approx_position.astype(float).copy()
    if np.linalg.norm(xb) < 1e6:
        raise ValueError("no coordinates of the base station (give base_position)")
    sol.info["base_position"] = xb
    if carried:
        def seen_from_base(spos, t):
            rho, _, az, el, llh = st_bas.geometry(xb, spos, np.zeros(3))
            return rho + _troposphere(troposphere, t, llh, el, az)[0] if cfg.correct_troposphere else rho

        moved = base_epochs.carry(base.epochs, [p.bas for p in pairs], [(p.slip_bas, p.usable_bas) for p in pairs], common, ephemeris,
                                  seen_from_base, cfg.base_epochs, max_age)
        for p, new in zip(pairs, moved):
            p.bas, p.slip_bas, p.usable_bas = new
        carried_sigma = base_epochs.carry_noise(common, base.epochs, cfg.base_epochs, cfg.base_age_noise)
        sol.info["base_epochs"] = {"method": cfg.base_epochs, "computed": int((~np.isin(common, base.epochs)).sum()), "max_age": max_age}
    for p in pairs:
        p.slip, p.usable = p.slip_rov | p.slip_bas, p.usable_rov & p.usable_bas
    farthest: Optional[np.ndarray] = None            # kinematic: rover position farthest from the base
    if moving:
        track_r, clock_r = attitude.track(rover, ephemeris, "".join(p.system for p in pairs))
        both = known & np.isfinite(track_r[:, 0])
        if not both.any():
            raise ValueError("no a priori positions of the rover")
        x0 = track_r[both][0] + xb - track_b[both][0]
        time_offset = clock_b - clock_r
        way, way_known = attitude.way_between(common, track_b, time_offset, base, ephemeris)
        if not way_known[both].all() and np.median(np.linalg.norm(track_r[both] - track_b[both], axis=1)) < 100.0:
            # both on one vehicle: the velocity of the other antenna will do
            other, other_known = attitude.way_between(common, track_r, time_offset, rover, ephemeris)
            way = np.where(way_known[:, None], way, other)
            way_known |= other_known
        if np.any(known & ~way_known & (np.abs(np.nan_to_num(time_offset)) > 1e-4)):
            warnings.warn("the receivers do not measure at the same moment, and the velocity of the base is not known at all "
                          "epochs (no Doppler observations and a long interval): the vector contains the way in between", stacklevel=2)
    elif initial_position is not None and np.linalg.norm(initial_position) > 1e6:
        x0 = np.asarray(initial_position, dtype=float).copy()
    else:
        thin = np.zeros(n_ep, dtype=bool)
        thin[:: max(1, n_ep // 60)] = True
        with warnings.catch_warnings():                          # unknown group delays: a start value may be wrong by some metres
            warnings.filterwarnings("ignore", message="the navigation file has no group delays")
            s0 = start_positions(_thin(rover, thin), ephemeris, "".join(p.system for p in pairs))
        x0 = s0.mean_position()
        if not np.isfinite(x0).all():
            x0 = rover.header.approx_position.astype(float).copy()
        elif cfg.mode == "kinematic":
            track = s0.xyz[s0.valid]
            farthest = track[int(np.argmax(np.linalg.norm(track - xb, axis=1)))]
    if np.linalg.norm(x0) < 1e6:
        raise ValueError("no a priori position of the rover")
    if moving:
        # not the largest distance: single code positions can be far off
        far = np.argsort(np.linalg.norm(track_r[both] - track_b[both], axis=1))[int(0.95 * (both.sum() - 1))]
        ends = track_r[both][far], track_b[both][far]
    else:
        ends = x0, xb
    length0 = float(np.linalg.norm(ends[0] - ends[1]))
    if farthest is not None:
        length0 = max(length0, float(np.linalg.norm(farthest - xb)))   # longest baseline of the session
    dh0 = abs(float(ecef_to_geodetic(ends[0])[2]) - float(ecef_to_geodetic(ends[1])[2]))
    est_zwd = cfg.estimate_troposphere
    if est_zwd is None:
        est_zwd = cfg.correct_troposphere and (length0 > 5000.0 or dh0 > 200.0)
    est_ion = cfg.estimate_ionosphere
    if est_ion is None:
        est_ion = length0 > 500.0 or cfg.iono_sigma_floor > 1e-3

    ion_start = np.full(n_ep, 3.0 if cfg.iono_sigma_ppm == "auto" else float(cfg.iono_sigma_ppm))
    if cfg.iono_sigma_ppm == "auto" and est_ion and not moving and not single:
        from ..atmosphere.gradients import delay_gradient          # not above: the analysis of the atmosphere uses this package

        measured = delay_gradient(every[1], ephemeris, xb, cfg.systems.replace("R", ""),
                                  {p.system: p.bands[:2] for p in pairs}).at(common)
        ion_start = np.where(np.isfinite(measured), np.clip(cfg.iono_auto_factor * measured, *cfg.iono_auto_range), ion_start)
        sol.info["ionosphere_ppm_start"] = ion_start
    ion_scale, ion_ppm = 1.0, float(ion_start[0])

    def ion_sigma(length: float) -> float:
        """Standard deviation of the relative ionospheric delay [m]."""
        return max(ion_ppm * 1e-6 * length, cfg.iono_sigma_floor)

    def learn_ionosphere(res, used, length: float, seconds: float) -> None:
        """Size of the delays from the states of a fixed epoch: expected square, the estimate and what it leaves open."""
        nonlocal ion_scale
        at = i_ion + used
        square = float(np.mean(res.x[at] ** 2 + np.maximum(np.diag(res.cov(at)), 0.0))) / max(1e-6 * length, 1e-9) ** 2
        gain, square = min(1.0, seconds / cfg.iono_learning_time), square * (ion_scale / ion_ppm) ** 2
        ion_scale = float(np.clip(np.sqrt(ion_scale ** 2 + gain * (square - ion_scale ** 2)), *cfg.iono_adaptive_range))

    code_sigma = cfg.code_sigma if cfg.code_sigma is not None else (1.0 if cfg.mode == "kinematic" else 0.3)
    sampling = base_epochs.sampling_step(common)
    # not in the tests of the residuals: the errors of one epoch do not become larger
    shared = max(1.0, cfg.error_correlation_time / sampling) if sampling > 0.0 else 1.0

    if cfg.smooth_motion and motion is None and sampling <= cfg.motion.max_gap:
        motion = _smooth_motion(rover, ephemeris, x0, cfg)

    # ---- state vector -------------------------------------------------------
    nsys = len(pairs)
    i_clk = 3                                     # one clock per constellation and frequency
    i_zwd = 3 + nb * nsys
    i_ion = i_zwd + (1 if est_zwd else 0)         # ionospheric delay of satellite g: i_ion + g
    n_fixed = i_ion + (n_sat_total if est_ion else 0)
    n_state = n_fixed + nb * n_sat_total          # ambiguity of satellite g, band b: n_fixed + nb g + b
    # states of the motion model: the position and what the model adds
    ride = np.concatenate([np.arange(3), np.arange(n_state, n_state + (motion.size if motion is not None else 0))])
    extra = ride[3:]
    n_state += extra.size
    ion_init = np.zeros(n_sat_total, dtype=bool)
    # effect of the delay on the frequencies (code +, phase -)
    mu = np.concatenate([np.stack([(pr.freq[:, 0] / pr.freq[:, b]) ** 2 if b else np.ones(pr.n_sats) for b in all_bands], axis=1)
                         for pr in pairs])
    x = np.zeros(n_state)
    p = np.zeros((n_state, n_state))
    x[:3] = x0
    p[0, 0] = p[1, 1] = p[2, 2] = cfg.position_sigma ** 2
    sol.info["a_priori_sigma"] = cfg.position_sigma
    if est_zwd:
        p[i_zwd, i_zwd] = (cfg.zwd_sigma if cfg.zwd_sigma is not None else zenith_delay_sigma(length0, dh0)) ** 2
    amb_init = np.zeros(nb * n_sat_total, dtype=bool)
    pending = np.ones(n_sat_total, dtype=bool)
    arc = np.zeros(nb * n_sat_total, dtype=np.int64)
    # groups of ambiguities with common receiver biases, and their wavelengths
    amb_group = np.full(nb * n_sat_total, -1)
    amb_lam = np.zeros(nb * n_sat_total)
    # GLONASS: channel number (NaN for the CDMA systems) and datum integer
    amb_k = np.full(nb * n_sat_total, np.nan)
    amb_n0 = np.zeros(nb * n_sat_total)
    group_names: List[str] = []
    fdma_groups: Dict[int, dict] = {}              # group -> band, signals, wavelength
    if cfg.glonass_ifb not in glo.IFB_MODES:
        raise ValueError(f"glonass_ifb must be one of {glo.IFB_MODES}")
    for pr in pairs:
        keys: Dict[tuple, int] = {}
        for j in range(pr.n_sats):
            fdma = [glo.is_fdma(pr.system, b_) for b_ in pr.bands]
            if pr.system == "R" and (not cfg.glonass_ar or not all(fdma)):
                continue
            for b in all_bands:
                # receiver biases cancel between two satellites if both
                # receivers track them with the same pair of signals
                key = (b, str(pr.rov.phase_names[j, b]), str(pr.bas.phase_names[j, b]))
                if not key[1] or not key[2]:
                    continue                       # no phase on this band
                if key not in keys:
                    keys[key] = len(group_names)
                    group_names.append(f"{pr.system}:{key[1]}" + ("" if key[1] == key[2] else f"-{key[2]}"))
                    if fdma[b]:
                        fdma_groups[keys[key]] = {"band": pr.bands[b], "rover": key[1], "base": key[2]}
                amb_group[nb * (pr.offset + j) + b] = keys[key]
                amb_lam[nb * (pr.offset + j) + b] = pr.lam[j, b]
                if fdma[b]:
                    amb_k[nb * (pr.offset + j) + b] = glo.channel_numbers(pr.freq[j, b], pr.bands[b])
    is_fdma = np.isfinite(amb_k)
    # inter-frequency bias rate of each GLONASS group: known from the start
    # (given, header, zero) or estimated (calibrator)
    ifb_rate = np.full(len(group_names), np.nan)
    # a rate from the header records of "auto" (or zero for the same make)
    # is a guess until the data confirm it (:meth:`.IFBCalibrator.confirms`,
    # usually after a few epochs); GLONASS is not fixed with a guess
    confirmed = np.ones(len(group_names), dtype=bool)
    calibrators: Dict[int, glo.IFBCalibrator] = {}
    same_make = glo.same_make(rover.header.receiver_type, base.header.receiver_type)
    for g, info in fdma_groups.items():
        rate, source = None, cfg.glonass_ifb
        estimate = cfg.glonass_ifb in ("auto", "estimate")
        if cfg.glonass_ifb_rate is not None:
            vals = np.atleast_1d(np.asarray(cfg.glonass_ifb_rate, dtype=float))
            rate = float(vals[0] if vals.size == 1 or info["band"] == "1" else vals[1])
            source, estimate = "given", False
        elif cfg.glonass_ifb == "zero":
            rate = 0.0
        elif cfg.glonass_ifb in ("auto", "header"):
            rate = glo.header_ifb_rate(rover.header.glonass_code_phase_bias, base.header.glonass_code_phase_bias,
                                       info["rover"], info["base"])
            source = "header"
            if rate is None and cfg.glonass_ifb == "auto" and same_make:
                rate, source = 0.0, "same receiver make"
            if rate is None:
                source, estimate = "estimate (no header values)", True
        if rate is not None:
            ifb_rate[g] = rate
        if estimate:
            if cfg.glonass_ifb == "auto" and rate is not None:
                source += ", replaced by the estimate once accepted"
                confirmed[g] = False
            lam_g = float(np.median(amb_lam[amb_group == g]))
            calibrators[g] = glo.IFBCalibrator(lam_g)
        info["source"] = source
        info["a_priori"] = rate
    ar_on = bool(cfg.ambiguity_resolution and (amb_group >= 0).sum() > cfg.ar.min_fixed)
    resolver = Resolver(cfg.ar, static=cfg.mode == "static")
    # GLONASS: the CDMA ambiguities are fixed first (by ``resolver``), then
    # all together (by ``resolver_all``) once the rates are known
    resolver_all = Resolver(cfg.ar, static=cfg.mode == "static")

    def rates_known(slots) -> np.ndarray:
        """Mask of the slots whose ambiguities can be resolved now."""
        g = amb_group[slots]
        ok = g >= 0
        f = ok & is_fdma[slots]
        ok[f] = np.isfinite(ifb_rate[g[f]]) & confirmed[g[f]]
        return ok

    def fdma_args(slots, n0):
        return amb_k[slots], n0, ifb_rate[np.maximum(amb_group[slots], 0)]

    def calibrate(res, slots, t_ns) -> None:
        """Feed the GLONASS ambiguities, conditioned on the fixed integers
        of the other constellations, to the rate estimation."""
        for g, cal in calibrators.items():
            m = slots[amb_group[slots] == g]
            if m.size < 3:
                continue
            ia = n_fixed + m
            q = res.cov(ia)
            # reference: the ambiguity whose differences are best determined
            dv = np.diag(q)[:, None] + np.diag(q)[None, :] - 2.0 * q
            r = int(np.argmin(np.median(dv, axis=1)))
            sd = np.sqrt(np.maximum(dv[r], 0.0))
            keep = sd <= cfg.glonass_calibration_sigma
            keep[r] = True
            m, ia = m[keep], ia[keep]
            r = int(np.sum(keep[:r]))
            if m.size < 3:
                continue
            others = np.arange(m.size) != r
            lam_i, lam_r = amb_lam[m[others]], amb_lam[m[r]]
            v = res.x[ia]
            a0 = ((v[others] - lam_i * amb_n0[m[others]]) - (v[r] - lam_r * amb_n0[m[r]])) / lam_i
            cal.add(a0, amb_k[m[others]] - amb_k[m[r]], lam_i, t_ns)
            est = cal.estimate()
            if est is not None and est.accepted:
                ifb_rate[g] = round(est.rate, 4)
                confirmed[g] = True
            elif not confirmed[g] and cal.confirms(ifb_rate[g]):
                confirmed[g] = True             # the a priori rate fits the data
    keep_arcs = ar_on and cfg.mode == "static"
    done_slot: List[int] = []
    done_arc: List[int] = []
    done_n0: List[float] = []

    res_code = np.full((n_ep, n_sat_total), np.nan)
    res_phase = np.full((n_ep, n_sat_total), np.nan)
    elev = np.full((n_ep, n_sat_total), np.nan)
    azim = np.full((n_ep, n_sat_total), np.nan)
    fix_xyz = np.full((n_ep, 3), np.nan)
    fix_cov = np.full((n_ep, 3, 3), np.nan)
    ar_n = np.zeros(n_ep, dtype=np.int16)
    ar_ratio = np.full(n_ep, np.nan)
    n_glo_fixed = np.zeros(n_ep, dtype=bool)          # GLONASS part of the fixed solution
    n_glo_rejected = 0                                # joint solutions that disagreed with the CDMA one
    if cfg.record_ambiguities:
        rec_omc = np.full((n_ep, n_sat_total, nb), np.nan)
        rec_amb = np.full((n_ep, n_sat_total, nb), np.nan)
        rec_arc = np.full((n_ep, n_sat_total, nb), -1, dtype=np.int64)
    fix_last: Optional[tuple] = None
    lengths: List[tuple] = []                         # fixed distance from the moving base, and whether it contradicts the known one
    n_reject = n_reset = 0
    el_mask = np.radians(cfg.elevation_mask)
    t_prev = None
    last_epoch = np.full(n_sat_total, -1, dtype=np.int64)

    def start_arc(xs, ps, gi: int, values, age_ok: bool):
        """New ambiguities of satellite ``gi``; the old ones are kept as
        constants in static mode."""
        for b in all_bands:
            slot = nb * gi + b
            if keep_arcs and amb_init[slot] and age_ok and amb_group[slot] >= 0 and len(done_slot) < cfg.ar.max_finished_arcs:
                xs, ps = _append_copy(xs, ps, n_fixed + slot)
                done_slot.append(slot)
                done_arc.append(int(arc[slot]))
                done_n0.append(float(amb_n0[slot]))
            _reset(xs, ps, n_fixed + slot, values[b], cfg.ambiguity_sigma ** 2)
            reset_now.add(n_fixed + slot)
            if is_fdma[slot]:
                # datum integer of the new arc (see :mod:`.glonass`)
                amb_n0[slot] = np.round(values[b] / amb_lam[slot])
            amb_init[slot] = True
            arc[slot] += 1
        return xs, ps

    first_of_arc = np.zeros(n_sat_total, dtype=np.int64)
    if single:
        # phase differences (reduced) of the last epoch, with its position and directions, and
        # the running variance of their changes: detection of small cycle slips
        td_prev, td_var = np.full(n_sat_total, np.nan), np.zeros(n_sat_total)
        td_pos, td_dir, td_post = (np.zeros((n_sat_total, 3)) for _ in range(3))
        slip_gap, n_slips = effective_max_gap(common, cfg.slip), 0
    smoothing = cfg.smoothing and cfg.mode == "kinematic"
    store, store_bytes = [], 0.0
    reset_now: set = set()                       # states set up anew at this epoch
    ion_phi = 1.0
    common_ns = common.astype("datetime64[ns]").astype(np.int64)

    def ambiguity_slots(g) -> np.ndarray:
        """Numbers of the ambiguities of the satellites ``g``."""
        return (nb * np.asarray(g)[:, None] + np.arange(nb)).ravel()

    def resolve_epoch(k, x, p, used, arc, n0, resolver, resolver_all, learn: bool):
        """Fixed solution of one epoch from the ambiguities of the satellites
        tracked at it (in static mode all arcs are fixed together at the end)."""
        nonlocal n_glo_rejected, last_result
        last_result = None
        slots = np.sort(ambiguity_slots(used))
        slots = slots[amb_group[slots] >= 0]
        res = None
        cdma = slots[~is_fdma[slots]]
        if cdma.size > cfg.ar.min_fixed:
            res = resolver.fix_direct(x, p, n_fixed + cdma, cdma, arc[cdma], amb_group[cdma], amb_lam[cdma])
        if fdma_groups and slots.size > cdma.size:
            if learn and res is not None and calibrators:
                calibrate(res, slots[is_fdma[slots]], int(common_ns[k]))
            sl = slots[rates_known(slots)]
            if sl.size > cdma.size and sl.size > cfg.ar.min_fixed:
                res_all = resolver_all.fix_direct(x, p, n_fixed + sl, sl, arc[sl], amb_group[sl], amb_lam[sl],
                                                  fdma=fdma_args(sl, n0[sl]))
                if res_all is not None and (res is None or res_all.n_fixed > res.n_fixed):
                    if res is None or _consistent(res_all, res, cfg.glonass_consistency):
                        res = res_all
                        n_glo_fixed[k] = 1
                    else:
                        n_glo_rejected += 1
        if moving and cfg.baseline_length is not None:
            origin, size, tolerance = track_b[k] + way[k], cfg.baseline_length, cfg.baseline_length_sigma
            if res is not None:
                away = np.linalg.norm(res.x[:3] - origin) - size
                lengths.append((away + size, abs(away) > 4.0 * np.sqrt(tolerance ** 2 + np.trace(res.cov_position))))
                if lengths[-1][1]:
                    res = None                                      # integers of another vector
                    resolver.reset()
                    resolver_all.reset()
            if res is None and cdma.size > cfg.ar.min_fixed:
                res = attitude.length_search(resolver, x, p, n_fixed + cdma, cdma, arc[cdma], amb_group[cdma], amb_lam[cdma],
                                             origin, size, tolerance)
        if res is None:
            return None
        fix_xyz[k] = res.x[:3]
        fix_cov[k] = res.cov_position
        ar_n[k] = res.n_fixed
        ar_ratio[k] = res.ratio
        if cfg.record_ambiguities:
            _record(k, x, res.x, slots)
        last_result = res
        if learn and cfg.iono_adaptive and est_ion:
            learn_ionosphere(res, np.asarray(used), float(np.linalg.norm(res.x[:3] - xb)), sampling)
            sol.info.setdefault("ionosphere_ppm", np.full(n_ep, np.nan))[k] = ion_scale * ion_start[k]
        return res.x[:3].copy(), res.cov_position.copy()

    def keep_epoch(k, x, p, x_pred, p_pred, total=None) -> None:
        """Store the states of the epoch for the smoother."""
        nonlocal ion_phi, store_bytes, smoothing
        # the ambiguities of the satellites tracked recently and the common states
        recent = np.where((last_epoch >= 0) & (common_ns[k] - common_ns[np.maximum(last_epoch, 0)] <= 600e9))[0]
        act = np.concatenate([np.arange(i_ion) if est_ion else np.arange(n_fixed),
                              i_ion + recent if est_ion else np.zeros(0, dtype=int),
                              n_fixed + ambiguity_slots(recent), extra if riding else extra[:0]]).astype(int)
        act = np.unique(act)
        carried = np.array([int(i) not in reset_now for i in act])
        decay = np.where((act >= i_ion) & (act < n_fixed), ion_phi, 1.0)     # transition since the epoch before
        ix = np.ix_(act, act)
        xs = x.copy()
        if total is not None:
            xs[extra] = total
        store.append((k, act, xs[act], p[ix].copy(), x_pred[act].copy(), p_pred[ix].copy(), carried,
                      (arc.copy(), amb_n0.copy()), decay) + (((ride, link),) if link is not None else ()))
        ion_phi = 1.0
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
        x, p, total = motion.settle(common[k], x, p, ride)
        sol.xyz[k], sol.cov[k] = x[:3], p[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p[:3, :3]), 0.0))
        motion.remember(k, p[np.ix_(ride, ride)], total)
        unseen[k] = True
        if smoothing:
            keep_epoch(k, x, p, x_pred, p_pred, total)
        reset_now.clear()

    def _record(k, x, x_fix, slots):
        """Store the observed minus computed phases of the epoch and the
        ambiguities that the fixed solution made integer (relative to the
        reference of their group)."""
        for grp in np.unique(amb_group[slots]):
            m = slots[amb_group[slots] == grp]
            ref = resolver._refs.get(int(grp))
            if ref is None or ref[0] not in m or grp in fdma_groups:
                continue
            lam_g = amb_lam[m]
            d = (x_fix[n_fixed + m] - x_fix[n_fixed + ref[0]]) / lam_g
            dfl = (x[n_fixed + m] - x[n_fixed + ref[0]]) / lam_g
            ok = (np.abs(d - np.round(d)) < 1e-3) & (np.abs(dfl - np.round(d)) < 0.35)
            for sl, good_ in zip(m, ok):
                if good_:
                    rec_amb[k, sl // nb, sl % nb] = x_fix[n_fixed + sl]

    riding, link, last_result, fixed_run = False, None, None, []
    unseen = np.zeros(n_ep, dtype=bool)                 # positions of the motion model with too few satellites

    def leave_out_unseen() -> None:
        """Without a sensor the prediction alone is no result."""
        if motion is not None and not motion.bridges:
            for a in (sol.xyz, sol.cov, sol.sigma, fix_xyz, fix_cov):
                a[unseen] = np.nan
    for k in range(n_ep):
        t = common[k]
        ion_ppm = ion_scale * float(ion_start[k])
        # ---- motion of the rover since the last epoch ------------------------
        began, riding = riding, motion is not None and motion.running and motion.covers(t)
        link = None
        if riding:
            link = motion.advance(t, x, p, ride)
        elif began:                                       # the data of the model end here
            for i in extra:
                _reset(x, p, int(i), 0.0, 0.0)
        # ---- observations of the epoch --------------------------------------
        g_l, sys_l = [], []
        for isys, pr in enumerate(pairs):
            sl = pr.slip[k]
            if sl.any():
                pending[pr.offset + np.where(sl)[0]] = True
            ok = np.where(pr.usable[k])[0]
            if ok.size:
                g_l.append(pr.offset + ok)
                sys_l.append(np.full(ok.size, isys))
        if not g_l:
            without_observations(k)
            continue
        g_idx = np.concatenate(g_l)
        isys_a = np.concatenate(sys_l)
        loc = g_idx - np.array([pairs[i].offset for i in isys_a])
        sats = all_sats[g_idx].tolist()
        n = g_idx.size
        code_r = np.empty((n, nb))
        code_b = np.empty((n, nb))
        phase_r = np.empty((n, nb))
        phase_b = np.empty((n, nb))
        lam = np.empty((n, nb))
        for isys, pr in enumerate(pairs):
            m = isys_a == isys
            if m.any():
                j = loc[m]
                code_r[m], code_b[m] = pr.rov.code[k, j], pr.bas.code[k, j]
                phase_r[m], phase_b[m] = pr.rov.phase[k, j], pr.bas.phase[k, j]
                lam[m] = pr.lam[j]

        # ---- satellites at the emission times of both receivers --------------
        def satellites(code):
            _, c0 = ephemeris.state(sats, t, -code / C)
            return ephemeris.state(sats, t, -code / C - np.nan_to_num(c0))

        spos_r, sclk_r = satellites(code_r[:, 0])
        spos_b, sclk_b = satellites(code_b[:, 0])
        good = np.isfinite(spos_r[:, 0]) & np.isfinite(spos_b[:, 0]) & np.isfinite(sclk_r) & np.isfinite(sclk_b)
        if good.sum() < (2 if riding else cfg.min_sats):
            without_observations(k)
            continue

        if moving:
            if not known[k]:
                continue
            x[:3] += track_b[k] - xb                      # the state continues relative to the base
            xb = track_b[k]
        # ---- kinematic rover: process noise of the position ------------------
        if cfg.mode == "kinematic" and t_prev is not None and cfg.kinematic_noise is not None:
            dtk = float((t - t_prev).astype(np.int64)) / 1e9
            for i in range(3):
                p[i, i] += cfg.kinematic_noise ** 2 * dtk
        if est_zwd and t_prev is not None:
            p[i_zwd, i_zwd] += cfg.zwd_noise ** 2 * float((t - t_prev).astype(np.int64)) / 1e9
        if est_ion and t_prev is not None:
            # Gauss-Markov process with the variance of the current baseline length
            ii = i_ion + np.where(ion_init)[0]
            dtk = float((t - t_prev).astype(np.int64)) / 1e9
            phi = np.exp(-dtk / cfg.iono_correlation_time)
            ion_phi *= float(phi)                          # since the last stored epoch
            x[ii] *= phi
            p[ii, :] *= phi
            p[:, ii] *= phi
            p[ii, ii] += (1.0 - phi * phi) * ion_sigma(float(np.linalg.norm(x[:3] - xb))) ** 2
        t_prev = t

        disp_r = disp_b = np.zeros(3)
        if cfg.solid_tides:
            sun, moon = sun_moon_ecef(t, 0.0)
            gmst = float(gtime.gmst(t, 0.0))
            disp_b = tides.solid_earth_tide(xb, sun, moon, gmst, t=t)
            disp_r = tides.solid_earth_tide(x[:3], sun, moon, gmst, t=t)
        if own_displacements:
            disp_b = disp_b + displacement(own_displacements, t, xb)
            disp_r = disp_r + displacement(own_displacements, t, x[:3])
        rho_b, e_b, az_b, el_b, llh_b = st_bas.geometry(xb, spos_b, disp_b)

        ion_map = np.zeros(n)                      # difference of the delays of the map, first frequency

        def rover_model(xm):
            """Computed between-receiver differences per band (without clocks)."""
            rho_r, e_r, az_r, el_r, llh_r = st_rov.geometry(xm, spos_r, disp_r)
            base_part = (rho_r - C * sclk_r) - (rho_b - C * sclk_b)
            mw = np.zeros(n)
            if cfg.correct_troposphere:
                tr, mw = _troposphere(troposphere, t, llh_r, el_r, az_r)
                tb, _ = _troposphere(troposphere, t, llh_b, el_b, az_b)
                base_part = base_part + tr - tb
            if ionex is not None:
                q = np.where(good)[0]              # not for satellites without orbit
                f1 = C / lam[q, 0]
                ion_map[q] = (ionex.slant_delay(t, llh_r[0], llh_r[1], az_r[q], el_r[q], f1)
                              - ionex.slant_delay(t, llh_b[0], llh_b[1], az_b[q], el_b[q], f1))
            model = np.repeat(base_part[:, None], nb, axis=1)
            for isys, pr in enumerate(pairs):
                m = isys_a == isys
                if not m.any():
                    continue
                for st, pco, az_, el_, sign in ((st_rov, pr.pco_rov, az_r, el_r, 1.0), (st_bas, pr.pco_bas, az_b, el_b, -1.0)):
                    if st.antenna is None:
                        continue
                    e_enu = np.stack([np.cos(el_[m]) * np.sin(az_[m]), np.cos(el_[m]) * np.cos(az_[m]), np.sin(el_[m])], axis=1)
                    for f in all_bands:
                        corr = -e_enu @ pco[f] + st.antenna.pcv(pr.freq_codes[f], np.pi / 2.0 - el_[m], az_[m])
                        model[m, f] += sign * corr
            return model, e_r, az_r, el_r, mw

        model, e, az, el, mw = rover_model(x[:3])
        if cfg.record_ambiguities:
            omc_now = phase_r - phase_b - model
        use = good & (el >= el_mask) & (el_b >= el_mask)
        if use.sum() < (2 if riding else cfg.min_sats):
            without_observations(k)
            continue
        idx = np.where(use)[0]
        if el_scale is None:
            sig_scale = np.sqrt(2.0 * (1.0 + 1.0 / np.maximum(np.sin(np.minimum(el, el_b)), 0.05) ** 2))
        else:
            sig_scale = np.sqrt(2.0) * el_scale(np.minimum(el, el_b))
        fac_c = np.array([cfg.code_factor.get(pairs[i].system, 1.0) for i in isys_a])
        fac_p = np.array([cfg.phase_factor.get(pairs[i].system, 1.0) for i in isys_a])
        code_sig = code_sigma * fac_c * sig_scale
        phase_sig = cfg.phase_sigma * fac_p * sig_scale
        if carried and carried_sigma[k] > 0.0:             # sig_scale is 2 at the zenith
            code_sig, phase_sig = (np.hypot(s, 0.5 * carried_sigma[k] * sig_scale) for s in (code_sig, phase_sig))
        if cfg.mode == "kinematic" and cfg.kinematic_noise is None and not riding \
                and not _code_position_sigma(e, idx, isys_a, code_sig / np.sqrt(nb)) <= cfg.position_sigma:
            continue
        dcode = code_r - code_b
        dphase = phase_r - phase_b
        if own_corrections:
            (cc_r, cp_r), (cc_b, cp_b) = (corrections(own_corrections, t, sats, a_, e_, C / lam) for a_, e_ in ((az, el), (az_b, el_b)))
            dcode = dcode - (cc_r - cc_b)
            dphase = dphase - (cp_r - cp_b)

        def prefit(model):
            """Observed minus computed differences of code and phase."""
            if est_zwd:
                model = model + (mw * x[i_zwd])[:, None]
            if ionex is not None:
                ion = mu[g_idx] * (ion_map + (x[i_ion + g_idx] if est_ion else 0.0))[:, None]
                return dcode - model - ion, dphase - model + ion
            if est_ion:
                ion = mu[g_idx] * x[i_ion + g_idx][:, None]
                return dcode - model - ion, dphase - model + ion
            return dcode - model, dphase - model

        pc, pl = prefit(model)
        slope = None                               # change of the slant delays with the position
        present = np.unique(isys_a[idx])

        def clocks(pc):
            out = np.zeros((nsys, nb))
            for i in present:
                m = idx[isys_a[idx] == i]
                out[i] = np.median(pc[m], axis=0)
            return out

        clk = clocks(pc)
        if cfg.mode == "kinematic" and cfg.kinematic_noise is None and not riding:
            # rover position from the code differences; the start is the last epoch, which
            # can be far away: repeated until the position is known to some metres
            xr = x[:3].copy()
            for _ in range(5):
                step = _code_step(pc, e, idx, code_sig, isys_a)
                xr = xr + step
                model, e, az, el, mw = rover_model(xr)
                pc, pl = prefit(model)
                if np.linalg.norm(step) < 20.0:
                    break
            for i in range(3):
                _reset(x, p, i, xr[i], cfg.position_sigma ** 2)
                reset_now.add(i)
            if cfg.correct_troposphere:
                # the height from the code is wrong by metres, the troposphere calculated there by
                # 0.3 mm per metre at the zenith: its change with the height belongs to the equations
                llh = tuple(float(v) for v in ecef_to_geodetic(xr))
                low, high = (_troposphere(troposphere, t, (llh[0], llh[1], llh[2] + d), el, az)[0] for d in (-10.0, 10.0))
                slope = ((high - low) / 20.0)[:, None] * enu_to_ecef(np.array([0.0, 0.0, 1.0]), llh[0], llh[1])
            clk = clocks(pc)
        if est_ion:
            # new satellite, or back after a long gap: no memory of the delay;
            # the length comes from the current position (code solution in
            # kinematic mode), not from a distant a priori one
            new_ion = False
            length = float(np.linalg.norm(x[:3] - xb))
            for gi in g_idx[idx]:
                if not ion_init[gi] or float((t - common[last_epoch[gi]]).astype(np.int64)) > 600e9:
                    _reset(x, p, i_ion + gi, 0.0, ion_sigma(length) ** 2)
                    reset_now.add(int(i_ion + gi))
                    ion_init[gi] = True
                    new_ion = True
            if new_ion:
                pc, pl = prefit(model)
                clk = clocks(pc)
        for i in present:
            for b in all_bands:
                _reset(x, p, i_clk + nb * i + b, clk[i, b], cfg.clock_sigma ** 2)
                reset_now.add(int(i_clk + nb * i + b))
        clk_all = clk[isys_a]

        if single:
            # small cycle slips: change of the phase differences since the last epoch.  Estimated values
            # of the atmosphere must not enter, because they jump when the filter learns.  The last
            # epoch is referred to a better position than the one from its codes: the present one if
            # the rover rests, otherwise the solution of that epoch
            now = (dphase - model)[:, 0] + ion_map
            here = x[:3].copy()
            better = td_post[g_idx] if cfg.mode == "kinematic" else here
            before = td_prev[g_idx] + np.einsum("ij,ij->i", td_dir[g_idx], better - td_pos[g_idx])
            since = (common_ns[k] - common_ns[np.maximum(last_epoch[g_idx], 0)]) / 1e9
            both = use & ~pending[g_idx] & (last_epoch[g_idx] >= 0) & (since <= slip_gap) & np.isfinite(before)
            if both.sum() >= (5 if cfg.mode == "kinematic" else 3):
                q = np.where(both)[0]
                gq = g_idx[q]
                limit = cfg.slip.single_threshold + cfg.slip.single_rate * float(since[q].max())
                jumped, misfit = time_difference_slips(now[q] - before[q], e[q],
                                                       np.maximum(limit, cfg.slip.single_sigma * np.sqrt(td_var[gq])),
                                                       cfg.mode == "kinematic")
                pending[gq[jumped]] = True
                n_slips += int(jumped.sum())
                # the scatter also learns from the jumps, but slowly
                seen = np.where(jumped, np.minimum(np.abs(misfit), 2.0 * limit), misfit)
                td_var[gq] += 0.1 * (seen ** 2 - td_var[gq])
            td_prev[g_idx[use]], td_pos[g_idx[use]], td_dir[g_idx[use]] = now[use], here, e[use]

        # new ambiguities
        pre_phase = pl - clk_all
        for ii in idx:
            gi = g_idx[ii]
            if pending[gi] or not amb_init[nb * gi]:
                long_enough = k - first_of_arc[gi] >= 2 and last_epoch[gi] >= 0
                x, p = start_arc(x, p, gi, pre_phase[ii], long_enough)
                pending[gi] = False
                first_of_arc[gi] = k

        # ---- measurement update with outlier rejection ----------------------
        m_sat = idx.size
        use_code = np.ones((m_sat, nb), dtype=bool)

        def equations(x, use_code):
            """Design matrix, misclosures and variances of the codes that are used and of all phases, with their
            satellites and bands."""
            ns = x.size
            rc_i, rc_b = np.where(use_code)
            rp_i, rp_b = np.where(np.ones((m_sat, nb), dtype=bool))
            nc, npb = rc_i.size, rp_i.size
            h = np.zeros((nc + npb, ns))
            z = np.empty(nc + npb)
            r = np.empty(nc + npb)
            rows = np.concatenate([idx[rc_i], idx[rp_i]])
            bands = np.concatenate([rc_b, rp_b])
            h[:, 0:3] = -e[rows] + (0.0 if slope is None else slope[rows])
            h[np.arange(nc + npb), i_clk + nb * isys_a[rows] + bands] = 1.0
            if est_zwd:
                h[:, i_zwd] = mw[rows]
            if est_ion:
                sign = np.concatenate([np.ones(nc), -np.ones(npb)])
                h[np.arange(nc + npb), i_ion + g_idx[rows]] = sign * mu[g_idx[rows], bands]
            amb_cols = n_fixed + nb * g_idx[idx[rp_i]] + rp_b
            h[np.arange(nc, nc + npb), amb_cols] = 1.0
            ck = x[i_clk + nb * isys_a[rows] + bands]
            z[:nc] = pc[idx[rc_i], rc_b] - ck[:nc]
            z[nc:] = pl[idx[rp_i], rp_b] - ck[nc:] - x[amb_cols]
            r[:nc] = shared * code_sig[idx[rc_i]] ** 2
            r[nc:] = shared * phase_sig[idx[rp_i]] ** 2
            return h, z, r, rc_i, rc_b, rp_i, rp_b

        if riding:
            # the motion model knows the position: observations that disagree are found before they do harm
            h, z, r, rc_i, rc_b, rp_i, rp_b = equations(x, use_code)
            nc = rc_i.size
            wrong = motion.screen(h, z, r / shared, p, slice(i_clk, i_clk + nb * nsys), nc)
            if wrong is None:
                # most phases contradict the prediction: it is wrong, perhaps because of wrong integers that were held
                wrong = np.zeros(z.size, dtype=bool)
                for i in np.unique(rp_i):
                    x, p = start_arc(x, p, g_idx[idx[i]], pre_phase[idx[i]], False)
                    first_of_arc[g_idx[idx[i]]] = k
                motion.doubt(p)
                resolver.reset()
                resolver_all.reset()
                n_reset += 1
            use_code[rc_i[wrong[:nc]], rc_b[wrong[:nc]]] = False
            for i in np.unique(rp_i[wrong[nc:]]):
                gi = g_idx[idx[i]]
                x, p = start_arc(x, p, gi, pre_phase[idx[i]], False)
                first_of_arc[gi] = k
                n_reset += 1
            n_reject += int(wrong.sum())
        x_pred, p_pred = x.copy(), p.copy()
        updated = False
        for attempt in range(cfg.max_rejections + 1):
            x, p = x_pred.copy(), p_pred.copy()
            h, z, r, rc_i, rc_b, rp_i, rp_b = equations(x, use_code)
            nc, npb = rc_i.size, rp_i.size
            ph = p @ h.T
            s = h @ ph
            s[np.diag_indices_from(s)] += r
            try:
                gain = np.linalg.solve(s, ph.T).T
            except np.linalg.LinAlgError:
                break
            dx = gain @ z
            x = x + dx
            p = p - gain @ ph.T
            p = 0.5 * (p + p.T)
            post = z - h @ dx
            updated = True
            norm = np.abs(post) / np.sqrt(r / shared)
            floor = np.concatenate([np.full(nc, cfg.code_floor), np.full(npb, cfg.phase_floor)])
            bad = (norm > cfg.outlier_sigma) & (np.abs(post) > floor)
            if not bad.any() or attempt == cfg.max_rejections:
                break
            w = int(np.argmax(np.where(bad, norm, 0.0)))
            n_reject += 1
            if w < nc:
                use_code[rc_i[w], rc_b[w]] = False
            else:
                # treat as an undetected cycle slip: restart the ambiguities of the satellite
                ii = idx[rp_i[w - nc]]
                gi = g_idx[ii]
                x_pred, p_pred = start_arc(x_pred, p_pred, gi, pre_phase[ii], k - first_of_arc[gi] >= 2)
                first_of_arc[gi] = k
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
        if riding:
            if ar_on:
                fix_last = resolve_epoch(k, x, p, g_idx[idx], arc, amb_n0, resolver, resolver_all, True)
                x, p, total = motion.keep_integers(t, x, p, ride, last_result, n_fixed + ambiguity_slots(g_idx[idx]), total)
            motion.remember(k, p[np.ix_(ride, ride)], total)

        # ---- store -----------------------------------------------------------
        sol.xyz[k] = x[:3]
        sol.cov[k] = p[:3, :3]
        sol.sigma[k] = np.sqrt(np.maximum(np.diag(p[:3, :3]), 0.0))
        sol.n_sat[k] = m_sat
        unseen[k] = m_sat < cfg.min_sats
        sol.rms[k] = float(np.sqrt(np.mean(post[nc:] ** 2)))
        used = g_idx[idx]
        last_epoch[used] = k
        if single:
            td_post[g_idx[use]] = x[:3]
        # residuals of the first frequency
        mb = rc_b == 0
        res_code[k, g_idx[idx[rc_i[mb]]]] = post[:nc][mb]
        mb = rp_b == 0
        res_phase[k, g_idx[idx[rp_i[mb]]]] = post[nc:][mb]
        elev[k, used] = el[idx]
        azim[k, used] = az[idx]
        if cfg.record_ambiguities:
            rec_omc[k, used] = omc_now[idx]
            for b in all_bands:
                rec_arc[k, used, b] = arc[nb * used + b]
        try:
            hh = np.hstack([-e[idx], np.ones((idx.size, 1))])
            dop = float(np.trace(np.linalg.inv(hh.T @ hh)[:3, :3])) if idx.size > 3 else -1.0
            sol.pdop[k] = np.sqrt(dop) if dop >= 0.0 else np.nan
        except np.linalg.LinAlgError:
            pass
        if ar_on and not riding:
            fix_last = resolve_epoch(k, x, p, used, arc, amb_n0, resolver, resolver_all, True)
            if cfg.hold_time is not None and cfg.mode == "kinematic":
                fixed_run = fixed_run + [int(common_ns[k])] if last_result is not None else []
                if len(fixed_run) >= cfg.hold_epochs and fixed_run[-1] - fixed_run[0] >= cfg.hold_time * 1e9:
                    x, p = last_result.x.copy(), last_result.cov(np.arange(x.size))
                    p = 0.5 * (p + p.T)
                    held = n_fixed + ambiguity_slots(used)
                    p[held, held] += cfg.hold_sigma ** 2
                    sol.info["held_epochs"] = sol.info.get("held_epochs", 0) + 1
        if smoothing:
            keep_epoch(k, x, p, x_pred, p_pred, total)
        reset_now.clear()

    leave_out_unseen()
    valid = sol.valid
    if smoothing and len(store) > 1:
        sol.info["forward_xyz"] = sol.xyz.copy()
        if ar_on:
            sol.info["forward_fixed"] = np.isfinite(fix_xyz[:, 0]) & valid
            fix_xyz[:], fix_cov[:], ar_n[:], ar_ratio[:], n_glo_fixed[:] = np.nan, np.nan, 0, np.nan, False
        n_glo_rejected = 0
        back, back_all = Resolver(cfg.ar, static=False), Resolver(cfg.ar, static=False)
        ridden = {}
        for k, act, xs, ps, (arc_k, n0_k) in _rts_smooth(store):
            if extra.size and act[-1] == extra[-1]:
                m = np.searchsorted(act, ride)
                ridden[k] = xs[m], ps[np.ix_(m, m)]
            sol.xyz[k] = xs[:3]
            sol.cov[k] = ps[:3, :3]
            sol.sigma[k] = np.sqrt(np.maximum(np.diag(ps[:3, :3]), 0.0))
            if ar_on:
                x_all, p_all = np.zeros(n_state), np.zeros((n_state, n_state))
                x_all[act] = xs
                p_all[np.ix_(act, act)] = ps
                resolve_epoch(k, x_all, p_all, np.where(np.isfinite(elev[k]))[0], arc_k, n0_k, back, back_all, False)
                if not np.trace(fix_cov[k]) <= cfg.smoothing_fix_sigma ** 2:
                    fix_xyz[k], fix_cov[k], ar_n[k], ar_ratio[k], n_glo_fixed[k] = np.nan, np.nan, 0, np.nan, False
        sol.info["smoothed"] = True
        if motion is not None:
            motion.smoothed(ridden)
        leave_out_unseen()
    if motion is not None:
        motion.fill(sol)
    float_final = (x[:3].copy(), p[:3, :3].copy()) if valid.any() else None
    if keep_arcs and done_slot and valid.any():
        # final position: the ambiguities of all arcs of the session together
        cur = np.where(amb_init & (amb_group >= 0))[0]
        slots = np.concatenate([cur, np.array(done_slot, dtype=int)])
        arcs = np.concatenate([arc[cur], np.array(done_arc, dtype=int)])
        n0 = np.concatenate([amb_n0[cur], np.array(done_n0, dtype=float)])
        ia = np.concatenate([n_fixed + cur, n_state + np.arange(len(done_slot))])
        c = ~is_fdma[slots]
        res = resolver.fix_direct(x, p, ia[c], slots[c], arcs[c], amb_group[slots[c]], amb_lam[slots[c]])
        ok = rates_known(slots)
        if fdma_groups and ok.sum() > c.sum():
            slots, arcs, n0, ia = slots[ok], arcs[ok], n0[ok], ia[ok]
            res_all = resolver_all.fix_direct(x, p, ia, slots, arcs, amb_group[slots], amb_lam[slots],
                                              fdma=fdma_args(slots, n0))
            if res_all is not None and (res is None or _consistent(res_all, res, cfg.glonass_consistency)):
                res = res_all
        if res is not None:
            fix_last = (res.x[:3].copy(), res.cov_position.copy())
            sol.info["final_ambiguities"] = {"fixed": res.n_fixed, "candidates": res.n_candidates, "ratio": res.ratio}
    if cfg.record_ambiguities:
        sol.extra["phase_omc"] = rec_omc
        sol.extra["ambiguities"] = rec_amb
        sol.extra["arcs"] = rec_arc
        sol.extra["frequencies"] = np.concatenate([pr.freq for pr in pairs])
    sol.info["estimate_troposphere"] = bool(est_zwd)
    sol.info["troposphere"] = tropo.model_name(troposphere) if cfg.correct_troposphere else "off"
    sol.info["estimate_ionosphere"] = bool(est_ion)
    sol.info["ionosphere_map"] = ionex is not None
    sol.info["rejected_observations"] = n_reject
    sol.info["ambiguity_resets"] = n_reset
    sol.info["frequencies"] = nb
    if single:
        sol.info["cycle_slips"] = n_slips
    sol.info["a_priori"] = x0
    sol.residuals = {"satellites": all_sats, "code": res_code, "phase": res_phase, "elevation": elev, "azimuth": azim}
    if ar_on:
        fixed = np.isfinite(fix_xyz[:, 0]) & valid
        sol.info["float_xyz"] = sol.xyz.copy()
        sol.info["float_sigma"] = sol.sigma.copy()
        sol.xyz[fixed] = fix_xyz[fixed]
        sol.cov[fixed] = fix_cov[fixed]
        sol.sigma[fixed] = np.sqrt(np.maximum(np.diagonal(fix_cov[fixed], axis1=1, axis2=2), 0.0))
        sol.extra["fixed"] = fixed
        sol.extra["n_fixed"] = ar_n
        sol.extra["ratio"] = ar_ratio
        n_valid = int(valid.sum())
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": int(fixed.sum()),
            "fix_rate": float(fixed.sum() / n_valid) if n_valid else 0.0,
            "groups": group_names,
            "searches": resolver.n_searches + resolver_all.n_searches,
        }
        sol.extra["glonass_fixed"] = n_glo_fixed & fixed
    elif cfg.ambiguity_resolution:
        sol.info["ambiguity_resolution"] = {
            "fixed_epochs": 0, "fix_rate": 0.0, "groups": group_names,
            "note": "the receivers have no common phase signals with integer double differences",
        }
    if fdma_groups:
        gl = {}
        for g, info in fdma_groups.items():
            entry = {"band": info["band"], "signals": (info["rover"], info["base"]), "source": info["source"],
                     "a_priori": info["a_priori"], "confirmed": bool(confirmed[g]),
                     "rate": None if not np.isfinite(ifb_rate[g]) else float(ifb_rate[g])}
            if g in calibrators:
                est = calibrators[g].estimate()
                if est is not None:
                    entry.update({"estimate": float(est.rate), "rms": float(est.rms), "contrast": float(est.contrast),
                                  "epochs": est.epochs, "span": est.span, "accepted": est.accepted})
            gl[group_names[g]] = entry
        sol.info["glonass"] = gl
        sol.info["glonass_rejected_epochs"] = n_glo_rejected
    if float_final is not None:
        if cfg.mode == "static":
            sol.final_xyz, sol.final_cov = float_final
            if ar_on:
                sol.info["float_final_xyz"] = float_final[0]
                sol.info["final_fixed"] = fix_last is not None
                if fix_last is not None:
                    sol.final_xyz, sol.final_cov = fix_last
        if moving:
            vector = sol.xyz - track_b - way
            sol.extra.update({"baseline": vector, **attitude.direction(vector, sol.cov, track_b), "time_offset": time_offset})
            sol.info["moving_base"] = True
            contradicting = [v for v, bad in lengths if bad]
            if len(contradicting) > max(10, 0.5 * len(lengths)):
                warnings.warn(f"the given distance between the antennas, {cfg.baseline_length:.3f} m, does not agree with the "
                              f"observations, which give {np.median(contradicting):.3f} m", stacklevel=2)
        else:
            best = sol.final_xyz if sol.final_xyz is not None else sol.position
            sol.info["baseline"] = best - xb
            sol.info["baseline_length"] = float(np.linalg.norm(best - xb))
    return sol


def _consistent(res_all, res, limit: float) -> bool:
    """Whether the fixed position with GLONASS agrees with the one without."""
    return glo.consistent(res_all, res, limit)


def _code_step(v, e, idx, code_sig, group):
    """One weighted least-squares step of the rover position on the observed
    minus computed code differences ``v`` (all frequencies), with one clock per
    frequency and ``group`` (constellation)."""
    nb = v.shape[1]
    names, g = np.unique(group[idx], return_inverse=True)
    clocks = np.zeros((idx.size * nb, names.size * nb))
    clocks[np.arange(idx.size * nb), (g[:, None] * nb + np.arange(nb)).ravel()] = 1.0
    h = np.hstack([-np.repeat(e[idx], nb, axis=0), clocks])
    y = v[idx].reshape(-1)
    w = np.repeat(1.0 / code_sig[idx], nb)
    dx, _, rank, _ = np.linalg.lstsq(h * w[:, None], y * w, rcond=None)
    if rank < h.shape[1] or not np.isfinite(dx).all() or np.linalg.norm(dx[:3]) > 1e6:
        return np.zeros(3)
    return dx[:3]
