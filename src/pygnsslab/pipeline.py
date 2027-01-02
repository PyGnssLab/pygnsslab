"""High-level processing functions tying readers, download and engines
together.

Typical use::

    from pygnsslab import pipeline
    sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")
    print(sol.summary())
"""

from __future__ import annotations

import datetime
import warnings
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

import numpy as np

from . import extensions, gtime
from ._renamed import old_order, renamed_arguments
from .constants import C
from .download import Downloader, DownloadError, say_if_silent
from .io import read_as
from .io.antex import Antex, CombinedAntex
from .io.bias import BiasData
from .io.erp import ERP
from .io.rinex_nav import NavData
from .io.rinex_obs import ObsData
from .orbits.broadcast import BroadcastEphemeris
from .orbits.precise import PreciseEphemeris
from .positioning.ambiguity import ARConfig
from .positioning.ppp import PPPConfig, ppp
from .positioning.relative import RelativeConfig, relative
from .positioning.solution import PositionSolution
from .positioning.spp import SPPConfig, spp, start_positions

PathLike = Union[str, Path]


@dataclass
class Products:
    """Precise products loaded into memory."""

    ephemeris: PreciseEphemeris
    antex: Optional[Antex] = None
    bias: Optional[BiasData] = None
    erp: Optional[ERP] = None
    attitude: Optional[object] = None
    files: Dict[str, object] = field(default_factory=dict)


def _as_list(x) -> List:
    if x is None:
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _load(content: str, value):
    """Files are read with the reader of their format, also a registered one
    (:data:`pygnsslab.extensions.formats`); an object that was read before
    is returned as it is."""
    files = _as_list(value)
    if files and all(isinstance(f, (str, Path)) for f in files):
        return read_as(content, *files)
    return value


def _broadcast(nav):
    """Ephemeris object and navigation data of navigation files, of loaded
    data or of an own ephemeris (object with ``state``)."""
    data = _load("navigation", nav)
    if hasattr(data, "state"):
        return data, getattr(data, "nav", None)
    return BroadcastEphemeris(data), data


def load_products(
    sp3: Union[PathLike, Sequence[PathLike]],
    clk: Union[PathLike, Sequence[PathLike], None] = None,
    antex: Optional[PathLike] = None,
    bias: Union[PathLike, Sequence[PathLike], None] = None,
    erp: Union[PathLike, Sequence[PathLike], None] = None,
    attitude: Union[PathLike, Sequence[PathLike], None] = None,
    satellite_antex: Optional[PathLike] = None,
    check_attitude: bool = True,
) -> Products:
    """Read precise products from files.

    Instead of file names loaded objects can be given: every argument
    accepts what :data:`pygnsslab.extensions.CONTENTS` says, ``sp3`` also an own
    ephemeris (object with ``has`` and ``state``, then without ``clk``).

    Several SP3 / clock / ERP / attitude files (e.g. three consecutive
    days) may be given; they are merged.  ``satellite_antex`` is an ANTEX
    file from which the satellite antennas are taken instead of ``antex``
    (the version the products were computed with, see
    :meth:`pygnsslab.download.Downloader.antex`).

    With ``check_attitude`` the attitude quaternions are compared with the
    orbit (:meth:`pygnsslab.io.orbex.Orbex.nadir_misalignment`): if the
    body +z axis does not point to the Earth (median misalignment above
    10 degrees) the file was misread, a warning is issued and the nominal
    attitude is used instead (``files["attitude_rejected"]`` holds the
    angle).
    """
    orbit = _load("orbits", sp3)
    clock = _load("clocks", clk) if _as_list(clk) else None
    atx = _load("antennas", antex) if antex else None
    if satellite_antex:
        sat_atx = _load("antennas", satellite_antex)
        atx = CombinedAntex(atx, sat_atx) if atx is not None else sat_atx
    att = None
    if _as_list(attitude):
        att = _load("attitude", attitude)
    rejected = None
    if check_attitude and hasattr(att, "nadir_misalignment") and not hasattr(orbit, "state"):
        angle = att.nadir_misalignment(orbit)
        if np.isfinite(angle) and angle > 10.0:
            warnings.warn(
                f"attitude quaternions do not point the satellites to the Earth "
                f"(median misalignment {angle:.1f} deg); using the nominal attitude",
                stacklevel=2,
            )
            att, rejected = None, angle
    return Products(
        ephemeris=orbit if hasattr(orbit, "state") else PreciseEphemeris(orbit, clock),
        antex=atx,
        bias=_load("biases", bias) if _as_list(bias) else None,
        erp=_load("earth rotation", erp) if _as_list(erp) else None,
        attitude=att,
        files={
            "sp3": _as_list(sp3), "clk": _as_list(clk), "antex": antex, "bias": _as_list(bias),
            "erp": _as_list(erp), "attitude": _as_list(attitude), "satellite_antex": satellite_antex,
            **({"attitude_rejected": rejected} if rejected is not None else {}),
        },
    )


@renamed_arguments(gpt="troposphere")
def ppp_files(
    obs: Union[PathLike, ObsData],
    sp3,
    clk=None,
    antex=None,
    bias=None,
    erp=None,
    blq=None,
    config: Optional[PPPConfig] = None,
    initial_position=None,
    troposphere=None,
    attitude=None,
    satellite_antex=None,
    second_order=None,
) -> PositionSolution:
    """PPP of one observation file with products given as file paths.

    ``troposphere`` is the name of a model (:data:`TROPOSPHERE_MODELS`, its files are downloaded), a GPT2w or GPT3 grid file, or a loaded
    model (:class:`~pygnsslab.models.gpt.GPT2w`,
    :class:`~pygnsslab.models.gpt.GPT3`,
    :class:`~pygnsslab.models.vmf3.VMF3Grid`,
    :class:`~pygnsslab.models.vmf3.VMF3Sites`, or the result of
    :func:`troposphere_model`); without it the Niell mapping functions and a
    standard atmosphere are used.  ``attitude`` (ORBEX) and
    ``satellite_antex`` are optional and matter for ambiguity resolution,
    see :func:`load_products`.  ``second_order`` is an IONEX file (or loaded
    maps) for the correction of the second-order effect of the ionosphere.
    """
    data = _load("observations", obs)
    prod = load_products(sp3, clk, antex, bias, erp, attitude, satellite_antex)
    blq_rec = _station_blq(blq, data.header.station) if blq is not None else None
    troposphere = _a_priori(troposphere, data.epochs)
    sol = ppp(
        data, prod.ephemeris, prod.antex, prod.bias, prod.erp, blq_rec, config, initial_position, troposphere,
        attitude=prod.attitude, second_order=_tec_map(second_order),
    )
    sol.info["station"] = data.header.station
    sol.info["files"] = prod.files
    return sol


def _tec_map(source, date=None, downloader=None):
    """TEC maps of an IONEX file, loaded maps, or ``True``: those of CODE for
    the day."""
    if source is True:
        source = downloader.ionex(date)
    return _load("ionosphere maps", source) or None


_GPT_CACHE: Dict[str, object] = {}


def _load_gpt(path):
    """Read a GPT2w or GPT3 grid once per process (the type is recognised
    from the number of columns)."""
    from .models.gpt import GPT2w

    key = str(path)
    if key not in _GPT_CACHE:
        _GPT_CACHE[key] = GPT2w.read(path)
    return _GPT_CACHE[key]


def _a_priori(troposphere, epochs):
    """Troposphere model of the functions that work with files: a loaded model, the name of a model (downloaded for the days of the
    observations), or a GPT2w or GPT3 grid file."""
    if isinstance(troposphere, str) and troposphere.lower() in extensions.troposphere.names():
        days = epochs[[0, -1]].astype("datetime64[D]")
        return troposphere_model(troposphere, epochs[0], **({} if days[0] == days[1] else dict(start=epochs[0], end=epochs[-1])))
    if isinstance(troposphere, (str, Path)):
        return _load_gpt(troposphere)
    return troposphere


def _station_blq(blq, station: str):
    """Accept BLQ coefficients as a file path, a parsed table or one record;
    warns if a table does not contain the station."""
    blq = _load("ocean loading", blq)
    if isinstance(blq, dict) and "amplitude" in blq:
        return blq
    if isinstance(blq, dict):
        record = blq.get(station.upper()[:4])
        if record is None:
            import warnings

            warnings.warn(f"no ocean loading coefficients for station {station[:4]!r}: ocean loading is not applied")
        return record
    return None


def default_campaign(systems: str) -> str:
    """CODE solution covering the requested constellations: the operational
    one for GPS/GLONASS/Galileo, the MGEX one otherwise."""
    return "OPS" if set(systems) <= set("GRE") else "MGX"


#: product line used for ambiguity resolution when none is given: the
#: all-frequency rapid products of Wuhan University (orbits, phase clocks
#: and observable-specific code and phase biases of GPS, Galileo and
#: BeiDou-3), available from NASA CDDIS (Earthdata login required)
AR_PRODUCTS = ("WUM", "MGX", "RAP")


def resolve_products(
    date,
    systems: str = "G",
    ambiguity_resolution: bool = False,
    ac: Optional[str] = None,
    campaign: Optional[str] = None,
    solution: Optional[str] = None,
    downloader: Optional[Downloader] = None,
):
    """Choose and download the product line for PPP.

    With ``ac=None`` the CODE products are used for float PPP.  For
    ambiguity resolution the Wuhan University all-frequency products
    (:data:`AR_PRODUCTS`) are taken; they come from CDDIS, so without an
    Earthdata login, or if they are not available for the day, the CODE
    products are used instead (with a warning).

    Returns ``(files, (ac, campaign, solution))`` where ``files`` is the
    dictionary of :meth:`Downloader.ppp_products`.
    """
    dl = downloader or Downloader()
    if ac is None and ambiguity_resolution:
        if dl.http.has_earthdata_login:
            w_ac, w_campaign, w_solution = AR_PRODUCTS
            w_campaign = campaign or w_campaign
            w_solution = solution or w_solution
            try:
                files = dl.ppp_products(date, w_ac, w_campaign, w_solution, ambiguity_resolution=True)
                if files.get("clk") is not None and files.get("bias") is not None:
                    return files, (w_ac, w_campaign, w_solution)
                problem = "clock or bias file missing"
            except DownloadError as exc:
                problem = str(exc)
            warnings.warn(f"Wuhan all-frequency products not available ({problem}); using CODE final products")
        else:
            warnings.warn(
                "no NASA Earthdata login (~/.netrc or EARTHDATA_USERNAME / EARTHDATA_PASSWORD): the Wuhan "
                "all-frequency products cannot be downloaded from CDDIS, using CODE final products for "
                "ambiguity resolution"
            )
        campaign = solution = None
    ac = ac or "COD"
    if campaign is None:
        campaign = default_campaign(systems) if ac.upper() == "COD" else ("MGX" if ac.upper() == "WUM" else "OPS")
    if solution is None:
        solution = "RAP" if ac.upper() == "WUM" else "FIN"
    files = dl.ppp_products(date, ac, campaign, solution, ambiguity_resolution=ambiguity_resolution)
    return files, (ac.upper(), campaign, solution)


def ppp_auto(
    station: str,
    date,
    systems: str = "G",
    mode: str = "static",
    ac: Optional[str] = None,
    campaign: Optional[str] = None,
    solution: Optional[str] = None,
    config: Optional[PPPConfig] = None,
    downloader: Optional[Downloader] = None,
    obs: Union[PathLike, ObsData, None] = None,
    blq=None,
    troposphere: str = "vmf3",
    ambiguity_resolution: Optional[bool] = None,
    glonass_biases: Union[PathLike, Sequence[PathLike], None] = None,
    second_order: Union[bool, PathLike] = False,
) -> PositionSolution:
    """Download everything needed and run PPP for one station and day.

    Parameters
    ----------
    station : station id (``"WTZR"`` or ``"WTZR00DEU"``)
    date : day to process
    systems, mode : shortcuts for the corresponding :class:`PPPConfig`
        fields (ignored if ``config`` is given)
    ac, campaign, solution : product line, e.g. ``("COD", "OPS", "FIN")`` or
        ``("IGS", "OPS", "FIN")``; ``campaign`` defaults to the one that
        covers the requested constellations.  By default (``ac=None``) the
        CODE final products are used for float PPP and the Wuhan
        all-frequency products for ambiguity resolution, see
        :func:`resolve_products`
    obs : use this observation file instead of downloading one
    blq : ocean loading coefficients: BLQ file, parsed table or record of the
        station; ``True`` downloads those of the stations that CODE processes
        (:meth:`Downloader.ocean_loading`)
    troposphere : a priori troposphere model, see :func:`troposphere_model`:
        ``"vmf3"`` (default; VMF3 grid + GRAD gradients, files of the day from
        TU Wien), ``"vmf3-site"`` (site-wise VMF3 for listed stations),
        ``"gpt3"`` (empirical, VMF3 mapping + gradients), ``"gpt2w"``
        (empirical, VMF1 mapping) or ``"niell"`` (standard
        atmosphere + Niell, no file)
    ambiguity_resolution : resolve the integer ambiguities (overrides the
        field of ``config``); needs products with satellite phase biases
        such as the Wuhan all-frequency or the CODE final ones.  The
        satellite attitude file and the ANTEX version of the time are
        downloaded in addition.
    glonass_biases : SINEX-BIAS file(s) with GLONASS satellite phase biases
        (:func:`glonass_biases`, estimated for the same day and product
        line); they are read together with the biases of the product, so
        that GLONASS ambiguities are fixed too (``config.glonass_ar``).
        The GLONASS channel numbers missing in the observation header are
        taken from the broadcast navigation file of the day.
    second_order : correct the second-order effect of the ionosphere with the
        final TEC maps of CODE (``True``) or with the given IONEX file
    """
    dl = downloader or Downloader()
    cfg = config or PPPConfig(systems=systems, mode=mode)
    if ambiguity_resolution is not None and ambiguity_resolution != cfg.ambiguity_resolution:
        from dataclasses import replace

        cfg = replace(cfg, ambiguity_resolution=bool(ambiguity_resolution))
    files, (ac, campaign, solution) = resolve_products(
        date, cfg.systems, cfg.ambiguity_resolution, ac, campaign, solution, dl
    )
    obs_path = obs if obs is not None else dl.obs(station, date)
    bias_files = _as_list(files.get("bias"))
    if glonass_biases is not None:
        bias_files = bias_files + _as_list(glonass_biases)
    if "R" in cfg.systems:
        obs_path = _load("observations", obs_path)
        _fill_glonass_channels(obs_path, date, dl)
    model = troposphere_model(troposphere, date, dl)
    sol = ppp_files(
        obs_path, files["sp3"], files.get("clk"), files.get("antex"), bias_files or None, files.get("erp"),
        blq=dl.ocean_loading() if blq is True else blq, config=cfg, troposphere=model, attitude=files.get("attitude"),
        satellite_antex=files.get("satellite_antex"), second_order=_tec_map(second_order, date, dl),
    )
    sol.info["products"] = f"{ac} {campaign} {solution}"
    return sol


def water_vapour_auto(
    station: str,
    date,
    systems: str = "GE",
    config: Optional[PPPConfig] = None,
    downloader: Optional[Downloader] = None,
    obs: Union[PathLike, ObsData, None] = None,
    troposphere: str = "vmf3",
    met: Union[bool, PathLike] = False,
    **kwargs,
):
    """Precipitable water vapour above a station for one day.

    Static PPP with smoothing gives the zenith total delay,
    :func:`pygnsslab.atmosphere.water_vapour` converts it.  Ambiguity
    resolution does not improve the zenith delay and is off by default.

    Parameters
    ----------
    station, date, systems, config, downloader, obs, troposphere : as in
        :func:`ppp_auto`, to which further arguments (``ac``, ``blq``, ...)
        are passed on
    met : take the pressure from a RINEX meteorological file: ``True``
        downloads the file of the station, or the path of a file.  By default
        the pressure is that of the troposphere model (weather model grid).

    Returns ``(water_vapour, solution)``.
    """
    from .atmosphere import water_vapour

    dl = downloader or Downloader()
    cfg = config or PPPConfig(systems=systems, mode="static", smoothing=True)
    model = troposphere_model(troposphere, date, dl)
    if met is True:
        met = dl.met(station, date)
    data = _load("meteorology", met) if met else None
    sol = ppp_auto(station, date, config=cfg, downloader=dl, obs=obs, troposphere=model, **kwargs)
    sol.info["station"] = sol.info.get("station") or station.upper()[:4]
    return water_vapour(sol, model, troposphere_model("gpt3", date, dl), data), sol


def ionosphere_auto(
    station: str,
    date,
    systems: str = "GE",
    calibration: str = "map",
    config=None,
    downloader: Optional[Downloader] = None,
    obs: Union[PathLike, ObsData, None] = None,
    elevation_mask: float = 20.0,
    **kwargs,
):
    """Total electron content above a station for one day.

    Uncombined static PPP on two frequencies gives the slant delays,
    :func:`pygnsslab.atmosphere.total_electron_content` separates the receiver
    biases: ``calibration`` is ``"map"`` (CODE global ionosphere map of the
    day) or ``"local"`` (only the data of the station).  Further arguments go to :func:`ppp_uc_auto`.

    Returns ``(total_electron_content, solution)``.
    """
    from .atmosphere import total_electron_content
    from .positioning.ppp_uc import UCPPPConfig

    if calibration not in ("local", "map"):
        raise ValueError("calibration must be 'local' or 'map'")
    dl = downloader or Downloader()
    # the slant delays must be free to follow a disturbed ionosphere
    cfg = config or UCPPPConfig(systems=systems, mode="static", frequencies=2, iono_noise=0.05)
    sol = ppp_uc_auto(station, date, config=cfg, downloader=dl, obs=obs, **kwargs)
    sol.info["station"] = sol.info.get("station") or station.upper()[:4]
    source = read_as("ionosphere maps", dl.ionex(date)) if calibration == "map" else "local"
    return total_electron_content(sol, source, elevation_mask), sol


def _fill_glonass_channels(obs: ObsData, date, dl: Downloader) -> None:
    """Complete the GLONASS channel numbers of an observation header from
    the broadcast navigation file of the day (headers often list only the
    satellites tracked at the start of the file)."""
    from .positioning.glonass import channel_table

    try:
        nav = read_as("navigation", dl.nav(date))
    except (DownloadError, OSError) as exc:
        warnings.warn(f"no broadcast navigation file for the GLONASS channel numbers ({exc})")
        return
    obs.header.glonass_slots = channel_table(obs.header, nav)


def _own_series_row(engine, station: str, date, dl: Downloader, min_hours: float) -> tuple:
    """Position of one station and day from an own engine."""
    sol = extensions.engines.resolve(engine)(station, date, downloader=dl)
    if not sol.valid.any():
        raise ValueError("no position")
    used = sol.epochs[sol.valid]
    hours = (used[-1] - used[0]) / np.timedelta64(3600, "s")
    if hours < min_hours:
        raise ValueError(f"only {hours:.1f} hours of data")
    sigma = np.sqrt(np.diag(sol.final_cov)) if sol.final_cov is not None else np.nanmedian(sol.sigma[sol.valid], axis=0)
    return (used[0] + (used[-1] - used[0]) // 2, sol.position, sigma, bool(sol.info.get("final_fixed", False)),
            str(sol.info.get("antenna_type", "")), str(sol.info.get("receiver_type", "")))


def _series_day(args):
    """All stations of one day of :func:`coordinate_series` (module level for
    multiprocessing); the products are read once."""
    date, stations, cfg, line, troposphere, blq, cache, min_hours, second_order, engine, archive = args
    dl = Downloader(cache, archive=archive) if cache else Downloader(archive=archive)
    out = []
    try:
        if engine is not None:
            files = {}
        else:
            files, _ = resolve_products(date, cfg.systems, cfg.ambiguity_resolution, *line, dl)
            prod = load_products(files["sp3"], files.get("clk"), files.get("antex"), files.get("bias"), files.get("erp"),
                                 files.get("attitude"), files.get("satellite_antex"))
            model = troposphere_model(troposphere, date, dl)
            maps = _tec_map(second_order, date, dl)
    except Exception as exc:
        return date, [(s, None, f"{type(exc).__name__}: {exc}") for s in stations]
    for station in stations:
        try:
            if engine is not None:
                out.append((station, _own_series_row(engine, station, date, dl, min_hours), None))
                continue
            obs = read_as("observations", dl.obs(station, date))
            sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, _station_blq(blq, station) if blq else None,
                      cfg, None, model, attitude=prod.attitude, second_order=maps)
            if sol.final_xyz is None:
                raise ValueError("no position")
            used = sol.epochs[sol.valid]
            hours = (used[-1] - used[0]) / np.timedelta64(3600, "s")
            if hours < min_hours:
                raise ValueError(f"only {hours:.1f} hours of data")
            row = (used[0] + (used[-1] - used[0]) // 2, sol.final_xyz, np.sqrt(np.diag(sol.final_cov)),
                   bool(sol.info.get("final_fixed", False)), obs.header.antenna_type, obs.header.receiver_type)
            out.append((station, row, None))
        except Exception as exc:             # a missing or bad file must not stop the series
            out.append((station, None, f"{type(exc).__name__}: {exc}"))
    return date, out


def coordinate_series(
    stations: Union[str, Sequence[str]],
    dates: Sequence,
    directory: Optional[PathLike] = None,
    systems: str = "GE",
    config: Optional[PPPConfig] = None,
    ac: Optional[str] = "COD",
    campaign: Optional[str] = None,
    solution: Optional[str] = None,
    troposphere: str = "vmf3",
    blq=True,
    second_order: bool = False,
    min_hours: float = 12.0,
    jobs: int = 1,
    downloader: Optional[Downloader] = None,
    progress=None,
    engine=None,
):
    """Daily static positions of stations over many days.

    Every day is processed with static PPP with ambiguity resolution and the
    same products (CODE final by default), so that the series is homogeneous.

    Parameters
    ----------
    stations : one station id, or several, which share the products of a day
    dates : days to process, see :func:`series_dates`
    directory : the positions are written to ``<station>.csv`` in this
        directory after every day; days that are already there are not
        processed again, so that an interrupted run or one that is extended
        by new days continues
    config : :class:`PPPConfig`; default: static, ``systems``, ambiguities
        resolved, one epoch every two minutes
    ac, campaign, solution, troposphere : as in :func:`ppp_auto`.  Do not mix
        products of different reference frames: CODE changed from IGb14 to IGS20
        on 2022-11-27
    blq : ocean loading coefficients as in :func:`ppp_auto` (default: downloaded)
    second_order : correct the second-order effect of the ionosphere
    min_hours : days with shorter sessions are left out [h]
    jobs : days processed in parallel (processes; on macOS and Windows call
        this from under ``if __name__ == "__main__":``)
    progress : called as ``progress(date, station, error_or_None)``
    engine : own engine (name or function, :data:`pygnsslab.extensions.engines`),
        called as ``engine(station, date, downloader=...)`` instead of the
        static PPP described above

    Returns a :class:`~pygnsslab.timeseries.CoordinateSeries`, or for several
    stations a dictionary of them; ``failed`` lists the days without a position.
    """
    from .timeseries import CoordinateSeries

    single = isinstance(stations, str)
    names = [stations] if single else list(stations)
    ids = {s: s.upper()[:4] for s in names}
    dl = downloader or Downloader()
    cfg = config or PPPConfig(systems=systems, mode="static", ambiguity_resolution=True, interval=120.0)
    if cfg.mode != "static":
        raise ValueError("a coordinate series needs static positions")
    if blq is True:
        blq = dl.ocean_loading()
    blq = _load("ocean loading", blq)
    days = [np.datetime64(gtime.to_datetime64(d), "D") for d in dates]
    rows: Dict[str, list] = {s: [] for s in names}
    paths = {}
    if directory is not None:
        Path(directory).mkdir(parents=True, exist_ok=True)
        for s in names:
            paths[s] = Path(directory) / f"{ids[s]}.csv"
            if paths[s].exists() and paths[s].stat().st_size > 60:
                old = CoordinateSeries.read_csv(paths[s])
                rows[s] = [(old.epochs[i], old.xyz[i], old.sigma[i], old.fixed[i], old.antenna[i], old.receiver[i])
                           for i in range(len(old))]
    done = {s: {np.datetime64(r[0], "D") for r in rows[s]} for s in names}
    cache, archive = str(dl.cache_dir), getattr(dl, "archive", "bkg")
    tasks = [(str(d), todo, cfg, (ac, campaign, solution), troposphere, blq, cache, min_hours, second_order, engine, archive)
             for d in days for todo in [[s for s in names if d not in done[s]]] if todo]
    failed: Dict[str, Dict[str, str]] = {s: {} for s in names}

    def series(s):
        cols = [np.array([r[k] for r in rows[s]]) for k in range(6)]
        return CoordinateSeries(ids[s], *cols, failed=failed[s])

    def collect(result):
        date, found = result
        for s, row, err in found:
            if row is not None:
                rows[s].append(row)
                if s in paths:
                    series(s).write_csv(paths[s])
            else:
                failed[s][date] = err
            if progress is not None:
                progress(date, s, err)

    if jobs > 1 and len(tasks) > 1:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        with ProcessPoolExecutor(jobs) as pool:
            for job in as_completed([pool.submit(_series_day, t) for t in tasks]):
                collect(job.result())
    else:
        for t in tasks:
            collect(_series_day(t))
    out = {}
    for s in names:
        if not rows[s]:
            why = next(iter(failed[s].values()), "no days")
            if single:
                raise DownloadError(f"no position of {s}: {why}")
            continue
        out[s] = series(s)
    return out[names[0]] if single else out


def series_dates(start, end, every: Union[int, str] = 1) -> List[np.datetime64]:
    """Days from ``start`` to ``end`` (inclusive), every so many days, or the
    same day of every month with ``every="month"``."""
    a, b = (np.datetime64(gtime.to_datetime64(d), "D") for d in (start, end))
    if every == "month":
        first, day = a.astype("datetime64[M]"), int((a - a.astype("datetime64[M]")).astype(int))
        months = np.arange(first, b.astype("datetime64[M]") + np.timedelta64(1, "M"), np.timedelta64(1, "M"))
        last = (months + np.timedelta64(1, "M")).astype("datetime64[D]") - np.timedelta64(1, "D")
        out = np.minimum(months.astype("datetime64[D]") + np.timedelta64(day, "D"), last)
        return [d for d in out if a <= d <= b]
    return list(np.arange(a, b + np.timedelta64(1, "D"), np.timedelta64(int(every), "D")))


def _network_station(args):
    """One station of :func:`glonass_biases` (module level for multiprocessing)."""
    from .positioning.glonass_bias import station_arcs

    station, date, files, channels, cfg, troposphere, cache = args
    dl = Downloader(cache) if cache else Downloader()
    try:
        obs = read_as("observations", dl.obs(station, date))
        obs.header.glonass_slots = {**channels, **obs.header.glonass_slots}
        model = troposphere_model(troposphere, date, dl)
        sol = ppp_files(
            obs, files["sp3"], files.get("clk"), files.get("antex"), files.get("bias"), files.get("erp"), config=cfg,
            troposphere=model, attitude=files.get("attitude"), satellite_antex=files.get("satellite_antex"),
        )
    except Exception as exc:  # one bad station must not stop the network
        return station, None, f"{type(exc).__name__}: {exc}"
    arcs = station_arcs(sol, obs.header.station or station, obs.header.receiver_type)
    if arcs is None:
        return station, None, "no GLONASS arcs (or the GPS/Galileo fix failed)"
    return station, arcs, None


def glonass_biases(
    stations: Sequence[str],
    date,
    ac: str = "WUM",
    campaign: str = "MGX",
    solution: str = "RAP",
    step: float = 3600.0,
    jobs: int = 1,
    output: Optional[PathLike] = None,
    window: float = 300.0,
    downloader: Optional[Downloader] = None,
    troposphere: str = "vmf3",
    progress=None,
):
    """Estimate GLONASS satellite phase biases for PPP ambiguity resolution
    from a network of stations (:mod:`pygnsslab.positioning.glonass_bias`).

    Every station is processed with static 24 h PPP (GPS, GLONASS, Galileo;
    GPS and Galileo fixed) with the product line ``ac, campaign, solution``,
    which must have phase biases for GPS and Galileo; the GLONASS arcs of
    all stations then give the satellite biases.  About 30 stations with
    Septentrio, Leica or Javad receivers spread over a continent are
    enough; 70 EPN stations were used in the validation
    (``docs/glonass.md``).

    Parameters
    ----------
    stations : station ids (``"WTZR"`` or ``"WTZR00DEU"``)
    date : day to process
    step : spacing of the narrow-lane bias knots [s]
    jobs : stations processed in parallel (processes; on macOS and Windows
        call this from under ``if __name__ == "__main__":``)
    output : write the biases to this SINEX-BIAS file (``.gz`` compressed)
    window : length of the bias windows in that file [s]
    troposphere : a priori troposphere model (see :func:`troposphere_model`)
    progress : called as ``progress(station, error_or_None)`` after each
        station

    Returns
    -------
    :class:`~pygnsslab.positioning.glonass_bias.GlonassBiases`; the
    stations that failed are listed in ``info["failed"]``.
    """
    from .positioning.ambiguity import ARConfig
    from .positioning.glonass import channel_table
    from .positioning.glonass_bias import estimate_glonass_biases

    if isinstance(stations, (str, np.datetime64, datetime.date)):
        old_order("glonass_biases()", "stations, date")
        stations, date = date, stations
    dl = downloader or Downloader()
    files = dl.ppp_products(date, ac, campaign, solution, ambiguity_resolution=True)
    if files.get("bias") is None or files.get("clk") is None:
        raise DownloadError(f"{ac} {campaign} {solution}: clock or bias file missing for {date}")
    channels = channel_table(read_as("navigation", dl.nav(date)))
    # GLONASS float, GPS and Galileo fixed; a nearly constant inter-system
    # bias ties the GLONASS arcs of different hours together
    cfg = PPPConfig(systems="GER", mode="static", ambiguity_resolution=True, record_arcs=True, glonass_ar=False,
                    isb_noise=1e-5, ar=ARConfig(min_arc_time=600.0))
    cache = str(dl.cache_dir)
    tasks = [(st, date, files, channels, cfg, troposphere, cache) for st in stations]
    results = []
    if jobs > 1:
        import multiprocessing as mp

        # the platform's default start method: "fork" on Linux works from
        # any script; with "spawn" (macOS, Windows) the calling script needs
        # an ``if __name__ == "__main__":`` guard
        with mp.get_context().Pool(jobs) as pool:
            for r in pool.imap_unordered(_network_station, tasks):
                results.append(r)
                if progress is not None:
                    progress(r[0], r[2])
    else:
        for t in tasks:
            r = _network_station(t)
            results.append(r)
            if progress is not None:
                progress(r[0], r[2])
    arcs = [r[1] for r in sorted(results, key=lambda r: r[0]) if r[1] is not None]
    gb = estimate_glonass_biases(arcs, step=step, products=f"{ac.upper()}0{campaign.upper()}{solution.upper()}")
    gb.info["failed"] = {r[0]: r[2] for r in results if r[1] is None}
    if output is not None:
        gb.write_sinex_bias(output, window=window)
    return gb


def spp_files(
    obs: Union[PathLike, ObsData],
    nav: Union[PathLike, Sequence[PathLike], NavData],
    config: Optional[SPPConfig] = None,
    ionex=None,
    velocity: bool = False,
) -> PositionSolution:
    """Single point positioning with broadcast ephemerides from files.

    ``ionex`` (a file path or loaded maps) is needed for
    ``SPPConfig(ionosphere="ionex")``.  ``velocity``: also compute the velocity
    from the Doppler observations
    (:func:`~pygnsslab.positioning.velocity.doppler_velocity`).
    """
    data = _load("observations", obs)
    eph, navd = _broadcast(nav)
    ionex = _load("ionosphere maps", ionex)
    sol = spp(data, eph, navd, config, ionex=ionex)
    if velocity:
        _add_velocity(data, eph, sol, config.systems if config else "GREC", navd)
    sol.info["station"] = data.header.station
    return sol


def _add_velocity(obs, ephemeris, solution, systems: str, nav=None) -> None:
    from .positioning.velocity import VelocityConfig, doppler_velocity

    channels = dict(obs.header.glonass_slots)
    if nav is not None:
        for sat, number in nav.glonass_channels().items():
            channels.setdefault(sat, number)
    doppler_velocity(obs, ephemeris, solution, VelocityConfig(systems=systems), channels)


def _missing_epochs(epochs: np.ndarray, start, end) -> np.ndarray:
    """Epochs that are absent between two others, as in a tunnel, in the usual interval."""
    e = epochs.astype("datetime64[ns]").astype(np.int64)
    if e.size < 3:
        return epochs[:0]
    step = int(np.median(np.diff(e)))
    out = [np.arange(a + step, b - step // 2, step) for a, b in zip(e[:-1], e[1:]) if b - a > 1.5 * step]
    found = np.concatenate(out).astype("datetime64[ns]") if out else epochs[:0]
    return found[(found >= start) & (found <= end)]


@renamed_arguments(gpt="troposphere")
def ins_files(
    rover: Union[PathLike, ObsData],
    imu,
    base: Union[PathLike, ObsData, None] = None,
    nav=None,
    sp3=None,
    clk=None,
    base_position=None,
    antex=None,
    bias=None,
    erp=None,
    attitude=None,
    satellite_antex=None,
    config: Union[RelativeConfig, PPPConfig, None] = None,
    ins=None,
    coupling: str = "tight",
    troposphere=None,
) -> PositionSolution:
    """Trajectory of a vehicle from a GNSS receiver and an inertial measurement unit (IMU).

    With the observations of a ``base`` station the vehicle is positioned relative to it; without one by precise
    point positioning, which needs precise products (``sp3``, ``clk`` ... as in :func:`ppp_files`).

    Parameters
    ----------
    rover, base, nav, sp3, clk, base_position, antex, troposphere : as in :func:`relative_files`; without a base ``nav`` gives only the
        frequency channels of GLONASS, if the header of the observations does not contain them
    bias, erp, attitude, satellite_antex : as in :func:`ppp_files`, only without a base
    imu : :class:`~pygnsslab.io.imu.ImuData` in the axes forward, right, down (:func:`~pygnsslab.io.imu.read_imu`), or
        a file whose header names the columns and whose axes are forward, right, down
    config : options of the engine, ``RelativeConfig`` or ``PPPConfig`` (default: GPS, GLONASS and Galileo,
        for PPP with ambiguity resolution and ``ARConfig.fast()``); ``smoothing`` belongs to ``ins``
    ins : :class:`~pygnsslab.inertial.coupled.InsConfig` with the class of the IMU and the lever arm
    coupling : ``"tight"``: the IMU is a part of the filter that resolves the ambiguities;
        ``"loose"``: the positions are computed first and then combined with the IMU

    Returns
    -------
    solution of the antenna position, also at epochs that are missing in the observation file; ``extra`` contains velocity and
    attitude as described in :func:`~pygnsslab.inertial.coupled.gnss_ins`.  ``info["gnss"]`` is the solution without the IMU.
    """
    from .inertial import InertialMotion, InsConfig, gnss_ins
    from .positioning.attitude import track

    if coupling not in ("tight", "loose"):
        raise ValueError(f"unknown coupling {coupling!r}; available: tight, loose")
    wanted = PPPConfig if base is None else RelativeConfig
    if config is not None and not isinstance(config, wanted):
        raise ValueError(f"{'without' if base is None else 'with'} a base station config must be a {wanted.__name__}")
    ins = ins or InsConfig()
    data = _load("inertial", imu)
    rov = _load("observations", rover)
    missing = _missing_epochs(rov.epochs, data.epochs[0], data.epochs[-1])
    rov = rov.with_epochs(missing)                          # the IMU knows the way through a tunnel
    if config is None:
        # a vehicle rarely sees a satellite for ten minutes without interruption: the ambiguities of PPP must be found early
        config = RelativeConfig(systems="GRE") if base is not None else PPPConfig(
            systems="GRE", ambiguity_resolution=True, ar=ARConfig.fast())
    cfg = replace(config, mode="kinematic")
    broadcast, messages = _broadcast(nav) if nav is not None else (None, None)
    troposphere = _a_priori(troposphere, rov.epochs)
    if base is None:
        if not _as_list(sp3):
            raise ValueError("without a base station precise orbits and clocks are needed (sp3, clk)")
        prod = load_products(sp3, clk, antex, bias, erp, attitude, satellite_antex)
        eph = prod.ephemeris
        if messages is not None:
            from .positioning.glonass import channel_table

            rov.header.glonass_slots = channel_table(rov.header, messages)

        def engine(smoothing, motion=None):
            return ppp(rov, eph, prod.antex, prod.bias, prod.erp, config=replace(cfg, smoothing=smoothing), troposphere=troposphere, attitude=prod.attitude,
                       motion=motion)
    else:
        bas = _load("observations", base).with_epochs(missing)
        if _as_list(sp3):
            eph = load_products(sp3, clk).ephemeris
        elif broadcast is not None:
            eph = broadcast
        else:
            raise ValueError("give broadcast ephemerides (nav) or precise orbits (sp3)")
        atx = _load("antennas", antex)

        def engine(smoothing, motion=None):
            return relative(rov, bas, eph, base_position, atx, replace(cfg, smoothing=smoothing), troposphere, motion=motion)
    first = engine(False)
    if not first.valid.any():
        raise ValueError("no positions from the observations")
    systems = first.info.get("systems") or "G"
    if any(code[0] == "D" for s in systems for code in rov.systems[s].codes):
        _add_velocity(rov, eph, first, systems, messages)      # without Doppler the velocity comes from the positions
    if base is not None:
        # the time tags are those of the receiver; its clock error comes from the code observations
        _, clock = track(rov, eph, systems)
        _, i, j = np.intersect1d(first.epochs, rov.epochs, return_indices=True)
        offset = np.full(first.epochs.size, np.nan)
        offset[i] = clock[j] * C
        first.clock[systems[0]] = offset
    if coupling == "loose":
        sol = gnss_ins(data, first, ins)
        sol.info.update({k: first.info[k] for k in ("station", "base_station", "systems", "base_position") if k in first.info})
    else:
        sol = engine(ins.smoothing, InertialMotion(data, first, ins))
        sol.kind = "gnss-ins"
    sol.info["coupling"] = coupling
    sol.info["gnss"] = first
    return sol


def spp_auto(
    station: str, date, config: Optional[SPPConfig] = None, downloader: Optional[Downloader] = None, velocity: bool = False,
    nav_version: Optional[int] = None,
) -> PositionSolution:
    """Download the observation and navigation files of a station and day
    (and the CODE ionosphere map if ``config.ionosphere == "ionex"``) and
    compute single point positions; ``velocity`` as in :func:`spp_files`.

    ``nav_version``: RINEX version of the navigation file, see :meth:`Downloader.nav`.  Default: 4
    if ``config.bands`` asks for signals whose group delays only these
    files have (GPS L5, BeiDou B1C, B2a and B2b), otherwise 3.
    """
    dl = downloader or Downloader()
    ionex = dl.ionex(date) if config is not None and config.ionosphere == "ionex" else None
    nav = dl.nav(date, version=4) if (nav_version or _nav_version(config)) == 4 else dl.nav(date)
    return spp_files(dl.obs(station, date), nav, config, ionex, velocity)


def _nav_version(config: Optional[SPPConfig]) -> int:
    bands = config.bands if config is not None else {}
    return 4 if set(bands.get("G") or "") & {"5"} or set(bands.get("C") or "") & {"1", "5", "7"} else 3


@renamed_arguments(gpt="troposphere")
def relative_files(
    rover: Union[PathLike, ObsData],
    base: Union[PathLike, ObsData],
    nav: Union[PathLike, Sequence[PathLike], NavData, None] = None,
    sp3=None,
    clk=None,
    base_position=None,
    antex: Optional[PathLike] = None,
    config: Optional[RelativeConfig] = None,
    troposphere=None,
    velocity: bool = False,
    ionex=None,
) -> PositionSolution:
    """Baseline solution of two observation files.

    Give broadcast ephemerides (``nav``) or precise orbits and clocks
    (``sp3``, ``clk``); for baselines up to some tens of kilometres the
    broadcast ones are sufficient.  ``base_position`` are the coordinates
    of the base marker that are held fixed (default: the approximate
    position of its RINEX header); with ``RelativeConfig(moving_base=True)``
    leave them out or give a solution of the base.  ``velocity``: also compute the velocity
    of the rover from its Doppler observations.  ``ionex``: ionosphere maps
    (file or loaded) for the difference of the delay between the stations.
    """
    rov, bas = _load("observations", rover), _load("observations", base)
    if _as_list(sp3):
        eph = load_products(sp3, clk).ephemeris
    elif nav is not None:
        eph = _broadcast(nav)[0]
    else:
        raise ValueError("give broadcast ephemerides (nav) or precise orbits (sp3)")
    troposphere = _a_priori(troposphere, rov.epochs)
    atx = _load("antennas", antex)
    sol = relative(rov, bas, eph, base_position, atx, config, troposphere, ionex=_tec_map(ionex))
    if velocity:
        _add_velocity(rov, eph, sol, sol.info.get("systems") or "G", getattr(eph, "nav", None))
    return sol


def relative_auto(
    rover: str,
    base: str,
    date,
    systems: str = "G",
    mode: str = "static",
    config: Optional[RelativeConfig] = None,
    downloader: Optional[Downloader] = None,
    base_position=None,
    orbits: str = "broadcast",
    troposphere: str = "vmf3",
    velocity: bool = False,
    frequencies: int = 2,
    ionosphere_map: Union[bool, PathLike, None] = None,
) -> PositionSolution:
    """Download the data of two stations and compute the baseline.

    Parameters
    ----------
    rover, base : station ids
    systems, mode, frequencies : shortcuts for the :class:`RelativeConfig` fields
        (ignored if ``config`` is given)
    base_position : coordinates of the base that are held fixed; by default
        those of :func:`reference_position` (CODE daily solution or IGS20
        frame), else the RINEX header
    orbits : ``"broadcast"`` or ``"precise"`` (CODE final products)
    troposphere : one of :data:`TROPOSPHERE_MODELS` as in :func:`ppp_auto`
    velocity : also compute the velocity of the rover from Doppler
    ionosphere_map : use the CODE ionosphere map (or this file) for the
        difference of the delay between the stations; default: with one
        frequency
    """
    dl = downloader or Downloader()
    cfg = config or (RelativeConfig.single if frequencies == 1 else RelativeConfig)(systems=systems, mode=mode)
    if ionosphere_map is None:
        ionosphere_map = cfg.frequencies == 1
    if orbits == "precise":
        files = dl.ppp_products(date, "COD", default_campaign(cfg.systems), "FIN")
        eph_args = dict(sp3=files["sp3"], clk=files.get("clk"))
    elif orbits == "broadcast":
        eph_args = dict(nav=dl.nav(date))
    else:
        raise ValueError("orbits must be 'broadcast' or 'precise'")
    model = troposphere_model(troposphere, date, dl)
    try:
        antex = dl.antex(date)
    except DownloadError as exc:
        say_if_silent(exc, "no antenna calibrations are used")
        antex = None
    source = "given"
    if cfg.moving_base:
        source = "code observations of every epoch" if base_position is None else source
    elif base_position is None:
        base_position = reference_position(base, date, dl)
        source = "reference coordinates" if base_position is not None else "RINEX header"
    sol = relative_files(
        dl.obs(rover, date), dl.obs(base, date), base_position=base_position, antex=antex, config=cfg, troposphere=model,
        velocity=velocity, ionex=_tec_map(ionosphere_map or None, date, dl), **eph_args,
    )
    sol.info["orbits"] = orbits
    sol.info["base_position_source"] = source
    return sol


def _warn_extrapolated(stations: str, date) -> None:
    warnings.warn(f"{stations}: in no daily solution of {np.datetime64(date, 'D')}, coordinates of the reference frame IGS20 "
                  "extrapolated to the date; they can be wrong by centimetres", stacklevel=3)


def reference_position(station: str, date, downloader: Optional[Downloader] = None) -> Optional[np.ndarray]:
    """Reference coordinates of a station for comparison purposes.

    Tries the CODE daily SINEX solution of the day first, then the EPN
    daily combined solution (European stations, see
    :meth:`Downloader.euref_sinex`), and falls back to the IGS20 reference
    frame propagated to the date.  Returns ``None`` if the station is in
    none of them.

    The frame is the weakest source, and a warning says when it is used: a station whose position has changed
    since the frame was made is wrong there by the whole change (ISTA: 6 cm).
    """
    from .io.sinex import read_sinex

    dl = downloader or Downloader()
    sta = station.upper()[:4]
    try:
        xyz = read_sinex(dl.sinex(date)).coordinates(sta)
        if xyz is not None:
            return xyz
    except (DownloadError, ValueError) as exc:
        say_if_silent(exc, f"{sta} is not looked up in the daily coordinates of CODE")
    try:
        xyz = read_sinex(dl.euref_sinex(date)).coordinates(sta)
        if xyz is not None:
            return xyz
    except (DownloadError, ValueError) as exc:
        say_if_silent(exc, f"{sta} is not looked up in the daily coordinates of the EPN")
    try:
        xyz = read_sinex(dl.reference_frame()).coordinates(sta, date)
    except (DownloadError, ValueError) as exc:
        say_if_silent(exc, f"{sta} is not looked up in the IGS20 frame")
        return None
    if xyz is not None:
        _warn_extrapolated(sta, date)
    return xyz


# ---------------------------------------------------------------------------
# uncombined PPP
# ---------------------------------------------------------------------------

def _uc_bands(cfg) -> Dict[str, tuple]:
    """Bands per constellation that the uncombined engine will look for."""
    from .positioning.ppp_uc import DEFAULT_BANDS, _n_bands

    out = {}
    for system in cfg.systems:
        bands = tuple(cfg.bands.get(system, DEFAULT_BANDS.get(system, ())))[: _n_bands(cfg)]
        if len(bands) >= min(2, _n_bands(cfg)):
            out[system] = bands
    return out


@renamed_arguments(gpt="troposphere")
def ppp_uc_files(
    obs: Union[PathLike, ObsData],
    sp3,
    clk=None,
    antex=None,
    bias=None,
    erp=None,
    config=None,
    troposphere=None,
    attitude=None,
    satellite_antex=None,
    ionex=None,
    initial_position=None,
    uniform_signals: bool = True,
    blq=None,
    second_order=None,
) -> PositionSolution:
    """Uncombined multi-frequency PPP(-AR) of one observation file with
    products given as file paths.

    Parameters
    ----------
    obs : observation file or :class:`~pygnsslab.io.rinex_obs.ObsData`
    sp3, clk, antex, bias, erp, attitude, satellite_antex : product files
        as in :func:`ppp_files`.  ``bias`` must contain the
        observable-specific code biases of *all* frequencies used and, for
        ambiguity resolution, the phase biases (e.g. the Wuhan
        all-frequency ``WUM0MGXRAP`` products)
    config : :class:`~pygnsslab.positioning.ppp_uc.UCPPPConfig`
    troposphere : name of a model, loaded model or GPT grid file as in :func:`ppp_files`;
        without it Niell mapping
    ionex : global ionosphere map (file path or loaded
        :class:`~pygnsslab.io.ionex.Ionex`) that constrains the slant
        ionospheric delays when they are set up
    uniform_signals : track every band of a constellation with one signal
        for all satellites (:func:`~pygnsslab.positioning.network.common_signals`),
        so that all ambiguities of a band fall into one group; otherwise the
        engine chooses the signal per satellite
    blq : ocean loading coefficients: BLQ file, parsed table or record of the
        station
    second_order : IONEX file or loaded maps for the correction of the
        second-order effect of the ionosphere; independent of ``ionex``
    """
    from .positioning.network import common_signals, restrict_signals
    from .positioning.ppp_uc import UCPPPConfig, ppp_uc

    cfg = config or UCPPPConfig()
    data = _load("observations", obs)
    if uniform_signals:
        data = restrict_signals(data, common_signals([data], _uc_bands(cfg))[0], strength=True)
    prod = load_products(sp3, clk, antex, bias, erp, attitude, satellite_antex)
    troposphere = _a_priori(troposphere, data.epochs)
    ionex = _tec_map(ionex)
    sol = ppp_uc(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, cfg, initial_position, troposphere,
                 attitude=prod.attitude, ionex=ionex,
                 blq=_station_blq(blq, data.header.station) if blq is not None else None,
                 second_order=_tec_map(second_order))
    sol.info["station"] = data.header.station
    sol.info["files"] = prod.files
    return sol


def ppp_uc_auto(
    station: str,
    date,
    systems: str = "GE",
    mode: str = "static",
    frequencies: int = 3,
    ac: Optional[str] = None,
    campaign: Optional[str] = None,
    solution: Optional[str] = None,
    config=None,
    downloader: Optional[Downloader] = None,
    obs: Union[PathLike, ObsData, None] = None,
    ionosphere_map: Union[bool, PathLike, None] = None,
    troposphere: str = "vmf3",
    ambiguity_resolution: Optional[bool] = None,
    uniform_signals: bool = True,
    blq=None,
    second_order: Union[bool, PathLike] = False,
) -> PositionSolution:
    """Download everything needed and run uncombined PPP(-AR) for one
    station and day.

    Parameters
    ----------
    station, date : station id and day (as in :func:`ppp_auto`)
    systems, mode, frequencies : shortcuts for the
        :class:`~pygnsslab.positioning.ppp_uc.UCPPPConfig` fields (ignored
        if ``config`` is given); ``frequencies=1`` uses
        :meth:`~pygnsslab.positioning.ppp_uc.UCPPPConfig.single`
    ac, campaign, solution : product line; by default the Wuhan
        all-frequency rapid products (CDDIS, Earthdata login), else the
        CODE final ones, see :func:`resolve_products`.  Products with
        observable-specific biases of all frequencies are needed even
        without ambiguity resolution.
    obs : use this observation file instead of downloading one
    ionosphere_map : constrain the slant ionospheric delays with the CODE
        final global ionosphere map of the day (``True``) or with the given
        IONEX file; default (``None``): only with one frequency
    troposphere : one of :data:`TROPOSPHERE_MODELS` as in :func:`ppp_auto`
    ambiguity_resolution : overrides the field of ``config``
    uniform_signals : see :func:`ppp_uc_files`
    blq, second_order : ocean loading and second-order effect of the ionosphere,
        as in :func:`ppp_auto`
    """
    from dataclasses import replace

    from .positioning.ppp_uc import UCPPPConfig

    dl = downloader or Downloader()
    if config is None and frequencies == 1:
        config = UCPPPConfig.single(systems=systems, mode=mode)
    cfg = config or UCPPPConfig(systems=systems, mode=mode, frequencies=frequencies)
    if ionosphere_map is None:
        ionosphere_map = cfg.frequencies == 1
    if ambiguity_resolution is not None and ambiguity_resolution != cfg.ambiguity_resolution:
        cfg = replace(cfg, ambiguity_resolution=bool(ambiguity_resolution))
    files, (ac, campaign, solution) = resolve_products(date, cfg.systems, True, ac, campaign, solution, dl)
    obs_path = obs if obs is not None else dl.obs(station, date)
    model = _gpt_or_none(troposphere, dl, date)
    if isinstance(ionosphere_map, (str, Path)):
        ionex = ionosphere_map
    else:
        ionex = dl.ionex(date) if ionosphere_map else None
    sol = ppp_uc_files(
        obs_path, files["sp3"], files.get("clk"), files.get("antex"), files.get("bias"), files.get("erp"),
        config=cfg, troposphere=model, attitude=files.get("attitude"), satellite_antex=files.get("satellite_antex"),
        ionex=ionex, uniform_signals=uniform_signals, blq=dl.ocean_loading() if blq is True else blq,
        second_order=_tec_map(second_order, date, dl),
    )
    sol.info["products"] = f"{ac} {campaign} {solution}"
    return sol


#: names accepted by the ``troposphere`` argument of the ``*_auto`` functions
TROPOSPHERE_MODELS = ("vmf3", "vmf3-site", "gpt3", "gpt2w", "niell")


def troposphere_model(
    kind: str = "vmf3",
    date=None,
    downloader: Optional[Downloader] = None,
    start=None,
    end=None,
    resolution: Optional[int] = None,
    version: str = "OP",
    gradients: bool = True,
):
    """Download and load an a priori troposphere model.

    Parameters
    ----------
    kind : one of :data:`TROPOSPHERE_MODELS`, the name of an own model
        (:data:`pygnsslab.extensions.troposphere`), or an already loaded model
        object, which is returned as it is

        * ``"vmf3"``: grid-wise VMF3 with GRAD gradients (``V3GR`` files of
          TU Wien, 1°x1° by default) for any receiver, also moving ones;
        * ``"vmf3-site"``: site-wise VMF3 + GRAD of the station list of TU
          Wien (``gnss.ell``); receivers farther than 2 km from a listed
          station (rovers) use the VMF3 grid;
        * ``"gpt3"``: empirical GPT3 (5° grid) with VMF3 mapping and
          empirical gradients, no daily files;
        * ``"gpt2w"``: empirical GPT2w (5° grid) with VMF1 mapping (the
          default up to version 0.3);
        * ``"niell"``: standard atmosphere + Niell, nothing to download.
    date : processing day; the VMF3 files are fetched for it
    start, end : time span to cover instead of the whole day of ``date``
    resolution : grid resolution in degrees (VMF3: 1 or 5, default 1;
        GPT3/GPT2w: 5 or 1, default 5)
    version : VMF3 product version ``"OP"`` (operational, default) or
        ``"EI"``; see :meth:`Downloader.vmf3_grid`
    gradients : apply the a priori gradients of VMF3/GPT3

    If the files cannot be downloaded (e.g. VMF3 for today, which TU Wien
    publishes in the evening of the following day), the next simpler model
    is used: ``vmf3-site`` -> ``vmf3`` -> ``gpt3`` -> ``gpt2w`` -> Niell,
    with a :class:`UserWarning`.  The returned model's ``name`` (and the
    ``info["troposphere"]`` of the solutions) tells which one is in use.
    Returns ``None`` for the Niell model.
    """
    import warnings

    from .models.gpt import GPT3
    from .models.vmf3 import VMF3Grid, VMF3Sites

    if not isinstance(kind, str):
        return kind                     # an already loaded model (or None)
    kind = kind.lower()
    if kind not in TROPOSPHERE_MODELS or kind in dict(extensions.troposphere.own()):
        return extensions.troposphere.get(kind)(date, downloader or Downloader(), start, end)
    if kind == "niell":
        return None
    dl = downloader or Downloader()
    if kind in ("vmf3", "vmf3-site"):
        if start is None and date is None:
            raise ValueError("VMF3 needs the processing date or time span")
        t0 = np.datetime64(gtime.to_datetime64(start if start is not None else date), "ns")
        if start is None:
            t0 = t0.astype("datetime64[D]").astype("datetime64[ns]")
        t1 = gtime.to_datetime64(end) if end is not None else t0.astype("datetime64[D]") + np.timedelta64(1, "D")
        res = resolution or 1
        try:
            key = ("grid", str(t0), str(t1), res, version, gradients)
            grid = _TROPO_CACHE.get(key)
            if grid is None:
                files = dl.vmf3_grids(t0, t1, res, "V3GR", version)
                grid = VMF3Grid.read(files, dl.vmf3_orography(res), apply_gradients=gradients)
                _TROPO_CACHE[key] = grid
        except (DownloadError, ValueError) as exc:
            warnings.warn(f"VMF3 grid not available ({exc}); using GPT3 instead", stacklevel=2)
            return troposphere_model("gpt3", date, dl, start, end, None, version, gradients)
        if kind == "vmf3":
            return grid
        try:
            days = np.arange(t0.astype("datetime64[D]"), np.datetime64(t1, "D") + np.timedelta64(1, "D"))
            paths = [dl.vmf3_sites(d, "V3GR", version) for d in days[:-1]]
            try:
                paths.append(dl.vmf3_sites(days[-1], "V3GR", version))
            except DownloadError as exc:                   # the epoch 00 UT of the next day is in its file only
                say_if_silent(exc, "the troposphere of 00 UT of the next day is not used")
            return VMF3Sites.read(paths, dl.vmf3_stations(), fallback=grid, apply_gradients=gradients)
        except (DownloadError, ValueError) as exc:
            warnings.warn(f"site-wise VMF3 not available ({exc}); using the VMF3 grid", stacklevel=2)
            return grid
    try:
        path = dl.gpt_grid(resolution or 5, kind)
    except DownloadError as exc:
        if kind == "gpt3":
            warnings.warn(f"GPT3 grid not available ({exc}); using GPT2w", stacklevel=2)
            return troposphere_model("gpt2w", date, dl, start, end, resolution, version, gradients)
        warnings.warn(f"GPT2w grid not available ({exc}); using the Niell mapping functions", stacklevel=2)
        return None
    model = _load_gpt(path)
    if isinstance(model, GPT3) and not gradients:
        import copy

        model = copy.copy(model)          # the loaded grid is shared
        model.apply_gradients = False
        model.name = "GPT3 + VMF3"
    return model


def _troposphere_factory(kind: str):
    """The built-in models with the interface of the extension point."""
    def make(date=None, downloader=None, start=None, end=None, **options):
        return troposphere_model(kind, date, downloader, start, end, **options)

    return make


_TROPO_CACHE: Dict[tuple, object] = {}


def _gpt_or_none(troposphere: str, dl: Downloader, date=None, start=None, end=None):
    """Troposphere model of the ``*_auto`` functions (see
    :func:`troposphere_model`)."""
    return troposphere_model(troposphere, date, dl, start, end)


# ---------------------------------------------------------------------------
# network RTK
# ---------------------------------------------------------------------------

def station_coordinates(
    stations: Sequence[str],
    date,
    downloader: Optional[Downloader] = None,
    sinex: Union[PathLike, Sequence[PathLike], None] = None,
) -> Dict[str, np.ndarray]:
    """Known coordinates of the stations of a reference network.

    The sources are tried in this order, each for the stations still
    missing: the SINEX file(s) given by ``sinex``, the EPN daily combined
    solution of the day (:meth:`Downloader.euref_sinex`), the CODE daily
    solution and the IGS20 frame propagated to the date.  Taking all
    stations from one solution keeps the network consistent; the EPN one
    covers most European stations.

    Returns a dictionary by four-character station name; raises
    ``ValueError`` naming the stations that were found nowhere.  The
    source of each station is in the attribute ``sources`` of the
    returned dictionary.
    """
    from .io.sinex import read_sinex

    dl = downloader or Downloader()
    names = [s.upper()[:4] for s in stations]
    out = _Coordinates()

    def take(sx, label, epoch=None):
        for n in names:
            if n in out:
                continue
            try:
                xyz = sx.coordinates(n, epoch) if epoch is not None else sx.coordinates(n)
            except (KeyError, ValueError):
                xyz = None
            if xyz is not None and np.all(np.isfinite(xyz)):
                out[n] = np.asarray(xyz, dtype=float)
                out.sources[n] = label

    for path in _as_list(sinex):
        take(read_sinex(path), str(Path(path).name), date)
    for label, getter, epoch in (
        ("EPN daily", lambda: dl.euref_sinex(date), None),
        ("CODE daily", lambda: dl.sinex(date), None),
        ("IGS20", lambda: dl.reference_frame(), date),
    ):
        if all(n in out for n in names):
            break
        try:
            take(read_sinex(getter()), label, epoch)
        except (DownloadError, ValueError) as exc:
            say_if_silent(exc, f"no coordinates are taken from {label}")
    old = [n for n in names if out.sources.get(n) == "IGS20"]
    if old:
        _warn_extrapolated(" ".join(old), date)
    missing = [n for n in names if n not in out]
    if missing:
        raise ValueError(f"no known coordinates for {' '.join(missing)}; give them with a SINEX file")
    return out


class _Coordinates(dict):
    """Coordinates by station, with the source of each."""

    def __init__(self):
        super().__init__()
        self.sources: Dict[str, str] = {}


def _coordinates_dict(coordinates) -> Dict[str, np.ndarray]:
    if coordinates is None:
        return {}
    if isinstance(coordinates, (str, Path)):
        from .io.sinex import read_sinex

        sx = read_sinex(coordinates)
        return _LazySinex(sx)
    return {k.upper()[:4]: np.asarray(v, dtype=float) for k, v in coordinates.items()}


class _LazySinex(dict):
    def __init__(self, sx):
        super().__init__()
        self.sx = sx

    def __missing__(self, key):
        xyz = self.sx.coordinates(key.upper()[:4])
        if xyz is None:
            raise KeyError(key)
        self[key] = np.asarray(xyz, dtype=float)
        return self[key]


def _ephemeris(nav=None, sp3=None, clk=None):
    if _as_list(sp3):
        return load_products(sp3, clk).ephemeris
    if nav is not None:
        return _broadcast(nav)[0]
    raise ValueError("give broadcast ephemerides (nav) or precise orbits (sp3)")


def _read(obs) -> ObsData:
    return _load("observations", obs)


def _window(obs: ObsData, start, end) -> ObsData:
    return obs.select(start=start, end=end) if (start is not None or end is not None) else obs


@renamed_arguments(gpt="troposphere")
def network_files(
    master: Union[PathLike, ObsData],
    auxiliaries: Union[Dict[str, Union[PathLike, ObsData]], Sequence[Union[PathLike, ObsData]]],
    coordinates,
    nav=None,
    sp3=None,
    clk=None,
    antex=None,
    troposphere=None,
    config=None,
    uniform_signals: bool = True,
    start=None,
    end=None,
    extra_observations: Sequence[ObsData] = (),
):
    """Corrections of a reference station network from observation files.

    Parameters
    ----------
    master : observations of the master station (usually the one nearest
        to the users)
    auxiliaries : observations of the auxiliary stations, as a list or a
        dictionary by station name (the names of the RINEX headers are used
        for a list)
    coordinates : known ECEF coordinates of all stations including the
        master, as a dictionary by station name or a SINEX file
    nav, sp3, clk : broadcast navigation file(s), or precise orbits and
        clocks
    antex : ANTEX file (or loaded) with the receiver antenna calibrations
    troposphere : name of a model, loaded model or GPT grid file as in :func:`ppp_files`
    config : :class:`~pygnsslab.positioning.network.NetworkConfig`
    uniform_signals : restrict all stations to one common tracking mode
        per band (:func:`~pygnsslab.positioning.network.common_signals`);
        needed whenever the receivers track a band with several signals
    start, end : process only this time window
    extra_observations : further receivers (the rover) that must track
        the chosen signals too

    Returns a :class:`~pygnsslab.positioning.network.NetworkCorrections`;
    ``info["baselines"]`` holds, per auxiliary station, the length, the
    share of fixed ambiguities and the position error of the baseline
    solution, ``info["signals"]`` the signals used at each station.
    """
    from .positioning.network import NetworkConfig, common_signals, network_corrections, restrict_signals

    cfg = config or NetworkConfig()
    m = _window(_read(master), start, end)
    if isinstance(auxiliaries, dict):
        aux = {k.upper()[:4]: _window(_read(v), start, end) for k, v in auxiliaries.items()}
    else:
        aux = {}
        for a in auxiliaries:
            o = _window(_read(a), start, end)
            aux[o.header.station.upper()[:4]] = o
    if not aux:
        raise ValueError("a network needs at least one auxiliary station (two for interpolation)")
    signals = None
    if uniform_signals:
        bands = {s: tuple(cfg.bands[s]) for s in cfg.systems if s in cfg.bands}
        names = [m.header.station.upper()[:4], *aux]
        picks = common_signals([m, *aux.values(), *extra_observations], bands)
        signals = dict(zip(names, picks))
        if not picks[0]:
            raise ValueError("the master station has no signals in the bands of the configuration")
        m = restrict_signals(m, picks[0])
        aux = {k: restrict_signals(v, signals[k]) for k, v in aux.items()}
    crd = _coordinates_dict(coordinates)
    troposphere = _a_priori(troposphere, m.epochs)
    atx = _load("antennas", antex)
    net = network_corrections(m, aux, crd, _ephemeris(nav, sp3, clk), atx, troposphere, cfg)
    net.info["signals"] = signals
    net.info["master_observations"] = m
    return net


@renamed_arguments(gpt="troposphere")
def network_rtk_files(
    rover: Union[PathLike, ObsData],
    master: Union[PathLike, ObsData],
    auxiliaries,
    coordinates,
    method: str = "vrs",
    nav=None,
    sp3=None,
    clk=None,
    antex=None,
    troposphere=None,
    config=None,
    rover_config=None,
    rover_position=None,
    corrections=None,
    uniform_signals: bool = True,
    start=None,
    end=None,
) -> PositionSolution:
    """Network RTK of a rover from observation files: the corrections of
    the reference network, then the baseline of the rover to the
    corrected base.

    Parameters
    ----------
    rover : observations of the rover
    master, auxiliaries, coordinates, nav, sp3, clk, antex : as in :func:`network_files`
    troposphere, config, uniform_signals, start, end : as in :func:`network_files`
    method : ``"vrs"`` (virtual reference station at the rover),
        ``"fkp"`` (area correction parameters) or ``"mac"``
        (master-auxiliary concept)
    rover_config : baseline options of the rover, a
        :class:`~pygnsslab.positioning.relative.RelativeConfig`; default
        :func:`~pygnsslab.positioning.network.rover_config` (kinematic,
        no troposphere, ionosphere with a 2 cm constraint) with the
        constellations and bands of ``config``
    rover_position : approximate rover position for which the corrections
        are interpolated (and where the virtual station is placed); default
        the mean single point position of the first five minutes
    corrections : a :class:`~pygnsslab.positioning.network.NetworkCorrections`
        computed before (e.g. by :func:`network_files` for several rovers
        or methods); the network is then not processed again

    The rover must lie inside the network (the corrections are not
    extrapolated); otherwise ``ValueError`` is raised.  The solution's
    ``info["network"]`` describes the network and the method.
    """
    from .positioning.network import (
        NetworkConfig, corrected_master, restrict_signals, rover_config as default_rover_config,
        virtual_station,
    )

    extensions.network_methods.resolve(method)
    method = method.lower() if isinstance(method, str) else method
    label = method if isinstance(method, str) else getattr(method, "__name__", type(method).__name__)
    cfg = config or NetworkConfig()
    rov = _window(_read(rover), start, end)
    eph = _ephemeris(nav, sp3, clk)
    atx = _load("antennas", antex)
    troposphere = _a_priori(troposphere, rov.epochs)
    net = corrections
    if net is None:
        net = network_files(master, auxiliaries, coordinates, nav, sp3, clk, atx, troposphere, cfg, uniform_signals,
                            start, end, extra_observations=(rov,))
    m = net.info.get("master_observations")
    if m is None:
        m = _window(_read(master), start, end)
        if net.info.get("signals"):
            m = restrict_signals(m, net.info["signals"][net.master])
    if uniform_signals:
        from .positioning.network import common_signals

        bands = {s: tuple(cfg.bands[s]) for s in cfg.systems if s in cfg.bands}
        rov_signals = common_signals([m, rov], bands)[1]
        rov = restrict_signals(rov, rov_signals)
    else:
        rov_signals = None
    if rover_position is None:
        first = rov.select(end=rov.epochs[0] + np.timedelta64(300, "s"))
        rover_position = start_positions(first, eph, cfg.systems).mean_position()
    xr = np.asarray(rover_position, dtype=float)
    if not np.all(np.isfinite(xr)):
        raise ValueError("no approximate rover position (single point positioning failed)")
    if not np.isfinite(net.at(xr, method)).any():
        raise ValueError(
            f"the rover is outside the network: {label.upper()} corrections cannot be interpolated at its "
            "position (stations must surround the rover; MAC needs a triangle of master and two auxiliaries)"
        )
    rcfg = rover_config or default_rover_config(
        systems=cfg.systems, elevation_mask=cfg.elevation_mask, bands={s: cfg.bands[s] for s in cfg.systems if s in cfg.bands}
    )
    if method == "vrs":
        base = virtual_station(m, net, xr, eph, atx, troposphere)
        base_xyz = xr
    else:
        base = corrected_master(m, net, xr, method)
        base_xyz = net.master_xyz
    sol = relative(rov, base, eph, base_xyz, atx, rcfg, troposphere)
    sol.info["station"] = rov.header.station
    sol.info["base_station"] = "VRS" if method == "vrs" else f"{net.master} ({label.upper()})"
    if method == "vrs":
        del sol.info["base_header"]
    enu = net.offset(xr)
    sol.info["network"] = {
        "method": label,
        "master": net.master,
        "auxiliaries": list(net.stations),
        "baselines": net.info.get("baselines", {}),
        "signals": net.info.get("signals"),
        "rover_signals": rov_signals,
        "correction_position": xr,
        "distance_to_master_km": float(np.hypot(enu[0], enu[1]) / 1e3),
        "mac_cell": net.info.get("mac_triangle") if method == "mac" else None,
    }
    sol.info["network_corrections"] = net
    return sol


def network_rtk_auto(
    rover: str,
    master: str,
    auxiliaries: Sequence[str],
    date,
    method: str = "vrs",
    systems: str = "GE",
    mode: str = "kinematic",
    config=None,
    rover_config=None,
    downloader: Optional[Downloader] = None,
    coordinates=None,
    orbits: str = "broadcast",
    troposphere: str = "vmf3",
    rover_obs: Union[PathLike, ObsData, None] = None,
    start=None,
    end=None,
    rover_position=None,
) -> PositionSolution:
    """Download the data of a reference network and a rover and compute
    the network RTK solution of the rover.

    Parameters
    ----------
    rover, master, auxiliaries : station ids (daily 30 s files from BKG)
    date : day to process
    method : ``"vrs"``, ``"fkp"`` or ``"mac"``
    systems : constellations (GPS and Galileo by default; GLONASS is not
        supported by the network corrections)
    mode : motion of the rover (``"kinematic"`` or ``"static"``)
    config, rover_config : :class:`~pygnsslab.positioning.network.NetworkConfig`
        and the rover's :class:`~pygnsslab.positioning.relative.RelativeConfig`
    coordinates : known coordinates of the network stations (dictionary or
        SINEX file); by default :func:`station_coordinates` (EPN daily
        solution, CODE, IGS20)
    orbits : ``"broadcast"`` (as in real time) or ``"precise"`` (CODE final)
    troposphere : one of :data:`TROPOSPHERE_MODELS` as in :func:`ppp_auto`
    rover_obs : use this observation file for the rover instead of
        downloading one (a moving receiver, for instance)
    start, end : process only this time window, e.g. a two-hour session;
        a full day of a network takes some minutes
    rover_position : see :func:`network_rtk_files`
    """
    from .positioning.network import NetworkConfig, rover_config as default_rover_config

    dl = downloader or Downloader()
    cfg = config or NetworkConfig(systems=systems)
    names = [master] + list(auxiliaries)
    if coordinates is None:
        coordinates = station_coordinates(names, date, dl)
    if orbits == "precise":
        files = dl.ppp_products(date, "COD", default_campaign(cfg.systems), "FIN")
        eph = dict(sp3=files["sp3"], clk=files.get("clk"))
    elif orbits == "broadcast":
        eph = dict(nav=dl.nav(date))
    else:
        raise ValueError("orbits must be 'broadcast' or 'precise'")
    model = _gpt_or_none(troposphere, dl, date, start, end)
    try:
        antex = dl.antex(date)
    except DownloadError as exc:
        say_if_silent(exc, "no antenna calibrations are used")
        antex = None
    rcfg = rover_config or default_rover_config(
        systems=cfg.systems, mode=mode, elevation_mask=cfg.elevation_mask,
        bands={s: cfg.bands[s] for s in cfg.systems if s in cfg.bands},
    )
    aux = {a.upper()[:4]: dl.obs(a, date) for a in auxiliaries}
    sol = network_rtk_files(
        rover_obs if rover_obs is not None else dl.obs(rover, date), dl.obs(master, date), aux, coordinates,
        method, antex=antex, troposphere=model, config=cfg, rover_config=rcfg, start=start, end=end,
        rover_position=rover_position, **eph,
    )
    sol.info["orbits"] = orbits
    sol.info["coordinate_sources"] = dict(getattr(coordinates, "sources", {}))
    return sol
