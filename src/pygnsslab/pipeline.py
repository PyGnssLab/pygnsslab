"""High-level processing functions tying readers, download and engines
together.

Typical use::

    from pygnsslab import pipeline
    sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")
    print(sol.summary())
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

import numpy as np

from .download import Downloader, DownloadError
from .io.antex import Antex, CombinedAntex, read_antex
from .io.bias import BiasData, read_bias
from .io.erp import ERP, read_erp
from .io.rinex_clk import read_rinex_clk
from .io.rinex_nav import NavData, read_rinex_nav
from .io.rinex_obs import ObsData, read_rinex_obs
from .io.sp3 import read_sp3
from .orbits.broadcast import BroadcastEphemeris
from .orbits.precise import PreciseEphemeris
from .positioning.ppp import PPPConfig, ppp
from .positioning.relative import RelativeConfig, relative
from .positioning.solution import PositionSolution
from .positioning.spp import SPPConfig, spp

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
    if isinstance(x, (str, Path)):
        return [x]
    return list(x)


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
    orbit = read_sp3(*_as_list(sp3))
    clock = read_rinex_clk(*_as_list(clk)) if _as_list(clk) else None
    atx = read_antex(antex) if antex else None
    if satellite_antex:
        sat_atx = read_antex(satellite_antex)
        atx = CombinedAntex(atx, sat_atx) if atx is not None else sat_atx
    att = None
    if _as_list(attitude):
        from .io.orbex import read_orbex

        att = read_orbex(*_as_list(attitude))
    rejected = None
    if att is not None and check_attitude:
        angle = att.nadir_misalignment(orbit)
        if np.isfinite(angle) and angle > 10.0:
            warnings.warn(
                f"attitude quaternions do not point the satellites to the Earth "
                f"(median misalignment {angle:.1f} deg); using the nominal attitude",
                stacklevel=2,
            )
            att, rejected = None, angle
    return Products(
        ephemeris=PreciseEphemeris(orbit, clock),
        antex=atx,
        bias=read_bias(*_as_list(bias)) if _as_list(bias) else None,
        erp=read_erp(*_as_list(erp)) if _as_list(erp) else None,
        attitude=att,
        files={
            "sp3": _as_list(sp3), "clk": _as_list(clk), "antex": antex, "bias": _as_list(bias),
            "erp": _as_list(erp), "attitude": _as_list(attitude), "satellite_antex": satellite_antex,
            **({"attitude_rejected": rejected} if rejected is not None else {}),
        },
    )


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
    gpt=None,
    attitude=None,
    satellite_antex=None,
) -> PositionSolution:
    """PPP of one observation file with products given as file paths.

    ``gpt`` is the GPT2w grid file (or a loaded
    :class:`~pygnsslab.models.gpt.GPT2w`); without it the Niell mapping
    functions and a standard atmosphere are used.  ``attitude`` (ORBEX) and
    ``satellite_antex`` are optional and matter for ambiguity resolution,
    see :func:`load_products`.
    """
    data = obs if isinstance(obs, ObsData) else read_rinex_obs(obs)
    prod = load_products(sp3, clk, antex, bias, erp, attitude, satellite_antex)
    blq_rec = _station_blq(blq, data.header.station) if blq is not None else None
    if isinstance(gpt, (str, Path)):
        gpt = _load_gpt(gpt)
    sol = ppp(
        data, prod.ephemeris, prod.antex, prod.bias, prod.erp, blq_rec, config, initial_position, gpt,
        attitude=prod.attitude,
    )
    sol.info["station"] = data.header.station
    sol.info["files"] = prod.files
    return sol


_GPT_CACHE: Dict[str, object] = {}


def _load_gpt(path):
    """Read a GPT2w grid once per process."""
    from .models.gpt import GPT2w

    key = str(path)
    if key not in _GPT_CACHE:
        _GPT_CACHE[key] = GPT2w.read(path)
    return _GPT_CACHE[key]


def _station_blq(blq, station: str):
    """Accept BLQ coefficients as a file path, a parsed table or one record."""
    if isinstance(blq, (str, Path)):
        from .io.blq import read_blq

        blq = read_blq(blq)
    if isinstance(blq, dict) and "amplitude" in blq:
        return blq
    if isinstance(blq, dict):
        return blq.get(station.upper()[:4])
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
    troposphere: str = "gpt2w",
    ambiguity_resolution: Optional[bool] = None,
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
    troposphere : ``"gpt2w"`` (GPT2w + VMF1; the grid is downloaded once) or
        ``"niell"`` (standard atmosphere + Niell mapping, no extra file)
    ambiguity_resolution : resolve the integer ambiguities (overrides the
        field of ``config``); needs products with satellite phase biases
        such as the Wuhan all-frequency or the CODE final ones.  The
        satellite attitude file and the ANTEX version of the time are
        downloaded in addition.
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
    gpt = None
    if troposphere == "gpt2w":
        try:
            gpt = dl.gpt_grid()
        except DownloadError:
            gpt = None   # fall back to the Niell mapping functions
    elif troposphere != "niell":
        raise ValueError("troposphere must be 'gpt2w' or 'niell'")
    sol = ppp_files(
        obs_path, files["sp3"], files.get("clk"), files.get("antex"), files.get("bias"), files.get("erp"),
        blq=blq, config=cfg, gpt=gpt, attitude=files.get("attitude"), satellite_antex=files.get("satellite_antex"),
    )
    sol.info["products"] = f"{ac} {campaign} {solution}"
    return sol


def spp_files(
    obs: Union[PathLike, ObsData],
    nav: Union[PathLike, Sequence[PathLike], NavData],
    config: Optional[SPPConfig] = None,
    ionex=None,
) -> PositionSolution:
    """Single point positioning with broadcast ephemerides from files.

    ``ionex`` (a file path or loaded maps) is needed for
    ``SPPConfig(ionosphere="ionex")``.
    """
    data = obs if isinstance(obs, ObsData) else read_rinex_obs(obs)
    navd = nav if isinstance(nav, NavData) else read_rinex_nav(*_as_list(nav))
    if isinstance(ionex, (str, Path)):
        from .io.ionex import read_ionex

        ionex = read_ionex(ionex)
    sol = spp(data, BroadcastEphemeris(navd), navd, config, ionex=ionex)
    sol.info["station"] = data.header.station
    return sol


def spp_auto(
    station: str, date, config: Optional[SPPConfig] = None, downloader: Optional[Downloader] = None
) -> PositionSolution:
    """Download the observation and navigation files of a station and day
    (and the CODE ionosphere map if ``config.ionosphere == "ionex"``) and
    compute single point positions."""
    dl = downloader or Downloader()
    ionex = dl.ionex(date) if config is not None and config.ionosphere == "ionex" else None
    return spp_files(dl.obs(station, date), dl.nav(date), config, ionex)


def relative_files(
    rover: Union[PathLike, ObsData],
    base: Union[PathLike, ObsData],
    nav: Union[PathLike, Sequence[PathLike], NavData, None] = None,
    sp3=None,
    clk=None,
    base_position=None,
    antex: Optional[PathLike] = None,
    config: Optional[RelativeConfig] = None,
    gpt=None,
) -> PositionSolution:
    """Baseline solution of two observation files.

    Give broadcast ephemerides (``nav``) or precise orbits and clocks
    (``sp3``, ``clk``); for baselines up to some tens of kilometres the
    broadcast ones are sufficient.  ``base_position`` are the coordinates
    of the base marker that are held fixed (default: the approximate
    position of its RINEX header).
    """
    rov = rover if isinstance(rover, ObsData) else read_rinex_obs(rover)
    bas = base if isinstance(base, ObsData) else read_rinex_obs(base)
    if _as_list(sp3):
        eph = load_products(sp3, clk).ephemeris
    elif nav is not None:
        eph = BroadcastEphemeris(nav if isinstance(nav, NavData) else read_rinex_nav(*_as_list(nav)))
    else:
        raise ValueError("give broadcast ephemerides (nav) or precise orbits (sp3)")
    if isinstance(gpt, (str, Path)):
        gpt = _load_gpt(gpt)
    atx = read_antex(antex) if isinstance(antex, (str, Path)) else antex
    return relative(rov, bas, eph, base_position, atx, config, gpt)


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
    troposphere: str = "gpt2w",
) -> PositionSolution:
    """Download the data of two stations and compute the baseline.

    Parameters
    ----------
    rover, base : station ids
    systems, mode : shortcuts for the :class:`RelativeConfig` fields
        (ignored if ``config`` is given)
    base_position : coordinates of the base that are held fixed; by default
        those of :func:`reference_position` (CODE daily solution or IGS20
        frame), else the RINEX header
    orbits : ``"broadcast"`` or ``"precise"`` (CODE final products)
    troposphere : ``"gpt2w"`` or ``"niell"`` as in :func:`ppp_auto`
    """
    dl = downloader or Downloader()
    cfg = config or RelativeConfig(systems=systems, mode=mode)
    if orbits == "precise":
        files = dl.ppp_products(date, "COD", default_campaign(cfg.systems), "FIN")
        eph_args = dict(sp3=files["sp3"], clk=files.get("clk"))
    elif orbits == "broadcast":
        eph_args = dict(nav=dl.nav(date))
    else:
        raise ValueError("orbits must be 'broadcast' or 'precise'")
    gpt = None
    if troposphere == "gpt2w":
        try:
            gpt = dl.gpt_grid()
        except DownloadError:
            gpt = None
    elif troposphere != "niell":
        raise ValueError("troposphere must be 'gpt2w' or 'niell'")
    try:
        antex = dl.antex(date)
    except DownloadError:
        antex = None
    source = "given"
    if base_position is None:
        base_position = reference_position(base, date, dl)
        source = "reference coordinates" if base_position is not None else "RINEX header"
    sol = relative_files(
        dl.obs(rover, date), dl.obs(base, date), base_position=base_position, antex=antex, config=cfg, gpt=gpt,
        **eph_args,
    )
    sol.info["orbits"] = orbits
    sol.info["base_position_source"] = source
    return sol


def reference_position(station: str, date, downloader: Optional[Downloader] = None) -> Optional[np.ndarray]:
    """Reference coordinates of a station for comparison purposes.

    Tries the CODE daily SINEX solution of the day first and falls back to
    the IGS20 reference frame propagated to the date.  Returns ``None`` if
    the station is in neither.
    """
    from .io.sinex import read_sinex

    dl = downloader or Downloader()
    sta = station.upper()[:4]
    try:
        xyz = read_sinex(dl.sinex(date)).coordinates(sta)
        if xyz is not None:
            return xyz
    except (DownloadError, ValueError):
        pass
    try:
        return read_sinex(dl.reference_frame()).coordinates(sta, date)
    except (DownloadError, ValueError):
        return None
