"""Command line interface: ``pygnsslab <command> ...``.

Commands
--------
``download``  fetch observations, navigation data or products
``info``      summarise a GNSS file (format detected automatically)
``qc``        quality check of observation files
``convert``   write an observation file as RINEX 3 (decimate, cut, select)
``crx2rnx``   decompress a Hatanaka (Compact RINEX) file
``spp``       single point positioning
``ppp``       precise point positioning (ionosphere-free combination)
``ppp-uc``    uncombined multi-frequency PPP(-AR), optionally with a global ionosphere map
``relative``  baseline between two receivers (RTK in post-processing)
``ins``       GNSS combined with an inertial measurement unit (position, velocity, attitude)
``nrtk``      network RTK (VRS, FKP or MAC) from a reference station network
``extensions``  what can be extended with own models, formats and methods
"""

from __future__ import annotations

import argparse
import functools
import sys
from pathlib import Path
from typing import List, Optional

import numpy as np

from . import extensions


def _downloader(args):
    from .download import Downloader

    return Downloader(getattr(args, "cache", None), verbose=not getattr(args, "quiet", False), archive=getattr(args, "archive", None) or "bkg")


def _observations(path):
    from .io import read_as

    return read_as("observations", path)


def _navigation(*paths):
    from .io import read_as

    return read_as("navigation", *paths)


def _with_settings(config, args):
    """The configuration with what was given with ``--set``."""
    return extensions.apply_settings(config, getattr(args, "set", None) or [])


def _troposphere(args, date):
    """Troposphere model for runs with the user's own product files:
    ``--vmf3`` files, else ``--gpt``, else ``--troposphere`` (downloaded)."""
    files = getattr(args, "vmf3", None)
    if files:
        import re

        from .models.vmf3 import VMF3Grid, VMF3Sites, read_orography, read_vmf3_grid

        site = [f for f in files if re.search(r"\.(v3gr|vmf3)_g(\.gz)?$", str(f), re.IGNORECASE)]
        grid = [f for f in files if f not in site]
        model = None
        if grid:
            eps = [read_vmf3_grid(f) for f in grid]
            res = int(round(eps[0].resolution))
            oro = read_orography(args.orography or _downloader(args).vmf3_orography(res))
            model = VMF3Grid([e for e in eps if e.has_delays], oro, [e for e in eps if not e.has_delays] or None,
                             apply_gradients=not args.no_tropo_gradients)
        if site:
            model = VMF3Sites.read(site, args.vmf3_stations or _downloader(args).vmf3_stations(), fallback=model,
                                   apply_gradients=not args.no_tropo_gradients)
        return model
    if getattr(args, "gpt", None):
        return args.gpt
    from .pipeline import troposphere_model

    return troposphere_model(args.troposphere, date, _downloader(args), gradients=not args.no_tropo_gradients)


def _blq(args):
    """Ocean loading coefficients for runs with the user's own product files."""
    return _downloader(args).ocean_loading() if args.blq is True else args.blq


def _second_order(args, date):
    """TEC maps for runs with the user's own product files."""
    return _downloader(args).ionex(date) if args.second_order is True else args.second_order or None


def _tropo_auto(args, date):
    """``troposphere`` argument of the ``*_auto`` functions: the model name,
    or a loaded model when files are given or gradients are switched off."""
    if getattr(args, "vmf3", None) or getattr(args, "gpt", None) or getattr(args, "no_tropo_gradients", False):
        return _troposphere(args, date)
    return args.troposphere


def _reference(args, station: Optional[str], date) -> Optional[np.ndarray]:
    if getattr(args, "ref", None):
        return np.array(args.ref, dtype=float)
    if getattr(args, "ref_sinex", None):
        from .io import read_as

        if station:
            return read_as("coordinates", args.ref_sinex).coordinates(station, date)
    if getattr(args, "compare", False) and station and date is not None:
        from .pipeline import reference_position

        return reference_position(station, date, _downloader(args))
    return None


# ---------------------------------------------------------------------------
def cmd_download(args) -> int:
    dl = _downloader(args)
    what = args.what
    if what == "obs":
        if not args.station:
            print("error: --station is required for 'download obs'", file=sys.stderr)
            return 2
        for s in args.station:
            print(dl.obs(s, args.date))
    elif what == "nav":
        print(dl.nav(args.date, args.nav_version))
    elif what == "products":
        from .pipeline import resolve_products

        files, line = resolve_products(args.date, args.systems, args.ar, args.ac, args.campaign, args.solution, dl)
        print(f"products: {' '.join(line)}")
        for key, val in files.items():
            for p in val if isinstance(val, list) else [val]:
                print(f"{key:15s} {p if p else '(not available)'}")
    elif what == "antex":
        print(dl.antex(args.date, archived=args.archived))
    elif what in ("sp3", "clk", "erp", "bia", "dcb", "snx", "ionex", "tro", "att"):
        campaign = args.campaign or "OPS"
        print(dl.product(what, args.date, args.ac or "COD", campaign, args.solution or "FIN"))
    else:
        print(f"error: unknown item {what!r}", file=sys.stderr)
        return 2
    return 0


def cmd_info(args) -> int:
    from . import io

    for path in args.files:
        kind = io.detect_format(path)
        print(f"{path}: {kind}")
        if kind == "unknown":
            continue
        obj = io.read(path)
        if hasattr(obj, "summary"):
            print(obj.summary())
        elif kind == "blq":
            print(f"  ocean loading coefficients of {len(obj)} stations: {' '.join(sorted(obj)[:20])}")
        else:
            print(f"  {obj!r}")
    return 0


def cmd_qc(args) -> int:
    from .preprocess.quality import quality_check

    for path in args.files:
        report = quality_check(_observations(path), args.systems)
        print(report.summary())
        if args.satellites:
            print()
            print(report.satellite_table())
    return 0


def cmd_convert(args) -> int:
    from .io.rinex_writer import write_rinex_obs

    obs = _observations(args.file)
    if args.systems or args.start or args.end or args.interval or args.satellites:
        obs = obs.select(
            systems=args.systems, start=args.start, end=args.end, interval=args.interval, satellites=args.satellites
        )
    if obs.n_epochs == 0 or not obs.systems:
        print("error: no observations left after the selection", file=sys.stderr)
        return 1
    out = write_rinex_obs(obs, args.output)
    print(f"{out}: {obs.n_epochs} epochs, systems {''.join(obs.systems)}")
    return 0


def cmd_crx2rnx(args) -> int:
    from .io.hatanaka import crx_to_rnx

    for path in args.files:
        out = crx_to_rnx(path, args.output if len(args.files) == 1 else None)
        print(out)
    return 0


def _geoid(args):
    if args.geoid is None:
        return None
    from .geoid import load_geoid

    return load_geoid(args.geoid, _downloader(args))


def _finish(sol, args, station, date) -> int:
    ref = _reference(args, station, date)
    geoid = _geoid(args)
    print(sol.summary(ref, args.map, geoid))
    if args.out:
        sol.write(args.out, ref, args.map, geoid)
        print(f"solution written to {args.out}")
    if args.plot:
        from . import plot

        plot.report(sol, ref, args.plot)
        print(f"overview figure written to {args.plot}")
    return 0 if sol.valid.any() else 1


def cmd_spp(args) -> int:
    from .pipeline import _nav_version, spp_auto, spp_files
    from .positioning.spp import SPPConfig

    cfg = _with_settings(SPPConfig(systems=args.systems, elevation_mask=args.elevation, ionosphere=args.ionosphere), args)
    target = args.target
    if Path(target).exists():

        obs = _observations(target)
        nav = args.nav or [_downloader(args).nav(obs.epochs[0], version=args.nav_version or _nav_version(cfg))]
        ionex = args.ionex
        if cfg.ionosphere == "ionex" and not ionex:
            ionex = _downloader(args).ionex(obs.epochs[0])
        sol = spp_files(obs, nav, cfg, ionex, args.velocity)
        station = sol.info.get("station")
        date = sol.epochs[0] if sol.epochs.size else None
    else:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        if args.ionex:
            dl = _downloader(args)
            nav = dl.nav(args.date, version=args.nav_version or _nav_version(cfg))
            sol = spp_files(dl.obs(target, args.date), nav, cfg, args.ionex, args.velocity)
        else:
            sol = spp_auto(target, args.date, cfg, _downloader(args), args.velocity, args.nav_version)
        station, date = target, args.date
    return _finish(sol, args, station, date)


def cmd_ppp(args) -> int:
    from .pipeline import ppp_auto, ppp_files
    from .positioning.ambiguity import ARConfig
    from .positioning.ppp import PPPConfig

    args.ar = args.ar or args.fast_ar
    if args.systems is None:
        args.systems = "GEC" if args.fast_ar else "G"
    cfg = PPPConfig(
        ar=ARConfig.fast() if args.fast_ar else ARConfig(),
        systems=args.systems, mode=args.mode, elevation_mask=args.elevation, interval=args.interval,
        estimate_gradients=args.gradients, smoothing=args.smoothing, ambiguity_resolution=args.ar,
        osb_matching=args.osb_matching, glonass_ar=not args.no_glonass_ar,
        glonass_wl_rate=args.glonass_wl_rate, glonass_ifb_rate=args.glonass_ifb_rate,
    )
    _with_settings(cfg, args)
    target = args.target
    gbias = args.glonass_biases
    if Path(target).exists():
        if args.sp3:

            target = _observations(target)
            gpt = _troposphere(args, target.epochs[0])
            if "R" in cfg.systems and args.nav:
                from .positioning.glonass import channel_table

                target.header.glonass_slots = channel_table(target.header, _navigation(*args.nav))
            sol = ppp_files(
                target, args.sp3, args.clk, args.antex, (args.bias or []) + (gbias or []) or None, args.erp, _blq(args),
                cfg, troposphere=gpt, attitude=args.attitude, satellite_antex=args.sat_antex,
                second_order=_second_order(args, target.epochs[0]),
            )
        else:

            obs = _observations(target)
            sol = ppp_auto(
                obs.header.station, obs.epochs[0], ac=args.ac, campaign=args.campaign, solution=args.solution,
                config=cfg, downloader=_downloader(args), obs=obs, blq=args.blq, troposphere=_tropo_auto(args, obs.epochs[0]),
                glonass_biases=gbias, second_order=args.second_order,
            )
        station = sol.info.get("station")
        date = sol.epochs[0] if sol.epochs.size else None
    else:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        sol = ppp_auto(
            target, args.date, ac=args.ac, campaign=args.campaign, solution=args.solution, config=cfg,
            downloader=_downloader(args), blq=args.blq, troposphere=_tropo_auto(args, args.date),
            glonass_biases=gbias, second_order=args.second_order,
        )
        station, date = target, args.date
    print(f"products: {sol.info.get('products', 'user files')}   constellations: {sol.info.get('systems')}"
          f"   troposphere: {sol.info.get('troposphere')}")
    if sol.info.get("second_order_ionosphere"):
        print("second-order ionosphere: corrected")
    if args.ar:
        print(f"satellite attitude: {sol.info.get('attitude')}")
        for name, g in (sol.info.get("glonass") or {}).items():
            wl = "not resolved" if not g.get("wl_accepted") else f"{g['wl_rate']:+.3f} cycles per channel"
            nl = "not estimated" if g.get("rate") is None else f"{1000 * g['rate']:+.1f} mm per channel ({g['source']})"
            fixed = sol.extra.get("glonass_fixed")
            share = ""
            if fixed is not None and sol.valid.any():
                share = f", GLONASS fixed in {100 * fixed[sol.valid].mean():.1f} % of the epochs"
            print(f"GLONASS {name}: receiver wide-lane rate {wl}, narrow-lane rate {nl}{share}")
    return _finish(sol, args, station, date)


def _station_day(args):
    """Station id, day and observations of a target that is a file or a
    station id with ``--date``."""

    if Path(args.target).exists():
        obs = _observations(args.target)
        return obs.header.station, obs.epochs[0], obs
    if not args.date:
        raise ValueError("give an observation file, or a station id together with --date")
    return args.target, args.date, None


def _write(result, figure, args) -> int:
    print(result.summary())
    if args.out:
        result.write_csv(args.out)
        print(f"written to {args.out}")
    if args.plot:
        figure(result, path=args.plot)
        print(f"figure written to {args.plot}")
    return 0


def cmd_pwv(args) -> int:
    from . import plot
    from .pipeline import water_vapour_auto

    station, date, obs = _station_day(args)
    wv, sol = water_vapour_auto(
        station, date, systems=args.systems, downloader=_downloader(args), obs=obs, troposphere=args.troposphere,
        met=args.met or False, ac=args.ac, campaign=args.campaign, solution=args.solution, blq=args.blq)
    print(f"products: {sol.info.get('products')}")
    return _write(wv.average(args.average) if args.average else wv, plot.water_vapour, args)


def cmd_tec(args) -> int:
    from . import plot
    from .pipeline import ionosphere_auto

    station, date, obs = _station_day(args)
    tec, sol = ionosphere_auto(
        station, date, systems=args.systems, calibration=args.calibration, downloader=_downloader(args), obs=obs,
        elevation_mask=args.elevation, ac=args.ac, campaign=args.campaign, solution=args.solution)
    print(f"products: {sol.info.get('products')}")
    return _write(tec, plot.electron_content, args)


def cmd_roti(args) -> int:
    from . import plot
    from .atmosphere import roti
    from .orbits.broadcast import BroadcastEphemeris

    station, date, obs = _station_day(args)
    dl = _downloader(args)
    obs = obs if obs is not None else _observations(dl.obs(station, date))
    nav = _navigation(*(args.nav or [dl.nav(obs.epochs[0])]))
    return _write(roti(obs, BroadcastEphemeris(nav), systems=args.systems, window=60.0 * args.window,
                       elevation_mask=args.elevation), plot.roti, args)


def cmd_series(args) -> int:
    from . import plot
    from .pipeline import coordinate_series, series_dates
    from .timeseries import CoordinateSeries

    files = [s for s in args.targets if Path(s).suffix.lower() == ".csv"]
    stations = [s for s in args.targets if s not in files]
    series = {s: CoordinateSeries.read_csv(s) for s in files}
    if stations:
        if not (args.start and args.end):
            raise ValueError("give --start and --end, or the CSV file of a series")
        every = args.every if args.every == "month" else int(args.every)

        def progress(date, station, err):
            if not args.quiet:
                print(f"  {date} {station:9s} {'ok' if err is None else 'skipped: ' + err}", flush=True)

        series.update(coordinate_series(
            stations, series_dates(args.start, args.end, every), directory=args.dir, systems=args.systems, ac=args.ac or "COD",
            campaign=args.campaign, solution=args.solution, second_order=args.second_order, jobs=args.jobs,
            downloader=_downloader(args), progress=progress))
    for name, s in series.items():
        for epoch, kind, before, after in s.equipment_changes():
            print(f"{s.station}: {kind} changed about {str(epoch)[:10]}: {before} -> {after}")
        motion = s.fit(steps=args.steps)
        print(motion.summary())
        hint = s.suggest_step(steps=args.steps)
        if hint:
            print(f"  a step about {str(hint[0])[:10]} would reduce the scatter by a factor of {hint[1]:.1f}: "
                  "earthquake or change at the station? (--steps DATE)")
        if args.plot:
            path = Path(args.plot)
            path = path if len(series) == 1 else path.with_name(f"{path.stem}_{s.station}{path.suffix}")
            plot.coordinate_series(s, motion, path=path)
            print(f"figure written to {path}")
    return 0 if series else 1


def cmd_transform(args) -> int:
    from .coords import ecef_to_enu, ecef_to_geodetic, geodetic_to_ecef
    from .frames import decimal_year, transform

    v = np.array(args.coordinates, dtype=float)
    if args.geodetic:
        v = np.array(geodetic_to_ecef(np.radians(v[0]), np.radians(v[1]), v[2]))
    elif np.linalg.norm(v) < 6.0e6:
        raise ValueError("X Y Z are Earth-fixed coordinates in metres (latitude, longitude and height: --geodetic)")
    out, vel = transform(v, args.source, args.target, args.epoch, args.velocity, args.plate, args.to_epoch)
    lat, lon, h = (float(q) for q in ecef_to_geodetic(out))
    end = decimal_year(args.to_epoch if args.to_epoch is not None else args.epoch)
    print(f"{args.source} at {decimal_year(args.epoch):.4f} -> {args.target} at {end:.4f}")
    print(f"  X {out[0]:.4f}  Y {out[1]:.4f}  Z {out[2]:.4f} m")
    print(f"  lat {np.degrees(lat):.10f} deg  lon {np.degrees(lon):.10f} deg  h {h:.4f} m")
    geoid = _geoid(args)
    if args.map or geoid is not None:
        from .projection import map_positions

        for text in map_positions(out, args.map, geoid).lines():
            print(f"  {text}")
    if vel is not None:
        e = 1e3 * ecef_to_enu(vel, lat, lon)
        print(f"  velocity  X {vel[0]:.4f}  Y {vel[1]:.4f}  Z {vel[2]:.4f} m/yr   (east {e[0]:.1f}, north {e[1]:.1f}, up {e[2]:.1f} mm/yr)")
    return 0


def cmd_coords(args) -> int:
    from .coords import dms_string, ecef_to_geodetic, geodetic_to_ecef
    from .geoid import geoid_height
    from .projection import get_projection, map_positions

    v = [float(x) for x in args.coordinates]
    geoid = _geoid(args)
    if args.from_map:
        lat, lon = (float(x) for x in get_projection(args.from_map).inverse(v[0], v[1]))
        if not np.isfinite(lat):
            raise ValueError(f"{v[0]:.3f}, {v[1]:.3f} are not map coordinates of {args.from_map} (easting, northing, height)")
        h = v[2]
    elif args.geodetic:
        lat, lon, h = v
        if abs(lat) > 90.0 or abs(lon) > 360.0:
            raise ValueError("--geodetic: latitude and longitude in degrees and the height in metres are expected")
    else:
        if np.linalg.norm(v) < 6.0e6:
            raise ValueError("X Y Z are Earth-fixed coordinates in metres (others: --geodetic, --from-map)")
        lat, lon, h = (float(q) for q in ecef_to_geodetic(np.array(v)))
        lat, lon = np.degrees(lat), np.degrees(lon)
    if args.orthometric:
        if geoid is None:
            raise ValueError("--orthometric needs a geoid model (--geoid)")
        h += float(geoid_height(geoid, lat, lon))
    xyz = geodetic_to_ecef(np.radians(lat), np.radians(lon), h)
    print(f"X {xyz[0]:.4f}  Y {xyz[1]:.4f}  Z {xyz[2]:.4f} m")
    print(f"lat {lat:.10f} deg  lon {lon:.10f} deg  h {h:.4f} m")
    print(f"    {dms_string(np.radians(lat))}   {dms_string(np.radians(lon), False)}")
    print("\n".join(map_positions(xyz, args.map or "utm", geoid).lines()))
    return 0


def cmd_glonass_biases(args) -> int:
    from .pipeline import glonass_biases

    stations = list(args.stations)
    if args.station_file:
        stations += [w for line in Path(args.station_file).read_text(encoding="utf-8").splitlines()
                     for w in line.split("#", 1)[0].split()]
    if len(stations) < 2:
        print("error: give at least two stations", file=sys.stderr)
        return 2

    def progress(st, err):
        if not args.quiet:
            print(f"  {st:9s} {'ok' if err is None else 'skipped: ' + err}", flush=True)

    gb = glonass_biases(
        stations, args.date, ac=args.ac, campaign=args.campaign, solution=args.solution, step=args.step,
        jobs=args.jobs, output=args.output, window=args.window, downloader=_downloader(args),
        troposphere=args.troposphere, progress=progress,
    )
    print(gb.summary())
    print(f"biases written to {args.output}")
    return 0


def cmd_relative(args) -> int:
    from .pipeline import reference_position, relative_auto, relative_files
    from .positioning.relative import RelativeConfig

    if args.systems is None:
        args.systems = "GE" if args.frequencies == 1 else "G"
    if args.moving_base:
        if args.base_position:
            print("error: --moving-base computes the position of the base itself, leave --base-position out", file=sys.stderr)
            return 2
        args.mode = "kinematic"
    elif args.length is not None:
        print("error: --length is for two antennas on one platform, use it with --moving-base", file=sys.stderr)
        return 2
    # between two antennas on one platform the ionosphere is the same
    use_map = args.gim if args.gim is not None else args.frequencies == 1 and not args.moving_base
    cfg = (RelativeConfig.single if args.frequencies == 1 else RelativeConfig)(
        systems=args.systems, mode=args.mode, elevation_mask=args.elevation, interval=args.interval,
        ambiguity_resolution=not args.float, glonass_ar=not args.no_glonass_ar, glonass_ifb=args.glonass_ifb,
        glonass_ifb_rate=tuple(args.glonass_ifb_rate) if args.glonass_ifb_rate else None,
        align_epochs=args.align_epochs, smoothing=args.smoothing, moving_base=args.moving_base, baseline_length=args.length,
    )
    _with_settings(cfg, args)
    base_pos = np.array(args.base_position, dtype=float) if args.base_position else None
    if Path(args.rover).exists() and Path(args.base).exists():

        rov, bas = _observations(args.rover), _observations(args.base)
        date = rov.epochs[0] if rov.n_epochs else None
        dl = None
        nav = args.nav
        if not nav and not args.sp3:
            dl = _downloader(args)
            nav = [dl.nav(date)]
        antex = args.antex
        if antex is None:
            from .download import DownloadError, say_if_silent

            try:
                antex = (dl or _downloader(args)).antex(date)
            except DownloadError as exc:
                say_if_silent(exc, "no antenna calibrations are used")
                antex = None
        if base_pos is None and args.compare and not args.moving_base:
            base_pos = reference_position(bas.header.station, date, _downloader(args))
        ionex = args.ionex
        if use_map and not ionex:
            from .download import DownloadError

            try:
                ionex = _downloader(args).ionex(date)
            except DownloadError as exc:
                print(f"no ionosphere map ({exc}); the baseline is computed without it", file=sys.stderr)
        sol = relative_files(rov, bas, nav, args.sp3, args.clk, base_pos, antex, cfg, troposphere=_troposphere(args, date),
                             velocity=args.velocity, ionex=ionex)
        station = sol.info.get("station")
    else:
        if not args.date:
            print("error: give two observation files, or two station ids together with --date", file=sys.stderr)
            return 2
        sol = relative_auto(
            args.rover, args.base, args.date, config=cfg, downloader=_downloader(args), base_position=base_pos,
            orbits="precise" if args.precise else "broadcast", troposphere=_tropo_auto(args, args.date),
            velocity=args.velocity, ionosphere_map=args.ionex or use_map,
        )
        station, date = args.rover, args.date
    print(f"rover {sol.info.get('station')}   base {sol.info.get('base_station')}   constellations: {sol.info.get('systems')}"
          f"   {'one frequency' if sol.info.get('frequencies') == 1 else 'two frequencies'}"
          f"   ionosphere {'estimated' if sol.info.get('estimate_ionosphere') else 'neglected'}"
          f"{' after correction with the map' if sol.info.get('ionosphere_map') else ''}"
          f"   troposphere {'estimated' if sol.info.get('estimate_troposphere') else 'model'}")
    for name, g in (sol.info.get("glonass") or {}).items():
        rate = g.get("rate")
        text = "not determined" if rate is None else f"{1000.0 * rate:+.1f} mm per channel"
        print(f"GLONASS {name}: inter-frequency bias rate {text} ({g.get('source')})")
    if args.save_baseline:
        from .positioning.adjustment import Baseline, write_baselines

        if sol.final_xyz is None:
            print("error: --save-baseline needs a static solution", file=sys.stderr)
            return 2
        write_baselines([Baseline.from_solution(sol, label=str(sol.epochs[0])[:16])], args.save_baseline)
        print(f"baseline added to {args.save_baseline}")
    return _finish(sol, args, station, date)


def cmd_ins(args) -> int:
    from .download import DownloadError, say_if_silent
    from .inertial import InsConfig
    from .io import read_imu
    from .pipeline import ins_files, reference_position, resolve_products
    from .positioning.ambiguity import ARConfig
    from .positioning.ppp import PPPConfig
    from .positioning.relative import RelativeConfig

    if args.output_rate and not args.loose:
        print("error: --output-rate needs --loose", file=sys.stderr)
        return 2
    rov = _observations(args.rover)
    date = rov.epochs[0] if rov.n_epochs else None
    imu = read_imu(args.imu, columns=args.imu_columns, axes=args.imu_axes, accel_unit=args.accel_unit, gyro_unit=args.gyro_unit,
                   time_system=args.imu_time, week=args.imu_week)
    print(imu.summary())
    ins = InsConfig(noise=args.imu_class, lever_arm=args.lever_arm, vehicle=args.vehicle, rear_axle=args.rear_axle or (0.0, 0.0, 0.0),
                    smoothing=args.smoothing, heading=args.heading, output_rate=args.output_rate)
    # --set reaches the options of the IMU and those of the engine
    mine = [s for s in args.set or [] if hasattr(ins, str(s).partition("=")[0].strip().split(".")[0])]
    extensions.apply_settings(ins, mine)
    files = dict(nav=args.nav, sp3=args.sp3, clk=args.clk, antex=args.antex)
    dl = _downloader(args)
    if args.base is None:
        cfg = PPPConfig(mode="kinematic", systems=args.systems, elevation_mask=args.elevation, ambiguity_resolution=not args.float,
                        ar=ARConfig.fast())
        files.update(bias=args.bias, erp=args.erp)
        if not args.sp3:
            found, line = resolve_products(date, args.systems, not args.float, downloader=dl)
            print("products:", " ".join(line))
            files.update({k: found.get(k) for k in ("sp3", "clk", "antex", "bias", "erp", "attitude", "satellite_antex")})
        if not args.nav and "R" in args.systems:
            files["nav"] = [dl.nav(date)]                   # frequency channels of GLONASS
        base, base_pos = None, None
    else:
        cfg = RelativeConfig(mode="kinematic", systems=args.systems, elevation_mask=args.elevation, align_epochs=args.align_epochs,
                             ambiguity_resolution=not args.float)
        base = _observations(args.base)
        if not args.nav and not args.sp3:
            files["nav"] = [dl.nav(date)]
        if args.antex is None:
            try:
                files["antex"] = dl.antex(date)
            except DownloadError as exc:
                say_if_silent(exc, "no antenna calibrations are used")
        base_pos = np.array(args.base_position, dtype=float) if args.base_position else None
        if base_pos is None and args.compare and base.header.station:
            base_pos = reference_position(base.header.station, date, dl)
    extensions.apply_settings(cfg, [s for s in args.set or [] if s not in mine])
    sol = ins_files(rov, imu, base, base_position=base_pos, config=cfg, ins=ins, coupling="loose" if args.loose else "tight",
                    troposphere=_troposphere(args, date), **files)
    return _finish(sol, args, None, date)


def cmd_adjust(args) -> int:
    from .positioning.adjustment import adjust_network, loop_misclosures, read_baselines

    def positions(items):
        return {name: np.array([float(v) for v in xyz], dtype=float) for name, *xyz in items or ()}

    baselines = read_baselines(args.baselines)
    net = adjust_network(baselines, positions(args.fix), positions(args.approximate), args.remove_outliers, args.limit,
                         args.relative_error * 1e-6, args.constant_error * 1e-3)
    print(net.summary())
    if args.loops:
        print("  misclosure of the triangles [mm]")
        for names, d in loop_misclosures([r.baseline for r in net.baselines if r.used]):
            print(f"  {' - '.join(names):30s} dX {1e3 * d[0]:7.1f}  dY {1e3 * d[1]:7.1f}  dZ {1e3 * d[2]:7.1f}")
    geoid = _geoid(args)
    if args.map or geoid is not None:
        from .projection import map_positions, model_name

        m = map_positions(net.xyz, args.map, geoid)
        head = ([f"{'easting':>14s} {'northing':>14s}"] if args.map else []) + ([f"{'height above geoid':>19s}"] if geoid is not None else [])
        title = ", ".join(model_name(x) for x in (m.projection, geoid) if x is not None)
        print(f"  {title} [m]\n  {'station':9s} " + " ".join(head))
        for i, s in enumerate(net.stations):
            row = [f"{v[i]:14.4f}" for k, v in m.columns().items() if k != "orthometric_height"]
            print(f"  {s:9s} " + " ".join(row + ([f"{m.orthometric_height[i]:19.3f}"] if geoid is not None else [])))
    if args.out:
        if args.out.lower().endswith(".snx"):
            from .io import read_antex, read_rinex_obs, write_sinex

            headers = [read_rinex_obs(f).header for f in args.observations or ()]
            write_sinex(net, args.out, epoch=args.epoch, headers={h.station: h for h in headers},
                        antex=read_antex(args.antex) if args.antex else None)
        else:
            net.write_csv(args.out, args.map, geoid)
        print(f"coordinates written to {args.out}")
    return 0


def _bands(items) -> dict:
    """``["G125", "E157"]`` -> ``{"G": ("1", "2", "5"), "E": ("1", "5", "7")}``."""
    out = {}
    for it in items or ():
        it = it.replace(":", "").replace("=", "").replace(",", "")
        if len(it) < 3 or not it[0].isalpha() or not it[1:].isdigit():
            raise ValueError(f"bands {it!r}: write the constellation letter and the band digits, e.g. G125")
        out[it[0].upper()] = tuple(it[1:])
    return out


def cmd_ppp_uc(args) -> int:
    from .pipeline import ppp_uc_auto, ppp_uc_files
    from .positioning.ambiguity import ARConfig
    from .positioning.ppp_uc import UCPPPConfig

    if args.systems is None:
        args.systems = "GEC" if args.fast_ar else "GE"
    kw = dict(systems=args.systems, mode=args.mode, elevation_mask=args.elevation, interval=args.interval,
              frequencies=args.frequencies, bands=_bands(args.bands), ambiguity_resolution=not args.float,
              map_sigma_tecu=args.map_sigma, map_every_epoch=args.map_every_epoch, estimate_gradients=args.gradients)
    if args.min_arc is not None:
        kw["ar"] = (ARConfig.fast if args.fast_ar else ARConfig)(min_arc_time=args.min_arc)
    if args.frequencies == 1:
        if args.fast_ar:
            print("error: --fast-ar needs two frequencies", file=sys.stderr)
            return 2
        kw["ambiguity_resolution"] = False
        args.gim = True
        cfg = UCPPPConfig.single(**kw)
    else:
        cfg = UCPPPConfig.fast(**kw) if args.fast_ar else UCPPPConfig(**kw)
    _with_settings(cfg, args)
    use_map = args.ionex or bool(args.gim)
    target = args.target
    window = args.start is not None or args.end is not None
    if not Path(target).exists() and window:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        target = str(_downloader(args).obs(target, args.date))
    if Path(target).exists():
        if window:

            target = _observations(target).select(start=args.start, end=args.end)
            if target.n_epochs == 0:
                print("error: no epochs between --start and --end", file=sys.stderr)
                return 1
        if args.sp3:

            if isinstance(target, str):
                target = _observations(target)
            gpt = _troposphere(args, target.epochs[0])
            ionex = args.ionex
            if args.gim and not ionex:

                first = target.epochs[0] if not isinstance(target, str) else _observations(target).epochs[0]
                ionex = _downloader(args).ionex(first)
            sol = ppp_uc_files(
                target, args.sp3, args.clk, args.antex, args.bias, args.erp, cfg, troposphere=gpt, attitude=args.attitude,
                satellite_antex=args.sat_antex, ionex=ionex, uniform_signals=not args.any_signal, blq=_blq(args),
                second_order=_second_order(args, target.epochs[0]),
            )
        else:

            obs = target if not isinstance(target, str) else _observations(target)
            sol = ppp_uc_auto(
                obs.header.station, obs.epochs[0], ac=args.ac, campaign=args.campaign, solution=args.solution,
                config=cfg, downloader=_downloader(args), obs=obs, ionosphere_map=use_map,
                troposphere=_tropo_auto(args, obs.epochs[0]), uniform_signals=not args.any_signal, blq=args.blq,
                second_order=args.second_order,
            )
        station = sol.info.get("station")
        date = sol.epochs[0] if sol.epochs.size else None
    else:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        sol = ppp_uc_auto(
            target, args.date, ac=args.ac, campaign=args.campaign, solution=args.solution, config=cfg,
            downloader=_downloader(args), ionosphere_map=use_map, troposphere=_tropo_auto(args, args.date),
            uniform_signals=not args.any_signal, blq=args.blq, second_order=args.second_order,
        )
        station, date = target, args.date
    freqs = " ".join(f"{k}:{''.join(v)}" for k, v in sol.info.get("frequencies", {}).items())
    print(f"products: {sol.info.get('products', 'user files')}   constellations: {sol.info.get('systems')}"
          f"   bands: {freqs}   ionosphere map: {'yes' if sol.info.get('ionosphere_map') else 'no'}")
    if sol.info.get("second_order_ionosphere"):
        print("second-order ionosphere: corrected")
    ar = sol.info.get("ambiguity_resolution")
    if ar:
        print(f"ambiguity groups: {' '.join(ar['groups'])}")
    return _finish(sol, args, station, date)


def cmd_nrtk(args) -> int:
    from .pipeline import network_rtk_auto, network_rtk_files, station_coordinates
    from .positioning.network import NetworkConfig, rover_config

    bands = _bands(args.bands) or {"G": ("1", "2"), "E": ("1", "5")}
    missing = [s for s in args.systems if s not in bands]
    if missing:
        print(f"error: no band pair for constellation(s) {''.join(missing)}; give e.g. --bands C26", file=sys.stderr)
        return 2
    cfg = _with_settings(NetworkConfig(systems=args.systems, bands=bands, elevation_mask=args.elevation, interval=args.interval), args)
    rcfg = rover_config(systems=args.systems, mode=args.mode, elevation_mask=args.elevation, bands=bands,
                        iono_sigma=args.iono_sigma, ambiguity_resolution=not args.float, interval=args.interval,
                        align_epochs=args.align_epochs)
    rpos = np.array(args.rover_position, dtype=float) if args.rover_position else None
    files = [args.rover, args.master, *args.aux]
    if all(Path(f).exists() for f in files):

        rov = _observations(args.rover)
        date = rov.epochs[0] if rov.n_epochs else None
        dl = None
        nav = args.nav
        if not nav and not args.sp3:
            dl = _downloader(args)
            nav = [dl.nav(date)]
        antex = args.antex
        if antex is None:
            from .download import DownloadError, say_if_silent

            try:
                antex = (dl or _downloader(args)).antex(date)
            except DownloadError as exc:
                say_if_silent(exc, "no antenna calibrations are used")
                antex = None
        master = _observations(args.master)
        aux = [_observations(a) for a in args.aux]
        names = [master.header.station] + [a.header.station for a in aux]
        coords = args.coordinates or station_coordinates(names, date, _downloader(args))
        sol = network_rtk_files(
            rov, master, aux, coords, args.method, nav=nav, sp3=args.sp3, clk=args.clk, antex=antex, troposphere=_troposphere(args, date),
            config=cfg, rover_config=rcfg, rover_position=rpos, start=args.start, end=args.end,
        )
        station = sol.info.get("station")
    else:
        if not args.date:
            print("error: give observation files, or station ids together with --date", file=sys.stderr)
            return 2
        rover_obs = args.rover if Path(args.rover).exists() else None
        sol = network_rtk_auto(
            args.rover, args.master, args.aux, args.date, args.method, config=cfg, rover_config=rcfg,
            downloader=_downloader(args), coordinates=args.coordinates,
            orbits="precise" if args.precise else "broadcast", troposphere=_tropo_auto(args, args.date),
            rover_obs=rover_obs, start=args.start, end=args.end, rover_position=rpos,
        )
        station, date = (None, sol.epochs[0] if sol.epochs.size else None) if rover_obs else (args.rover, args.date)
    net = sol.info["network"]
    print(f"network: master {net['master']}, auxiliaries {' '.join(net['auxiliaries'])}   method {args.method.upper()}"
          f"   rover {net['distance_to_master_km']:.1f} km from the master")
    if net.get("signals"):
        groups = {}
        per = dict(net["signals"])
        if net.get("rover_signals") is not None:
            per["rover"] = net["rover_signals"]
        for name, sig in per.items():
            text = "  ".join(f"{k}: {' '.join(v)}" for k, v in sig.items())
            groups.setdefault(text, []).append(name)
        for text, names in groups.items():
            print(f"signals {' '.join(names)}: {text}")
    for name, st in net["baselines"].items():
        print(f"  {net['master']} - {name}: {st['length_km']:6.1f} km, ambiguities fixed "
              f"{100.0 * st['fixed_fraction']:5.1f} %, position error {st['position_error_m'] * 1e3:6.1f} mm")
    if net.get("mac_cell"):
        print(f"MAC cell: {' - '.join(net['mac_cell'])}")
    return _finish(sol, args, station, date)


# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    from . import __version__

    # abbreviated options would change their meaning with every new option
    p = argparse.ArgumentParser(prog="pygnsslab", description="GNSS data handling and positioning toolkit", allow_abbrev=False)
    p.add_argument("--version", action="version", version=f"pygnsslab {__version__}")
    p.add_argument("--plugin", metavar="FILE", help="load a Python file or module with own models, formats and methods "
                                                    "(may be repeated; allowed at any place; docs/extending.md)")
    sub = p.add_subparsers(dest="command", required=True, parser_class=functools.partial(argparse.ArgumentParser, allow_abbrev=False))

    def common(sp):
        sp.add_argument("--cache", help="data cache directory (default: $PYGNSSLAB_DATA or ~/.pygnsslab)")
        sp.add_argument("-q", "--quiet", action="store_true", help="do not print downloads")
        sp.add_argument("--archive", metavar="NAME",
                        help="archive of observations and navigation files (" + ", ".join(extensions.archives.names())
                             + "; default bkg), or a folder on this computer")

    def tropo_opts(sp):
        g = sp.add_argument_group("troposphere")
        g.add_argument("--troposphere", default="vmf3", choices=extensions.troposphere.names(),
                       help="a priori model (default vmf3; falls back to gpt3 when the files of the day are not yet published): vmf3 = VMF3 grid + GRAD gradients (TU Wien, files of the day), "
                            "vmf3-site = site-wise VMF3 of listed stations (grid for others), gpt3 = empirical "
                            "GPT3 + VMF3 mapping + gradients, gpt2w = empirical GPT2w + VMF1, "
                            "niell = standard atmosphere + Niell")
        g.add_argument("--gpt", help="GPT2w or GPT3 grid file (instead of downloading one)")
        g.add_argument("--vmf3", nargs="+", metavar="FILE",
                       help="VMF3 files to use instead of downloading: grid files (V3GR_*/VMF3_*/GRAD_*.Hhh, "
                            "six-hourly, covering the session) and/or site-wise files (*.v3gr_g, *.vmf3_g)")
        g.add_argument("--orography", help="ellipsoidal heights of the VMF3 grid points (orography_ell_1x1 or "
                                           "_5x5; downloaded if omitted)")
        g.add_argument("--vmf3-stations", help="station coordinates of the site-wise VMF3 files (gnss.ell; "
                                               "downloaded if omitted)")
        g.add_argument("--no-tropo-gradients", action="store_true",
                       help="do not apply the a priori gradients of VMF3 / GPT3")

    def align_opt(sp):
        sp.add_argument("--align-epochs", action="store_true",
                        help="move the epochs to full seconds (or multiples of the sampling interval) if the receiver "
                             "gives times like 10:00:00.996; code and phase are corrected accordingly")

    def blq_opt(sp):
        sp.add_argument("--blq", nargs="?", const=True, metavar="FILE",
                        help="apply ocean tide loading: BLQ file with the coefficients of the station (without FILE: "
                             "downloaded, for the stations that CODE processes)")

    def second_opt(sp):
        sp.add_argument("--second-order", nargs="?", const=True, default=False, metavar="IONEX",
                        help="correct the second-order effect of the ionosphere (without IONEX: with the final TEC "
                             "maps of CODE, downloaded)")

    def product_opts(sp):
        sp.add_argument("--ac", default=None,
                        help="analysis centre of the products (COD, WUM, IGS, ...); default: COD, and for "
                             "ambiguity resolution WUM (Wuhan all-frequency, needs an Earthdata login)")
        sp.add_argument("--campaign", default=None, help="OPS or MGX (default: chosen from the constellations)")
        sp.add_argument("--solution", default=None, help="FIN, RAP or ULT (default: FIN, RAP for WUM)")

    def map_opts(sp):
        sp.add_argument("--map", metavar="NAME",
                        help="also give map coordinates: utm, tm (zone of the position), utm35n, tm30 (3-degree zone with the "
                             "central meridian 30), or tm:<meridian>,<scale>,<false easting>,<false northing>")
        sp.add_argument("--geoid", nargs="?", const="egm2008-5", metavar="MODEL",
                        help="also give the height above the geoid: egm2008 (default), egm96, egm84 (downloaded), or a file "
                             "(.pgm, .gtx, .isg)")

    def output_opts(sp):
        map_opts(sp)
        sp.add_argument("--set", nargs="+", metavar="NAME=VALUE", action="extend",
                        help="any other setting of the configuration, e.g. outlier_sigma=5 slip.gf_threshold=0.05 "
                             "(the documentation of this engine lists them)")
        sp.add_argument("-o", "--out", "--output", help="write the solution to this file: .kml (Google Earth), .gpx, .geojson, .snx (SINEX, static solutions), otherwise CSV")
        sp.add_argument("--plot", help="write an overview figure to this file (PNG, PDF or SVG; needs matplotlib)")
        sp.add_argument("--ref", nargs=3, type=float, metavar=("X", "Y", "Z"), help="reference ECEF coordinates [m]")
        sp.add_argument("--ref-sinex", help="SINEX file with reference coordinates")
        sp.add_argument("--compare", action="store_true",
                        help="compare with the CODE daily SINEX / IGS20 coordinates of the station")

    d = sub.add_parser("download", help="download data or products")
    d.add_argument("what", help="obs, nav, products, antex, sp3, clk, erp, bia, dcb, snx, ionex, tro or att")
    d.add_argument("date", help="day, e.g. 2024-04-09 or '2024 100'")
    d.add_argument("-s", "--station", nargs="+", help="station id(s) for 'obs'")
    d.add_argument("--systems", default="G", help="constellations the products must cover")
    d.add_argument("--nav-version", type=int, default=3, choices=(2, 3, 4))
    d.add_argument("--ar", action="store_true",
                   help="'products': also fetch what ambiguity resolution needs (attitude, ANTEX of the time)")
    d.add_argument("--archived", action="store_true",
                   help="'antex': the file version that was in use at the date instead of the current one")
    product_opts(d)
    common(d)
    d.set_defaults(func=cmd_download)

    i = sub.add_parser("info", help="summarise GNSS files")
    i.add_argument("files", nargs="+")
    i.set_defaults(func=cmd_info)

    k = sub.add_parser("qc", help="quality check of observation files (completeness, slips, multipath, SNR)")
    k.add_argument("files", nargs="+")
    k.add_argument("--systems", default=None, help="constellations to analyse (default: all)")
    k.add_argument("--satellites", action="store_true", help="also print the per-satellite table")
    k.set_defaults(func=cmd_qc)

    v = sub.add_parser("convert", help="write an observation file as RINEX 3, optionally filtered")
    v.add_argument("file", help="observation file (RINEX 2/3/4, Hatanaka, compressed)")
    v.add_argument("-o", "--output", "--out", required=True, help="output file (.gz is compressed)")
    v.add_argument("--systems", default=None, help="keep these constellations, e.g. GE")
    v.add_argument("--satellites", nargs="+", default=None, help="keep these satellites")
    v.add_argument("--start", default=None, help="first epoch, e.g. 2024-04-09T06:00:00")
    v.add_argument("--end", default=None, help="last epoch")
    v.add_argument("--interval", type=float, default=None, help="decimate to this interval [s]")
    v.set_defaults(func=cmd_convert)

    c = sub.add_parser("crx2rnx", help="decompress Hatanaka files")
    c.add_argument("files", nargs="+")
    c.add_argument("-o", "--output", "--out", help="output file (single input only)")
    c.set_defaults(func=cmd_crx2rnx)

    s = sub.add_parser("spp", help="single point positioning")
    s.add_argument("target", help="RINEX observation file, or a station id (with --date)")
    s.add_argument("--date", help="day to process when a station id is given")
    s.add_argument("--nav", nargs="+", help="navigation file(s); downloaded if omitted")
    s.add_argument("--nav-version", type=int, choices=(3, 4),
                   help="RINEX version of the downloaded navigation file (default: 4 if the signals need its group delays, otherwise 3)")
    s.add_argument("--systems", default="GREC")
    s.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    s.add_argument("--ionosphere", default="auto", choices=["auto", "iono-free", "klobuchar", "ionex", "none"] + extensions.ionosphere.names(),
                   help="ionosphere handling; 'ionex' uses a global ionosphere map on one frequency")
    s.add_argument("--ionex", help="IONEX file for --ionosphere ionex (downloaded if omitted)")
    s.add_argument("--velocity", action="store_true", help="also compute the velocity from the Doppler observations")
    output_opts(s)
    common(s)
    s.set_defaults(func=cmd_spp)

    q = sub.add_parser("ppp", help="precise point positioning")
    q.add_argument("target", help="RINEX observation file, or a station id (with --date)")
    q.add_argument("--date", help="day to process when a station id is given")
    q.add_argument("--systems", default=None, help="constellations, e.g. G, GE, GREC (default G, with --fast-ar GEC)")
    q.add_argument("--mode", default="static", choices=("static", "kinematic"))
    q.add_argument("--elevation", type=float, default=7.0, help="elevation mask [deg]")
    q.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    q.add_argument("--gradients", dest="gradients", action="store_true", default=None,
                   help="estimate tropospheric gradients (default: in static mode)")
    q.add_argument("--no-gradients", dest="gradients", action="store_false")
    q.add_argument("--smoothing", "--smooth", dest="smoothing", action="store_true", default=None,
                   help="apply the backward smoother (default: in kinematic mode)")
    q.add_argument("--no-smoothing", dest="smoothing", action="store_false")
    q.add_argument("--sp3", nargs="+", help="orbit file(s); products are downloaded if omitted")
    q.add_argument("--clk", nargs="+", help="clock file(s)")
    q.add_argument("--antex", help="ANTEX file")
    q.add_argument("--bias", nargs="+", help="bias file(s)")
    q.add_argument("--erp", nargs="+", help="Earth rotation parameter file(s)")
    q.add_argument("--ar", action="store_true",
                   help="resolve the integer ambiguities (needs satellite phase biases, e.g. CODE final products)")
    q.add_argument("--float", dest="ar", action="store_false", help="do not resolve the integer ambiguities (default)")
    q.add_argument("--fast-ar", action="store_true",
                   help="--ar with other acceptance rules: earlier first fix, tested with little data")
    q.add_argument("--osb-matching", default="lenient", choices=("lenient", "strict"),
                   help="match observed signals to the satellite biases exactly (strict) or fall back to the bias "
                        "of another tracking mode of the same band / signal (lenient, default)")
    q.add_argument("--attitude", nargs="+", help="satellite attitude file(s) (ORBEX)")
    q.add_argument("--sat-antex", help="ANTEX file for the satellite antennas (the version the products refer to)")
    blq_opt(q)
    second_opt(q)
    g = q.add_argument_group("GLONASS ambiguity resolution (with --ar)")
    g.add_argument("--glonass-biases", nargs="+", metavar="FILE",
                   help="SINEX-BIAS file(s) with GLONASS satellite phase biases (pygnsslab glonass-biases) "
                        "for the same day and product line")
    g.add_argument("--no-glonass-ar", action="store_true", help="keep the GLONASS ambiguities float")
    g.add_argument("--glonass-wl-rate", type=float, default=None, metavar="CYC",
                   help="receiver wide-lane bias rate [cycles per channel] (default: estimated)")
    g.add_argument("--glonass-ifb-rate", type=float, default=None, metavar="M",
                   help="receiver narrow-lane bias rate [m per channel] (default: estimated)")
    g.add_argument("--nav", nargs="+", help="broadcast navigation file(s) for the GLONASS channel numbers "
                                            "(with --sp3; otherwise downloaded)")
    tropo_opts(q)
    product_opts(q)
    output_opts(q)
    common(q)
    q.set_defaults(func=cmd_ppp)

    def analysis(name, text, systems, func, products=True):
        a = sub.add_parser(name, help=text)
        a.add_argument("target", help="RINEX observation file, or a station id (with --date)")
        a.add_argument("--date", help="day to process when a station id is given")
        a.add_argument("--systems", default=systems, help=f"constellations (default {systems})")
        a.add_argument("-o", "--out", "--output", help="write the series to this CSV file")
        a.add_argument("--plot", help="write a figure to this file (PNG, PDF or SVG; needs matplotlib)")
        if products:
            product_opts(a)
        common(a)
        a.set_defaults(func=func)
        return a

    a = analysis("pwv", "precipitable water vapour above a station (static PPP)", "GE", cmd_pwv)
    a.add_argument("--met", nargs="?", const=True, metavar="FILE",
                   help="use measured pressure: RINEX meteorological file (without FILE: downloaded for the station); "
                        "default: pressure of the troposphere model")
    a.add_argument("--troposphere", default="vmf3", choices=("vmf3", "vmf3-site"),
                   help="weather model for pressure and mapping functions (default vmf3)")
    a.add_argument("--average", type=float, metavar="MIN", help="means over this many minutes")
    blq_opt(a)

    a = analysis("tec", "total electron content above a station (uncombined PPP)", "GE", cmd_tec)
    a.add_argument("--calibration", default="map", choices=("map", "local"),
                   help="receiver biases from the CODE global ionosphere map (default) or from the station's own data")
    a.add_argument("--elevation", type=float, default=20.0, help="elevation mask [deg] (default 20)")

    a = analysis("roti", "rate of TEC index: how disturbed the ionosphere is", "GE", cmd_roti, products=False)
    a.add_argument("--window", type=float, default=5.0, help="length of the windows [min] (default 5)")
    a.add_argument("--elevation", type=float, default=30.0, help="elevation mask [deg] (default 30)")
    a.add_argument("--nav", nargs="+", help="broadcast navigation file(s) (downloaded if omitted)")

    ts = sub.add_parser("series", help="coordinate time series: velocity, seasonal motion and steps of stations")
    ts.add_argument("targets", nargs="+", metavar="STATION|FILE.csv",
                    help="station ids to process, or CSV files of series to analyse again")
    ts.add_argument("--start", help="first day, e.g. 2022-12-15")
    ts.add_argument("--end", help="last day")
    ts.add_argument("--every", default="month", metavar="N", help="one day per 'month' (default) or every N days")
    ts.add_argument("--dir", default=".", help="directory of the CSV files; days in them are not processed again")
    ts.add_argument("--systems", default="GE", help="constellations (default GE)")
    ts.add_argument("--second-order", action="store_true",
                    help="correct the second-order effect of the ionosphere with the TEC maps of CODE")
    ts.add_argument("--jobs", type=int, default=1, help="days processed in parallel")
    ts.add_argument("--steps", nargs="*", default=None, metavar="DATE",
                    help="dates of steps, e.g. earthquakes (default: changes of the antenna; without DATE: none)")
    ts.add_argument("--plot", help="write a figure to this file (PNG, PDF or SVG; needs matplotlib)")
    product_opts(ts)
    common(ts)
    ts.set_defaults(func=cmd_series)

    tf = sub.add_parser("transform", help="coordinates in another reference frame (ITRF, IGS, ETRF) and at another epoch")
    tf.add_argument("coordinates", nargs=3, type=float, metavar=("X", "Y", "Z"), help="Earth-fixed coordinates [m]")
    tf.add_argument("--geodetic", action="store_true", help="the coordinates are latitude, longitude [deg] and ellipsoidal height [m] (GRS80)")
    tf.add_argument("--from", dest="source", required=True, metavar="FRAME", help="e.g. IGS20, ITRF2014")
    tf.add_argument("--to", dest="target", required=True, metavar="FRAME", help="e.g. ETRF2000")
    tf.add_argument("--epoch", required=True, help="epoch of the coordinates: date or decimal year")
    tf.add_argument("--to-epoch", help="epoch of the result (needs --velocity or --plate)")
    tf.add_argument("--velocity", nargs=3, type=float, metavar=("VX", "VY", "VZ"), help="velocity in the source frame [m/yr]")
    tf.add_argument("--plate", help="velocity of a tectonic plate, e.g. EURA, NUBI, NOAM (ITRF2020 plate motion model)")
    map_opts(tf)
    common(tf)
    tf.set_defaults(func=cmd_transform)

    cs = sub.add_parser("coords", help="convert coordinates: Earth-fixed, geographic, map (UTM, 3-degree zones), height above the geoid")
    cs.add_argument("coordinates", nargs=3, type=float, metavar=("X", "Y", "Z"), help="Earth-fixed coordinates [m]")
    given = cs.add_mutually_exclusive_group()
    given.add_argument("--geodetic", action="store_true", help="the coordinates are latitude, longitude [deg] and height [m]")
    given.add_argument("--from-map", metavar="NAME", help="the coordinates are easting, northing and height [m] in this projection, e.g. utm35n, tm30")
    cs.add_argument("--orthometric", action="store_true", help="the given height is above the geoid (needs --geoid)")
    map_opts(cs)
    common(cs)
    cs.set_defaults(func=cmd_coords)

    gb = sub.add_parser("glonass-biases",
                        help="estimate GLONASS satellite phase biases for PPP ambiguity resolution from a network")
    gb.add_argument("date", help="day, e.g. 2026-10-12")
    gb.add_argument("stations", nargs="*", help="network station ids (e.g. WTZR VIS0 ONSA ...)")
    gb.add_argument("--station-file", help="text file with station ids (whitespace separated, # comments)")
    gb.add_argument("-o", "--output", "--out", required=True, help="SINEX-BIAS output file (.gz is compressed)")
    gb.add_argument("--ac", default="WUM", help="analysis centre of the products (default WUM)")
    gb.add_argument("--campaign", default="MGX", help="campaign (default MGX)")
    gb.add_argument("--solution", default="RAP", help="solution type (default RAP)")
    gb.add_argument("--step", type=float, default=3600.0, help="spacing of the narrow-lane bias knots [s]")
    gb.add_argument("--window", type=float, default=300.0, help="length of the bias windows in the file [s]")
    gb.add_argument("--jobs", type=int, default=1, help="stations processed in parallel")
    gb.add_argument("--troposphere", default="vmf3", choices=[n for n in extensions.troposphere.names() if n != "vmf3-site"],
                    help="a priori troposphere model (default vmf3)")
    common(gb)
    gb.set_defaults(func=cmd_glonass_biases)

    u = sub.add_parser("ppp-uc", help="uncombined multi-frequency PPP with ambiguity resolution")
    u.add_argument("target", help="RINEX observation file, or a station id (with --date)")
    u.add_argument("--date", help="day to process when a station id is given")
    u.add_argument("--systems", default=None,
                   help="constellations: G, E, C (BeiDou-3), J; default GE, with --fast-ar GEC")
    u.add_argument("--mode", default="static", choices=("static", "kinematic"))
    u.add_argument("--frequencies", type=int, default=3, choices=(1, 2, 3),
                   help="frequencies per constellation (default 3 where the receiver tracks them)")
    u.add_argument("--bands", nargs="+", metavar="SYS+BANDS",
                   help="bands per constellation, e.g. G125 E157 C265 (default: these)")
    u.add_argument("--elevation", type=float, default=7.0, help="elevation mask [deg]")
    u.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    u.add_argument("--start", default=None, help="first epoch, e.g. 2024-04-09T06:00:00 (a cold start there)")
    u.add_argument("--end", default=None, help="last epoch")
    u.add_argument("--float", action="store_true", help="do not resolve the integer ambiguities")
    u.add_argument("--ar", dest="float", action="store_false", help="resolve the integer ambiguities (default)")
    u.add_argument("--fast-ar", action="store_true",
                   help="other acceptance rules, BeiDou-3 added: earlier first fix, tested with little data")
    u.add_argument("--min-arc", type=float, default=None,
                   help="use an ambiguity for fixing after this many seconds (default 120)")
    u.add_argument("--gim", action="store_true",
                   help="constrain the slant ionospheric delays with the CODE global ionosphere map")
    u.add_argument("--ionex", help="IONEX file to use as ionosphere constraint (implies --gim)")
    u.add_argument("--map-sigma", type=float, default=3.0,
                   help="minimum standard deviation of the map's vertical TEC [TECU] (default 3)")
    u.add_argument("--map-every-epoch", action="store_true",
                   help="apply the map constraint at every epoch, not only when a delay is set up")
    u.add_argument("--any-signal", action="store_true",
                   help="let the engine choose the signal per satellite instead of one per band and constellation")
    u.add_argument("--sp3", nargs="+", help="orbit file(s); products are downloaded if omitted")
    u.add_argument("--clk", nargs="+", help="clock file(s)")
    u.add_argument("--antex", help="ANTEX file")
    u.add_argument("--bias", nargs="+", help="bias file(s) with code and phase OSB of all frequencies used")
    u.add_argument("--erp", nargs="+", help="Earth rotation parameter file(s)")
    u.add_argument("--attitude", nargs="+", help="satellite attitude file(s) (ORBEX)")
    u.add_argument("--sat-antex", help="ANTEX file for the satellite antennas (the version the products refer to)")
    u.add_argument("--gradients", action="store_true", help="estimate horizontal troposphere gradients")
    u.add_argument("--no-gradients", dest="gradients", action="store_false", help="do not estimate them (default)")
    blq_opt(u)
    second_opt(u)
    tropo_opts(u)
    product_opts(u)
    output_opts(u)
    common(u)
    u.set_defaults(func=cmd_ppp_uc)

    r = sub.add_parser("relative", help="baseline between two receivers (double differences)")
    r.add_argument("rover", help="RINEX observation file of the rover, or a station id (with --date)")
    r.add_argument("base", help="RINEX observation file of the base station, or a station id")
    r.add_argument("--date", help="day to process when station ids are given")
    r.add_argument("--systems", default=None, help="constellations, e.g. G, GE (default G, with one frequency GE)")
    r.add_argument("--mode", default="static", choices=("static", "kinematic"), help="motion of the rover")
    r.add_argument("--frequencies", type=int, default=2, choices=(1, 2),
                   help="1: use L1 and E1 only, for receivers with one frequency (default 2)")
    r.add_argument("--moving-base", action="store_true",
                   help="the base moves too, e.g. two antennas on one vehicle: vector, heading and pitch at every epoch")
    r.add_argument("--length", type=float, metavar="M", help="known distance between the two antennas [m] (with --moving-base)")
    r.add_argument("--gim", action=argparse.BooleanOptionalAction, default=None,
                   help="take the difference of the ionosphere between the stations from the CODE map (default: with one frequency)")
    r.add_argument("--ionex", help="IONEX file to use instead of downloading one (implies --gim)")
    r.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    r.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    align_opt(r)
    r.add_argument("--save-baseline", metavar="FILE", help="add the static baseline to a file for the adjustment of a network (command adjust)")
    r.add_argument("--smoothing", "--smooth", dest="smoothing", action="store_true",
                   help="kinematic mode: smooth forward and backward and fix the ambiguities from the smoothed states")
    r.add_argument("--no-smoothing", dest="smoothing", action="store_false", help="filter forward only (default)")
    r.add_argument("--velocity", action="store_true", help="also compute the velocity of the rover from its Doppler observations")
    r.add_argument("--base-position", nargs=3, type=float, metavar=("X", "Y", "Z"),
                   help="ECEF coordinates of the base marker [m] (default: reference coordinates or RINEX header)")
    r.add_argument("--float", action="store_true", help="do not resolve the integer ambiguities")
    r.add_argument("--ar", dest="float", action="store_false", help="resolve the integer ambiguities (default)")
    r.add_argument("--no-glonass-ar", action="store_true", help="keep the GLONASS ambiguities float")
    r.add_argument("--glonass-ifb", default="auto", choices=("auto", "estimate", "header", "zero"),
                   help="GLONASS inter-frequency phase bias rate between the receivers: auto (default: header "
                        "records, then the estimate from the data), estimate (data only), header (header records "
                        "only) or zero (same receiver make); see docs/glonass.md")
    r.add_argument("--glonass-ifb-rate", nargs="+", type=float, metavar="RATE",
                   help="known GLONASS inter-frequency bias rate [m per channel number, rover minus base], "
                        "one value or one per band (G1 G2)")
    r.add_argument("--nav", nargs="+", help="broadcast navigation file(s); downloaded if omitted")
    r.add_argument("--sp3", nargs="+", help="precise orbit file(s) instead of broadcast ephemerides")
    r.add_argument("--clk", nargs="+", help="clock file(s) for --sp3")
    r.add_argument("--precise", action="store_true", help="station mode: use CODE final orbits")
    r.add_argument("--antex", help="ANTEX file (downloaded if omitted)")
    tropo_opts(r)
    output_opts(r)
    common(r)
    r.set_defaults(func=cmd_relative)

    im = sub.add_parser("ins", help="GNSS combined with an inertial measurement unit: position, velocity and attitude")
    im.add_argument("rover", help="RINEX observation file of the vehicle")
    im.add_argument("imu", help="table of the IMU measurements")
    im.add_argument("base", nargs="?", help="RINEX observation file of the base station; without it precise point positioning is used")
    im.add_argument("--imu-columns", metavar="NAMES", help="meaning of the columns, e.g. 'week tow ax ay az gx gy gz' (default: from the header); see pygnsslab.io.read_imu")
    im.add_argument("--imu-axes", default="x y z", metavar="AXES",
                    help="axes of the IMU that point forward, right and down, e.g. 'y x -z' (default 'x y z'); write --imu-axes='-x y -z' if the first is negative")
    im.add_argument("--accel-unit", choices=("m/s2", "g", "mg"), help="unit of the specific force (default: from the header, m/s2)")
    im.add_argument("--gyro-unit", choices=("rad/s", "deg/s", "deg/h"), help="unit of the angular rate (default: from the header, rad/s)")
    im.add_argument("--imu-time", default="GPS", choices=("GPS", "UTC"), help="time system of the IMU table")
    im.add_argument("--imu-week", type=int, help="GPS week, if the table has only seconds of the week")
    im.add_argument("--imu-class", default="industrial", choices=("consumer", "industrial", "tactical", "navigation"), help="quality of the IMU")
    im.add_argument("--lever-arm", nargs=3, type=float, required=True, metavar=("F", "R", "D"),
                    help="GNSS antenna seen from the IMU: forward, right, down [m]")
    im.add_argument("--vehicle", action="store_true", help="the IMU is fixed to a car, which moves neither sideways nor upwards")
    im.add_argument("--rear-axle", nargs=3, type=float, metavar=("F", "R", "D"), help="middle of the rear axle seen from the IMU [m] (with --vehicle)")
    im.add_argument("--heading", type=float, metavar="DEG", help="heading at the beginning, if the vehicle does not move enough to show it")
    im.add_argument("--loose", action="store_true", help="combine the positions with the IMU instead of the observations")
    im.add_argument("--no-smoothing", "--forward", dest="smoothing", action="store_false", help="filter forward only, as in real time (default: smoothed)")
    im.add_argument("--smoothing", "--smooth", dest="smoothing", action="store_true", help="smooth forward and backward (default)")
    im.add_argument("--output-rate", type=float, metavar="HZ", help="positions per second (with --loose; default: the GNSS epochs)")
    im.add_argument("--systems", default="GRE", help="constellations (default GRE)")
    im.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    align_opt(im)
    im.add_argument("--float", action="store_true", help="do not resolve the integer ambiguities")
    im.add_argument("--ar", dest="float", action="store_false", help="resolve the integer ambiguities (default)")
    im.add_argument("--base-position", nargs=3, type=float, metavar=("X", "Y", "Z"), help="ECEF coordinates of the base marker [m]")
    im.add_argument("--nav", nargs="+", help="broadcast navigation file(s); downloaded if omitted")
    im.add_argument("--sp3", nargs="+", help="precise orbit file(s); needed without a base station, downloaded if omitted")
    im.add_argument("--clk", nargs="+", help="clock file(s) for --sp3")
    im.add_argument("--bias", nargs="+", help="bias file(s) for --sp3 (without a base station)")
    im.add_argument("--erp", nargs="+", help="Earth rotation file(s) for --sp3 (without a base station)")
    im.add_argument("--antex", help="ANTEX file (downloaded if omitted)")
    tropo_opts(im)
    output_opts(im)
    common(im)
    im.set_defaults(func=cmd_ins)

    ad = sub.add_parser("adjust", help="least-squares adjustment of a network of baselines")
    ad.add_argument("baselines", help="file of baselines, see relative --save-baseline")
    ad.add_argument("--fix", nargs=4, action="append", metavar=("STATION", "X", "Y", "Z"),
                    help="station that is held fixed, with its coordinates [m]; may be repeated")
    ad.add_argument("--approximate", nargs=4, action="append", metavar=("STATION", "X", "Y", "Z"),
                    help="approximate coordinates of a station of a network without fixed stations")
    ad.add_argument("--remove-outliers", action="store_true", help="leave out baselines that contradict the others")
    ad.add_argument("--limit", type=float, default=3.29, help="of the standardised residuals (default 3.29)")
    ad.add_argument("--relative-error", type=float, default=0.0, metavar="PPM", help="additional error proportional to the length [mm/km]")
    ad.add_argument("--constant-error", type=float, default=0.0, metavar="MM", help="additional constant error [mm]")
    ad.add_argument("--loops", action="store_true", help="also print the misclosures of the triangles")
    ad.add_argument("-o", "--out", "--output", help="write the coordinates to this file: .snx (SINEX, with the covariances), otherwise CSV")
    ad.add_argument("--epoch", help="epoch of the coordinates, needed for .snx, e.g. 2026-06-15T12:00")
    ad.add_argument("--observations", nargs="+", metavar="FILE",
                    help="for .snx: observation files of the stations; receiver, antenna and antenna height are taken from their headers")
    ad.add_argument("--antex", help="for .snx: antenna calibrations, for the phase centre offsets")
    map_opts(ad)
    common(ad)
    ad.set_defaults(func=cmd_adjust)

    n = sub.add_parser("nrtk", help="network RTK (VRS, FKP or MAC) from a reference station network")
    n.add_argument("rover", help="RINEX observation file of the rover, or a station id (with --date)")
    n.add_argument("--master", required=True, help="master station: observation file or station id")
    n.add_argument("--aux", nargs="+", required=True, help="auxiliary stations: observation files or station ids")
    n.add_argument("--date", help="day to process when station ids are given")
    n.add_argument("--method", default="vrs", choices=extensions.network_methods.names(),
                   help="vrs: virtual reference station; fkp: area correction parameters; "
                        "mac: master-auxiliary concept (default vrs)")
    n.add_argument("--systems", default="GE", help="constellations (default GE; GLONASS is not supported)")
    n.add_argument("--bands", nargs="+", metavar="SYS+BANDS", help="band pair per constellation (default G12 E15)")
    n.add_argument("--mode", default="kinematic", choices=("static", "kinematic"), help="motion of the rover")
    n.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    n.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    align_opt(n)
    n.add_argument("--start", default=None, help="first epoch, e.g. 2025-11-27T08:00:00")
    n.add_argument("--end", default=None, help="last epoch")
    n.add_argument("--coordinates", help="SINEX file with the coordinates of the network stations "
                                         "(default: EPN daily solution, CODE daily solution, IGS20)")
    n.add_argument("--rover-position", nargs=3, type=float, metavar=("X", "Y", "Z"),
                   help="approximate rover position for the corrections (default: single point position)")
    n.add_argument("--iono-sigma", type=float, default=0.02,
                   help="standard deviation of the ionosphere left after the corrections [m] (default 0.02)")
    n.add_argument("--float", action="store_true", help="do not resolve the rover's integer ambiguities")
    n.add_argument("--ar", dest="float", action="store_false", help="resolve the integer ambiguities (default)")
    n.add_argument("--nav", nargs="+", help="broadcast navigation file(s); downloaded if omitted")
    n.add_argument("--sp3", nargs="+", help="precise orbit file(s) instead of broadcast ephemerides")
    n.add_argument("--clk", nargs="+", help="clock file(s) for --sp3")
    n.add_argument("--precise", action="store_true", help="station mode: use CODE final orbits")
    n.add_argument("--antex", help="ANTEX file (downloaded if omitted)")
    tropo_opts(n)
    output_opts(n)
    common(n)
    n.set_defaults(func=cmd_nrtk)
    x = sub.add_parser("extensions", help="list the extension points with the built-in and own models, formats and methods")
    x.add_argument("--own", action="store_true", help="only what plugins have added")
    x.set_defaults(func=cmd_extensions)
    for name, command in extensions.commands.own():
        c = sub.add_parser(name, help=extensions.commands.description(name))
        command.add_arguments(c)
        common(c)
        c.set_defaults(func=command.run)
    return p


def _plugins(argv: List[str]) -> List[str]:
    """Load the plugins named with ``--plugin`` (allowed at any place) and
    return the other arguments."""
    rest, k = [], 0
    while k < len(argv):
        name, sign, value = argv[k].partition("=")
        if name == "--plugin":
            if not sign:
                k += 1
                if k == len(argv):
                    raise ValueError("--plugin needs the name of a file or module")
                value = argv[k]
            extensions.load(value)
        else:
            rest.append(argv[k])
        k += 1
    extensions.load_installed()
    return rest


def cmd_extensions(args) -> int:
    print(extensions.describe(args.own))
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    import warnings

    form = warnings.formatwarning
    warnings.formatwarning = lambda message, *_, **__: f"warning: {message}\n"
    try:
        args = build_parser().parse_args(_plugins(list(sys.argv[1:] if argv is None else argv)))
        return int(args.func(args) or 0)
    except KeyboardInterrupt:
        return 130
    except Exception as exc:  # report cleanly instead of a traceback
        from .download import DownloadError
        from .io.common import FormatError

        if isinstance(exc, (DownloadError, FormatError, FileNotFoundError, ValueError)):
            print(f"error: {exc}", file=sys.stderr)
            return 1
        raise
    finally:
        warnings.formatwarning = form


if __name__ == "__main__":
    sys.exit(main())
