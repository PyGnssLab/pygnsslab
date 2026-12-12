"""Command line interface: ``pygnsslab <command> ...``.

Commands
--------
``download``  fetch observations, navigation data or products
``info``      summarise a GNSS file (format detected automatically)
``qc``        quality check of observation files
``convert``   write an observation file as RINEX 3 (decimate, cut, select)
``crx2rnx``   decompress a Hatanaka (Compact RINEX) file
``spp``       single point positioning
``ppp``       precise point positioning
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

import numpy as np


def _downloader(args):
    from .download import Downloader

    return Downloader(getattr(args, "cache", None), verbose=not getattr(args, "quiet", False))


def _reference(args, station: Optional[str], date) -> Optional[np.ndarray]:
    if getattr(args, "ref", None):
        return np.array(args.ref, dtype=float)
    if getattr(args, "ref_sinex", None):
        from .io.sinex import read_sinex

        if station:
            return read_sinex(args.ref_sinex).coordinates(station, date)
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
    from .io.rinex_obs import read_rinex_obs
    from .preprocess.quality import quality_check

    for path in args.files:
        report = quality_check(read_rinex_obs(path), args.systems)
        print(report.summary())
        if args.satellites:
            print()
            print(report.satellite_table())
    return 0


def cmd_convert(args) -> int:
    from .io.rinex_obs import read_rinex_obs
    from .io.rinex_writer import write_rinex_obs

    obs = read_rinex_obs(args.file)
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


def _finish(sol, args, station, date) -> int:
    ref = _reference(args, station, date)
    print(sol.summary(ref))
    if args.out:
        sol.write_csv(args.out, ref)
        print(f"epoch solutions written to {args.out}")
    if args.plot:
        from . import plot

        plot.report(sol, ref, args.plot)
        print(f"overview figure written to {args.plot}")
    return 0 if sol.valid.any() else 1


def cmd_spp(args) -> int:
    from .pipeline import spp_auto, spp_files
    from .positioning.spp import SPPConfig

    cfg = SPPConfig(systems=args.systems, elevation_mask=args.elevation, ionosphere=args.ionosphere)
    target = args.target
    if Path(target).exists():
        from .io.rinex_obs import read_rinex_obs

        obs = read_rinex_obs(target)
        nav = args.nav or [_downloader(args).nav(obs.epochs[0])]
        ionex = args.ionex
        if cfg.ionosphere == "ionex" and not ionex:
            ionex = _downloader(args).ionex(obs.epochs[0])
        sol = spp_files(obs, nav, cfg, ionex)
        station = sol.info.get("station")
        date = sol.epochs[0] if sol.epochs.size else None
    else:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        if args.ionex:
            dl = _downloader(args)
            sol = spp_files(dl.obs(target, args.date), dl.nav(args.date), cfg, args.ionex)
        else:
            sol = spp_auto(target, args.date, cfg, _downloader(args))
        station, date = target, args.date
    return _finish(sol, args, station, date)


def cmd_ppp(args) -> int:
    from .pipeline import ppp_auto, ppp_files
    from .positioning.ppp import PPPConfig

    cfg = PPPConfig(
        systems=args.systems, mode=args.mode, elevation_mask=args.elevation, interval=args.interval,
        estimate_gradients=args.gradients, smoothing=args.smoothing, ambiguity_resolution=args.ar,
        osb_matching=args.osb_matching,
    )
    target = args.target
    if Path(target).exists():
        if args.sp3:
            gpt = args.gpt
            if gpt is None and args.troposphere == "gpt2w":
                from .download import DownloadError

                try:
                    gpt = _downloader(args).gpt_grid()
                except DownloadError:
                    gpt = None
            sol = ppp_files(
                target, args.sp3, args.clk, args.antex, args.bias, args.erp, args.blq, cfg, gpt=gpt,
                attitude=args.attitude, satellite_antex=args.sat_antex,
            )
        else:
            from .io.rinex_obs import read_rinex_obs

            obs = read_rinex_obs(target)
            sol = ppp_auto(
                obs.header.station, obs.epochs[0], ac=args.ac, campaign=args.campaign, solution=args.solution,
                config=cfg, downloader=_downloader(args), obs=obs, blq=args.blq, troposphere=args.troposphere,
            )
        station = sol.info.get("station")
        date = sol.epochs[0] if sol.epochs.size else None
    else:
        if not args.date:
            print("error: give an observation file, or a station id together with --date", file=sys.stderr)
            return 2
        sol = ppp_auto(
            target, args.date, ac=args.ac, campaign=args.campaign, solution=args.solution, config=cfg,
            downloader=_downloader(args), blq=args.blq, troposphere=args.troposphere,
        )
        station, date = target, args.date
    print(f"products: {sol.info.get('products', 'user files')}   constellations: {sol.info.get('systems')}"
          f"   troposphere: {sol.info.get('troposphere')}")
    if args.ar:
        print(f"satellite attitude: {sol.info.get('attitude')}")
    return _finish(sol, args, station, date)


def cmd_relative(args) -> int:
    from .pipeline import reference_position, relative_auto, relative_files
    from .positioning.relative import RelativeConfig

    cfg = RelativeConfig(
        systems=args.systems, mode=args.mode, elevation_mask=args.elevation, interval=args.interval,
        ambiguity_resolution=not args.float,
    )
    base_pos = np.array(args.base_position, dtype=float) if args.base_position else None
    if Path(args.rover).exists() and Path(args.base).exists():
        from .io.rinex_obs import read_rinex_obs

        rov, bas = read_rinex_obs(args.rover), read_rinex_obs(args.base)
        date = rov.epochs[0] if rov.n_epochs else None
        dl = None
        nav = args.nav
        if not nav and not args.sp3:
            dl = _downloader(args)
            nav = [dl.nav(date)]
        antex = args.antex
        if antex is None:
            from .download import DownloadError

            try:
                antex = (dl or _downloader(args)).antex(date)
            except DownloadError:
                antex = None
        if base_pos is None and args.compare:
            base_pos = reference_position(bas.header.station, date, _downloader(args))
        sol = relative_files(rov, bas, nav, args.sp3, args.clk, base_pos, antex, cfg, gpt=args.gpt)
        station = sol.info.get("station")
    else:
        if not args.date:
            print("error: give two observation files, or two station ids together with --date", file=sys.stderr)
            return 2
        sol = relative_auto(
            args.rover, args.base, args.date, config=cfg, downloader=_downloader(args), base_position=base_pos,
            orbits="precise" if args.precise else "broadcast", troposphere=args.troposphere,
        )
        station, date = args.rover, args.date
    print(f"rover {sol.info.get('station')}   base {sol.info.get('base_station')}   constellations: {sol.info.get('systems')}"
          f"   ionosphere {'estimated' if sol.info.get('estimate_ionosphere') else 'neglected'}"
          f"   troposphere {'estimated' if sol.info.get('estimate_troposphere') else 'model'}")
    return _finish(sol, args, station, date)


# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    from . import __version__

    p = argparse.ArgumentParser(prog="pygnsslab", description="GNSS data handling and positioning toolkit")
    p.add_argument("--version", action="version", version=f"pygnsslab {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    def common(sp):
        sp.add_argument("--cache", help="data cache directory (default: $PYGNSSLAB_DATA or ~/.pygnsslab)")
        sp.add_argument("-q", "--quiet", action="store_true", help="do not print downloads")

    def product_opts(sp):
        sp.add_argument("--ac", default=None,
                        help="analysis centre of the products (COD, WUM, IGS, ...); default: COD, and for "
                             "ambiguity resolution WUM (Wuhan all-frequency, needs an Earthdata login)")
        sp.add_argument("--campaign", default=None, help="OPS or MGX (default: chosen from the constellations)")
        sp.add_argument("--solution", default=None, help="FIN, RAP or ULT (default: FIN, RAP for WUM)")

    def output_opts(sp):
        sp.add_argument("--out", help="write the epoch solutions to this CSV file")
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
    v.add_argument("-o", "--output", required=True, help="output file (.gz is compressed)")
    v.add_argument("--systems", default=None, help="keep these constellations, e.g. GE")
    v.add_argument("--satellites", nargs="+", default=None, help="keep these satellites")
    v.add_argument("--start", default=None, help="first epoch, e.g. 2024-04-09T06:00:00")
    v.add_argument("--end", default=None, help="last epoch")
    v.add_argument("--interval", type=float, default=None, help="decimate to this interval [s]")
    v.set_defaults(func=cmd_convert)

    c = sub.add_parser("crx2rnx", help="decompress Hatanaka files")
    c.add_argument("files", nargs="+")
    c.add_argument("-o", "--output", help="output file (single input only)")
    c.set_defaults(func=cmd_crx2rnx)

    s = sub.add_parser("spp", help="single point positioning")
    s.add_argument("target", help="RINEX observation file, or a station id (with --date)")
    s.add_argument("--date", help="day to process when a station id is given")
    s.add_argument("--nav", nargs="+", help="navigation file(s); downloaded if omitted")
    s.add_argument("--systems", default="GREC")
    s.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    s.add_argument("--ionosphere", default="auto", choices=("auto", "iono-free", "klobuchar", "ionex", "none"),
                   help="ionosphere handling; 'ionex' uses a global ionosphere map on one frequency")
    s.add_argument("--ionex", help="IONEX file for --ionosphere ionex (downloaded if omitted)")
    output_opts(s)
    common(s)
    s.set_defaults(func=cmd_spp)

    q = sub.add_parser("ppp", help="precise point positioning")
    q.add_argument("target", help="RINEX observation file, or a station id (with --date)")
    q.add_argument("--date", help="day to process when a station id is given")
    q.add_argument("--systems", default="G", help="constellations, e.g. G, GE, GREC")
    q.add_argument("--mode", default="static", choices=("static", "kinematic"))
    q.add_argument("--elevation", type=float, default=7.0, help="elevation mask [deg]")
    q.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    q.add_argument("--gradients", dest="gradients", action="store_true", default=None,
                   help="estimate tropospheric gradients (default: in static mode)")
    q.add_argument("--no-gradients", dest="gradients", action="store_false")
    q.add_argument("--smoothing", dest="smoothing", action="store_true", default=None,
                   help="apply the backward smoother (default: in kinematic mode)")
    q.add_argument("--no-smoothing", dest="smoothing", action="store_false")
    q.add_argument("--sp3", nargs="+", help="orbit file(s); products are downloaded if omitted")
    q.add_argument("--clk", nargs="+", help="clock file(s)")
    q.add_argument("--antex", help="ANTEX file")
    q.add_argument("--bias", nargs="+", help="bias file(s)")
    q.add_argument("--erp", nargs="+", help="Earth rotation parameter file(s)")
    q.add_argument("--ar", action="store_true",
                   help="resolve the integer ambiguities (needs satellite phase biases, e.g. CODE final products)")
    q.add_argument("--osb-matching", default="lenient", choices=("lenient", "strict"),
                   help="match observed signals to the satellite biases exactly (strict) or fall back to the bias "
                        "of another tracking mode of the same band / signal (lenient, default)")
    q.add_argument("--attitude", nargs="+", help="satellite attitude file(s) (ORBEX)")
    q.add_argument("--sat-antex", help="ANTEX file for the satellite antennas (the version the products refer to)")
    q.add_argument("--blq", help="ocean loading coefficients (BLQ)")
    q.add_argument("--troposphere", default="gpt2w", choices=("gpt2w", "niell"),
                   help="a priori model and mapping function (default: GPT2w + VMF1)")
    q.add_argument("--gpt", help="GPT2w grid file (downloaded if omitted)")
    product_opts(q)
    output_opts(q)
    common(q)
    q.set_defaults(func=cmd_ppp)

    r = sub.add_parser("relative", help="baseline between two receivers (double differences)")
    r.add_argument("rover", help="RINEX observation file of the rover, or a station id (with --date)")
    r.add_argument("base", help="RINEX observation file of the base station, or a station id")
    r.add_argument("--date", help="day to process when station ids are given")
    r.add_argument("--systems", default="G", help="constellations, e.g. G, GE")
    r.add_argument("--mode", default="static", choices=("static", "kinematic"), help="motion of the rover")
    r.add_argument("--elevation", type=float, default=10.0, help="elevation mask [deg]")
    r.add_argument("--interval", type=float, default=None, help="decimate the observations to this interval [s]")
    r.add_argument("--base-position", nargs=3, type=float, metavar=("X", "Y", "Z"),
                   help="ECEF coordinates of the base marker [m] (default: reference coordinates or RINEX header)")
    r.add_argument("--float", action="store_true", help="do not resolve the integer ambiguities")
    r.add_argument("--nav", nargs="+", help="broadcast navigation file(s); downloaded if omitted")
    r.add_argument("--sp3", nargs="+", help="precise orbit file(s) instead of broadcast ephemerides")
    r.add_argument("--clk", nargs="+", help="clock file(s) for --sp3")
    r.add_argument("--precise", action="store_true", help="station mode: use CODE final orbits")
    r.add_argument("--antex", help="ANTEX file (downloaded if omitted)")
    r.add_argument("--troposphere", default="gpt2w", choices=("gpt2w", "niell"))
    r.add_argument("--gpt", help="GPT2w grid file")
    output_opts(r)
    common(r)
    r.set_defaults(func=cmd_relative)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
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


if __name__ == "__main__":
    sys.exit(main())
