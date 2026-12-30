"""Validate the PPP engine against published station coordinates.

For each station the daily observation file and the precise products are
downloaded, PPP solutions are computed and compared with the coordinates of
the CODE daily SINEX solution of the same day.

    python examples/validate_ppp.py 2024-04-09 WTZR ZIMM MATE --systems G
    python examples/validate_ppp.py 2024-04-09 WTZR --systems GE --mode kinematic
    python examples/validate_ppp.py 2024-04-09 WTZR POTS --systems GE --ar
    python examples/validate_ppp.py 2024-04-09 WTZR POTS --systems GE --ar --session 1

With ``--session H`` the day is cut into static sessions of H hours that are
processed independently; with ``--ar`` the integer ambiguities are resolved
and the float and the fixed result of the same run are compared.
"""

import argparse
import time

import numpy as np

from pygnsslab import pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader, DownloadError
from pygnsslab.io import read_rinex_obs
from pygnsslab.io.sinex import read_sinex
from pygnsslab.positioning.ppp import PPPConfig, ppp


def rms(rows) -> np.ndarray:
    return np.sqrt(np.mean(np.asarray(rows, dtype=float) ** 2, axis=0))


def fmt(d) -> str:
    return f"E {d[0]:6.1f}  N {d[1]:6.1f}  U {d[2]:6.1f}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("date")
    ap.add_argument("stations", nargs="+")
    ap.add_argument("--systems", default="G")
    ap.add_argument("--mode", default="static", choices=("static", "kinematic"))
    ap.add_argument("--ac", default=None,
                    help="analysis centre (default: COD, with --ar WUM if an Earthdata login is available)")
    ap.add_argument("--solution", default=None, help="FIN, RAP or ULT (default: FIN, RAP for WUM)")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--no-smoothing", action="store_true", help="kinematic: forward filter only")
    ap.add_argument("--ar", action="store_true", help="resolve the integer ambiguities")
    ap.add_argument("--session", type=float, default=None, metavar="HOURS",
                    help="static mode: independent sessions of this length instead of the whole day")
    args = ap.parse_args()

    dl = Downloader(args.cache)
    reference = read_sinex(dl.sinex(args.date))
    files, line = pipeline.resolve_products(args.date, args.systems, args.ar, args.ac, None, args.solution, dl)
    print("products:", " ".join(line))
    prod = pipeline.load_products(
        files["sp3"], files.get("clk"), files.get("antex"), files.get("bias"), files.get("erp"),
        files.get("attitude"), files.get("satellite_antex"),
    )
    try:
        from pygnsslab.models.gpt import GPT2w

        gpt = GPT2w.read(dl.gpt_grid())
    except DownloadError:
        gpt = None
    cfg = PPPConfig(
        systems=args.systems, mode=args.mode, smoothing=False if args.no_smoothing else None,
        ambiguity_resolution=args.ar,
    )
    day = np.datetime64(args.date, "D").astype("datetime64[s]")

    def solve(obs):
        return ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=cfg, troposphere=gpt, attitude=prod.attitude)

    all_float, all_fixed, n_sessions = [], [], 0
    for sta in args.stations:
        ref = reference.coordinates(sta)
        if ref is None:
            print(f"{sta}: not in the reference solution, skipped")
            continue
        try:
            obs = read_rinex_obs(dl.obs(sta, args.date))
        except DownloadError as exc:
            print(f"{sta}: {exc}")
            continue
        lat, lon, _ = ecef_to_geodetic(ref)

        def enu_mm(xyz):
            return ecef_to_enu(np.asarray(xyz) - ref, float(lat), float(lon)) * 1e3

        t0 = time.time()
        if args.mode == "kinematic":
            sol = solve(obs)
            line = f"{sta}  epoch RMS [mm]:  {fmt(sol.statistics(ref)['rms'] * 1e3)}"
            all_fixed.append(sol.statistics(ref)["rms"] * 1e3)
            if args.ar and "float_xyz" in sol.info:
                flt = rms(enu_mm(sol.info["float_xyz"])[sol.valid])
                all_float.append(flt)
                line += f"   float: {fmt(flt)}   fixed epochs {100 * sol.info['ambiguity_resolution']['fix_rate']:.1f} %"
            print(f"{line}   [{sol.info.get('systems')}, {time.time() - t0:.0f} s]")
            continue

        # static: the whole day or consecutive sessions
        length = args.session if args.session else 24.0
        flt, fix = [], []
        h = 0.0
        while h + length <= 24.0 + 1e-9:
            start = day + np.timedelta64(int(round(h * 3600)), "s")
            end = day + np.timedelta64(int(round((h + length) * 3600)) - 1, "s")
            h += length
            sub = obs.select(start=start, end=end) if args.session else obs
            if sub.n_epochs < 20:
                continue
            sol = solve(sub)
            if sol.final_xyz is None:
                continue
            n_sessions += 1
            if args.ar:
                if not sol.info.get("final_fixed"):
                    continue
                flt.append(enu_mm(sol.info["float_final_xyz"]))
            fix.append(enu_mm(sol.final_xyz))
        if not fix:
            print(f"{sta}: no solution")
            continue
        all_fixed += fix
        all_float += flt
        what = "fixed" if args.ar else "final"
        if len(fix) == 1:
            line = f"{sta}  {what} - reference [mm]:  {fmt(fix[0])}   3D {np.linalg.norm(fix[0]):5.1f}"
            if flt:
                line += f"   float: {fmt(flt[0])}"
        else:
            line = f"{sta}  {len(fix)} sessions, RMS {what} - reference [mm]:  {fmt(rms(fix))}"
            if flt:
                line += f"   float: {fmt(rms(flt))}"
        print(f"{line}   [{sol.info.get('systems')}, {time.time() - t0:.0f} s]")

    if all_fixed:
        what = "fixed" if args.ar else ("epoch RMS" if args.mode == "kinematic" else "final")
        line = f"\n{len(all_fixed)} solutions: RMS {what}  {fmt(rms(all_fixed))} mm"
        if all_float:
            line += f"   float  {fmt(rms(all_float))} mm"
        if args.ar and args.mode == "static":
            line += f"   ({len(all_fixed)} of {n_sessions} sessions fixed)"
        print(line)


if __name__ == "__main__":
    main()
