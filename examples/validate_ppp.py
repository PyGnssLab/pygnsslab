"""Validate the PPP engine against published station coordinates.

For each station the daily observation file and the precise products are
downloaded, a PPP solution is computed and compared with the coordinates of
the CODE daily SINEX solution of the same day.

    python examples/validate_ppp.py 2024-04-09 WTZR ZIMM MATE --systems G
    python examples/validate_ppp.py 2024-04-09 WTZR --systems GE --mode kinematic
"""

import argparse
import time

import numpy as np

from pygnsslab import pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader, DownloadError
from pygnsslab.io.sinex import read_sinex
from pygnsslab.positioning.ppp import PPPConfig


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("date")
    ap.add_argument("stations", nargs="+")
    ap.add_argument("--systems", default="G")
    ap.add_argument("--mode", default="static", choices=("static", "kinematic"))
    ap.add_argument("--ac", default="COD")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--no-smoothing", action="store_true", help="kinematic: forward filter only")
    args = ap.parse_args()

    dl = Downloader(args.cache)
    reference = read_sinex(dl.sinex(args.date))
    rows = []
    for sta in args.stations:
        ref = reference.coordinates(sta)
        if ref is None:
            print(f"{sta}: not in the reference solution, skipped")
            continue
        t0 = time.time()
        try:
            cfg = PPPConfig(systems=args.systems, mode=args.mode, smoothing=False if args.no_smoothing else None)
            sol = pipeline.ppp_auto(sta, args.date, config=cfg, ac=args.ac, downloader=dl)
        except DownloadError as exc:
            print(f"{sta}: {exc}")
            continue
        lat, lon, _ = ecef_to_geodetic(ref)
        if args.mode == "static":
            d = ecef_to_enu(sol.final_xyz - ref, float(lat), float(lon)) * 1e3
            label = "final - reference [mm]"
        else:
            d = sol.statistics(ref)["rms"] * 1e3
            label = "epoch RMS, whole day [mm]" if sol.info.get("smoothed") else "epoch RMS incl. convergence [mm]"
        rows.append((sta, d, time.time() - t0, sol.info.get("systems")))
        print(f"{sta}  {label}:  E {d[0]:7.1f}  N {d[1]:7.1f}  U {d[2]:7.1f}   3D {np.linalg.norm(d):6.1f}"
              f"   [{sol.info.get('systems')}, {rows[-1][2]:.0f} s]")
    if rows:
        d = np.array([r[1] for r in rows])
        print(f"\n{len(rows)} stations: RMS  E {np.sqrt((d[:, 0] ** 2).mean()):.1f}  N {np.sqrt((d[:, 1] ** 2).mean()):.1f}"
              f"  U {np.sqrt((d[:, 2] ** 2).mean()):.1f} mm,  mean 3D {np.linalg.norm(d, axis=1).mean():.1f} mm")


if __name__ == "__main__":
    main()
