"""Receiver biases and vertical TEC against CODE.

The receiver biases found with the global map and with the local model are
compared with those that CODE estimates for the same receivers, the vertical
TEC of the local model with the map.  CODE gives the GPS biases for C1W - C2W;
for receivers that also deliver C1C the difference C1C - C1W of the receiver is
taken from its observations::

    python validate_tec.py 2026-10-13 2026-11-20 --jobs 4
"""

import argparse
import multiprocessing as mp
import os
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

from pygnsslab import pipeline
from pygnsslab.atmosphere import total_electron_content
from pygnsslab.constants import C
from pygnsslab.coords import ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.ionex import read_ionex
from pygnsslab.io.rinex_obs import read_rinex_obs

STATIONS = "KIRU POTS WTZR MATE NKLG MGUE BRUX KOUR HARB REYK ISTA RIO2".split()


def one(task):
    station, day = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    try:
        gim = read_ionex(dl.ionex(day))
        by_map, sol = pipeline.ionosphere_auto(station, day, downloader=dl)
        local = total_electron_content(sol, "local")
        seen = np.isfinite(local.slant).any(axis=1)
        code = {s: gim.receiver_bias.get((s, station), np.nan) for s in "GE"}
        s = read_rinex_obs(dl.obs(station, day)).systems["G"]
        used = by_map.info["codes"]["G"][:3]
        if used != "C1W" and "C1W" in s.codes:
            code["G"] += np.nanmedian(s.values[:, s.codes.index(used)] - s.values[:, s.codes.index("C1W")]) / C * 1e9
        return station, day, float(np.degrees(ecef_to_geodetic(sol.position)[0])), {
            "map": by_map.info["bias_ns"], "local": local.info["bias_ns"], "CODE": code,
            "bias": {s: local.bias[s] - by_map.bias[s] for s in by_map.bias},
            "vtec": (local.vtec - by_map.vtec)[seen][::60], "mean": float(np.mean(by_map.vtec))}
    except Exception as exc:
        return station, day, f"{type(exc).__name__}: {exc}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("days", nargs="+")
    ap.add_argument("--stations", nargs="+", default=STATIONS)
    ap.add_argument("--jobs", type=int, default=mp.cpu_count())
    args = ap.parse_args()
    for day in args.days:
        pipeline.resolve_products(day, "GE", True)
        Downloader().ionex(day)
    with mp.get_context("fork").Pool(args.jobs) as pool:
        rows = pool.map(one, [(s, d) for d in args.days for s in args.stations], chunksize=1)
    print("station  day         latitude | receiver bias [ns] GPS: map, local, CODE | Galileo: map, local, CODE | "
          "local - map [TECU]: GPS, Galileo, VTEC RMS | mean VTEC")
    good = []
    for r in rows:
        if len(r) == 3:
            print(*r)
            continue
        good.append(r)
        x = r[3]
        print(f"{r[0]}  {r[1]}  {r[2]:6.1f}  " + "  ".join(
            f"{x[k].get(s, np.nan):7.2f}" for s in "GE" for k in ("map", "local", "CODE"))
            + "  " + "  ".join(f"{x['bias'].get(s, np.nan):6.2f}" for s in "GE")
            + f"  {np.sqrt(np.mean(x['vtec'] ** 2)):5.2f}  {x['mean']:5.1f}")
    for day in args.days:
        for s in "GE":
            for k in ("map", "local"):
                d = np.array([r[3][k].get(s, np.nan) - r[3]["CODE"][s] for r in good if r[1] == day])
                d = d[np.isfinite(d)]
                if d.size:
                    print(f"{day} {s} {k:5s} - CODE: median {np.median(d):+.2f} ns, scatter {np.std(d):.2f} ns ({d.size} receivers)")
    for label, sel in (("|latitude| > 30", [r for r in good if abs(r[2]) > 30]), ("|latitude| < 30", [r for r in good if abs(r[2]) <= 30])):
        if sel:
            b = np.array([v for r in sel for v in r[3]["bias"].values()])
            v = np.concatenate([r[3]["vtec"] for r in sel])
            print(f"{label}: local - map RMS: bias {np.sqrt(np.mean(b ** 2)):.1f} TECU, vertical TEC {np.sqrt(np.mean(v ** 2)):.1f} TECU ({len(sel)} station-days)")


if __name__ == "__main__":
    main()
