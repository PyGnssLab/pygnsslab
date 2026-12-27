"""Baselines with one frequency: how long until the ambiguities are fixed, and how good are they then?

Pairs of stations of the public archives, from less than 100 m to 24 km, and low-cost receivers with patch
antennas.  Sessions of two hours start without any information; the rover is processed as static and as if it
moved.  The baselines to compare with are the static ones of the whole day with two frequencies.

    python validate.py --day 2026-06-15 --jobs 4
    python validate.py --day 2021-03-19 --low-cost --jobs 4

The settings (``RelativeConfig.single``) were chosen with other pairs, days and receivers, see DEVELOPMENT.
"""

import argparse
import functools
import multiprocessing as mp
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

PAIRS = ("JOZ2-JOZE SUTH-SUTM HEL2-HELG FAA1-THTI MET3-METG WAB2-ZIM2 PALB-SNIK BRST-GUIP STR1-TID1 ASIR-M0SE "
         "GUAM-GUUG CAGS-NRC1 ROVE-TREU PASA-SCOA AXPV-MARS").split()
#: used to choose the settings, on 2024-04-09 and 2025-11-27
DEVELOPMENT = "HERS-HERT TLSE-TLSG KIR0-KIRU IENG-TORI BADH-KLOP CEBR-MADR IGMI-PRAT BOLG-MEDI KOUG-KOUR".split()

#: Marut G (2022), doi:10.5281/zenodo.6488497 (CC BY 4.0): u-blox ZED-F9P with patch antennas in Wroclaw.  They observe
#: two bands; the second one is used for the comparison only
RECORD = 6488497
LOW_COST = [f"{s}-WROC" for s in "BX05 BX06 BX08 BX09 BX15 BX17 BX22".split()]
#: used to choose the settings, on 2021-03-10
LOW_COST_DEVELOPMENT = [f"{s}-WROC" for s in "BX02 BX03 BX04 BX07 BX10 BX12 BX13 BX14".split()]

MARKS = (5, 10, 20, 30, 60, 120)        # minutes after the start
CLASSES = ((0, 3), (3, 10), (10, 15), (15, 40))     # km


@functools.lru_cache(maxsize=2)
def day_inputs(day):
    dl = Downloader()
    return (BroadcastEphemeris(io.read_rinex_nav(dl.nav(day))), io.read_antex(dl.antex(day)),
            pipeline.troposphere_model("vmf3", day, dl), io.read_ionex(dl.ionex(day)))


@functools.lru_cache(maxsize=4)
def station(name, day):
    dl = Downloader()
    if name.startswith("BX"):
        doy = np.datetime64(day).astype(object).timetuple().tm_yday
        file = f"{name}00POL_S_{day[:4]}{doy:03d}0000_01D_30S_MO.rnx.gz"
        path = dl.zenodo(RECORD, [file])[file]
    else:
        path = dl.obs(name, day)
    return io.read_rinex_obs(path).select(systems="GE")


def rms(v):
    return np.sqrt(np.mean(np.square(v), axis=0)) if len(v) else np.full(3, np.nan)


def one(task):
    """All sessions of one pair on one day."""
    pair, day, every, variant, ppm = task
    warnings.simplefilter("ignore")
    a, b = pair.split("-")
    try:
        eph, atx, gpt, maps = day_inputs(day)
        rover, base = station(a, day), station(b, day)
        dl = Downloader()
        xb, known = (pipeline.reference_position(s, day, dl) for s in (b, a))
        if xb is None:
            xb = base.header.approx_position.astype(float)
            known = None
        ref = relative(rover, base, eph, xb, atx, RelativeConfig(systems="GE", interval=120.0), gpt)
        if not ref.info.get("final_fixed"):
            return task, "no baseline to compare with"
    except Exception as exc:  # noqa: BLE001 - no data of a station on this day
        return task, f"{type(exc).__name__}: {str(exc)[:80]}"
    x = ref.final_xyz
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(x))
    out = {"length": ref.info["baseline_length"], "known": None if known is None else 1e3 * ecef_to_enu(x - known, lat, lon)}
    start = np.datetime64(day, "ns")
    for mode in ("static", "kinematic"):
        out[mode] = []
        for h in range(0, 24, every):
            window = dict(start=start + np.timedelta64(h, "h"), end=start + np.timedelta64(h * 3600 + 7199, "s"))
            r, s = rover.select(**window), base.select(**window)
            if min(r.n_epochs, s.n_epochs) < 230:
                continue                                    # receivers switched off now and then
            if variant == "two":
                cfg, ionex = RelativeConfig(systems="GE", mode=mode), None
            else:
                cfg = RelativeConfig.single(mode=mode, **({"systems": "G"} if variant == "gps" else {}))
                if ppm is not None:
                    cfg.iono_sigma_ppm = ppm
                ionex = None if variant == "nomap" else maps
            sol = relative(r, s, eph, xb, atx, cfg, gpt, ionex=ionex)
            fixed = sol.extra["fixed"].astype(bool) if "fixed" in sol.extra else np.zeros(sol.epochs.size, dtype=bool)
            minute = (sol.epochs - window["start"]).astype("timedelta64[s]").astype(float) / 60.0
            out[mode].append((minute, 1e3 * ecef_to_enu(sol.xyz - x, lat, lon), fixed & sol.valid, sol.valid))
    return task, out


def static_row(sessions):
    """At each mark: share of fixed sessions, fixed ones with more than 3 cm horizontal error."""
    cells = []
    for mark in MARKS:
        fixed = wrong = n = 0
        for minute, enu, fx, valid in sessions:
            k = np.where(valid & (minute < mark))[0]
            if k.size:
                n += 1
                fixed += fx[k[-1]]
                wrong += fx[k[-1]] and np.hypot(*enu[k[-1], :2]) > 30.0
        cells.append(f"{100 * fixed / max(n, 1):4.0f}/{wrong:<2d}")
    last = np.array([enu[valid & fx][-1] for minute, enu, fx, valid in sessions if (valid & fx).any()]).reshape(-1, 3)
    e = rms(last)
    return " ".join(cells) + f"  {e[0]:5.1f} {e[1]:5.1f} {e[2]:5.1f}"


def kinematic_row(sessions):
    enu = np.concatenate([s[1] for s in sessions])
    fx, valid = (np.concatenate([s[i] for s in sessions]) for i in (2, 3))
    e = rms(enu[fx])
    wrong = int((np.hypot(enu[fx, 0], enu[fx, 1]) > 50.0).sum())
    first = np.median([s[0][np.argmax(s[2])] if s[2].any() else np.inf for s in sessions])
    first = f"{first:5.1f}" if np.isfinite(first) else " >120"
    return f"{100 * fx.sum() / max(valid.sum(), 1):5.1f}  {first}  {wrong:4d}  {e[0]:5.1f} {e[1]:5.1f} {e[2]:5.1f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", nargs="+", default=["2026-06-15"])
    ap.add_argument("--pairs", nargs="+", help="ROVER-BASE")
    ap.add_argument("--low-cost", action="store_true", help="receivers with patch antennas (days 2021-03-16 to 2021-03-28)")
    ap.add_argument("--variant", default="single", choices=("single", "nomap", "gps", "two"),
                    help="single: as RelativeConfig.single; nomap: without ionosphere maps; gps: GPS only; two: two frequencies")
    ap.add_argument("--ppm", type=float, help="assumed size of the ionosphere, RelativeConfig.iono_sigma_ppm")
    ap.add_argument("--development", action="store_true", help="the pairs or receivers with which the settings were chosen")
    ap.add_argument("--every", type=int, default=3, help="a session starts every so many hours")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    choices = (LOW_COST_DEVELOPMENT if args.development else LOW_COST) if args.low_cost else DEVELOPMENT if args.development else PAIRS
    pairs = args.pairs or choices
    for d in args.day:
        day_inputs(d)                                       # downloads once
    with mp.Pool(args.jobs) as pool:
        results = pool.map(one, [(p, d, args.every, args.variant, args.ppm) for d in args.day for p in pairs], chunksize=1)
    good = sorted((r for r in results if isinstance(r[1], dict)), key=lambda r: r[1]["length"])
    print(f"variant {args.variant}{'' if args.ppm is None else f', {args.ppm} ppm'}, sessions of 2 hours, every {args.every} hours")
    print("static: fixed sessions [%] / of these more than 3 cm off (horizontal) after so many minutes, and RMS of the fixed positions after 2 hours [mm]")
    print("as if moving: fixed epochs [%], minutes until the first fix (median), fixed epochs more than 5 cm off, RMS of the fixed epochs [mm]")
    print(f"{'':32s}" + " ".join(f"{m:5d}  " for m in MARKS) + "   e     n     u   |  fixed first >5cm    e     n     u")
    for (pair, day, *_), r in good:
        print(f"{day} {pair:10s} {r['length'] / 1e3:6.2f} km  {static_row(r['static'])}   | {kinematic_row(r['kinematic'])}")
    for lo, hi in CLASSES:
        part = [r for _, r in good if lo <= r["length"] / 1e3 < hi]
        if part:
            static, kinematic = ([s for r in part for s in r[m]] for m in ("static", "kinematic"))
            print(f"{lo:3d} to {hi:2d} km, {len(static):3d} sessions     {static_row(static)}   | {kinematic_row(kinematic)}")
    known = np.array([r["known"] for _, r in good if r["known"] is not None]).reshape(-1, 3)
    print(f"baselines compared with, minus coordinates of CODE or EPN: RMS {rms(known).round(1)} mm ({len(known)} pairs)")
    for task, r in results:
        if not isinstance(r, dict):
            print(f"left out: {task[0]} {task[1]}: {r}")


if __name__ == "__main__":
    main()
