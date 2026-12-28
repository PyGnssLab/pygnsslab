"""Cycle slips searched in all 30-second epochs of the file or only in those that are processed.

PPP with ambiguity resolution (GPS and Galileo, products of CODE) with one epoch every 2 and every 5 minutes against the
coordinates of CODE of the same day, stations and days of positions.py.  Detector `geometry-free`; "thinned": searched in the thinned data, "full rate":
`SlipConfig(full_rate=True)`.  With --slips every satellite gets a slip of one or two cycles about every two
hours in the 30-second data, on one or on both frequencies.  With --detection slips of known size are put into the
data and counted, without positions.

    python full_rate.py --detection --jobs 4 > results/full_rate_detection.txt
    python full_rate.py --jobs 4 > results/full_rate.txt
    python full_rate.py --jobs 4 --slips > results/full_rate_slips.txt
"""

import argparse
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
from positions import DAYS, STATIONS, add_slips, compare  # noqa: E402

from pygnsslab import pipeline  # noqa: E402
from pygnsslab.constants import C  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io import read_rinex_obs  # noqa: E402
from pygnsslab.io.rinex_obs import decimation_mask  # noqa: E402
from pygnsslab.positioning.observables import select_signals  # noqa: E402
from pygnsslab.positioning.ppp import PPPConfig  # noqa: E402
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips  # noqa: E402

SIZES = ((1, 0), (0, 1), (1, 1), (2, 2), (5, 4), (9, 7), (4, 3))
ROUNDS = 4


def position(task):
    mode, interval, day, station, full, slips = task
    warnings.simplefilter("ignore")
    try:
        dl = Downloader()
        ref = pipeline.reference_position(station, day, dl)
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
        cfg = PPPConfig(systems="GE", mode=mode, ambiguity_resolution=True, interval=float(interval), 
                        slip=SlipConfig(detector="geometry-free", full_rate=full))
        obs = read_rinex_obs(dl.obs(station, day)).select(systems="GE")
        if slips:
            obs = add_slips(obs, np.random.default_rng([STATIONS.index(station), int(day.replace("-", ""))]))
        sol = pipeline.ppp_auto(station, day, "GE", mode, config=cfg, downloader=dl, obs=obs)
        enu = np.full((sol.epochs.size, 3), np.nan)
        enu[sol.valid] = 1e3 * ecef_to_enu(sol.xyz[sol.valid] - ref, lat, lon)
        if mode == "static":
            enu = 1e3 * ecef_to_enu(sol.final_xyz - ref, lat, lon)[None]
        return task, enu, sol.extra["fixed"][sol.valid].astype(bool), int(np.nansum(sol.n_sat))
    except Exception as e:
        return task, None, repr(e), 0


def detection(task):
    """One slip at a random epoch of every unbroken arc, at least 20 epochs (10 minutes) from its ends, in several rounds:
    number, found in all epochs, found in the thinned data (at once or at the next epoch)."""
    day, station, interval = task
    obs = read_rinex_obs(Downloader().obs(station, day))
    rng = np.random.default_rng([STATIONS.index(station), int(day.replace("-", ""))])
    keep = decimation_mask(obs.epochs, float(interval))
    kept = np.where(keep)[0]
    out = {}
    for system in "GE":
        sig = select_signals(obs, system, None, require_phase=True)
        if sig is None or len(sig.bands) < 2:
            continue
        code, phase, lli, freq = sig.code[:, :, :2], sig.phase[:, :, :2], sig.lli[:, :, :2], sig.freq[:, :2]
        slip, usable = detect_cycle_slips(obs.epochs, code, phase, lli, freq)
        arcs = []
        for j in range(sig.n_sats):
            ends = np.where(slip[:, j] | (np.diff(usable[:, j].astype(int), prepend=0) != 0))[0].tolist() + [obs.n_epochs]
            arcs += [(a, b, j) for a, b in zip(ends[:-1], ends[1:]) if usable[a, j] and b - a > 60]
        for size in SIZES:
            n = out.setdefault(size, np.zeros(3, dtype=int))
            for _ in range(ROUNDS):
                p, put = phase.copy(), []
                for a, b, j in arcs:
                    k = int(rng.integers(a + 20, b - 20))
                    put.append((k, j))
                    p[k:, j] += np.array(size) * C / freq[j] * rng.choice((-1, 1))
                full, _ = detect_cycle_slips(obs.epochs, code, p, lli, freq)
                thin, _ = detect_cycle_slips(obs.epochs[keep], code[keep], p[keep], lli[keep], freq)
                for k, j in put:
                    q = np.searchsorted(kept, k)
                    n += (1, full[k:k + 2, j].any(), thin[q:q + 2, j].any())
    return task, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--stations", nargs="+", default=STATIONS)
    ap.add_argument("--days", nargs="+", default=DAYS)
    ap.add_argument("--modes", nargs="+", default=["static", "kinematic"])
    ap.add_argument("--intervals", nargs="+", type=int, default=[300, 120])
    ap.add_argument("--slips", action="store_true")
    ap.add_argument("--detection", action="store_true")
    args = ap.parse_args()
    if args.detection:
        total = {}
        with ProcessPoolExecutor(args.jobs) as pool:
            for (_, _, interval), out in pool.map(detection, [(d, s, i) for i in args.intervals for d in args.days for s in args.stations]):
                for size, n in out.items():
                    total[interval, size] = total.get((interval, size), 0) + n
        for (interval, size), (n, full, thin) in total.items():
            print(f"thinned to {interval:3d} s, slip of {size[0]} and {size[1]} cycles: {n:5d}, found in all epochs {100 * full / n:5.1f} %, "
                  f"in the thinned data {100 * thin / n:5.1f} %")
        return
    print("RMS east, north, up [mm]: slips searched in the thinned data  |  in all epochs  |  epochs with a position (\"only with\": all epochs)")
    tasks = [(m, i, d, s, f, args.slips) for m in args.modes for i in args.intervals for d in args.days for s in args.stations for f in (False, True)]
    res = {}
    with ProcessPoolExecutor(args.jobs) as pool:
        for task, enu, fixed, n in pool.map(position, tasks):
            if enu is None:
                print(*task[:5], "failed:", fixed, flush=True)
                continue
            res[task] = (enu, fixed, n)
            if task[4] and (*task[:4], False, args.slips) in res:
                print(f"{task[0]:9s} {task[1]:3d} s  {task[2]}  {task[3]}  " + compare([(*task[:4], args.slips)], res), flush=True)
    print("\nall station days together")
    for m in args.modes:
        for i in args.intervals:
            keys = [(*k[:4], k[5]) for k in res if k[0] == m and k[1] == i and k[4] and (*k[:4], False, k[5]) in res]
            if keys:
                print(f"{m:9s} {i:3d} s  " + compare(keys, res))


if __name__ == "__main__":
    main()
