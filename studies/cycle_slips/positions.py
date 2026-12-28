"""PPP with sparse data: positions with and without the look-ahead of the cycle slip detection.

Precise point positioning with ambiguity resolution (GPS and Galileo, products of CODE), as a fixed station and as if
the station moved, with one epoch every 2 and every 5 minutes, against the coordinates of CODE of the same day.
The errors are compared at the epochs that both solve; epochs that only one of them solves are counted separately.
With --slips every satellite gets a slip of one or two cycles about every two hours, on one or on both frequencies.

    python positions.py --jobs 4 > results/positions.txt
    python positions.py --jobs 4 --slips > results/positions_slips.txt
"""

import argparse
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab import pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io import read_rinex_obs  # noqa: E402
from pygnsslab.positioning.ppp import PPPConfig  # noqa: E402
from pygnsslab.preprocess.cycle_slip import SlipConfig  # noqa: E402

STATIONS = "KOUR NKLG PTVL COCO POTS KIRU".split()
DAYS = "2023-10-15 2024-04-15 2025-03-15 2026-07-15".split()


def add_slips(obs, rng):
    """One or two cycles on the first, the second or both frequencies, about every two hours and satellite."""
    step = np.median(np.diff(obs.epochs)).astype("timedelta64[ns]").astype(np.int64) / 1e9
    for system, bands in (("G", "12"), ("E", "15")):
        so = obs.systems.get(system)
        if so is None:
            continue
        so.values = so.values.copy()
        for k in range(len(so.sats)):
            rows = so.sat_idx == k
            for epoch in np.where(rng.random(obs.n_epochs) < step / 7200.0)[0]:
                size = rng.choice([-2, -1, 1, 2])
                which = [bands[0], bands[1], bands][rng.integers(3)]
                for j, code in enumerate(so.codes):
                    if code[0] == "L" and code[1] in which:
                        so.values[rows & (so.epoch_idx >= epoch), j] += size
    return obs


def one(task):
    mode, interval, day, station, look_ahead, slips = task
    warnings.simplefilter("ignore")
    try:
        dl = Downloader()
        ref = pipeline.reference_position(station, day, dl)
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
        slip = SlipConfig(detector="geometry-free", **({} if look_ahead else {"gf_look_ahead": np.inf}))
        cfg = PPPConfig(systems="GE", mode=mode, ambiguity_resolution=True, interval=float(interval), slip=slip)
        obs = read_rinex_obs(dl.obs(station, day)).select(systems="GE", interval=float(interval))
        if slips:
            obs = add_slips(obs, np.random.default_rng([STATIONS.index(station), int(day.replace("-", "")), interval]))
        sol = pipeline.ppp_auto(station, day, "GE", mode, config=cfg, downloader=dl, obs=obs)
        enu = np.full((sol.epochs.size, 3), np.nan)            # NaN: no position at this epoch
        enu[sol.valid] = 1e3 * ecef_to_enu(sol.xyz[sol.valid] - ref, lat, lon)
        if mode == "static":
            enu = 1e3 * ecef_to_enu(sol.final_xyz - ref, lat, lon)[None]
        return task, enu, sol.extra["fixed"][sol.valid].astype(bool), int(np.nansum(sol.n_sat))
    except Exception as e:
        return task, None, repr(e), 0


def compare(keys, res):
    """RMS east, north, up [mm] without and with the look-ahead at the epochs that both solve, and what else changes."""
    old, new = ([res[(*k[:4], a, k[4])] for k in keys] for a in (False, True))
    e = [np.vstack([r[0] for r in v]) for v in (old, new)]
    both = np.isfinite(e[0][:, 0]) & np.isfinite(e[1][:, 0])
    text = []
    for x, v in zip(e, (old, new)):
        d, f = np.linalg.norm(x[both], axis=1), np.concatenate([r[1] for r in v])
        text.append("{:6.1f} {:6.1f} {:6.1f}".format(*np.sqrt(np.mean(x[both] ** 2, axis=0)))
                    + ("  median {:4.1f}  > 20 cm {:4.1f} %".format(np.median(d), 100 * np.mean(d > 200)) if keys[0][0] == "kinematic" else "")
                    + f"  fixed {100 * f.mean():5.1f} %  observations {sum(r[2] for r in v):6d}")
    if keys[0][0] == "kinematic":
        only = [np.linalg.norm(e[i][np.isfinite(e[i][:, 0]) & ~both], axis=1) for i in (0, 1)]
        text.append(f"epochs: both {both.sum()}, only without {only[0].size}, only with {only[1].size}"
                    + (f" (median error {np.median(only[1]) / 1e3:.2f} m)" if only[1].size else ""))
    return "  |  ".join(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--stations", nargs="+", default=STATIONS)
    ap.add_argument("--days", nargs="+", default=DAYS)
    ap.add_argument("--modes", nargs="+", default=["static", "kinematic"])
    ap.add_argument("--intervals", nargs="+", type=int, default=[300, 120])
    ap.add_argument("--slips", action="store_true")
    args = ap.parse_args()
    tasks = [(m, i, d, s, a, args.slips) for m in args.modes for i in args.intervals for d in args.days for s in args.stations for a in (False, True)]
    res = {}
    with ProcessPoolExecutor(args.jobs) as pool:
        for task, enu, fixed, n in pool.map(one, tasks):
            if enu is None:
                print(*task[:4], "failed:", fixed, flush=True)
                continue
            res[task] = (enu, fixed, n)
            if not task[4] or (*task[:4], False, args.slips) not in res:
                continue
            print(f"{task[0]:9s} {task[1]:3d} s  {task[2]}  {task[3]}  " + compare([(*task[:4], args.slips)], res), flush=True)
    print("\nall station days together")
    for m in args.modes:
        for i in args.intervals:
            keys = [(*k[:4], k[5]) for k in res if k[0] == m and k[1] == i and k[4] and (*k[:4], False, k[5]) in res]
            if keys:
                print(f"{m:9s} {i:3d} s  " + compare(keys, res))


if __name__ == "__main__":
    main()
