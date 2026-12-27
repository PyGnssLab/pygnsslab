"""PPP with sparse data: positions with and without the look-ahead of the cycle slip detection.

Precise point positioning with ambiguity resolution (GPS and Galileo, products of CODE), as a fixed station and as if
the station moved, with one epoch every 2 and every 5 minutes, against the coordinates of CODE of the same day.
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
        slip = SlipConfig() if look_ahead else SlipConfig(gf_look_ahead=np.inf)
        cfg = PPPConfig(systems="GE", mode=mode, ambiguity_resolution=True, interval=float(interval), slip=slip)
        obs = read_rinex_obs(dl.obs(station, day)).select(systems="GE", interval=float(interval))
        if slips:
            obs = add_slips(obs, np.random.default_rng([STATIONS.index(station), int(day.replace("-", "")), interval]))
        sol = pipeline.ppp_auto(station, day, "GE", mode, config=cfg, downloader=dl, obs=obs)
        xyz = sol.final_xyz[None] if mode == "static" else sol.xyz[sol.valid]
        return task, 1e3 * ecef_to_enu(xyz - ref, lat, lon), sol.extra["fixed"][sol.valid].astype(bool), int(np.nansum(sol.n_sat))
    except Exception as e:
        return task, None, repr(e), 0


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
            text = []
            for a in (False, True):
                e, f, n = res[(*task[:4], a, args.slips)]
                d = np.linalg.norm(e, axis=1)
                text.append("{:6.1f} {:6.1f} {:6.1f}".format(*np.sqrt(np.mean(e ** 2, axis=0)))
                            + (f"  > 20 cm {100 * np.mean(d > 200):4.1f} %" if task[0] == "kinematic" else "")
                            + f"  epochs {f.size:3d} fixed {100 * f.mean():5.1f} %  observations {n:6d}")
            print(f"{task[0]:9s} {task[1]:3d} s  {task[2]}  {task[3]}  " + "  |  ".join(text), flush=True)
    print("\nall, without | with the look-ahead: RMS and median of the absolute east, north, up [mm]")
    for m in args.modes:
        for i in args.intervals:
            line = []
            for a in (False, True):
                keys = [k for k in res if k[0] == m and k[1] == i and k[4] == a and (*k[:4], not a, args.slips) in res]
                if not keys:
                    continue
                e = np.vstack([res[k][0] for k in keys])
                f = np.concatenate([res[k][1] for k in keys])
                d = np.linalg.norm(e, axis=1)
                line.append("{:6.1f} {:6.1f} {:6.1f}".format(*np.sqrt(np.mean(e ** 2, axis=0))) + "  median {:4.1f} {:4.1f} {:4.1f}".format(*np.median(np.abs(e), axis=0))
                            + (f"  > 20 cm {100 * np.mean(d > 200):4.1f} %" if m == "kinematic" else "") + f"  epochs {f.size:5d}  fixed {100 * f.mean():5.1f} %  observations {sum(res[k][2] for k in keys)}")
            print(f"{m:9s} {i:3d} s  " + "  |  ".join(line))


if __name__ == "__main__":
    main()
