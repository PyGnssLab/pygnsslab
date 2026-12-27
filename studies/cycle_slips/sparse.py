"""Cycle slip detection in sparse data: false alarms and missed slips.

Observations with 30 seconds between the epochs are thinned out.  Where the detection at 30 seconds finds an
unbroken arc, the thinned data have no slip either: every new arc there is a false alarm.  Then slips of a few cycles
are added to the thinned data, one per arc, and counted if a new arc starts there or at the next epoch.  Everything
is done with and without the look-ahead (``SlipConfig.gf_look_ahead``).  GPS and Galileo (their first two
frequencies), all elevations.

    python sparse.py --jobs 4 > results/sparse.txt
"""

import argparse
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab import io  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.positioning.observables import select_signals  # noqa: E402
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips  # noqa: E402

C = 299792458.0
SLIPS = [(1, 0), (0, 1), (1, 1), (2, 2), (2, 1), (4, 3), (5, 4), (9, 7), (10, 0), (30, 20)]
INTERVALS = (30, 60, 120, 300)
STATIONS = "KOUR NKLG PTVL COCO MATE POTS KIRU REYK".split()
DAYS = "2024-04-15 2024-10-15 2026-11-15".split()


def station_day(task):
    station, day = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    try:
        obs = io.read_rinex_obs(dl.obs(station, day)).select(interval=30)
    except Exception as e:
        return task, str(e)
    out = {}
    rng = np.random.default_rng([STATIONS.index(station) if station in STATIONS else 99, int(day.replace("-", ""))])
    for system in "GE":
        sig = select_signals(obs, system, require_phase=True)
        if sig is None:
            continue
        code, phase, lli = sig.code[:, :, :2], sig.phase[:, :, :2], sig.lli[:, :, :2]
        freq = sig.freq[:, :2]
        lam = C / freq
        full, use = detect_cycle_slips(obs.epochs, code, phase, lli, freq)
        arc = np.where(use, np.cumsum(full, axis=0), 0)
        second = np.round((obs.epochs - obs.epochs[0].astype("datetime64[D]")).astype("timedelta64[ns]").astype(np.int64) / 1e9).astype(int)
        for dt in INTERVALS:
            k = np.where(second % dt == 0)[0]
            a = arc[k]
            seen = a > 0
            same = np.zeros(a.shape, dtype=bool)              # the previous thinned epoch belongs to the same arc
            same[1:] = seen[1:] & (a[1:] == a[:-1])
            long = np.zeros(a.shape, dtype=bool)              # arcs of the thinned data long enough to be used
            for s in range(a.shape[1]):
                for n in np.unique(a[seen[:, s], s]):
                    long[:, s] |= (a[:, s] == n) & ((a[:, s] == n).sum() >= 3)
            thinned = [np.where(seen[..., None], v[k], np.nan) for v in (code, phase)]
            # one slip per arc: at the second epoch of the arc (True), and at a later one
            places = {first: [] for first in (True, False)}
            for s in range(a.shape[1]):
                for n in np.unique(a[long[:, s], s]):
                    rows = np.where(a[:, s] == n)[0]
                    if rows.size >= 6 and np.all(np.diff(rows) == 1):
                        places[True].append((rows[1], s, rng.choice([-1, 1])))
                        places[False].append((rng.choice(rows[3:-1]), s, rng.choice([-1, 1])))
            for ahead, cfg in ((False, SlipConfig(gf_look_ahead=np.inf)), (True, SlipConfig())):
                def detect(p):
                    return detect_cycle_slips(obs.epochs[k], thinned[0], p, np.zeros_like(lli[k]), freq, cfg)

                r = out.setdefault((dt, ahead), np.zeros(4 + 4 * len(SLIPS)))
                slip, usable = detect(thinned[1])
                r[:4] += (same & long).sum(), (slip & same & long).sum(), long.sum(), (long & ~usable).sum()
                for i, cycles in enumerate(SLIPS):
                    for j, first in enumerate((True, False)):
                        p = thinned[1].copy()
                        for e, s, sign in places[first]:
                            p[e:, s] += sign * np.array(cycles) * lam[s]
                        got, _ = detect(p)
                        r[4 + 4 * i + 2 * j] += len(places[first])
                        r[5 + 4 * i + 2 * j] += sum(got[e, s] or (e + 1 < len(k) and got[e + 1, s]) for e, s, _ in places[first])
    return task, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--stations", nargs="+", default=STATIONS)
    ap.add_argument("--days", nargs="+", default=DAYS)
    args = ap.parse_args()
    tasks = [(s, d) for d in args.days for s in args.stations]
    total = {}

    def table(o):
        return "   ".join(f"{1000 * o[dt, a][1] / max(o[dt, a][0], 1):6.1f} {100 * o[dt, a][3] / max(o[dt, a][2], 1):5.1f}"
                          for a in (False, True) for dt in INTERVALS)

    print("false alarms (new arcs per 1000 steps without a slip) and observations lost [%], at " + ", ".join(map(str, INTERVALS)) + " s")
    print("first without, then with the look-ahead")
    with ProcessPoolExecutor(args.jobs) as pool:
        for (station, day), out in pool.map(station_day, tasks):
            if isinstance(out, str) or not out:
                print(f"{station} {day}  no data: {out}")
                continue
            print(f"{station} {day}   {table(out)}", flush=True)
            for key, v in out.items():
                total[key] = total.get(key, 0) + v
    print(f"all               {table(total)}")
    print("\nadded slips found [%], at the second epoch of an arc / at a later one; first without, then with the look-ahead")
    print("cycles     " + "".join(f"{dt:>7d} s   " for dt in INTERVALS * 2))
    for i, (n1, n2) in enumerate(SLIPS):
        q = [total[dt, a][4 + 4 * i: 8 + 4 * i] for a in (False, True) for dt in INTERVALS]
        print(f"({n1:2d}, {n2:2d})   " + "".join(f"  {100 * v[1] / v[0]:3.0f} / {100 * v[3] / v[2]:3.0f} " for v in q))
    print("slips added per row: " + ", ".join(f"2 x {int(total[dt, True][4])} at {dt} s" for dt in INTERVALS))


if __name__ == "__main__":
    main()
