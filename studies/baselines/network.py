"""Adjustment of a network of baselines, compared with published coordinates.

Six stations of the EPN in northern Italy, six sessions of four hours.  In every
session five independent baselines are computed (a tree through all stations,
another one in every session), so that the 30 baselines are independent and each
station is reached in several ways.  BOLG is held fixed; the other coordinates
are compared with the EPN daily solution, their differences also with the standard
deviations of the adjustment.  Then one baseline is falsified by 5 cm.

    python network.py --jobs 4 > results/network.txt
"""

import argparse
import multiprocessing as mp
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning.adjustment import Baseline, adjust_network  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

DAY = "2025-11-27"
STATIONS = "BOLG MSEL MOPS CIMO PRAT GARI".split()


def trees(positions):
    """Spanning trees of short baselines; pairs that were used cost more, so
    that every session has another tree."""
    n = len(STATIONS)
    dist = np.array([[np.linalg.norm(positions[a] - positions[b]) for b in STATIONS] for a in STATIONS])
    used = np.zeros((n, n))
    for _ in range(6):
        inside, edges, cost = [0], [], dist * (1.0 + 0.7 * used)
        while len(inside) < n:
            i, j = min(((i, j) for i in inside for j in range(n) if j not in inside), key=lambda e: cost[e])
            inside.append(j)
            edges.append((STATIONS[i], STATIONS[j]))
            used[i, j] += 1
            used[j, i] += 1
        yield edges


def one(task):
    session, start, end = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    eph, atx, tropo = BroadcastEphemeris(io.read_rinex_nav(dl.nav(DAY))), io.read_antex(dl.antex(DAY)), pipeline.troposphere_model("vmf3", DAY, dl)
    t0 = np.datetime64(DAY, "ns") + np.timedelta64(4 * session, "h")
    a, b = (io.read_rinex_obs(dl.obs(s, DAY)).select(start=t0, end=t0 + np.timedelta64(4 * 3600 - 1, "s")) for s in (start, end))
    sol = relative(b, a, eph, pipeline.reference_position(start, DAY, dl), atx, RelativeConfig(systems="GE"), tropo)
    return Baseline.from_solution(sol, start, end, f"session {session}"), bool(sol.info.get("final_fixed"))


def compare(net, truth):
    d, z = [], []
    for s in net.stations:
        if s in net.fixed:
            continue
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(truth[s]))
        e = 1e3 * ecef_to_enu(net.coordinates(s) - truth[s], lat, lon)
        d.append(e)
        z.append(e / (1e3 * net.sigma(s)))
        print(f"  {s}  minus EPN: E {e[0]:6.1f}  N {e[1]:6.1f}  U {e[2]:6.1f} mm    sigma {' '.join(f'{v:5.1f}' for v in 1e3 * net.sigma(s))}")
    print(f"  RMS             E {np.sqrt(np.mean(np.square(d), axis=0))[0]:6.1f}  N {np.sqrt(np.mean(np.square(d), axis=0))[1]:6.1f}"
          f"  U {np.sqrt(np.mean(np.square(d), axis=0))[2]:6.1f} mm    differences / sigma: RMS {np.sqrt(np.mean(np.square(z))):.1f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    dl = Downloader()
    truth = {s: pipeline.reference_position(s, DAY, dl) for s in STATIONS}
    tasks = [(k, a, b) for k, edges in enumerate(trees(truth)) for a, b in edges]
    with mp.get_context("fork").Pool(args.jobs) as pool:
        results = pool.map(one, tasks, chunksize=1)
    baselines = [b for b, _ in results]
    err = []
    for b in baselines:
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(truth[b.start]))
        err.append(1e3 * ecef_to_enu(b.vector - (truth[b.end] - truth[b.start]), lat, lon))
    r = np.sqrt(np.mean(np.square(err), axis=0))
    print(f"{len(baselines)} baselines of 4 h, {sum(f for _, f in results)} with fixed ambiguities, "
          f"{min(b.length for b in baselines) / 1e3:.0f} to {max(b.length for b in baselines) / 1e3:.0f} km; "
          f"RMS of the single baselines against EPN: E {r[0]:.1f}  N {r[1]:.1f}  U {r[2]:.1f} mm\n")
    net = adjust_network(baselines, fixed={"BOLG": truth["BOLG"]})
    print(net.summary())
    compare(net, truth)
    print("\nthe same with one baseline falsified by 5 cm in east, outliers left out")
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(truth["BOLG"]))
    bad = [Baseline(b.start, b.end, b.vector, b.cov, b.label) for b in baselines]
    bad[7].vector = bad[7].vector + 0.05 * np.array([-np.sin(lon), np.cos(lon), 0.0])
    print(f"  falsified: {bad[7].start} - {bad[7].end}")
    for remove in (False, True):
        net = adjust_network(bad, fixed={"BOLG": truth["BOLG"]}, remove_outliers=remove)
        print(f"  outliers {'left out: ' + (', '.join(net.info['left_out']) or 'none') if remove else 'kept'}; variance factor {net.variance_factor:.1f}")
        compare(net, truth)


if __name__ == "__main__":
    main()
