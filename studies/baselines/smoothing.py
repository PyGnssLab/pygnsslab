"""Smoothing of kinematic baselines, tested with stations of known position.

Stations of the EPN in northern Italy are processed as if they moved: a new
position at every epoch, relative to BOLG, in windows of two hours that start
without any information.  The filter alone and the filter with smoothing are
compared with the coordinates of the EPN daily solution.  ``--mask 30`` hides the
sky below 30 degrees, so that satellites are lost and ambiguities start anew
more often.

    python smoothing.py --jobs 4 > results/smoothing.txt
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
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

DAY = "2025-11-27"
BASE = "BOLG"
ROVERS = "MSEL MOPS CIMO PRAT"
HOURS = 2


def one(task):
    rover, mask, smoothing = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    ref, base = (pipeline.reference_position(s, DAY, dl) for s in (rover, BASE))
    r, b = (io.read_rinex_obs(dl.obs(s, DAY)) for s in (rover, BASE))
    eph, atx, tropo = BroadcastEphemeris(io.read_rinex_nav(dl.nav(DAY))), io.read_antex(dl.antex(DAY)), pipeline.troposphere_model("vmf3", DAY, dl)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    cfg = RelativeConfig(systems="GE", mode="kinematic", elevation_mask=mask, smoothing=smoothing)
    enu, fixed, start = [], [], np.datetime64(DAY, "ns")
    for h in range(0, 24, HOURS):
        w = dict(start=start + np.timedelta64(h, "h"), end=start + np.timedelta64((h + HOURS) * 3600 - 1, "s"))
        sol = relative(r.select(**w), b.select(**w), eph, base, atx, cfg, tropo)
        enu.append(ecef_to_enu(sol.xyz - ref, lat, lon)[sol.valid])
        fixed.append(sol.extra["fixed"][sol.valid])
    return task, np.vstack(enu), np.concatenate(fixed).astype(bool), float(np.linalg.norm(ref - base))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rovers", nargs="+", default=ROVERS.split())
    ap.add_argument("--mask", type=float, nargs="+", default=[10.0, 30.0])
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    tasks = [(r, m, s) for m in args.mask for r in args.rovers for s in (False, True)]
    with mp.get_context("fork").Pool(args.jobs) as pool:
        results = pool.map(one, tasks, chunksize=1)
    print(f"kinematic baselines to {BASE}, {DAY}, GPS+Galileo, twelve windows of {HOURS} h each, RMS against the EPN daily coordinates [mm]")
    print(f"{'rover':6s}{'km':>6s}{'mask':>6s}  {'':9s}{'all epochs E':>13s}{'N':>6s}{'U':>6s}{'fixed':>9s}{'fixed epochs E':>16s}{'N':>6s}{'U':>6s}{'> 5 cm hor.':>13s}")
    total = {}
    for (rover, mask, smoothing), e, f, length in results:
        rms = lambda v: 1e3 * np.sqrt(np.mean(v ** 2, axis=0)) if len(v) else np.full(3, np.nan)  # noqa: E731
        a, b = rms(e), rms(e[f])
        wrong = int((np.hypot(e[f, 0], e[f, 1]) > 0.05).sum())
        print(f"{rover:6s}{length / 1e3:6.1f}{mask:6.0f}  {'smoothed' if smoothing else 'filter':9s}{a[0]:13.1f}{a[1]:6.1f}{a[2]:6.1f}"
              f"{100 * f.mean():8.1f}%{b[0]:16.1f}{b[1]:6.1f}{b[2]:6.1f}{wrong:7d} of {f.sum()}")
        t = total.setdefault((mask, smoothing), [[], []])
        t[0].append(e)
        t[1].append(f)
    for (mask, smoothing), (e, f) in total.items():
        e, f = np.vstack(e), np.concatenate(f)
        a, b = (1e3 * np.sqrt(np.mean(v ** 2, axis=0)) for v in (e, e[f]))
        wrong = int((np.hypot(e[f, 0], e[f, 1]) > 0.05).sum())
        print(f"{'all':12s}{mask:6.0f}  {'smoothed' if smoothing else 'filter':9s}{a[0]:13.1f}{a[1]:6.1f}{a[2]:6.1f}"
              f"{100 * f.mean():8.1f}%{b[0]:16.1f}{b[1]:6.1f}{b[2]:6.1f}{wrong:7d} of {f.sum()}")


if __name__ == "__main__":
    main()
