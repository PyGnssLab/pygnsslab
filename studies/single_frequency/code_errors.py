"""What limits single-frequency PPP over a whole day?

The observed GPS C/A code is replaced by a code without multipath and antenna
effects: the L1 phase plus twice its ionospheric delay (from the L1 and L2
phases), shifted to the mean of the observed code of every arc.  If an offset of the
position disappears, it was caused by errors of the code that do not average out.

    python code_errors.py --jobs 4 > results/code_errors.txt
"""

import argparse
import multiprocessing as mp
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.constants import C  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc  # noqa: E402
from pygnsslab.preprocess.cycle_slip import detect_cycle_slips  # noqa: E402
from validate import day_inputs, first_band  # noqa: E402

F1, F2 = 1575.42e6, 1227.60e6


def clean_code(full, obs):
    c1, c2 = full.grid("G", "C1C"), full.grid("G", "C2W")
    l1, l2 = full.grid("G", "L1C") * C / F1, full.grid("G", "L2W") * C / F2
    smooth = l1 + 2.0 * (l1 - l2) / ((F1 / F2) ** 2 - 1.0)
    phase = np.dstack([l1, l2])
    slip, usable = detect_cycle_slips(full.epochs, np.dstack([c1, c2]), phase, np.zeros(phase.shape, dtype=int),
                                      np.tile([F1, F2], (c1.shape[1], 1)))
    out = np.full_like(c1, np.nan)
    for s in range(c1.shape[1]):
        arc = np.cumsum(slip[:, s])
        for a in np.unique(arc[usable[:, s]]):
            m = usable[:, s] & (arc == a) & np.isfinite(c1[:, s] - smooth[:, s])
            if m.sum() > 20:
                out[m, s] = smooth[m, s] + (c1[m, s] - smooth[m, s]).mean()
    obs = obs.select(systems="G")
    g = obs.systems["G"]
    g.values = g.values.copy()
    column = {str(s): i for i, s in enumerate(full.systems["G"].sats)}
    g.values[:, g.codes.index("C1C")] = out[g.epoch_idx, [column[str(g.sats[i])] for i in g.sat_idx]]
    return obs


def one(task):
    station, day, clean = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    prod, tropo, maps, blq = day_inputs(day, dl)
    full = io.read_rinex_obs(dl.obs(station, day))
    obs = clean_code(full, first_band(full)) if clean else first_band(full)
    ref = pipeline.reference_position(station, day, dl)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    out = []
    for use_map in (True, False):
        sol = ppp_uc(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, UCPPPConfig.single(systems="G", mode="static", interval=120),
                     None, tropo, attitude=prod.attitude, ionex=maps if use_map else None, blq=blq.get(station))
        out.append(1e3 * ecef_to_enu(sol.final_xyz - ref, lat, lon))
    return task, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", default="2023-09-15")
    ap.add_argument("--stations", nargs="+", default="SUTM KIRU MATE HOB2".split())
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    with mp.get_context("fork").Pool(args.jobs) as pool:
        results = pool.map(one, [(s, args.day, c) for s in args.stations for c in (False, True)], chunksize=1)
    print(f"static 24 h, GPS L1 only, {args.day}, minus CODE - east north up [mm]")
    for (station, _, clean), (a, b) in results:
        line = lambda v: " ".join(f"{x:6.0f}" for x in v)  # noqa: E731
        print(f"{station}  {'code without multipath' if clean else 'observed code':24s} with map {line(a)}    without map {line(b)}")


if __name__ == "__main__":
    main()
