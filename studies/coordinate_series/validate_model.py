"""Validate the motion model with the daily coordinates of CODE.

The model of ``pygnsslab.timeseries`` is fitted to the coordinates of CODE
(SINEX_TRO files, one day per month) of all stations of the IGS20 reference
frame and the velocities are compared with those of the frame.  No positions
of pygnsslab are used: this tests the model and its uncertainties alone.

    python validate_model.py 2022-12-15 2026-11-15
"""

import argparse
import warnings

import numpy as np
from code_tro import load_days

from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.sinex import read_sinex
from pygnsslab.pipeline import series_dates
from pygnsslab.timeseries import CoordinateSeries


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("start")
    ap.add_argument("end")
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    dl = Downloader()
    days = [str(d) for d in series_dates(args.start, args.end, "month")]
    code = load_days(dl, days)
    igs = read_sinex(dl.reference_frame("IGS20"))
    names, diff, ratio, scatter, robust = [], [], [], [], []
    for s in sorted(set().union(*[c[0] for c in code.values()])):
        use = [d for d in days if s in code[d][0]]
        sol = [r for r in igs.solutions(s) if r.get("vel") is not None] if s in igs.stations else []
        if len(use) < 0.75 * len(days) or not sol:
            continue
        xyz = np.array([code[d][0][s] for d in use])
        antenna = [code[d][1].get(s, "") for d in use]
        for i in range(len(use) - 2, -1, -1):         # the first files do not name the antennas
            antenna[i] = antenna[i] or antenna[i + 1]
        n = len(use)
        epochs = np.array([np.datetime64(d, "ns") + np.timedelta64(43200, "s") for d in use])
        m = CoordinateSeries(s, epochs, xyz, np.full((n, 3), 1e-3), np.ones(n, bool), np.array(antenna), np.array([""] * n)).fit()
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(xyz[0]))
        names.append(s)
        diff.append(1e3 * (m.velocity - ecef_to_enu(sol[-1]["vel"], lat, lon)))
        ratio.append(diff[-1] / (1e3 * m.velocity_sigma))
        scatter.append([1e3 * c.rms for c in m.components.values()])
        robust.append([1e3 * (c.robust - c.velocity) for c in m.components.values()])
    diff, ratio, scatter, robust = map(np.array, (diff, ratio, scatter, robust))
    print(f"{len(names)} stations, {len(days)} days from {days[0]} to {days[-1]}; east north up")
    print("scatter about the model, median [mm]                   ", np.round(np.median(scatter, axis=0), 1))
    print("velocity minus IGS20, median of the absolute [mm/yr]   ", np.round(np.median(np.abs(diff), axis=0), 2))
    print("                      median [mm/yr]                   ", np.round(np.median(diff, axis=0), 2))
    print("                      in units of the stated sigma *   ", np.round(1.4826 * np.median(np.abs(ratio), axis=0), 1))
    print("robust_velocity minus model, median of the absolute    ", np.round(np.median(np.abs(robust), axis=0), 2))
    print("* 1.48 times the median of the absolute, 1 is expected if IGS20 were exact and the motion linear")
    print("\nlargest differences to IGS20 [mm/yr]")
    for i in np.argsort(-np.abs(diff).max(axis=1))[:12]:
        print(f"  {names[i]} " + " ".join(f"{v:6.1f}" for v in diff[i]))


if __name__ == "__main__":
    main()
