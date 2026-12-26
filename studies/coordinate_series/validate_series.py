"""Validate the coordinate series of pygnsslab.

Reads the CSV files of ``pygnsslab series`` and compares

* the velocities with those of the IGS20 reference frame,
* the daily positions, the velocities and the annual oscillations with those
  of the daily coordinates of CODE for the same days (SINEX_TRO files, 1 mm
  resolution).

    python validate_series.py results/positions --steps PTVL:2024-12-17 > results/series.txt
"""

import argparse
import warnings
from pathlib import Path

import numpy as np
from code_tro import load_days

from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.sinex import read_sinex
from pygnsslab.timeseries import CoordinateSeries

NAMES = ("E", "N", "U")


def rms(v, axis=0):
    return np.sqrt(np.nanmean(np.square(v), axis=axis))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("directory")
    ap.add_argument("--steps", nargs="*", default=[], metavar="STATION:DATE", help="steps besides the changes of the antenna")
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    dl = Downloader()
    series = {p.stem: CoordinateSeries.read_csv(p) for p in sorted(Path(args.directory).glob("*.csv"))}
    days = sorted({str(e)[:10] for s in series.values() for e in s.epochs})

    code = load_days(dl, days)
    frames = [(d, code[d][2]) for d in days]
    print(f"{len(days)} days from {days[0]} to {days[-1]}")
    print("frame of CODE:", ", ".join(f"{f} from {d}" for i, (d, f) in enumerate(frames) if i == 0 or f != frames[i - 1][1]))
    igs = read_sinex(dl.reference_frame("IGS20"))
    print("\nvelocities [mm/yr] and scatter of the daily positions about the model [mm], east north up")
    print(f"{'':5s} {'n':>3s} {'fixed':>5s} | {'this library':^38s} | {'minus IGS20':^20s} | {'minus CODE':^20s} | "
          f"{'scatter':^14s} | {'scatter CODE':^14s} | annual up [mm], own and CODE")
    d_igs, d_code, day_mean, day_scatter, z, amp = [], [], [], [], [], []
    for name, s in series.items():
        extra = [x.split(":")[1] for x in args.steps if x.startswith(name)]
        steps = [e for e, kind, *_ in s.equipment_changes() if kind == "antenna"] + extra
        m = s.fit(steps=steps)
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(s.reference))
        dv = np.full(3, np.nan)
        if name in igs.stations:
            sol = [r for r in igs.solutions(name) if r.get("vel") is not None]
            if sol:
                dv = 1e3 * (m.velocity - ecef_to_enu(sol[-1]["vel"], lat, lon))
                d_igs.append(dv)
                z.append(dv / (1e3 * m.velocity_sigma))
        ref = np.array([code[str(e)[:10]][0].get(name, np.full(3, np.nan)) for e in s.epochs])
        dc, sc, ac = np.full(3, np.nan), np.full(3, np.nan), np.nan
        if np.isfinite(ref[:, 0]).sum() > 12:
            c = CoordinateSeries(name, s.epochs, ref, s.sigma, s.fixed, s.antenna, s.receiver, reference=s.reference)
            cm = c.fit(steps=steps)
            dc, sc = 1e3 * (m.velocity - cm.velocity), [1e3 * v.rms for v in cm.components.values()]
            ac = 1e3 * cm.components["up"].amplitudes[1.0]
            diff = 1e3 * (s.enu - c.enu)
            d_code.append(dc)
            day_mean.append(np.nanmean(diff, axis=0))
            day_scatter.append(np.nanstd(diff, axis=0))
        own = " ".join(f"{1e3 * v:6.1f}+-{1e3 * e:3.1f}" for v, e in zip(m.velocity, m.velocity_sigma))
        three = lambda v: " ".join(f"{x:5.1f}" for x in v)  # noqa: E731
        scat = [1e3 * v.rms for v in m.components.values()]
        a = 1e3 * m.components["up"].amplitudes[1.0]
        amp.append(a - ac)
        print(f"{name:5s} {len(s):3d} {100 * np.mean(s.fixed):4.0f}% | {own:38s} | {three(dv):20s} | {three(dc):20s} | "
              f"{' '.join(f'{x:4.1f}' for x in scat)} | {' '.join(f'{x:4.1f}' for x in sc)} | {a:4.1f} {ac:4.1f}")
        for i, e in enumerate(m.step_epochs):
            print("        step", str(e)[:10], " ".join(f"{n} {1e3 * c.steps[i]:+.1f}+-{1e3 * c.step_sigmas[i]:.1f}"
                                                         for n, c in zip(NAMES, m.components.values())), "mm")
    print("\nall stations, east north up")
    print("velocity minus IGS20 [mm/yr], median of the absolute", np.round(np.median(np.abs(d_igs), axis=0), 2),
          " in units of the stated sigma:", np.round(np.median(np.abs(z), axis=0), 1))
    if d_code:
        print("velocity minus CODE [mm/yr], RMS    ", np.round(rms(d_code), 2))
        print("daily position minus CODE, mean [mm]", np.round(rms(day_mean), 1), " scatter [mm]:", np.round(rms(day_scatter), 1))
        print("annual amplitude, up, minus CODE, RMS [mm] %.1f" % rms(amp))


if __name__ == "__main__":
    main()
