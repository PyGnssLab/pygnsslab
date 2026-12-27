"""Heading and pitch between two antennas whose vector is known.

Neighbouring permanent stations, 1.6 to 30 m apart, are processed as if both moved
(``RelativeConfig(moving_base=True)``): the program knows nothing of their positions and that
they stand still.  Compared with the static baseline of the whole day.

    python stations.py --day 2026-06-15 2025-03-20 --jobs 4
"""

import argparse
import functools
import multiprocessing as mp
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning.attitude import direction  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

PAIRS = ("MNKW-MNSK WTZA-WTZR WUH2-WUHN GOP6-GOPE KIR0-KIR8 VIS0-VIS6 MOP2-MOPI PPSH-WUTH NYA1-NYAL SPT0-SPT7 KERG-KRGG "
         "DELF-DLF1 ZIM2-ZIMM BOGE-BOGI").split()
#: used during the development, on 2025-11-27
DEVELOPMENT = "CAG1-UCAG THTG-THTI KRA1-KRAW YAR2-YARR VIL0-VIL6 SKE0-SKE8 MAT1-MATE AREG-AREQ".split()

VARIANTS = {
    "two frequencies": {},
    "one frequency": {"frequencies": 1},
    "two frequencies, sky above 30 deg": {"elevation_mask": 30.0},
    "one frequency, sky above 30 deg": {"frequencies": 1, "elevation_mask": 30.0},
    "one frequency, GPS only": {"frequencies": 1, "systems": "G"},
    "one frequency, GPS only, above 25 deg": {"frequencies": 1, "systems": "G", "elevation_mask": 25.0},
}


@functools.lru_cache(maxsize=2)
def day_inputs(day):
    dl = Downloader()
    return (BroadcastEphemeris(io.read_rinex_nav(dl.nav(day))), io.read_antex(dl.antex(day)), pipeline.troposphere_model("vmf3", day, dl))


@functools.lru_cache(maxsize=4)
def station(name, day):
    return io.read_rinex_obs(Downloader().obs(name, day)).select(systems="GE")


def one(task):
    pair, day, every, variants = task
    warnings.simplefilter("ignore")
    a, b = pair.split("-")
    try:
        eph, atx, gpt = day_inputs(day)
        rover, base = station(a, day), station(b, day)
        xb = pipeline.reference_position(b, day, Downloader())
        if xb is None:
            xb = base.header.approx_position.astype(float)
        ref = relative(rover, base, eph, xb, atx, RelativeConfig(systems="GE", interval=120.0), gpt)
        if not ref.info.get("final_fixed"):
            return task, "no vector to compare with"
    except Exception as exc:  # noqa: BLE001 - no data of a station on this day
        return task, f"{type(exc).__name__}: {str(exc)[:70]}"
    known = ref.info["baseline"]
    want = direction(known[None], np.zeros((1, 3, 3)), xb[None])
    out = {"length": float(np.linalg.norm(known))}
    start = np.datetime64(day, "ns")
    for name in variants:
        for aided in (False, True):
            rows = []
            for h in range(0, 24, every):
                window = dict(start=start + np.timedelta64(h, "h"), end=start + np.timedelta64(h * 3600 + 3599, "s"))
                r, s = rover.select(**window), base.select(**window)
                if min(r.n_epochs, s.n_epochs) < 110:
                    continue
                cfg = RelativeConfig(**{"systems": "GE", "mode": "kinematic", "moving_base": True, **VARIANTS[name]})
                if aided:
                    cfg.baseline_length = out["length"]
                sol = relative(r, s, eph, None, atx, cfg, gpt)
                if "heading" not in sol.extra:
                    continue
                x = sol.extra
                error = np.linalg.norm(x["baseline"] - known, axis=1)
                size = np.sqrt(np.trace(sol.cov, axis1=1, axis2=2))
                fixed = x["fixed"].astype(bool) if "fixed" in x else np.zeros(sol.epochs.size, dtype=bool)
                rows.append(np.column_stack([
                    sol.valid, fixed, (error > 0.05) & (error > 4.0 * size), (x["heading"] - want["heading"][0] + 180.0) % 360.0 - 180.0,
                    x["pitch"] - want["pitch"][0], x["heading_sigma"], np.arange(sol.epochs.size) == (np.argmax(fixed) if fixed.any() else -1)]))
            out[name, aided] = rows
    return task, out


def line(rows):
    """Fixed epochs [%], median epoch of the first fix, wrong ones, RMS of heading and pitch of the right ones with a sigma below 1 degree."""
    v = np.vstack(rows)
    valid, fixed, wrong = (v[:, i].astype(bool) for i in range(3))
    first = np.median([np.argmax(r[:, 6]) + 1 if r[:, 1].any() else 999 for r in rows])
    use = fixed & ~wrong & (v[:, 5] < 1.0)
    rms = np.sqrt(np.mean(v[use, 3:5] ** 2, axis=0)) if use.any() else (np.nan, np.nan)
    return f"{100 * fixed.sum() / max(valid.sum(), 1):6.1f} {first:5.0f} {int((fixed & wrong).sum()):5d}  {rms[0]:7.3f} {rms[1]:7.3f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", nargs="+", default=["2026-06-15"])
    ap.add_argument("--pairs", nargs="+", default=PAIRS, help="ROVER-BASE")
    ap.add_argument("--variants", nargs="+", type=int, help="numbers of the variants, default all")
    ap.add_argument("--every", type=int, default=4, help="a session of one hour starts every so many hours")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    names = [n for i, n in enumerate(VARIANTS, 1) if args.variants is None or i in args.variants]
    for d in args.day:
        day_inputs(d)
    with mp.Pool(args.jobs) as pool:
        results = pool.map(one, [(p, d, args.every, names) for d in args.day for p in args.pairs], chunksize=1)
    good = sorted((r for r in results if isinstance(r[1], dict)), key=lambda r: r[1]["length"])
    print(f"sessions of one hour, every {args.every} hours, one epoch every 30 s")
    print("fixed epochs [%], epoch of the first fix (median), wrong ones (vector more than 5 cm and 4 sigma off), RMS of heading and pitch [deg]")
    for name in names:
        print(f"\n{name:44s}        length not known                  |  length known")
        for (pair, day, *_), r in good:
            if r[name, False]:
                print(f"{day} {pair:10s} {r['length']:6.2f} m       {line(r[name, False])}  |  {line(r[name, True])}")
        for aided in (False, True):
            rows = [s for _, r in good for s in r[name, aided]]
            print(f"{'all, length known' if aided else 'all':40s}{line(rows)}   {int(sum(s[:, 1].sum() for s in rows))} fixed epochs")
    for task, r in results:
        if not isinstance(r, dict):
            print(f"left out: {task[0]} {task[1]}: {r}")


if __name__ == "__main__":
    main()
