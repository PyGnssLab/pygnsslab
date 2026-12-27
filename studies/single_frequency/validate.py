"""Accuracy of PPP with one frequency.

Geodetic stations are processed with their code and phase on L1 and E1 only;
all other observations are removed from the file before.  Compared with the
daily coordinates of CODE:

* static positions of 24-hour, 3-hour and 1-hour sessions,
* a station processed as if it moved (every epoch, from one hour after the
  start of the day),
* the same with the code alone (single point positioning with the same map).

``--no-map`` leaves the ionosphere map out: then only the difference between
code and phase tells how the delay changes.

    python validate.py 2023-09-15 2025-03-15 --jobs 4 > results/validation.txt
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
from pygnsslab.positioning.network import restrict_signals  # noqa: E402
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc  # noqa: E402
from pygnsslab.positioning.spp import SPPConfig, spp  # noqa: E402

STATIONS = "MATE BRST HOB2 SUTM KIRU COCO WSRT HOFN"
_DAY = {}


def first_band(obs):
    """The observations of a receiver that tracks L1 and E1 only."""
    keep = {}
    for system in "GE":
        s = obs.systems.get(system)
        if s is None:
            continue
        count = {c[2]: np.isfinite(s.values[:, s.codes.index(c)]).sum() for c in s.codes
                 if c[:2] == "C1" and "L1" + c[2] in s.codes}
        if count:
            mode = "C" if "C" in count else max(count, key=count.get)
            keep[system] = [f"C1{mode}", f"L1{mode}"]
    return restrict_signals(obs, keep)


def day_inputs(day, dl):
    if day not in _DAY:
        files, _ = pipeline.resolve_products(day, "GE", True, "COD", downloader=dl)
        prod = pipeline.load_products(files["sp3"], files["clk"], files["antex"], files["bias"], files["erp"],
                                      files["attitude"], files["satellite_antex"])
        _DAY[day] = prod, pipeline.troposphere_model("vmf3", day, dl), io.read_ionex(dl.ionex(day)), io.read_blq(dl.ocean_loading())
    return _DAY[day]


def one(task):
    station, day, use_map = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    try:
        prod, tropo, maps, blq = day_inputs(day, dl)
        obs = first_band(io.read_rinex_obs(dl.obs(station, day)))
        ref = pipeline.reference_position(station, day, dl)
    except Exception as exc:
        return task, f"{type(exc).__name__}: {exc}"
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    enu = lambda x: 1e3 * ecef_to_enu(x - ref, lat, lon)  # noqa: E731

    def run(data, mode):
        return ppp_uc(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, UCPPPConfig.single(systems="GE", mode=mode), None,
                      tropo, attitude=prod.attitude, ionex=maps if use_map else None, blq=blq.get(station))

    out = {24: [enu(run(obs, "static").final_xyz)], 3: [], 1: []}
    start = np.datetime64(day, "ns")
    for hours in (3, 1):
        for h in range(0, 24, 3):                          # eight sessions of either length
            part = obs.select(start=start + np.timedelta64(h, "h"), end=start + np.timedelta64((h + hours) * 3600 - 1, "s"))
            if part.n_epochs > 100 * hours:
                out[hours].append(enu(run(part, "static").final_xyz))
    kin = run(obs, "kinematic")
    late = kin.valid & (kin.epochs >= start + np.timedelta64(1, "h"))
    out["kinematic"] = np.sqrt(np.mean(enu(kin.xyz[late]) ** 2, axis=0))
    out["epochs"] = int(late.sum())
    code = spp(obs, prod.ephemeris, config=SPPConfig(systems="GE", ionosphere="ionex"), ionex=maps, bias=prod.bias)
    late = code.valid & (code.epochs >= start + np.timedelta64(1, "h"))
    out["code"] = np.sqrt(np.mean(enu(code.xyz[late]) ** 2, axis=0))
    return task, out


def rms(rows):
    return np.sqrt(np.mean(np.square(np.vstack(rows)), axis=0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("days", nargs="+")
    ap.add_argument("--stations", nargs="+", default=STATIONS.split())
    ap.add_argument("--no-map", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    tasks = [(s, d, not args.no_map) for d in args.days for s in args.stations]
    with mp.get_context("fork").Pool(args.jobs) as pool:
        results = pool.map(one, tasks, chunksize=1)
    good = [(t, r) for t, r in results if isinstance(r, dict)]
    print("PPP with L1/E1 only,", "without a map" if args.no_map else "ionosphere map of CODE", "- east north up [mm]")
    print(f"{'':16s} {'static 24 h':>20s}   {'static 3 h, RMS':>18s}   {'static 1 h, RMS':>18s}   {'kinematic, RMS':>18s}   {'code only, RMS':>18s}")
    line = lambda v: " ".join(f"{x:6.0f}" for x in v)  # noqa: E731
    for (station, day, _), r in good:
        print(f"{station} {day}  {line(r[24][0])}   {line(rms(r[3]))}   {line(rms(r[1]))}   {line(r['kinematic'])}   {line(r['code'])}")
    print(f"{'all (RMS)':16s} {line(rms([r[24][0] for _, r in good]))}   {line(rms([x for _, r in good for x in r[3]]))}   "
          f"{line(rms([x for _, r in good for x in r[1]]))}   {line(rms([r['kinematic'] for _, r in good]))}   {line(rms([r['code'] for _, r in good]))}")
    print(f"{len(good)} station days, {sum(len(r[3]) for _, r in good)} sessions of 3 h, {sum(len(r[1]) for _, r in good)} of 1 h")
    for t, r in results:
        if not isinstance(r, dict):
            print("not processed:", *t[:2], r)


if __name__ == "__main__":
    main()
