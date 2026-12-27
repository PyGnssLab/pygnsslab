"""PPP with one frequency for low-cost receivers with patch antennas.

Data: Marut G (2022) RINEX files from low-cost GNSS receivers in Wrocław, Poland;
January - March, 2021. Zenodo, doi:10.5281/zenodo.6488497 (CC BY 4.0): u-blox
ZED-F9P with u-blox patch antennas, one epoch every 30 seconds.  The receivers
observe two bands; only L1 and E1 are used here.

The positions to compare with are those of the static 24-hour baselines of the
same data (two bands, ambiguities resolved) to the EPN station WROC.

    python low_cost.py --jobs 4 > results/low_cost.txt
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
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402
from pygnsslab.positioning.spp import SPPConfig, spp  # noqa: E402
from validate import day_inputs, first_band, rms  # noqa: E402

RECORD = 6488497
BASE = "WROC"


def one(task):
    station, day, code_sigma = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    name = f"{station}00POL_S_{day[:4]}{np.datetime64(day).astype(object).timetuple().tm_yday:03d}0000_01D_30S_MO.rnx.gz"
    try:
        full = io.read_rinex_obs(dl.zenodo(RECORD, [name])[name])
        prod, tropo, maps, _ = day_inputs(day, dl)
        base = io.read_rinex_obs(dl.obs(BASE, day))
        base_xyz = pipeline.reference_position(BASE, day, dl)
        fix = relative(full, base, BroadcastEphemeris(io.read_rinex_nav(dl.nav(day))), base_xyz, prod.antex,
                       RelativeConfig(systems="GE"), tropo)
    except Exception as exc:
        return task, f"{type(exc).__name__}: {exc}"
    ref = fix.final_xyz
    obs = first_band(full)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    enu = lambda x: 1e3 * ecef_to_enu(x - ref, lat, lon)  # noqa: E731

    def run(data, mode):
        return ppp_uc(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, UCPPPConfig.single(systems="GE", mode=mode, code_sigma=code_sigma), None,
                      tropo, attitude=prod.attitude, ionex=maps)

    start = np.datetime64(day, "ns")
    out = {"length": float(np.linalg.norm(ref - base_xyz)), "fixed": bool(fix.info.get("final_fixed")), 24: enu(run(obs, "static").final_xyz)}
    out[3] = []
    for h in range(0, 24, 3):
        part = obs.select(start=start + np.timedelta64(h, "h"), end=start + np.timedelta64((h + 3) * 3600 - 1, "s"))
        if part.n_epochs > 300:                             # the receivers were switched off now and then
            out[3].append(enu(run(part, "static").final_xyz))
    kin = run(obs, "kinematic")
    late = kin.valid & (kin.epochs >= start + np.timedelta64(1, "h"))
    out["kinematic"] = np.sqrt(np.mean(enu(kin.xyz[late]) ** 2, axis=0))
    code = spp(obs, prod.ephemeris, config=SPPConfig(systems="GE", ionosphere="ionex"), ionex=maps, bias=prod.bias)
    late = code.valid & (code.epochs >= start + np.timedelta64(1, "h"))
    out["code"] = np.sqrt(np.mean(enu(code.xyz[late]) ** 2, axis=0))
    return task, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--days", nargs="+", default=["2021-03-15", "2021-03-20"])
    ap.add_argument("--stations", nargs="+", default="BX03 BX06 BX09 BX13 BX22".split())
    ap.add_argument("--code-sigma", type=float, default=0.3, help="standard deviation of the code at the zenith [m]")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    with mp.get_context("fork").Pool(args.jobs) as pool:
        results = pool.map(one, [(s, d, args.code_sigma) for d in args.days for s in args.stations], chunksize=1)
    good = [(t, r) for t, r in results if isinstance(r, dict)]
    line = lambda v: " ".join(f"{x:6.0f}" for x in v)  # noqa: E731
    print(f"u-blox ZED-F9P with patch antenna, one frequency, ionosphere map of CODE, code_sigma {args.code_sigma} m, minus fixed baseline - "
          "east north up [mm]")
    print(f"{'':16s} {'km to WROC':>10s} {'static 24 h':>20s}   {'static 3 h, RMS':>18s}   {'kinematic, RMS':>18s}   {'code only, RMS':>18s}")
    for (station, day, _), r in good:
        print(f"{station} {day}  {r['length'] / 1e3:6.1f}{'' if r['fixed'] else ' float'}    {line(r[24])}   {line(rms(r[3]))}   {line(r['kinematic'])}   {line(r['code'])}")
    if good:
        print(f"{sum(len(r[3]) for _, r in good)} sessions of 3 h")
        print(f"{'all (RMS)':26s} {line(rms([r[24] for _, r in good]))}   {line(rms([x for _, r in good for x in r[3]]))}   "
              f"{line(rms([r['kinematic'] for _, r in good]))}   {line(rms([r['code'] for _, r in good]))}")
    for t, r in results:
        if not isinstance(r, dict):
            print("not processed:", *t[:2], str(r).split("; it has")[0])


if __name__ == "__main__":
    main()
