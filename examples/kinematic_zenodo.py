"""Kinematic test with open data: a car in Warsaw (Zenodo record 19347614).

A Septentrio receiver on a car (WUT0, 1 Hz, 50 minutes on 2025-11-27) drives
from the city centre to the EPN station JOZE, which serves as the base.  The
script downloads the data, computes the kinematic baseline solution and a
kinematic PPP solution, and compares them.  If an RTKLIB solution of the
same data is given (``--rtklib file.pos``, XYZ output with time as GPS week
and seconds) the fixed epochs are compared with it as well.

    python examples/kinematic_zenodo.py
    python examples/kinematic_zenodo.py --systems G --iono-ppm 1 --rtklib rtk.pos

Data: D. Borio, K. Węzka, M. Susi (2026), Zenodo, doi:10.5281/zenodo.19347614
(CC BY 4.0).
"""

import argparse
import time

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.models.gpt import GPT2w
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.relative import RelativeConfig, relative

RECORD = 19347614
ROVER = "WUT000XXX_R_20253310800_50M_01S_MO.rnx"
BASE = "JOZE00XXX_R_20253310800_50M_01S_MO.rnx"
NAV = "JOZE3310.25P"
DATE = "2025-11-27"


def horizontal_up(dxyz: np.ndarray, ref: np.ndarray) -> np.ndarray:
    lat, lon, _ = ecef_to_geodetic(ref)
    enu = ecef_to_enu(dxyz, float(lat), float(lon))
    return np.column_stack([np.linalg.norm(enu[:, :2], axis=1), enu[:, 2]]) * 1e3


def gps_seconds(epochs: np.ndarray) -> np.ndarray:
    return (epochs.astype("datetime64[s]") - np.datetime64("1980-01-06T00:00:00", "s")).astype(np.int64)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", default="GE")
    ap.add_argument("--iono-ppm", type=float, default=3.0, help="ionosphere constraint [ppm of the baseline]")
    ap.add_argument("--no-ppp", action="store_true", help="skip the PPP solution")
    ap.add_argument("--rtklib", help="RTKLIB .pos file (XYZ) of the same data to compare with")
    ap.add_argument("--cache", default=None)
    args = ap.parse_args()

    dl = Downloader(args.cache)
    files = dl.zenodo(RECORD, [ROVER, BASE, NAV])
    rover, base = io.read_rinex_obs(files[ROVER]), io.read_rinex_obs(files[BASE])
    nav = io.read_rinex_nav(files[NAV])
    base_xyz = pipeline.reference_position("JOZE", DATE, dl)
    antex = io.read_antex(dl.antex(DATE))
    gpt = GPT2w.read(dl.gpt_grid())

    t0 = time.time()
    cfg = RelativeConfig(systems=args.systems, mode="kinematic", iono_sigma_ppm=args.iono_ppm)
    rel = relative(rover, base, BroadcastEphemeris(nav), base_xyz, antex, cfg, gpt)
    fixed = rel.extra["fixed"].astype(bool)
    length = np.linalg.norm(rel.xyz - base_xyz, axis=1) / 1e3
    print(f"baseline solution ({time.time() - t0:.0f} s): {rel.valid.sum()} epochs, "
          f"{100 * fixed[rel.valid].mean():.0f} % with fixed ambiguities")
    for start in range(0, 3000, 600):
        m = slice(start, start + 600)
        print(f"  minutes {start // 60:2d}-{(start + 600) // 60:2d}: baseline {np.nanmean(length[m]):5.1f} km, "
              f"fixed {100 * fixed[m].mean():5.1f} %")

    if not args.no_ppp:
        t0 = time.time()
        prod_files = dl.ppp_products(DATE, "COD", pipeline.default_campaign(args.systems), "FIN")
        prod = pipeline.load_products(
            prod_files["sp3"], prod_files["clk"], prod_files["antex"], prod_files["bias"], prod_files["erp"],
        )
        kin = ppp(rover, prod.ephemeris, prod.antex, prod.bias, prod.erp,
                  config=PPPConfig(systems=args.systems, mode="kinematic"), gpt=gpt)
        both = fixed & kin.valid
        d = horizontal_up(kin.xyz[both] - rel.xyz[both], base_xyz)
        print(f"kinematic PPP ({time.time() - t0:.0f} s) minus fixed baseline solution, {both.sum()} epochs: "
              f"horizontal median {np.median(d[:, 0]):.0f} mm, height median {np.median(d[:, 1]):.0f} mm")

    if args.rtklib:
        rows = np.array([line.split()[:6] for line in open(args.rtklib) if not line.startswith("%")], dtype=float)
        sec = (rows[:, 0] * 604800 + rows[:, 1]).round().astype(np.int64)
        quality = rows[:, 5].astype(int)
        common, i_ours, i_rtk = np.intersect1d(gps_seconds(rel.epochs), sec, return_indices=True)
        m = fixed[i_ours] & (quality[i_rtk] == 1)
        d = horizontal_up(rel.xyz[i_ours[m]] - rows[i_rtk[m], 2:5], base_xyz)
        print(f"RTKLIB fixed: {100 * np.mean(quality == 1):.0f} % of its epochs; both fixed: {m.sum()} epochs, "
              f"horizontal median {np.median(d[:, 0]):.1f} mm, 95 % {np.percentile(d[:, 0], 95):.1f} mm, "
              f"more than 5 cm: {(d[:, 0] > 50).sum()}; height median {np.median(d[:, 1]):.1f} mm")


if __name__ == "__main__":
    main()
