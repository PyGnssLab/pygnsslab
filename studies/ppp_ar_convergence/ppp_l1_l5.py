"""Kinematic PPP with GPS L1 and L5: what the varying L5 bias does if only its first value is applied.

The stations are processed as if they moved, with the ionosphere-free combination of L1 and L5, once with the
phase biases of the Wuhan products as they are (every 15 minutes for Block IIF) and once with the first value of
the day only.  RMS of the epochs against the coordinates of CODE.

    python ppp_l1_l5.py > results/ppp_l1_l5.txt
"""

import argparse
import copy
import warnings

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.positioning.network import restrict_signals
from pygnsslab.positioning.ppp import PPPConfig, ppp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", default="2026-10-13")
    ap.add_argument("--stations", nargs="+", default="BRUX WTZR".split())
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    dl = Downloader()
    files, _ = pipeline.resolve_products(args.day, "G", True, "WUM", "MGX", "RAP", dl)
    prod = pipeline.load_products(files["sp3"], files["clk"], files["antex"], files["bias"], files["erp"], files["attitude"],
                                  files["satellite_antex"])
    first = copy.copy(prod.bias)
    first.osb = {k: [(None, None, *v[0][2:])] for k, v in prod.bias.osb.items()}
    tropo = pipeline.troposphere_model("vmf3", args.day, dl)
    cfg = PPPConfig(systems="G", mode="kinematic", bands={"G": ("1", "5")}, ambiguity_resolution=True)
    print(f"{args.day}, GPS L1/L5, one epoch per minute, east north up [mm]")
    for station in args.stations:
        obs = io.read_rinex_obs(dl.obs(station, args.day)).select(systems="G", interval=60)
        obs = restrict_signals(obs, {"G": ["C1C", "L1C", "C5Q", "L5Q"]})
        ref = pipeline.reference_position(station, args.day, dl)
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
        for name, bias in (("first value of the day", first), ("value of every epoch", prod.bias)):
            sol = ppp(obs, prod.ephemeris, prod.antex, bias, prod.erp, config=cfg, troposphere=tropo, attitude=prod.attitude)
            fixed = sol.extra["fixed"][sol.valid].astype(bool)
            line = []
            for xyz in (sol.info["float_xyz"][sol.valid], sol.xyz[sol.valid][fixed]):
                e = 1e3 * ecef_to_enu(xyz - ref, lat, lon)
                line.append(" ".join(f"{v:5.1f}" for v in np.sqrt(np.mean(e ** 2, axis=0))))
            print(f"{station}  {name:24s} float {line[0]}   fixed {100 * fixed.mean():5.1f} % of the epochs {line[1]}")


if __name__ == "__main__":
    main()
