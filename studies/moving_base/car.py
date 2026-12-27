"""A car as moving base, a station at rest as rover: real motion.

Data: Zenodo, doi:10.5281/zenodo.19347614 (CC BY 4.0), a drive of 50 minutes through a city, one epoch per second, and the EPN
station JOZE.  The vector from the car to the station computed with ``moving_base=True`` (nothing known of the car's
position) is compared with the ordinary baseline of the same data, in which the station is held at
its known place.  Both must agree with the opposite sign, apart from the way of the car between the two measurements.

    python car.py > results/car.txt
"""

import argparse
import warnings

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.relative import RelativeConfig, relative
from pygnsslab.positioning.velocity import doppler_velocity

RECORD, DAY = 19347614, "2025-11-27"
CAR, STATION = "WUT000XXX_R_20253310800_50M_01S_MO.rnx", "JOZE00XXX_R_20253310800_50M_01S_MO.rnx"


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    warnings.simplefilter("ignore")
    dl = Downloader()
    files = dl.zenodo(RECORD, [CAR, STATION])
    car, station = (io.read_rinex_obs(files[n]) for n in (CAR, STATION))
    ephemeris = BroadcastEphemeris(io.read_rinex_nav(dl.nav(DAY)))
    antex = io.read_antex(dl.antex(DAY))
    x_station = pipeline.reference_position("JOZE", DAY, dl)
    ordinary = relative(car, station, ephemeris, x_station, antex, RelativeConfig(systems="GE", mode="kinematic"))
    moving = relative(station, car, ephemeris, None, antex, RelativeConfig(systems="GE", mode="kinematic", moving_base=True))
    velocity = doppler_velocity(car, ephemeris, ordinary).extra["velocity"]
    offset = moving.extra["time_offset"]
    vector = x_station - ordinary.xyz
    both = ordinary.extra["fixed"].astype(bool) & moving.extra["fixed"].astype(bool)
    print(f"epochs {both.size}, fixed: ordinary {int(ordinary.extra['fixed'].sum())}, moving base {int(moving.extra['fixed'].sum())}, both {int(both.sum())}")
    print(f"distance {np.nanmin(moving.extra['baseline_length']):.0f} to {np.nanmax(moving.extra['baseline_length']):.0f} m, "
          f"speed up to {np.nanmax(ordinary.extra['speed']):.1f} m/s, station measures {1e3 * np.nanmedian(offset):.2f} ms after the car")
    for text, want in (("way between the measurements taken into account", vector - velocity * offset[:, None]), ("not taken into account", vector)):
        d = 1e3 * np.linalg.norm(moving.extra["baseline"] - want, axis=1)[both]
        print(f"{text:48s}: difference of the vectors median {np.nanmedian(d):.2f}, 95 % {np.nanpercentile(d, 95):.2f}, largest {np.nanmax(d):.1f} mm")


if __name__ == "__main__":
    main()
