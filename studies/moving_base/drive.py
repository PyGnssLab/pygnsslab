"""Two antennas on a vehicle that drives and turns: simulated motion, real observations.

No public data set with the raw observations of two antennas on one moving platform was found.
So real observations of two permanent stations are moved: to every code, phase and Doppler
observation the change is added that a drive of the antenna would have caused.  Noise, reflections, clocks,
cycle slips and satellites are those of the real receivers, the motion is known exactly.

The vehicle drives straight on for 40 s and then on a circle of 60 m radius for 40 s, and so on, at 15 m/s; it
pitches by 3 degrees.  Optionally one receiver measures some milliseconds later than the other.

    python drive.py --jobs 4 > results/drive.txt
"""

import argparse
import copy
import multiprocessing as mp
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from pygnsslab.constants import C  # noqa: E402
from pygnsslab.coords import ecef_to_geodetic, enu_rotation  # noqa: E402
from pygnsslab.gnss import frequency  # noqa: E402
from pygnsslab.models.satellite import sagnac_rotate  # noqa: E402
from pygnsslab.positioning.spp import SPPConfig, spp  # noqa: E402

SPEED, RADIUS, TURN = 15.0, 60.0, 40.0          # m/s, m, s


def way(t):
    """East and north [m] and direction of travel [rad] at the times ``t`` [s]."""
    fine = np.arange(-1.0, float(np.max(t)) + 1.0, 0.02)
    section = np.floor(fine / TURN).astype(int)
    rate = np.where(section % 2 == 0, 0.0, np.where(section % 4 == 1, SPEED / RADIUS, -SPEED / RADIUS))
    course = np.cumsum(rate) * 0.02
    east, north = np.cumsum(SPEED * np.sin(course)) * 0.02, np.cumsum(SPEED * np.cos(course)) * 0.02
    return tuple(np.interp(t, fine, v) for v in (east, north, course))


def antenna(t, distance, across=False):
    """Vector from the first to the second antenna (east, north, up) [m], its heading and pitch [rad]."""
    heading = way(t)[2] + (np.pi / 2.0 if across else 0.0)
    pitch = np.radians(3.0) * np.sin(np.asarray(t) / 7.0)
    return distance * np.stack([np.cos(pitch) * np.sin(heading), np.cos(pitch) * np.cos(heading), np.sin(pitch)], axis=1), heading, pitch


def _distance(ephemeris, sats, epoch, x, received):
    """Distance minus satellite clock [m] for a signal received ``received`` seconds after ``epoch``, and unit vectors."""
    tau = np.full(len(sats), 0.075)
    for _ in range(3):
        pos, clock = ephemeris.state(sats, epoch, received - tau)
        d = sagnac_rotate(pos, tau) - x
        rho = np.linalg.norm(d, axis=1)
        tau = np.where(np.isfinite(rho), rho / C, 0.075)
    return rho - C * clock, d / rho[:, None]


def move(obs, ephemeris, position, path, late=0.0):
    """Observations of a receiver at rest at ``position``, as if it had moved on ``path``.

    ``path``: function of the time since the first epoch [s] -> positions (n, 3).  ``late``: the
    receiver measures so many seconds later than it did, with the same time tags.
    Returns the observations and the true times of measurement [s].
    """
    out = copy.copy(obs)
    clock = spp(obs, ephemeris, config=SPPConfig(systems="G")).clock["G"] / C
    clock = np.where(np.isfinite(clock), clock, np.nanmedian(clock))
    t = (obs.epochs - obs.epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9 - clock + late
    x, v = path(t), (path(t + 0.05) - path(t - 0.05)) / 0.1
    out.systems = {}
    for letter, y in obs.systems.items():
        new = copy.copy(y)
        new.values = y.values.copy()
        order = np.argsort(y.epoch_idx, kind="stable")
        first = np.searchsorted(y.epoch_idx[order], np.arange(obs.n_epochs + 1))
        freq = [frequency(letter, c[1]) for c in y.codes]
        for k in range(obs.n_epochs):
            rows = order[first[k]:first[k + 1]]
            if rows.size == 0:
                continue
            sats = [str(y.sats[i]) for i in y.sat_idx[rows]]
            old, _ = _distance(ephemeris, sats, obs.epochs[k], position, -clock[k])
            now, e = _distance(ephemeris, sats, obs.epochs[k], x[k], late - clock[k])
            change = now - old - C * late
            for j, code in enumerate(y.codes):
                shift = {"C": change, "L": change * freq[j] / C, "D": (e @ v[k]) * freq[j] / C}.get(code[0], 0.0)
                new.values[rows, j] += np.where(y.values[rows, j] == 0.0, 0.0, shift)       # zero: not observed
        out.systems[letter] = new
    return out, t


def vehicle(rover, base, ephemeris, x_rover, x_base, distance, across=False, late=0.0):
    """Both antennas on the vehicle; returns the moved observations of rover and base, and the true
    heading and pitch [deg] at the moments the rover measured."""
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(x_base))
    r = enu_rotation(lat, lon)

    def first(t):
        east, north, _ = way(t)
        return x_base + np.stack([east, north, np.zeros_like(east)], axis=1) @ r

    moved_base, _ = move(base, ephemeris, x_base, first)
    moved_rover, t = move(rover, ephemeris, x_rover, lambda t: first(t) + antenna(t, distance, across)[0] @ r, late)
    _, heading, pitch = antenna(t, distance, across)
    return moved_rover, moved_base, np.degrees(heading) % 360.0, np.degrees(pitch)


CASES = [
    # distance, across, late [s], frequencies, distance known
    (1.0, False, 0.0, 2, False), (1.0, False, 0.0, 1, False), (2.0, False, 0.0, 2, False), (0.5, False, 0.0, 2, False), (0.5, False, 0.0, 2, True),
    (1.0, True, 0.0, 2, False), (1.0, True, 0.004, 2, False), (1.0, False, 0.004, 2, False), (1.0, True, 0.004, 1, True), (1.0, True, 0.02, 2, False),
]


def one(task):
    from pygnsslab.positioning.relative import RelativeConfig, relative
    from stations import day_inputs, station

    from pygnsslab import pipeline
    from pygnsslab.download import Downloader

    warnings.simplefilter("ignore")
    pair, day, hour, (distance, across, late, frequencies, known) = task
    a, b = pair.split("-")
    ephemeris, antex, gpt = day_inputs(day)
    window = dict(start=np.datetime64(f"{day}T{hour:02d}:00:00"), end=np.datetime64(f"{day}T{hour:02d}:59:59"))
    x_base = pipeline.reference_position(b, day, Downloader())
    x_rover = relative(station(a, day), station(b, day), ephemeris, x_base, antex, RelativeConfig(systems="GE", interval=300.0), gpt).final_xyz
    rover, base, heading, pitch = vehicle(station(a, day).select(**window), station(b, day).select(**window), ephemeris, x_rover, x_base,
                                          distance, across, late)
    sol = relative(rover, base, ephemeris, None, antex, RelativeConfig(systems="GE", mode="kinematic", moving_base=True, frequencies=frequencies,
                                                                      baseline_length=distance if known else None), gpt)
    x = sol.extra
    fixed = x["fixed"].astype(bool)
    dh = ((x["heading"] - heading + 180.0) % 360.0 - 180.0)[fixed]
    dp = (x["pitch"] - pitch)[fixed]
    # without the correction for the time between the measurements
    raw = direction_without(sol, x_base)
    dh0 = ((raw - heading + 180.0) % 360.0 - 180.0)[fixed]
    return task, 100.0 * fixed.mean(), *(np.sqrt(np.mean(v ** 2)) for v in (dh, dp, dh0)), np.abs(dh).max(), np.median(np.abs(x["baseline_length"][fixed] - distance))


def direction_without(sol, x_base):
    """Heading [deg] with the way of the vehicle between the two measurements left in."""
    t = (sol.epochs - sol.epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
    (e1, n1, _), (e0, n0, _) = way(t + 0.05), way(t - 0.05)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(x_base))
    enu = np.array([enu_rotation(lat, lon) @ v for v in sol.extra["baseline"]])
    offset = sol.extra["time_offset"]
    return np.degrees(np.arctan2(enu[:, 0] + (e1 - e0) / 0.1 * offset, enu[:, 1] + (n1 - n0) / 0.1 * offset)) % 360.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", nargs="+", default=["SPT0-SPT7", "GOP6-GOPE", "KIR0-KIR8"])
    ap.add_argument("--day", default="2026-06-15")
    ap.add_argument("--hours", nargs="+", type=int, default=[3, 15])
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    with mp.Pool(args.jobs) as pool:
        results = pool.map(one, [(p, args.day, h, c) for p in args.pairs for h in args.hours for c in CASES], chunksize=len(CASES))
    print(f"{args.day}, {len(args.pairs) * len(args.hours)} drives of one hour, one epoch every 30 s: {', '.join(args.pairs)}")
    print("antennas             one receiver  freq.  distance | fixed  heading RMS / largest  pitch RMS   length  | heading RMS without the time correction")
    for case in CASES:
        distance, across, late, frequencies, known = case
        v = np.array([r[1:] for r in results if r[0][3] == case])
        m = [v[:, 0].mean(), *np.sqrt(np.mean(v[:, 1:4] ** 2, axis=0)), v[:, 4].max(), np.median(v[:, 5])]
        print(f"{distance:3.1f} m {'across ' if across else 'lengthwise'}  {1e3 * late:5.1f} ms later    {frequencies}    {'known  ' if known else 'unknown'}"
              f"  | {m[0]:5.1f} %  {m[1]:6.3f} / {m[4]:5.2f} deg     {m[2]:6.3f} deg  {1e3 * m[5]:4.1f} mm | {m[3]:6.3f} deg")


if __name__ == "__main__":
    main()
