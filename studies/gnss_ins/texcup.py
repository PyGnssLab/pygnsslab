"""TEX-CUP (Austin, 2019-05-09): one drive with three inertial sensors.  Development data.

    python texcup.py fetch DIR             download the files (about 250 MB; the 850 MB of the base station are thinned to 1 Hz on the way)
    python texcup.py run DIR [--jobs 4]    all variants; writes results/texcup.txt
"""

import argparse
import math
import multiprocessing as mp
import pickle
import urllib.request
from copy import copy, deepcopy
from dataclasses import replace
from pathlib import Path

import numpy as np

from common import HEADER, Reference, attitude_line, interruptions, line, offsets, usable
from pygnsslab import gtime, io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.inertial import InertialMotion, InsConfig, gnss_ins
from pygnsslab.positioning.ambiguity import ARConfig
from pygnsslab.positioning.glonass import channel_table
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.relative import RelativeConfig, relative

SOURCE = "https://rnl-data.ae.utexas.edu/texcup/"
CODE = "https://www.aiub.unibe.ch/download/CODE_MGEX/CODE/2019/"
DATE = "2019-05-09"
#: position of the base antenna: static PPP with GPS (1.8 h, CODE final products), IGS14
BASE = np.array([-742080.4484, -5462030.9307, 3198338.9844])
INCH = 0.0254
# The receiver is connected to the antenna ALT1, 42 inches to the left of PRIMARY.  The description of the data does not say so; it follows
# from the swinging of the antenna in curves (the lever arm estimated from the data agrees with the drawing to 1 cm).
SENSORS = {
    "LORD": dict(file="lord_imu.log", axes="y -x z", noise="industrial", lever_arm=np.array([-4.9213, 18.1496 - 42.0, -4.6850]) * INCH),
    "Bosch": dict(file="bosch_imu.log", axes="y x -z", noise="consumer", lever_arm=np.array([-6.2992, 16.1811 - 42.0, -4.8425]) * INCH),
}
#: rear axle seen from the LORD sensor, from the motion of the reference trajectory in curves
AXLE = (-1.15, -0.07, 1.5)


def thin(source, target) -> None:
    """RINEX 2 observations: keep the epochs at full seconds."""
    types = 0
    for text in source:
        target.write(text)
        if "# / TYPES OF OBSERV" in text and text[:6].strip():
            types = int(text[:6])
        if "END OF HEADER" in text:
            break
    rows = math.ceil(types / 5)
    for text in source:
        flag, sats = int(text[26:29]), int(text[29:32])
        body = [next(source) for _ in range(math.ceil(sats / 12) - 1 + sats * rows if flag < 2 or flag == 6 else sats)]
        if flag > 1 or abs(float(text[15:26]) % 1.0) < 1e-4:
            target.write(text)
            target.writelines(body)


def fetch(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    rover, base = "2019May09-rover/", "2019May09-reference/"
    files = {"rover.19O": rover + "asterx4/SEPT1290.19O", "lord_imu.log": rover + "lord/lord_imu.log", "bosch_imu.log": rover + "bosch/bosch_imu.log",
             "ground_truth.log": rover + "atlans/ground_truth.log"}
    for name, path in files.items():
        if not (folder / name).exists():
            print(name, flush=True)
            urllib.request.urlretrieve(SOURCE + path, folder / name)
    for name in ("COM20523.EPH.Z", "COM20524.EPH.Z", "COM20525.EPH.Z", "COM20524.CLK.Z", "COM20524.BIA.Z", "COM20524.ERP.Z"):
        if not (folder / name).exists():
            urllib.request.urlretrieve(CODE + name, folder / name)
    if not (folder / "base.19O").exists():
        print("base station", flush=True)
        with urllib.request.urlopen(SOURCE + base + "asterx4/SEPT1290.19O") as remote, open(folder / "part", "w") as out:
            thin((b.decode("ascii") for b in remote), out)
        (folder / "part").rename(folder / "base.19O")


def reference(folder: Path) -> Reference:
    rows = [r.split() for r in open(folder / "ground_truth.log", encoding="latin1") if r[:2] == "20"]
    utc = np.array([r[0].replace("/", "-") + "T" + r[1] for r in rows]).astype("datetime64[ns]")
    v = np.array([[float(x) for x in r[-20:]] for r in rows])
    # the pitch of the file is positive when the nose goes down
    ref = Reference.from_geodetic(gtime.utc_to_gpst(utc), v[:, 0], v[:, 1], v[:, 2], v[:, 9], -v[:, 10], v[:, 8],
                                  velocity=np.column_stack([v[:, 14], v[:, 15], -v[:, 16]]), sigma=np.linalg.norm(v[:, 4:7], axis=1))
    # the file gives the position of the antenna, not that of the inertial sensor; the constant shift comes from other coordinates of the base station
    return ref.moved(ned=(-0.208, -0.142, 1.049))


_DATA: dict = {}


def load(folder: Path) -> dict:
    if not _DATA:
        nav, messages = pipeline._broadcast(Downloader().nav(DATE))
        rover = io.read_rinex_obs(folder / "rover.19O")
        rover.header.glonass_slots = channel_table(rover.header, messages)
        products = pipeline.load_products(
            [folder / f"COM2052{d}.EPH.Z" for d in (3, 4, 5)], folder / "COM20524.CLK.Z", Downloader().antex(DATE), folder / "COM20524.BIA.Z",
            folder / "COM20524.ERP.Z", satellite_antex=Downloader().antex(DATE, archived=True))    # the calibrations of the products
        _DATA.update(nav=nav, rover=rover, base=io.read_rinex_obs(folder / "base.19O"), products=products, reference=reference(folder))
    return _DATA


STARTS = [np.datetime64("2019-05-09T18:12:00") + np.timedelta64(120 * k, "s") for k in range(36)]


def cut(obs, first, seconds: int):
    """Take all observations away for ``seconds`` seconds every two minutes."""
    gone = np.zeros(obs.n_epochs, dtype=bool)
    for s in STARTS:
        gone |= (obs.epochs >= s) & (obs.epochs < s + np.timedelta64(seconds, "s"))
    out = copy(obs)
    out.systems = {k: replace(o, **{f: getattr(o, f)[~gone[o.epoch_idx]] for f in ("epoch_idx", "sat_idx", "values", "lli", "ssi")})
                   for k, o in obs.systems.items()}
    first = deepcopy(first)
    _, i, j = np.intersect1d(first.epochs, obs.epochs, return_indices=True)
    lost = i[gone[j]]
    first.xyz[lost], first.cov[lost], first.extra["velocity"][lost] = np.nan, np.nan, np.nan
    return out, first


def engine(d, method: str, smoothing: bool, rover=None, motion=None):
    rover = rover if rover is not None else d["rover"]
    if method == "RTK":
        return relative(rover, d["base"], d["nav"], BASE, None, RelativeConfig(mode="kinematic", systems="GRE", smoothing=smoothing), motion=motion)
    p = d["products"]
    return ppp(rover, p.ephemeris, p.antex, p.bias, p.erp, motion=motion,
               config=PPPConfig(mode="kinematic", systems="GRE", smoothing=smoothing, ambiguity_resolution=True, ar=ARConfig.fast()))


def compute(task):
    folder, name, method, sensor, coupling, smoothing, options, gap = task
    d = load(folder)
    if sensor is None:
        sol = engine(d, method, smoothing)
        if not smoothing:
            pipeline._add_velocity(d["rover"], d["nav"] if method == "RTK" else d["products"].ephemeris, sol, sol.info["systems"])
        return name, sol
    s = SENSORS[sensor]
    imu = io.read_imu(folder / s["file"], axes=s["axes"], name=sensor)
    first = pickle.load(open(folder / f"first_{method}.pkl", "rb"))
    rover = d["rover"]
    if gap:
        rover, first = cut(rover, first, gap)
    cfg = InsConfig(noise=s["noise"], lever_arm=s["lever_arm"], smoothing=smoothing, **options)
    sol = gnss_ins(imu, first, cfg) if coupling == "loose" else engine(d, method, smoothing, rover, InertialMotion(imu, first, cfg))
    return name, sol


def run(folder: Path, jobs: int) -> None:
    ref = load(folder)["reference"]
    car = dict(vehicle=True, rear_axle=AXLE)
    alone = [(folder, f"{m} alone{', smoothed' if s else ''}", m, None, None, s, {}, 0) for m in ("RTK", "PPP") for s in (False, True)]
    tasks = [(folder, f"{m} + {i}, {c}{', smoothed' if s else ''}", m, i, c, s, {}, 0)
             for m in ("RTK", "PPP") for i in SENSORS for c in ("loose", "tight") for s in (False, True)]
    gaps = [(folder, f"{i}, {c}{', smoothed' if s else ''}{', car' if o else ''}", "RTK", i, c, s, o, 60)
            for i in SENSORS for c in ("loose", "tight") for s in (False, True) for o in ({}, car)]
    text = ["TEX-CUP, 2019-05-09, 18:02 to 19:25, one epoch per second", ""]
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=2) as pool:
        done = dict(pool.imap(compute, alone, chunksize=1))
        for m in ("RTK", "PPP"):
            pickle.dump(done[f"{m} alone"], open(folder / f"first_{m}.pkl", "wb"))
        frame, point = offsets(ref, done["RTK alone"])
        text += [f"constant difference of the fixed RTK epochs to the reference: north, east, down {np.round(frame, 3)}, "
                 f"forward, right, down {np.round(point, 3)} m", "", HEADER]
        results = {**done, **dict(pool.imap(compute, tasks, chunksize=1))}
        text += [line(n, ref, s.epochs, s.xyz, s.extra.get("fixed")) for n, s in results.items()]
        good = Reference(*(getattr(ref, k)[ref.sigma < 0.03] for k in ("epochs", "xyz", "roll", "pitch", "heading", "velocity", "sigma")))
        text += ["", f"only the {good.epochs.size} epochs at which the reference is better than 3 cm (3D standard deviation)", HEADER]
        text += [line(n, good, s.epochs, s.xyz, s.extra.get("fixed")) for n, s in results.items() if "smoothed" in n]
        text += [""] + [attitude_line(n, ref, s) for n, s in results.items() if "heading" in s.extra]
        text += ["", "Every two minutes 60 seconds without any satellite.  Horizontal error [m] after 10, 20, 30, 60 s, largest one, and 3D error at the first "
                 "epoch with satellites"]
        # the same interruptions for all: the reference is good, and RTK without IMU agrees with it before and afterwards
        smooth = done["RTK alone, smoothed"]
        starts = [s for s in STARTS if usable(ref, smooth.epochs, smooth.xyz, s, 60)]
        medians = {}
        for n, s in pool.imap(compute, gaps, chunksize=1):
            errors, summary = interruptions(ref, s.epochs, s.xyz, starts, 60)
            medians[n] = np.median(errors, axis=0)
            text += [f"{n:34s} {summary}"]
    with open(Path(__file__).parent / "results" / "texcup_interruptions.csv", "w") as file:
        file.write("second," + ",".join(n.replace(", ", " ") for n in medians) + "\n")
        for k in range(62):
            file.write(f"{k}," + ",".join(f"{m[k]:.3f}" for m in medians.values()) + "\n")
    out = Path(__file__).parent / "results" / "texcup.txt"
    out.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("fetch", "run"))
    a.add_argument("folder", type=Path)
    a.add_argument("--jobs", type=int, default=4)
    args = a.parse_args()
    fetch(args.folder) if args.step == "fetch" else run(args.folder, args.jobs)
