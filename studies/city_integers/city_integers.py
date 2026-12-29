"""Few integer ambiguities on drives with a base station several kilometres away: what is assumed about the atmosphere.

    python city_integers.py troposphere                              what the models leave of the zenith delay between neighbours, 2 minutes
    python city_integers.py stations                                 baselines of 5 to 25 km, 30 to 60 minutes with four processes
    python city_integers.py drives --austin DIR --raw raw            the drives through Austin and Warsaw, 10 minutes
    python city_integers.py diagnosis --japan DIR --raw raw          the first drive through Nagoya, 10 minutes
    python city_integers.py properties --japan DIR --raw raw --ex PROGRAM --config FILE     the same drive with RTKLIB-EX, 15 minutes
    python city_integers.py validation --japan DIR --raw raw         the other drives through Nagoya and Tokyo, 1 hour

``--second``: the second round, with held integers and the motion model.

The folders of the drives are those of ../gnss_ins.  See the rules in README.md.
"""

import argparse
import multiprocessing as mp
import os
import pickle
import sys
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "high_rate"), str(HERE.parent / "gnss_ins"), str(HERE.parent / "single_frequency_baselines"), str(HERE.parent / "other_software")]

import high_rate as hr  # noqa: E402
import numpy as np  # noqa: E402
import ppc  # noqa: E402
import texcup  # noqa: E402
import validate as archive  # noqa: E402
from common import Reference  # noqa: E402
from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io.sinex import read_sinex  # noqa: E402
from pygnsslab.models import troposphere  # noqa: E402
from pygnsslab.positioning.motion import MotionConfig  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

TROPOSPHERE_DAYS = [f"{y}-{m}-20" for y in (2024, 2025) for m in ("01", "04", "07", "10")]
PAIRS = "KIR0-KIRU BADH-KLOP CEBR-MADR IGMI-PRAT BOLG-MEDI KOUG-KOUR".split()
DAYS = ("2024-04-09", "2025-11-27", "2024-05-11")          # the last one: a geomagnetic storm
ZWD = dict(zwd_sigma=None)
#: name -> options
VARIANTS = {
    "as before": {},
    "zenith delay": ZWD,
    "zenith delay, 2 ppm": dict(ZWD, iono_sigma_ppm=2.0),
    "zenith delay, 1 ppm": dict(ZWD, iono_sigma_ppm=1.0),
    "zenith delay, 0.5 ppm": dict(ZWD, iono_sigma_ppm=0.5),
    "zenith delay, learned up and down": dict(ZWD, iono_adaptive=True, iono_adaptive_range=(0.1, 3.0)),
    "zenith delay, learned": dict(ZWD, iono_adaptive=True),
    "zenith delay, measured x 1": dict(ZWD, iono_sigma_ppm="auto", iono_auto_factor=1.0),
    "zenith delay, measured x 1.5": dict(ZWD, iono_sigma_ppm="auto", iono_auto_factor=1.5),
    "zenith delay, measured x 2": dict(ZWD, iono_sigma_ppm="auto", iono_auto_factor=2.0),
    "zenith delay, measured x 1.5, learned": dict(ZWD, iono_sigma_ppm="auto", iono_auto_factor=1.5, iono_adaptive=True),
    "zenith delay, measured x 2, learned": dict(ZWD, iono_sigma_ppm="auto", iono_auto_factor=2.0, iono_adaptive=True),
}
#: second round: the integers go on in the filter, and the car does not jump
FIRST = "zenith delay, measured x 2, learned"
_A = VARIANTS[FIRST]
SECOND = {
    "atmosphere": _A,
    "held after 5 s": dict(_A, hold_time=5.0),
    "held after 10 s": dict(_A, hold_time=10.0),
    "held after 30 s": dict(_A, hold_time=30.0),
    "motion": dict(_A, smooth_motion=True),
    "motion, Doppler 0.05 m/s": dict(_A, smooth_motion=True, motion=MotionConfig(velocity_floor=0.05)),
    "motion, no Doppler": dict(_A, smooth_motion=True, motion=MotionConfig(use_velocity=False)),
    "motion, held after 10 s": dict(_A, smooth_motion=True, hold_time=10.0),
    "motion, held after 30 s": dict(_A, smooth_motion=True, hold_time=30.0),
    "motion, held after 30 s, no Doppler": dict(_A, smooth_motion=True, hold_time=30.0, motion=MotionConfig(use_velocity=False)),
}
CHOSEN = "motion, held after 30 s"
TAU = dict(error_correlation_time=hr.TAU)


# ---------------------------------------------------------------------------
# troposphere
# ---------------------------------------------------------------------------

def neighbours(day: str) -> list:
    """Distance [km], height difference [m], difference of the zenith delays minus the standard model and minus VMF3 [m]."""
    warnings.simplefilter("ignore")
    dl = Downloader()
    zenith, places, vmf3 = io.read_sinex_tro(dl.tropo(day)), read_sinex(dl.sinex(day)), pipeline.troposphere_model("vmf3", day, dl)
    xyz = {n: places.coordinates(n) for n in zenith.stations}
    names = [n for n in zenith.stations if xyz[n] is not None]
    p, near = np.array([xyz[n] for n in names]), []
    for i, a in enumerate(names):
        away = np.linalg.norm(p[i + 1:] - p[i], axis=1)
        near += [(a, names[j + i + 1], away[j]) for j in np.where((away > 100) & (away < 100e3))[0]]
    llh, rest = {n: [float(v) for v in ecef_to_geodetic(xyz[n])] for n in names}, {}
    up, hours = (np.array([np.pi / 2]), np.array([0.0])), (0, 6, 12, 18)
    for n in {n for a, b, _ in near for n in (a, b)}:
        for h in hours:
            t = np.datetime64(day, "ns") + np.timedelta64(h, "h")
            rest[n, h] = np.array([zenith.ztd(n, t) - float(np.ravel(troposphere.model_delay(m, t, *llh[n], *up).total)[0]) for m in (None, vmf3)])
    return [(d / 1e3, llh[a][2] - llh[b][2], *(rest[a, h] - rest[b, h])) for a, b, d in near for h in hours]


def troposphere_table(jobs: int) -> str:
    with mp.get_context("fork").Pool(jobs) as pool:
        r = np.array([row for day in pool.map(neighbours, TROPOSPHERE_DAYS, chunksize=1) for row in day])
    lines = [f"Difference of the zenith delays of neighbouring stations minus a model [mm], {len(r)} differences of the final troposphere of CODE", ""]
    for a, b in ((0.1, 1), (1, 5), (5, 15), (15, 30), (30, 60), (60, 100)):
        for low, high in ((0, 50), (50, 200), (200, 3000)):
            m = (r[:, 0] >= a) & (r[:, 0] < b) & (np.abs(r[:, 1]) >= low) & (np.abs(r[:, 1]) < high)
            if m.sum() < 8:
                continue
            cells = [f"{name} RMS {1e3 * np.sqrt(np.mean(v ** 2)):5.1f}  95 % {1e3 * np.percentile(np.abs(v), 95):5.1f}" for name, v in (("standard model", r[m, 2]), ("VMF3", r[m, 3]))]
            lines.append(f"{a:5.1f} to {b:3d} km, height difference {low:4d} to {high:4d} m, n {m.sum():4d}   {'   '.join(cells)}")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# baselines of stations
# ---------------------------------------------------------------------------

def stations(task) -> list:
    """Sessions of one hour every four hours, the rover treated as moving."""
    pair, day, variants = task
    warnings.simplefilter("ignore")
    a, b = pair.split("-")
    eph, atx, gpt, _ = archive.day_inputs(day)
    rover, base = archive.station(a, day), archive.station(b, day)
    xb, xr = (pipeline.reference_position(s, day, Downloader()) for s in (b, a))
    if xb is None:
        xb = base.header.approx_position
    if xr is None:
        xr = relative(rover, base, eph, xb, atx, RelativeConfig(systems="GE"), gpt).final_xyz
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(xr))
    out = []
    for h in range(1, 24, 4):
        start = np.datetime64(f"{day}T{h:02d}:00")
        r, s = (o.select(start=start, end=start + np.timedelta64(3570, "s")) for o in (rover, base))
        if min(r.n_epochs, s.n_epochs) < 100:
            continue
        for name, options in variants.items():
            sol = relative(r, s, eph, xb, atx, RelativeConfig(systems="GE", mode="kinematic", smoothing=False, **options), gpt)
            f = sol.extra["fixed"].astype(bool) & sol.valid
            e = ecef_to_enu(sol.xyz - xr, lat, lon)
            out.append((name, pair, day, sol.epochs.size, f.sum(), np.sum(f & (np.hypot(e[:, 0], e[:, 1]) > 0.05)),
                        np.sum(f & (np.linalg.norm(e, axis=1) > 0.10)), np.argmax(f) * 0.5 if f.any() else 60.0))
    return out


def stations_table(jobs: int, variants: dict) -> str:
    rows = []
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for k, r in enumerate(pool.imap_unordered(stations, [(p, d, variants) for d in DAYS for p in PAIRS], chunksize=1), 1):
            rows += r
            print(f"{k}/{len(DAYS) * len(PAIRS)} {r[0][1]} {r[0][2]}", flush=True)
    lines = ["Sessions of one hour, GPS+Galileo, every epoch as if the rover moved.  Fixed epochs [%], epochs with wrong integers",
             "(more than 5 cm horizontal error / more than 10 cm 3D), median time to the first fix [min]", ""]
    for title, pick in [(d, lambda x, d=d: x[2] == d) for d in DAYS] + [(p, lambda x, p=p: x[1] == p) for p in PAIRS] + [("all", lambda x: True)]:
        for name in variants:
            x = [r for r in rows if r[0] == name and pick(r)]
            if x:
                lines.append(f"{title:10s} {name:38s} sessions {len(x):3d}  fixed {100 * sum(r[4] for r in x) / sum(r[3] for r in x):5.1f} %  "
                             f"wrong {sum(r[5] for r in x):4d} / {sum(r[6] for r in x):4d}  first fix {np.median([r[7] for r in x]):4.1f} min")
        lines.append("")
    return "\n".join(lines).rstrip()


# ---------------------------------------------------------------------------
# drives
# ---------------------------------------------------------------------------

def solve(task) -> str:
    drive, folder, systems, step, smoothing, options, out = task
    if not out.exists():
        warnings.simplefilter("ignore")
        rover, base, nav, position, antex, gpt = hr.inputs(drive, folder)
        cfg = RelativeConfig(mode="kinematic", systems=systems, smoothing=smoothing, base_epochs="common" if step else "last", **TAU, **options)
        sol = relative(rover.select(interval=float(step)) if step else rover, base, nav, position, antex, cfg, gpt)
        with open(out, "wb") as file:
            pickle.dump((sol.epochs, sol.xyz, sol.valid, sol.extra["fixed"].astype(bool)), file)
    return out.stem


def compute(tasks, jobs: int) -> None:
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for k, name in enumerate(pool.imap_unordered(solve, tasks, chunksize=1), 1):
            print(f"{k}/{len(tasks)} {name}", flush=True)


def stored(raw: Path, drive: str, systems: str, step: int, smoothing: bool, name: str) -> Path:
    return raw / f"city_{drive}_{systems}_{step}_{'smoothed' if smoothing else 'forward'}_{name.replace(' ', '_').replace(',', '').replace('/', '-')}.pkl"


def drives_table(folder: Path, raw: Path, jobs: int, variants: dict) -> str:
    where = lambda d, n: stored(raw, d, "GRE", 1, False, n)  # noqa: E731
    compute([(d, folder, "GRE", 1, False, o, where(d, n)) for n, o in variants.items() for d in ("austin", "warsaw")], jobs)
    ref = texcup.reference(folder)
    tenth = ref.epochs.astype("datetime64[s]").astype(np.int64) % 10 == 0
    lines = ["GPS+GLONASS+Galileo, forward, errors shared by 5 s, every tenth second.  Austin (base station at most 3 km away): 3D error below 10 cm / 50 cm / 1 m", ""]
    for n in variants:
        t, _, valid, fixed = pickle.load(open(where("warsaw", n), "rb"))
        w = np.sum(fixed & valid & (t.astype("datetime64[s]").astype(np.int64) % 10 == 0)) / 300
        lines.append(f"{n:38s} Austin {hr.share(*hr.judge(ref, where('austin', n), tenth))}   Warsaw fixed {100 * w:4.1f} %")
    return "\n".join(lines)


def truth(folder: Path, drive: str) -> Reference:
    ref = ppc.at_antenna(ppc.reference(folder / drive[:-1] / f"run{drive[-1]}"), drive[:-1])
    keep = ppc.full(ref)
    return Reference(*(getattr(ref, k)[keep] for k in ("epochs", "xyz", "roll", "pitch", "heading", "velocity")))


def way(ref: Reference, size: np.ndarray) -> float:
    """Measure of the competition: share of the way with less than 50 cm error [%]."""
    speed = np.linalg.norm(ref.velocity, axis=1)
    return 100 * np.sum(speed[size <= 0.5]) / np.sum(speed)


def diagnosis_table(folder: Path, raw: Path, jobs: int, second: bool) -> str:
    rows = [(step, n) for step in (1, 0) for n in ("atmosphere", "held after 30 s", CHOSEN)] if second else [(1, n) for n in VARIANTS]
    where = lambda s, n: stored(raw, "nagoya1", "GRECJ", s, False, n)  # noqa: E731
    compute([("nagoya1", folder, "GRECJ", s, False, {**VARIANTS, **SECOND}[n], where(s, n)) for s, n in rows], jobs)
    ref, lines = truth(folder, "nagoya1"), ["Nagoya, first drive, five constellations, forward, errors shared by 5 s: 3D error below 10 cm / 50 cm / 1 m", ""]
    for s, n in rows:
        size, flag = hr.judge(ref, where(s, n))
        lines.append(f"{'one ' if s else 'five'} per second, {n:38s} {hr.share(size, flag)}   way {way(ref, size):4.1f} %")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# which property of RTKLIB-EX gives the integers?
# ---------------------------------------------------------------------------
_TWO, _LOOSE = {"pos1-frequency": "l1+l2"}, {"pos2-armode": "continuous"}
#: name -> interval (None: all epochs), changed options
PROPERTIES = {
    "settings of its authors": (None, {}), "one epoch per second": (1, {}), "L1, L2, L5": (None, {"pos1-frequency": "l1+l2+l5"}), "L1, L2": (None, _TWO),
    "integers not held": (None, _LOOSE), "not held, ratio 3": (None, {**_LOOSE, "pos2-arthresmin": "3", "pos2-arthresmax": "3"}),
    "L1, L2, not held": (None, {**_TWO, **_LOOSE}), "L1, L2, not held, one epoch per second": (1, {**_TWO, **_LOOSE}),
    "weak signals not left out": (None, {"pos1-snrmask_r": "off"}), "no motion model": (None, {"pos1-dynamics": "off"}),
    "new satellites fixed at once": (None, {"pos2-arfilter": "off"}), "atmosphere estimated": (None, {"pos1-ionoopt": "est-stec", "pos1-tropopt": "est-ztd"}),
    "BeiDou not fixed": (None, {"pos2-bdsarmode": "off"}), "no BeiDou": (None, {"pos1-navsys": "29"}), "elevation mask 10 deg": (None, {"pos1-elmask": "10"}),
}


def with_property(task) -> str:
    name, folder, raw, program, config = task
    import drives
    import rtklib

    interval, options = PROPERTIES[name]
    files, common = drives.prepare(("nagoya", 1), None, folder, raw)
    sol = rtklib.solve(files, {**common, **rtklib.configuration(config), **options}, interval=interval, program=program)
    ref = truth(folder, "nagoya1")
    e, flag = drives.errors(ref, sol.epochs, sol.xyz, sol.quality > 0, sol.quality == 1)
    size = np.linalg.norm(np.nan_to_num(e, nan=np.inf), axis=1)
    return f"{name:40s} {hr.share(size, flag)}   way {way(ref, size):4.1f} %"


def properties_table(folder: Path, raw: Path, jobs: int, program: str, config: Path) -> str:
    import drives

    drives.prepare(("nagoya", 1), None, folder, raw)
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        lines = pool.map(with_property, [(n, folder, raw, program, config) for n in PROPERTIES], chunksize=1)
    return "\n".join(["RTKLIB-EX on the first drive through Nagoya, one property changed at a time: 3D error below 10 cm / 50 cm / 1 m", "", *lines])


def validation_table(folder: Path, raw: Path, jobs: int, second: bool) -> str:
    names = ["as before", "zenith delay", FIRST]
    rows = [("GRECJ", 1, False, n) for n in names] + [("GRECJ", 1, True, n) for n in names] + [("GRECJ", 0, False, n) for n in names[::2]] + [("GRE", 1, False, n) for n in names[::2]]
    if second:
        rows = [("GRECJ", 1, False, n) for n in ("held after 30 s", CHOSEN)] + [("GRECJ", 1, True, CHOSEN), ("GRECJ", 0, False, CHOSEN), ("GRE", 1, False, CHOSEN)]
    drives = [f"{c}{r}" for c in ("tokyo", "nagoya") for r in (1, 2, 3)]
    compute([(d, folder, s, step, m, {**VARIANTS, **SECOND}[n], stored(raw, d, s, step, m, n)) for s, step, m, n in rows for d in drives], jobs)
    refs = {d: truth(folder, d) for d in drives}
    lines = ["3D error below 10 cm / 50 cm / 1 m; errors shared by 5 s.  way: share of the way below 50 cm, Tokyo 1 to 3 | Nagoya 1 (diagnosis) | Nagoya 2 and 3", ""]
    for s, step, m, n in rows:
        got = {d: hr.judge(refs[d], stored(raw, d, s, step, m, n)) for d in drives}
        lines.append(f"{s:5s} {'smoothed' if m else 'forward':8s} {'one ' if step else 'five'} per second, {n}")
        for title, group in (("Tokyo 1-3", drives[:3]), ("Nagoya 1", drives[3:4]), ("Nagoya 2-3", drives[4:])):
            size, flag = (np.concatenate([got[d][i] for d in group]) for i in (0, 1))
            lines.append(f"    {title:11s} {hr.share(size, flag)}   way {' '.join(f'{way(refs[d], got[d][0]):5.1f}' for d in group)}")
    return "\n".join(lines)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("troposphere", "stations", "drives", "diagnosis", "properties", "validation"))
    a.add_argument("--ex", default="rnx2rtkp-ex", help="properties: the program of RTKLIB-EX")
    a.add_argument("--config", type=Path, help="properties: its data/config/septentrio_urban.conf")
    a.add_argument("--second", action="store_true", help="second round: held integers and motion model")
    a.add_argument("--austin", type=Path)
    a.add_argument("--japan", type=Path)
    a.add_argument("--raw", type=Path, default=Path("raw"))
    a.add_argument("--jobs", type=int, default=4)
    args = a.parse_args()
    args.raw.mkdir(parents=True, exist_ok=True)
    if args.step == "troposphere":
        text = troposphere_table(args.jobs)
    elif args.step == "stations":
        text = stations_table(args.jobs, {n: SECOND[n] for n in ("atmosphere", "held after 30 s")} if args.second else VARIANTS)
    elif args.step == "drives":
        text = drives_table(args.austin, args.raw, args.jobs, SECOND if args.second else VARIANTS)
    elif args.step == "diagnosis":
        text = diagnosis_table(args.japan, args.raw, args.jobs, args.second)
    elif args.step == "properties":
        text = properties_table(args.japan, args.raw, args.jobs, args.ex, args.config)
    else:
        text = validation_table(args.japan, args.raw, args.jobs, args.second)
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / f"{args.step}{'-2' if args.second else ''}.txt").write_text(text + "\n")
    print(text)
