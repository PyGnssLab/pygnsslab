"""PPC-Dataset (Tokyo and Nagoya, 2024): six drives.  Validation data, processed with the default settings.

    python ppc.py check DIR                axes, point of the reference and lever arm, before anything with the IMU is computed
    python ppc.py run DIR [--jobs 4]       all variants of all drives; writes results/ppc.txt
    python ppc.py table DIR                writes results/ppc.txt again from the solutions computed before

DIR contains the folders ``tokyo`` and ``nagoya`` (https://github.com/taroz/PPC-Dataset, MIT licence, T. Suzuki).
"""

import argparse
import multiprocessing as mp
import pickle
from pathlib import Path

import numpy as np

from common import HEADER, Reference, attitude_line, axes, between, lever_arm, line, offsets, pooled_line
from pygnsslab import gtime, io, pipeline
from pygnsslab.inertial import InsConfig

RUNS = [(city, run) for city in ("tokyo", "nagoya") for run in (1, 2, 3)]
#: axes of the IMU that point forward, right, down.  The description says "x y z"; the data say otherwise (``check``).
AXES = "x -y -z"


def reference(folder: Path) -> Reference:
    q = np.loadtxt(folder / "reference.csv", delimiter=",", skiprows=1)
    week = (q[:, 1].astype(np.int64) * 604800 * 1000 + np.round(q[:, 0] * 1000).astype(np.int64)).astype("timedelta64[ms]")
    return Reference(np.datetime64("1980-01-06T00:00:00", "ns") + week, q[:, 5:8], q[:, 8], q[:, 9], q[:, 10],
                     velocity=np.column_stack([q[:, 12], q[:, 11], -q[:, 13]]))


def differences(ref: Reference) -> np.ndarray:
    """Velocities (Earth-fixed) from the positions of the reference."""
    v = np.zeros_like(ref.xyz)
    v[1:-1] = (ref.xyz[2:] - ref.xyz[:-2]) / ((ref.epochs[2:] - ref.epochs[:-2]).astype(np.int64)[:, None] / 1e9)
    return v


def at_antenna(ref: Reference, city: str) -> Reference:
    """The positions of the reference belong to the antenna, but in Nagoya the velocities belong to a point 1.25 m behind and 0.45 m to the
    left of it: they are replaced by the differences of the positions."""
    if city == "nagoya":
        ref = Reference(ref.epochs, ref.xyz, ref.roll, ref.pitch, ref.heading, np.einsum("nij,nj->ni", ref.to_ned, differences(ref)))
    return ref.moved(ned=SHIFT[city], body=BODY[city])


def imu(folder: Path):
    return io.read_imu(folder / "imu.csv", axes=AXES)


def rover(folder: Path):
    """One epoch per second: the base station does not measure more often."""
    return io.read_rinex_obs(folder / "rover.obs").select(interval=1.0)


def alone(folder: Path, smoothing: bool = False, systems: str = "GRE", **options):
    """RTK without the IMU, with the default settings."""
    from pygnsslab.download import Downloader
    from pygnsslab.positioning.relative import RelativeConfig

    antennas = Downloader().antex("2024-07-23")
    sol = pipeline.relative_files(rover(folder), folder / "base.obs", nav=folder / "base.nav", antex=antennas,
                                  config=RelativeConfig(mode="kinematic", systems=systems, smoothing=smoothing, **options), velocity=True)
    return sol


def check_one(task):
    folder, city, run = task
    ref, raw = reference(folder), io.read_imu(folder / "imu.csv")
    force, rate = axes(ref, raw)
    sol = alone(folder)
    pickle.dump(sol, open(folder / "first.pkl", "wb"))
    frame, point = offsets(ref, sol)
    data = imu(folder)
    arm, sigma = lever_arm(ref, data)
    position, s1 = between(ref, data, ref.epochs, differences(ref))
    seen = np.where((sol.n_sat >= 7)[:, None], sol.extra["velocity"], np.nan)
    antenna, s2 = between(ref, data, sol.epochs, seen)
    d = np.linalg.norm(ref.xyz - io.read_rinex_obs(folder / "base.obs").select(end=ref.epochs[0]).header.approx_position, axis=1)
    near, far = d.min(), d.max()
    show = lambda x: " ".join(f"{v:7.3f}" for v in np.ravel(x))  # noqa: E731
    return "\n".join([
        f"{city} run {run}: {ref.epochs[0]} to {ref.epochs[-1]}", f"  force from the reference = {show(force)} times that of the IMU",
        f"  rate  from the reference = {show(rate)} times that of the IMU",
        f"  fixed RTK epochs minus reference: north, east, down {show(frame)} m; forward, right, down {show(point)} m",
        f"  point of the velocities of the reference seen from the IMU: forward, right, down {show(arm)} m, standard deviation {show(sigma)}",
        f"  point of its positions minus point of its velocities:       forward, right, down {show(position)} m, standard deviation {show(s1)}",
        f"  antenna (Doppler) minus point of its velocities:            forward, right, down {show(antenna)} m, standard deviation {show(s2)}",
        f"  distance to the base station: {near / 1e3:.1f} to {far / 1e3:.1f} km"])


def check(folder: Path, jobs: int) -> None:
    tasks = [(folder / c / f"run{r}", c, r) for c, r in RUNS]
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        text = "\n".join(pool.imap(check_one, tasks, chunksize=1)) + "\n"
    (Path(__file__).parent / "results" / "ppc_check.txt").write_text(text)
    print(text)


#: antenna seen from the IMU: forward, right, down [m] (``check``)
#: Tokyo: as described in the README of the data set, the motion agrees.  Nagoya: the motion (Doppler velocities of the antenna, and
#: the reference) contradicts the description (0.593, -0.670); horizontal components from the motion, the vertical one as described.
LEVER = {"tokyo": (0.31, 0.0, -0.55), "nagoya": (1.46, 0.31, -1.216)}
#: fixed epochs of RTK without IMU minus reference: north, east, down [m], the same in the three drives of Tokyo (``check``).  In Nagoya
#: pygnsslab has too few fixed epochs; the values are the medians of the three drives from RTKLIB-EX with the settings of its authors, which
#: fixes 81 to 93 % of the epochs there (../other_software, 2026-12-29; before, no offset was removed).  A part of it moves with the car.
SHIFT = {"tokyo": (0.002, 0.002, 0.063), "nagoya": (0.046, 0.033, 0.062)}
#: the same, forward, right, down [m]
BODY = {"tokyo": (0.0, 0.0, 0.0), "nagoya": (0.028, -0.042, 0.0)}
METHODS = [("RTK", c, s) for c in ("", "loose", "tight") for s in (False, True)] + [("PPP", c, True) for c in ("", "tight")]
#: not the default, tried after the results were known: a tighter ionosphere, as the guide recommends for baselines of 5 to 15 km, and all
#: constellations
LATER = [("RTK, 1 ppm", c, True) for c in ("", "tight")] + [
    ("RTK, GRECJ", c, s) for c, s in (("", True), ("tight", False), ("tight", True))] + [("RTK, GRECJ, 1 ppm", "tight", s) for s in (False, True)]


def products(folder: Path) -> dict:
    """What the command ``pygnsslab ins`` uses without a base station."""
    from pygnsslab.download import Downloader

    dl = Downloader()
    date = str(reference(folder).epochs[0])[:10]
    files, _ = pipeline.resolve_products(date, "GRE", True, downloader=dl)
    return {k: files.get(k) for k in ("sp3", "clk", "antex", "bias", "erp", "attitude", "satellite_antex")}


def frame(folder: Path) -> np.ndarray:
    """Coordinates of the base station from static PPP minus those of the description, which belong to a Japanese reference frame.
    The reference trajectory is given relative to this station, so PPP differs from it by this vector."""
    from pygnsslab.positioning.ppp import PPPConfig

    base = io.read_rinex_obs(folder / "base.obs")
    sol = pipeline.ppp_files(base, config=PPPConfig(mode="static", systems="GRE", ambiguity_resolution=True), **products(folder))
    return sol.final_xyz - np.asarray(base.header.approx_position), sol.final_cov


def compute(task):
    from pygnsslab.download import Downloader
    from pygnsslab.positioning.ambiguity import ARConfig
    from pygnsslab.positioning.ppp import PPPConfig
    from pygnsslab.positioning.relative import RelativeConfig

    folder, city, method, coupling, smoothing = task
    if method == "frame":
        return task, frame(folder)
    ins = InsConfig(noise="industrial", lever_arm=LEVER[city], smoothing=smoothing)
    if method.startswith("RTK"):
        options = dict(iono_sigma_ppm=1.0) if "1 ppm" in method else {}
        options["systems"] = "GRECJ" if "GRECJ" in method else "GRE"
        if not coupling:
            return task, alone(folder, smoothing, **options)
        return task, pipeline.ins_files(rover(folder), imu(folder), folder / "base.obs", nav=folder / "base.nav",
                                        antex=Downloader().antex("2024-07-23"), ins=ins, coupling=coupling,
                                        config=RelativeConfig(**options))
    files = products(folder)
    if coupling:
        return task, pipeline.ins_files(rover(folder), imu(folder), nav=folder / "base.nav", ins=ins, coupling=coupling, **files)
    data = rover(folder)
    cfg = PPPConfig(mode="kinematic", systems="GRE", smoothing=smoothing, ambiguity_resolution=True, ar=ARConfig.fast())
    return task, pipeline.ppp_files(data, config=cfg, **files)


def run(folder: Path, jobs: int) -> None:
    tasks = [(folder / c / f"run{r}", c, "frame", "", False) for c, r in RUNS]
    tasks += [(folder / c / f"run{r}", c, *m) for m in METHODS + LATER for c, r in RUNS]
    # what was computed before is not computed again: remove DIR/results.pkl after a change of the software
    store = folder / "results.pkl"
    results = pickle.load(open(store, "rb")) if store.exists() else {}
    tasks = [t for t in tasks if (t[1], t[0].name, *t[2:]) not in results]
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for (path, city, *what), sol in pool.imap_unordered(compute, tasks, chunksize=1):
            results[(city, path.name, *what)] = sol
            print(city, path.name, *what, flush=True)
    pickle.dump(results, open(store, "wb"))
    evaluate(folder, results)


def evaluate(folder: Path, results: dict) -> None:
    text = ["PPC-Dataset, 2024, one epoch per second, default settings.  Shares of all epochs of the reference; 3D errors", ""]
    pooled, way = {}, {}
    for city, run_ in RUNS:
        ref = at_antenna(reference(folder / city / f"run{run_}"), city)
        whole = Reference(*(getattr(ref, k)[full(ref)] for k in ("epochs", "xyz", "roll", "pitch", "heading", "velocity")))
        shift, _ = results[(city, f"run{run_}", "frame", "", False)]
        text += [f"{city} run {run_}: {whole.epochs.size} s, {np.linalg.norm(np.diff(ref.xyz, axis=0), axis=1).sum() / 1e3:.1f} km; PPP minus the frame of the "
                 f"base station: {' '.join(f'{x:.3f}' for x in shift)} m", HEADER]
        for m, c, s in METHODS + LATER:
            sol = results[(city, f"run{run_}", m, c, s)]
            xyz = sol.xyz - shift if m == "PPP" else sol.xyz
            name = f"{m}{' + IMU, ' + c if c else ' alone'}{', smoothed' if s else ''}"
            text.append(line(name, whole, sol.epochs, xyz, sol.extra.get("fixed")))
            e, i, j = whole.errors(sol.epochs, xyz)
            if (m, c, s) == ("RTK", "tight", True):
                ok = np.asarray(sol.extra["fixed"], dtype=bool)[i]
                constant = f"fixed epochs of {name} minus reference, median north, east, down: {np.median(e[ok], axis=0).round(3)} m"
            every = np.full((whole.epochs.size, 3), np.nan)
            every[j] = e
            pace = np.linalg.norm(whole.velocity, axis=1)
            way.setdefault(name, []).append(100.0 * pace[np.linalg.norm(np.nan_to_num(every, nan=np.inf), axis=1) <= 0.5].sum() / pace.sum())
            pooled.setdefault(name, []).append((every, np.isin(np.arange(whole.epochs.size), j[np.asarray(sol.extra.get("fixed", np.zeros(sol.epochs.size)), dtype=bool)[i]])))
        text += [attitude_line(f"{m} + IMU, {c}{', smoothed' if s else ''}", whole, results[(city, f"run{run_}", m, c, s)]) for m, c, s in METHODS if c]
        text += [constant, ""]
    for title, part in (("Tokyo, three drives", slice(0, 3)), ("Nagoya, three drives", slice(3, 6)), ("all six drives", slice(0, 6))):
        text += [f"{title}, {sum(len(e) for e, _ in next(iter(pooled.values()))[part])} epochs", HEADER]
        text += [pooled_line(n, np.concatenate([e for e, _ in p[part]]), np.concatenate([f for _, f in p[part]])) for n, p in pooled.items()] + [""]
    text += ["measure of the competition: percentage of the way with a 3D error of at most 50 cm; six drives, mean"]
    text += [f"{n:44s} " + " ".join(f"{x:5.1f}" for x in v) + f"   {np.mean(v):5.1f}" for n, v in way.items()]
    (Path(__file__).parent / "results" / "ppc.txt").write_text("\n".join(text) + "\n")
    print("\n".join(text))


def full(ref: Reference) -> np.ndarray:
    """Epochs at full seconds."""
    return ref.epochs.astype("datetime64[s]").astype("datetime64[ns]") == ref.epochs


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("check", "run", "table"))
    a.add_argument("folder", type=Path)
    a.add_argument("--jobs", type=int, default=4)
    args = a.parse_args()
    if args.step == "check":
        check(args.folder, args.jobs)
    elif args.step == "run":
        run(args.folder, args.jobs)
    else:
        evaluate(args.folder, pickle.load(open(args.folder / "results.pkl", "rb")))
