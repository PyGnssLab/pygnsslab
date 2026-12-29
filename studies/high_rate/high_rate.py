"""A rover with more epochs than the base station, and errors that stay the same from epoch to epoch.

    python high_rate.py carry DIR                              error of the computed observations of a base station (downloads 110 MB)
    python high_rate.py development --austin DIR --raw raw     the drives through Austin and Warsaw, 20 minutes with four processes
    python high_rate.py validation --japan DIR --raw raw       the six drives through Tokyo and Nagoya, one to two hours

The folders of the drives are those of ../gnss_ins.  See the rules in README.md.
"""

import argparse
import importlib.util
import multiprocessing as mp
import os
import pickle
import sys
import tarfile
import urllib.request
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gnss_ins"))

import numpy as np  # noqa: E402

import ppc  # noqa: E402
import texcup  # noqa: E402
from common import Reference  # noqa: E402
from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning import base_epochs  # noqa: E402
from pygnsslab.positioning.observables import select_signals  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, _Station, _troposphere, relative  # noqa: E402
from pygnsslab.preprocess.cycle_slip import detect_cycle_slips  # noqa: E402

TAU = 5.0
DAY, STATION = "2025-11-16", "GOP700CZE"
ARCHIVE = f"https://igs.bkg.bund.de/root_ftp/IGS/highrate/2025/320/{STATION}_R_20253200000_01D_01S_MO.crx.tar.gz"
BANDS = {"G": ("1", "2"), "R": ("1", "2"), "E": ("1", "5"), "C": ("2", "6")}


# ---------------------------------------------------------------------------
# computed observations of the base station against the real ones
# ---------------------------------------------------------------------------

def one_second(folder: Path):
    """GOP7, 8 to 10 h, one epoch per second."""
    folder.mkdir(parents=True, exist_ok=True)
    name = folder / "GOP7.tar.gz"
    if not name.exists():
        urllib.request.urlretrieve(ARCHIVE, name)
    if not (folder / "GOP7").exists():
        with tarfile.open(name) as tar:
            tar.extractall(folder / "GOP7", filter="data")
    files = sorted(p for p in (folder / "GOP7").rglob("*.crx") if 8 <= int(p.name.split("_")[2][7:9]) < 10)
    return io.rinex_obs.merge_obs([io.read_rinex_obs(p).select(systems="GREC") for p in files])


def carry(task) -> str:
    folder, step, method = task
    warnings.simplefilter("ignore")
    dl, full = Downloader(), one_second(folder)
    thin, eph = full.select(interval=float(step)), BroadcastEphemeris(io.read_rinex_nav(dl.nav(DAY)))
    station, position = _Station(full, None, RelativeConfig()), full.header.approx_position
    gpt = pipeline.troposphere_model("vmf3", DAY, dl)
    pairs = [(select_signals(thin, s, b, require_phase=True), select_signals(full, s, b, require_phase=True)) for s, b in BANDS.items()]
    pairs = [(a, b) for a, b in pairs if a is not None]
    slips = [detect_cycle_slips(thin.epochs, a.code, a.phase, a.lli, a.freq) for a, _ in pairs]

    def delay(spos, t):
        rho, _, az, el, llh = station.geometry(position, spos, np.zeros(3))
        return rho + _troposphere(gpt, t, llh, el, az)[0]

    epochs = full.epochs[base_epochs.covered(full.epochs, thin.epochs, method, 1.5 * step)]
    at, between = np.searchsorted(full.epochs, epochs), ~np.isin(epochs, thin.epochs)
    new = base_epochs.carry(thin.epochs, [a for a, _ in pairs], slips, epochs, eph, delay, method, 1.5 * step)
    d = np.concatenate([n.phase[:, :, 0] - true.phase[at][:, :, 0] for (n, _, _), (_, true) in zip(new, pairs)], axis=1)
    sats, el = np.concatenate([a.sats for a, _ in pairs]).tolist(), np.full(d.shape, np.nan)
    for k in range(0, epochs.size, 60):
        pos, _ = eph.state(sats, epochs[k], -0.075)
        good = np.isfinite(pos[:, 0])
        el[k:k + 60, good] = np.degrees(station.geometry(position, pos[good], np.zeros(3))[3])
    d, el = d[between], el[between]
    d = d - np.nanmedian(np.where(el > 30, d, np.nan), axis=1)[:, None]                 # the receiver clock
    ok = np.isfinite(d) & (np.abs(d) < 0.09)                                           # 9 cm: slips of the full data
    cells = [f"{1e3 * np.sqrt(np.mean(d[ok & (el >= a) & (el < b)] ** 2)):6.1f}" for a, b in ((10, 20), (20, 40), (40, 90))]
    lost = np.isfinite(d) & ~ok & (el > 10)
    return f"base station every {step:2d} s, {method:11s}  RMS error of the phase [mm] at 10-20, 20-40, 40-90 deg: {' '.join(cells)}   more than 9 cm: {lost.sum()} of {ok.sum()}"


# ---------------------------------------------------------------------------
# drives
# ---------------------------------------------------------------------------

def warsaw() -> tuple:
    spec = importlib.util.spec_from_file_location("example", HERE.parent.parent / "examples" / "kinematic_zenodo.py")
    ex = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ex)
    dl = Downloader()
    files = dl.zenodo(ex.RECORD, [ex.ROVER, ex.BASE, ex.NAV])
    return (io.read_rinex_obs(files[ex.ROVER]), io.read_rinex_obs(files[ex.BASE]), BroadcastEphemeris(io.read_rinex_nav(files[ex.NAV])),
            pipeline.reference_position("JOZE", ex.DATE, dl), io.read_antex(dl.antex(ex.DATE)), pipeline.troposphere_model("vmf3", ex.DATE, dl))


def inputs(drive: str, folder: Path) -> tuple:
    """Rover, base station, orbits, position of the base station, antennas, troposphere model."""
    if drive == "austin":
        d = texcup.load(folder)
        return d["rover"], d["base"], d["nav"], texcup.BASE, None, None
    if drive == "warsaw":
        return warsaw()
    where = folder / drive[:-1] / f"run{drive[-1]}"
    return (io.read_rinex_obs(where / "rover.obs"), io.read_rinex_obs(where / "base.obs"), pipeline._broadcast(where / "base.nav")[0], None,
            io.read_antex(Downloader().antex("2024-07-23")), None)


def solve(task) -> str:
    """One solution, stored as epochs, positions, valid, fixed."""
    name, drive, folder, systems, step, base_step, method, tau, smoothing, out = task
    if out.exists():
        return name
    warnings.simplefilter("ignore")
    cfg = RelativeConfig(mode="kinematic", systems=systems, smoothing=smoothing, base_epochs=method, error_correlation_time=tau)
    rover, base, nav, position, antex, gpt = inputs(drive, folder)
    if step:
        rover = rover.select(interval=float(step))
    if base_step:
        base = base.select(interval=float(base_step))
    sol = relative(rover, base, nav, position, antex, cfg, gpt)
    with open(out, "wb") as file:
        pickle.dump((sol.epochs, sol.xyz, sol.valid, sol.extra["fixed"].astype(bool)), file)
    return name


def compute(tasks, jobs: int) -> None:
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for k, name in enumerate(pool.imap_unordered(solve, tasks, chunksize=1), 1):
            print(f"{k}/{len(tasks)} {name}", flush=True)


def judge(ref: Reference, path: Path, only=None) -> tuple:
    """Size of the 3D errors at the epochs of the reference (inf: no position), and the fixed ones."""
    epochs, xyz, valid, fixed = pickle.load(open(path, "rb"))
    ok = valid & np.isfinite(xyz[:, 0])
    e, i, j = ref.errors(epochs[ok], xyz[ok])
    size, flag = np.full(ref.epochs.size, np.inf), np.zeros(ref.epochs.size, dtype=bool)
    size[j], flag[j] = np.linalg.norm(e, axis=1), fixed[ok][i]
    return (size, flag) if only is None else (size[only], flag[only])


def share(size, flag) -> str:
    return (" / ".join(f"{100 * np.mean(size < x):4.1f}" for x in (0.1, 0.5, 1.0)) + f" %   fixed {100 * flag.mean():4.1f} %   fixed but more than 20 cm wrong {np.sum(flag & (size > 0.2)):3d}")


def development(folder: Path, raw: Path, jobs: int) -> str:
    grid = [(1, 0, "common", t) for t in (0.0, 2.0, 3.0, 5.0, 8.0, 15.0)] + [(s, 0, "common", 0.0) for s in (2, 5, 10)] + [(2, 0, "common", TAU)]
    grid += [(1, b, m, 0.0) for b in (5, 30) for m in ("interpolate", "last")]
    file = lambda drive, s, b, m, t: raw / f"{drive}_{s}_{b}_{m}_{t:g}.pkl"  # noqa: E731
    compute([(file(d, *g).stem, d, folder, "GRE", g[0], g[1], g[2], g[3], False, file(d, *g)) for d in ("austin", "warsaw") for g in grid], jobs)
    ref, lines = texcup.reference(folder), ["All at every tenth second, the epochs that all solutions have.  Austin: 3D error below 10 cm / 50 cm / 1 m", ""]
    tenth = ref.epochs.astype("datetime64[s]").astype(np.int64) % 10 == 0
    n_warsaw = 300                                                     # tenth seconds of the 50 minutes
    for g in grid:
        t, _, valid, fixed = pickle.load(open(file("warsaw", *g), "rb"))
        w = np.sum(fixed & valid & (t.astype("datetime64[s]").astype(np.int64) % 10 == 0)) / n_warsaw
        lines.append(f"rover every {g[0]:2d} s, base station {f'every {g[1]} s, {g[2]}' if g[1] else 'every second':25s} correlation time {g[3]:4.1f} s:   Austin {share(*judge(ref, file('austin', *g), tenth))}   Warsaw fixed {100 * w:4.1f} %")
    return "\n".join(lines)


def validation(folder: Path, raw: Path, jobs: int) -> str:
    drives = [f"{c}{r}" for c in ("tokyo", "nagoya") for r in (1, 2, 3)]
    rows = [(s, m, k, t) for s in ("GRE", "GRECJ") for m in (False, True) for k, t in (("common", 0.0), ("common", TAU))]
    rows[6:6] = [("GRECJ", False, "last", 0.0), ("GRECJ", False, "last", TAU)]
    file = lambda d, s, m, k, t: raw / f"{d}_{s}_{'smoothed' if m else 'forward'}_{k}_{t:g}.pkl"  # noqa: E731
    compute([(file(d, *r).stem, d, folder, r[0], 0 if r[2] == "last" else 1, 0, r[2], r[3], r[1], file(d, *r)) for r in rows for d in drives], jobs)
    refs = {}
    for d in drives:
        ref = ppc.at_antenna(ppc.reference(folder / d[:-1] / f"run{d[-1]}"), d[:-1])
        keep = ppc.full(ref)
        refs[d] = Reference(*(getattr(ref, k)[keep] for k in ("epochs", "xyz", "roll", "pitch", "heading", "velocity")))
    lines = ["3D error below 10 cm / 50 cm / 1 m, and the measure of the competition: share of the way below 50 cm, mean of the six drives", ""]
    for r in rows:
        got = {d: judge(refs[d], file(d, *r)) for d in drives}
        way = [100 * np.sum(np.linalg.norm(refs[d].velocity, axis=1)[got[d][0] <= 0.5]) / np.sum(np.linalg.norm(refs[d].velocity, axis=1)) for d in drives]
        lines.append(f"{r[0]:5s} {'smoothed' if r[1] else 'forward':8s} {'five' if r[2] == 'last' else 'one '} per second, correlation time {r[3]:.0f} s")
        for city in ("tokyo", "nagoya"):
            size, flag = (np.concatenate([got[d][i] for d in drives if d.startswith(city)]) for i in (0, 1))
            lines.append(f"    {city.capitalize():7s} {share(size, flag)}")
        lines.append(f"    way     {' '.join(f'{x:5.1f}' for x in way)}   mean {np.mean(way):.1f}")
    return "\n".join(lines)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("carry", "development", "validation"))
    a.add_argument("folder", type=Path, nargs="?")
    a.add_argument("--austin", type=Path)
    a.add_argument("--japan", type=Path)
    a.add_argument("--raw", type=Path, default=Path("raw"))
    a.add_argument("--jobs", type=int, default=4)
    args = a.parse_args()
    args.raw.mkdir(parents=True, exist_ok=True)
    if args.step == "carry":
        one_second(args.folder)
        with mp.get_context("fork").Pool(args.jobs) as pool:
            text = "\n".join(pool.map(carry, [(args.folder, s, m) for s in (2, 5, 30) for m in ("interpolate", "last")], chunksize=1))
    elif args.step == "development":
        text = development(args.austin, args.raw, args.jobs)
    else:
        text = validation(args.japan, args.raw, args.jobs)
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / f"{args.step}.txt").write_text(text + "\n")
    print(text)
