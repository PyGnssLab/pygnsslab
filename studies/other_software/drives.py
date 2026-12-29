"""RTKLIB on the seven drives of ../gnss_ins, without the IMU.

    python drives.py run --austin DIR --japan DIR --raw raw [--jobs 4] [--ex PATH] [--config septentrio_urban.conf]
    python drives.py table --austin DIR --japan DIR --raw raw          # writes results/drives.txt

The folders are those of ../gnss_ins/texcup.py and ppc.py, after their results have been computed.  ``--config`` is the file ``data/config/septentrio_urban.conf``
of RTKLIB-EX, with the settings that its authors recommend for such drives.
"""

import argparse
import multiprocessing as mp
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gnss_ins"))

import ppc  # noqa: E402
import rtklib  # noqa: E402
import texcup  # noqa: E402
from compare import NAMES, PROGRAMS  # noqa: E402
from common import HEADER, Reference, pooled_line  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402

DRIVES = [("austin", 0)] + ppc.RUNS
SYSTEMS = "GRE"
#: settings of the authors of RTKLIB-EX: with all epochs of the rover (five per second in Japan), and with one epoch per second as in all other rows
AUTHORS = {"settings of its authors": None, "settings of its authors, 1 Hz": 1}


def prepare(drive: tuple, austin: Path, japan: Path, raw: Path) -> tuple:
    """Files and options of one drive."""
    city, run = drive
    dl = Downloader()
    here = rtklib.Inputs(raw / "files" / f"{city}{run}")
    if city == "austin":
        obs, nav, date, base = [austin / "rover.19O", austin / "base.19O"], here.plain(dl.nav(texcup.DATE), "brdc.nav"), texcup.DATE, texcup.BASE
    else:
        folder = japan / city / f"run{run}"
        obs, nav, date = [folder / "rover.obs", folder / "base.obs"], folder / "base.nav", "2024-07-23"
        head = next(x for x in open(folder / "base.obs", encoding="latin1") if "APPROX POSITION" in x)
        base = np.array(head[:60].split(), dtype=float)
    antennas = here.plain(dl.antex(date), "antennas.atx")
    options = {"file-satantfile": antennas, "file-rcvantfile": antennas, "pos1-navsys": rtklib.navsys(SYSTEMS), "pos1-posmode": "kinematic",
               "pos1-frequency": "l1+2", "pos1-tidecorr": "off", "pos2-gloarmode": "off", "ant2-postype": "xyz",
               **{f"ant2-pos{i + 1}": f"{x:.4f}" for i, x in enumerate(base)}}
    return [*obs, nav], options


def one(task) -> str:
    drive, variant, version, smoothed, austin, japan, raw, programs, config = task
    if version == "own":
        out = raw / f"own_{drive[0]}{drive[1]}_{variant}_{'combined' if smoothed else 'forward'}.pkl"
        if not out.exists():
            pickle.dump(ppc.alone(japan / drive[0] / f"run{drive[1]}", smoothed, variant), open(out, "wb"))
        return out.stem
    name = f"{drive[0]}{drive[1]}_{variant.replace(', ', '-')}_{version.replace(' ', '')}_{'combined' if smoothed else 'forward'}"
    out = raw / f"drive_{name}.pkl"
    if not out.exists():
        files, options = prepare(drive, austin, japan, raw)
        try:
            special = rtklib.configuration(config) if variant in AUTHORS else rtklib.BASELINE[variant]
            sol = rtklib.solve(files, {**options, **special, "pos1-soltype": "combined" if smoothed else "forward"}, interval=AUTHORS.get(variant, 1), program=programs[version])
        except Exception as exc:  # noqa: BLE001 - a crash is a result of this study
            sol = f"{type(exc).__name__}: {exc}"
        pickle.dump(sol, open(out, "wb"))
    return name


def errors(ref: Reference, epochs, xyz, ok, fixed) -> tuple:
    """Errors at all epochs of the reference (NaN: no position), and the fixed ones."""
    ok = np.asarray(ok, dtype=bool) & np.isfinite(np.asarray(xyz)[:, 0])
    e, i, j = ref.errors(np.asarray(epochs)[ok], np.asarray(xyz)[ok])
    every, flag = np.full((ref.epochs.size, 3), np.nan), np.zeros(ref.epochs.size, dtype=bool)
    every[j], flag[j] = e, np.asarray(fixed)[ok][i]
    return every, flag


def competition(ref: Reference, e: np.ndarray) -> float:
    pace = np.linalg.norm(ref.velocity, axis=1)
    return 100.0 * pace[np.linalg.norm(np.nan_to_num(e, nan=np.inf), axis=1) <= 0.5].sum() / pace.sum()


def table(austin: Path, japan: Path, raw: Path) -> str:
    lines, way = [], {}
    solutions = pickle.load(open(japan / "results.pkl", "rb"))
    groups = {"Austin": DRIVES[:1], "Tokyo, three drives": DRIVES[1:4], "Nagoya, three drives": DRIVES[4:]}
    references = {}
    for city, run in DRIVES:
        if city == "austin":
            references[(city, run)] = texcup.reference(austin)
        else:
            ref = ppc.at_antenna(ppc.reference(japan / city / f"run{run}"), city)
            keep = ppc.full(ref)
            references[(city, run)] = Reference(*(getattr(ref, k)[keep] for k in ("epochs", "xyz", "roll", "pitch", "heading", "velocity")))
    for title, drives in groups.items():
        for smoothed in (False, True):
            lines += [f"{title}, {'smoothed' if smoothed else 'forward'}, {sum(references[d].epochs.size for d in drives)} epochs", HEADER]
            parts = []
            for d in drives:
                if d[0] == "austin":
                    sol = pickle.load(open(raw / f"own_austin_{'combined' if smoothed else 'forward'}.pkl", "rb"))
                else:
                    sol = solutions[(d[0], f"run{d[1]}", "RTK", "", smoothed)]
                parts.append(errors(references[d], sol.epochs, sol.xyz, sol.valid, sol.extra["fixed"].astype(bool)))
            lines.append(pooled_line("pygnsslab", *(np.concatenate(x) for x in zip(*parts))))
            if title != "Austin":
                way.setdefault((smoothed, "pygnsslab"), []).extend(competition(references[d], e) for d, (e, _) in zip(drives, parts))
            if title != "Austin":
                parts = []
                for d in drives:
                    sol = pickle.load(open(raw / f"own_{d[0]}{d[1]}_GRECJ_{'combined' if smoothed else 'forward'}.pkl", "rb"))
                    parts.append(errors(references[d], sol.epochs, sol.xyz, sol.valid, sol.extra["fixed"].astype(bool)))
                lines.append(pooled_line("pygnsslab, all five constellations", *(np.concatenate(x) for x in zip(*parts))))
                way.setdefault((smoothed, "pygnsslab, all five constellations"), []).extend(competition(references[d], e) for d, (e, _) in zip(drives, parts))
            for version in PROGRAMS:
                for variant in [*rtklib.BASELINE, *(AUTHORS if version == "EX" else ())]:
                    parts, failed = [], 0
                    for d in drives:
                        sol = pickle.load(open(raw / f"drive_{d[0]}{d[1]}_{variant.replace(', ', '-')}_{version.replace(' ', '')}_{'combined' if smoothed else 'forward'}.pkl", "rb"))
                        if isinstance(sol, str):
                            failed += 1
                            n = references[d].epochs.size
                            parts.append((np.full((n, 3), np.nan), np.zeros(n, dtype=bool)))
                        else:
                            parts.append(errors(references[d], sol.epochs, sol.xyz, sol.quality != 5, sol.quality == 1))
                    name = f"{NAMES[version]}, {variant}"
                    lines.append(pooled_line(name + (f" ({failed} failed)" if failed else ""), *(np.concatenate(x) for x in zip(*parts))))
                    if title != "Austin":
                        way.setdefault((smoothed, name), []).extend(competition(references[d], e) for d, (e, _) in zip(drives, parts))
            lines.append("")
    lines.append("measure of the competition (Tokyo 1 to 3, Nagoya 1 to 3): percentage of the way with a 3D error of at most 50 cm; mean")
    lines += [f"{n + (', smoothed' if s else ', forward'):70s} " + " ".join(f"{x:5.1f}" for x in v) + f"   {np.mean(v):5.1f}" for (s, n), v in sorted(way.items(), key=lambda x: x[0][0])]
    return "\n".join(lines)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("run", "table"))
    a.add_argument("--austin", type=Path, required=True)
    a.add_argument("--japan", type=Path, required=True)
    a.add_argument("--raw", type=Path, required=True)
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--config", type=Path, help="data/config/septentrio_urban.conf of RTKLIB-EX")
    a.add_argument("--ex", default="rnx2rtkp-ex")
    a.add_argument("--ex-release", default="rnx2rtkp-2.5.1-ex")
    args = a.parse_args()
    if args.step == "run":
        args.raw.mkdir(parents=True, exist_ok=True)
        rest = (args.austin, args.japan, args.raw, {**PROGRAMS, "EX": args.ex, "EX 2.5.1": args.ex_release}, args.config)
        tasks = [(d, v, p, s, *rest) for d in DRIVES for v in rtklib.BASELINE for p in PROGRAMS for s in (False, True)]
        tasks += [(d, "GRECJ", "own", s, *rest) for d in DRIVES[1:] for s in (False, True)]
        if args.config:
            tasks += [(d, v, "EX", s, *rest) for d in DRIVES for v in AUTHORS for s in (False, True)]
        for d in DRIVES:
            prepare(d, args.austin, args.japan, args.raw)
        for s in (False, True):                             # the drives in Japan are in results.pkl
            out = args.raw / f"own_austin_{'combined' if s else 'forward'}.pkl"
            if not out.exists():
                texcup.load(args.austin)
                pickle.dump(texcup.engine(texcup.load(args.austin), "RTK", s), open(out, "wb"))
        with mp.get_context("fork").Pool(args.jobs, maxtasksperchild=4) as pool:
            for i, name in enumerate(pool.imap_unordered(one, tasks, chunksize=1), 1):
                print(f"{i}/{len(tasks)} {name}", flush=True)
    else:
        text = table(args.austin, args.japan, args.raw)
        (HERE / "results" / "drives.txt").write_text(text)
        print(text)
