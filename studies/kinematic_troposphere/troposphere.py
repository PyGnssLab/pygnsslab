"""Zenith delay and gradients of the troposphere in kinematic PPP: how much may they change?

    python troposphere.py run raw --set development --jobs 4      # half an hour; continues where it was stopped
    python troposphere.py table raw --set development             # writes results/development.txt
    python troposphere.py run raw --set validation --chosen "zwd 5e-5, gradients 1.7e-6" --jobs 4

See the rules in README.md.
"""

import argparse
import json
import multiprocessing as mp
import os
import sys
import time
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "accuracy_matrix"), str(HERE.parent / "other_software")]

import numpy as np  # noqa: E402

import csrs  # noqa: E402
import matrix  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io.sinex import read_sinex  # noqa: E402

DEVELOPMENT = [(s, d) for d in ("2023-10-15", "2024-04-15", "2025-03-15", "2026-07-15") for s in ("KOUR", "NKLG", "PTVL", "COCO", "POTS", "KIRU")]
VALIDATION_DAYS = ("2024-01-17", "2024-07-17", "2025-01-15", "2025-07-16")
USED = {s for s, _ in DEVELOPMENT} | set(matrix.STATIONS) | {"BRUX", "WTZR", "HARB", "MGUE", "REYK"}
DEFAULT = "zwd 1e-4, no gradients"
VARIANTS = {f"zwd {z}, " + (f"gradients {g}" if g else "no gradients"): dict(zwd_noise=float(z), estimate_gradients=bool(g), **({"gradient_noise": float(g)} if g else {}))
            for z in ("1e-4", "5e-5", "2.5e-5") for g in ("", "1e-5", "1.7e-6")}
#: no products of Wuhan in the archive; the library then takes those of CODE by itself
CODE_DAYS = {"2023-10-15", "2026-07-15"}
MODES = {"smoothed": dict(mode="kinematic"), "forward": dict(mode="kinematic", smoothing=False), "static": dict(mode="static")}


def validation() -> list:
    """Every 24th station of the alphabetical list, or the next one with GPS and Galileo on all days."""
    dl = Downloader()
    names = sorted(set.intersection(*({x[:4] for x in read_sinex(dl.sinex(d)).stations} for d in VALIDATION_DAYS)) - USED)
    out = []
    for i in range(0, len(names), 24):
        for station in names[i:i + 24]:
            try:
                if all({"G", "E"} <= set(matrix._observations(station, d, dl).systems) for d in VALIDATION_DAYS):
                    out.append(station)
                    break
            except Exception as exc:  # noqa: BLE001 - no file on one of the days
                print("not used:", station, f"{type(exc).__name__}: {exc}"[:120], flush=True)
    return [(s, d) for d in VALIDATION_DAYS for s in out]


def reference(station: str, date: str) -> np.ndarray:
    both = csrs.references(station, date)
    return both["IGS"] if both["IGS"] is not None else both["CODE"]


def one_day(task) -> str:
    station, date, variants, modes, path = task
    matrix._DATA.clear()
    done = {tuple(json.loads(x)["key"]) for x in path.open()} if path.exists() else set()
    truth = lat = lon = None
    for name in variants:
        for mode in modes:
            if (name, mode) in done:
                continue
            if truth is None:
                truth = reference(station, date)
                lat, lon, _ = ecef_to_geodetic(truth)
            settings = dict(VARIANTS[name])
            if mode == "static" and name == DEFAULT:
                settings = {}                              # gradients are estimated by default in static mode
            row, t0 = dict(key=(name, mode), station=station, date=date), time.time()
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    sol = matrix.solve("ppp", dict(systems="GE", ambiguity_resolution=True, **settings, **{k: v for k, v in MODES[mode].items() if k != "mode"}), "COD" if date in CODE_DAYS else "WUM", MODES[mode]["mode"], station, date)
                x = sol.final_xyz[None] if mode == "static" else sol.xyz[sol.valid]
                e = 1e3 * ecef_to_enu(x - truth, lat, lon)
                row.update(rms=[round(float(v), 2) for v in np.sqrt(np.mean(e ** 2, axis=0))], std=[round(float(v), 2) for v in e.std(axis=0)], median=round(float(np.median(np.linalg.norm(e, axis=1))), 2),
                           epochs=int(len(e)), fixed=round(float(np.mean(sol.extra["fixed"][sol.valid])), 4))
            except Exception as exc:  # noqa: BLE001 - a crash is a result of this study
                row["error"] = f"{type(exc).__name__}: {exc}"[:300]
            with path.open("a") as file:
                file.write(json.dumps(dict(row, seconds=round(time.time() - t0, 1))) + "\n")
    return f"{station} {date}"


def run(raw: Path, which: str, jobs: int, chosen) -> None:
    raw.mkdir(parents=True, exist_ok=True)
    days = DEVELOPMENT if which == "development" else validation()
    variants, modes = (list(VARIANTS), ["smoothed"]) if which == "development" else ([DEFAULT, chosen], list(MODES))
    tasks = [(s, d, variants, modes, raw / f"{which}_{s}_{d}.jsonl") for s, d in days]
    t0 = time.time()
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for i, name in enumerate(pool.imap_unordered(one_day, tasks, chunksize=1), 1):
            print(f"{i}/{len(tasks)} {name} {(time.time() - t0) / 60:.0f} min", flush=True)


def table(raw: Path, which: str) -> str:
    rows: dict = {}
    for path in sorted(raw.glob(f"{which}_*.jsonl")):
        for text in path.open():
            r = json.loads(text)
            rows.setdefault(r["key"][1], {}).setdefault(r["key"][0], {})[r["station"], r["date"]] = r
    lines = []
    for mode, variants in rows.items():
        base = variants[DEFAULT]
        lines += [f"{which}, {mode}, {len(base)} station-days; errors in mm", f"{'':34s} {'median of the days H / U / 3D':>30s} {'RMS E / N / U':>22s} {'fixed':>7s}  better / worse than the default (3D)"]
        for name, days in variants.items():
            good = [k for k in days if "error" not in days[k] and "error" not in base[k]]
            e, b = (np.array([v[k]["rms"] for k in good]) for v in (days, base))
            d, d0 = np.linalg.norm(e, axis=1), np.linalg.norm(b, axis=1)
            lines.append(f"{name:34s} {np.median(np.hypot(e[:, 0], e[:, 1])):10.1f} /{np.median(e[:, 2]):6.1f} /{np.median(d):6.1f}  " + " /".join(f"{v:6.1f}" for v in np.sqrt(np.mean(e ** 2, axis=0)))
                         + f"  {100 * np.mean([days[k]['fixed'] for k in good]):5.1f} %  {np.sum(d < d0):3d} / {np.sum(d > d0):d}" + (f"  failed {len(days) - len(good)}" if len(good) < len(days) else ""))
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("run", "table"))
    a.add_argument("raw", type=Path)
    a.add_argument("--set", default="development", choices=("development", "validation"))
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--chosen", choices=list(VARIANTS))
    args = a.parse_args()
    if args.step == "run":
        run(args.raw, args.set, args.jobs, args.chosen)
    else:
        text = table(args.raw, args.set)
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / f"{args.set}.txt").write_text(text + "\n")
        print(text)
