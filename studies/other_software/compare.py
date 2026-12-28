"""pygnsslab and RTKLIB with the same data.

    python compare.py run raw --jobs 4 [--only ppp relative spp drive] [--ex PATH]     # one to two hours; continues where it was stopped
    python compare.py table raw                                                             # writes results/table.md and results/solutions.json

The stations, days, sessions and baselines are those of ../accuracy_matrix, the drives those of ../gnss_ins (``--austin DIR --japan DIR``).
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
sys.path.insert(0, str(HERE.parent / "accuracy_matrix"))

import numpy as np  # noqa: E402

import matrix  # noqa: E402
import rtklib  # noqa: E402
from pygnsslab import pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io import read_as  # noqa: E402

PROGRAMS = {"2.4.3": "rnx2rtkp", "EX": "rnx2rtkp-ex"}
#: name of the mode: (static?, smoothed?, sessions of an hour?)
MODES = {"static 24 h": (True, False, False), "static 1 h": (True, False, True), "forward": (False, False, False), "smoothed": (False, True, False)}
PPP_ROWS = {"G": "G", "GE": "GE"}
BASELINE_ROWS = ("G", "GE", "GREC")
SPP_ROWS = {f"{s} {n}": (s, n) for s in ("G", "GE") for n in ("one frequency", "two frequencies")}


def windows(date: str, sessions: bool) -> list:
    if not sessions:
        return [None]
    day = np.datetime64(date)
    return [(day + np.timedelta64(h, "h"), day + np.timedelta64(h, "h") + np.timedelta64(3600, "s")) for h in matrix.SESSIONS]


# ---------------------------------------------------------------------------
# errors
# ---------------------------------------------------------------------------

def summary(epochs, xyz, ok, fixed, truth, static: bool, expected: int) -> dict:
    """Errors east, north, up [mm] of the last position (static), or their RMS, percentiles and the share of epochs (moving)."""
    lat, lon, _ = ecef_to_geodetic(truth)
    ok = np.asarray(ok, dtype=bool) & np.isfinite(np.asarray(xyz)[:, 0])
    if not ok.any():
        return dict(error="no position")
    e = 1e3 * ecef_to_enu(np.asarray(xyz)[ok] - truth, lat, lon)
    f = np.asarray(fixed, dtype=bool)[ok]
    if static:
        return dict(enu=[round(float(v), 2) for v in e[-1]], fixed=bool(f[-1]))
    h, u = np.hypot(e[:, 0], e[:, 1]), np.abs(e[:, 2])
    return dict(rms=[round(float(v), 2) for v in np.sqrt(np.mean(e ** 2, axis=0))], median=[round(float(np.median(x)), 2) for x in (h, u)],
                p95=[round(float(np.percentile(x, 95)), 2) for x in (h, u)], epochs=round(float(ok.sum()) / expected, 4), fixed=round(float(f.mean()), 4))


# ---------------------------------------------------------------------------
# RTKLIB
# ---------------------------------------------------------------------------

def rtklib_files(folder: Path, place: str, date: str, dl: Downloader) -> tuple:
    """Plain files of the day, options that name them."""
    rover, _, base = place.partition("-")
    day, here = rtklib.Inputs(folder / date), rtklib.Inputs(folder / date / place)
    names = {}
    for s in (rover, base):
        if s:
            names[matrix._observations(s, date, dl).header.marker_name.strip() or s] = s
    found, line = pipeline.resolve_products(date, "GE", True, ac="COD", downloader=dl)
    assert line[0] == "COD"
    files = dict(obs=[here.plain(dl.obs(s, date), f"{s}.rnx") for s in (rover, base) if s], nav=day.plain(dl.nav(date), "brdc.nav"),
                 products=[day.plain(f, f"orbit{i}.sp3") for i, f in enumerate(found["sp3"])] + [day.plain(found["clk"], "clock.clk")])
    options = {"file-satantfile": day.plain(found["satellite_antex"], "satellites.atx"), "file-rcvantfile": day.plain(found["antex"], "receivers.atx"),
               "file-dcbfile": day.differential_biases(found["bias"], date), "file-eopfile": day.plain(found["erp"], "erp.erp"),
               "file-blqfile": here.loading(dl.ocean_loading(), names)}
    return files, options


def rtklib_row(kind: str, systems: str, mode: str, variant: str, version: str, files: dict, options: dict, base) -> tuple:
    static, smoothed, _ = MODES[mode]
    o = {**options, "pos1-navsys": rtklib.navsys(systems), "pos1-soltype": "combined" if smoothed else "forward"}
    if kind == "ppp":
        o = {**rtklib.PPP, **o, "pos1-posmode": "ppp-static" if static else "ppp-kine", "pos1-elmask": 7}
        if version == "EX":
            o.update({"pos1-frequency": "l1+2"}, **({"pos1-soltype": "combined-nophasereset"} if smoothed else {}))
        return [*files["obs"][:1], files["nav"], *files["products"]], o
    if kind == "spp":
        return [*files["obs"][:1], files["nav"]], {**rtklib.SINGLE[variant], **o, "pos1-posmode": "single", "pos1-frequency": "l1+2+3" if version != "EX" else "l1+2"}
    o = {**rtklib.BASELINE[variant], **o, "pos1-posmode": "static" if static else "kinematic", "pos1-frequency": "l1+2", "pos2-gloarmode": "off",
         "pos2-bdsarmode": "on" if version == "EX" else "off", "ant2-postype": "xyz", **{f"ant2-pos{i + 1}": f"{x:.4f}" for i, x in enumerate(base)}}
    return [*files["obs"], files["nav"]], o


# ---------------------------------------------------------------------------
# pygnsslab
# ---------------------------------------------------------------------------

def own(kind: str, systems: str, mode: str, variant: str, place: str, date: str, window):
    static, smoothed, _ = MODES[mode]
    kine = "static" if static else "kinematic"
    if kind == "spp":
        return matrix.solve("spp", dict(systems=systems, ionosphere="klobuchar" if variant == "one frequency" else "iono-free"), None, kine, place, date)
    if kind == "ppp":
        settings = dict(systems=systems, ambiguity_resolution=variant == "integers")
        if not static:
            settings["smoothing"] = smoothed
        return matrix.solve("ppp", settings, "COD", kine, place, date, window)
    return matrix.solve("relative", dict(systems=systems, **({} if static else {"smoothing": smoothed})), None, kine, place, date, window)


# ---------------------------------------------------------------------------
# all solutions of one place and day
# ---------------------------------------------------------------------------

def rows(kind: str) -> list:
    """(systems, variant, program) of all lines."""
    if kind == "ppp":
        out = [(s, "float", p) for s in PPP_ROWS for p in ("pygnsslab", *PROGRAMS)] + [("GE", "integers", "pygnsslab")]
    elif kind == "spp":
        out = [(s, n, p) for s, n in SPP_ROWS.values() for p in ("pygnsslab", *PROGRAMS)]
    else:
        out = [(s, "", "pygnsslab") for s in BASELINE_ROWS] + [(s, v, p) for s in BASELINE_ROWS for v in rtklib.BASELINE for p in PROGRAMS]
    return out


def one_day(task) -> str:
    kind, place, date, out, programs = task
    path = out / f"{kind}_{place}_{date}.jsonl"
    done = {tuple(json.loads(x)["key"]) for x in path.open()} if path.exists() else set()
    matrix._DATA.clear()
    dl = matrix._once("dl", Downloader)
    rover, _, base = place.partition("-")
    truth = matrix.reference(rover, date)
    expected = {}
    files = options = None
    for systems, variant, program in rows(kind):
        for mode, (static, _, sessions) in MODES.items():
            if kind == "spp" and mode != "forward":
                continue
            for window in windows(date, sessions):
                key = (systems, variant, program, mode, str(window[0])[11:13] if window else "")
                if key in done:
                    continue
                t0 = time.time()
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        n = expected.setdefault(None, matrix._observations(rover, date, dl).n_epochs)
                        if program == "pygnsslab":
                            sol = own(kind, systems, mode, variant, place, date, window)
                            fixed = sol.extra.get("fixed")
                            fixed = np.zeros(sol.epochs.size, dtype=bool) if fixed is None else np.nan_to_num(np.asarray(fixed, dtype=float)) > 0
                            if static:
                                ok = np.zeros(sol.epochs.size, dtype=bool)
                                xyz = np.array(sol.xyz)
                                if sol.final_xyz is not None:
                                    ok[-1], xyz[-1] = True, sol.final_xyz
                                    fixed[-1] = bool(np.any(fixed) and fixed[sol.valid][-1])
                                row = summary(sol.epochs, xyz, ok, fixed, truth, True, n)
                            else:
                                row = summary(sol.epochs, sol.xyz, sol.valid, fixed, truth, False, n)
                        else:
                            if files is None:
                                files, options = rtklib_files(out / "files", place, date, dl)
                            inputs, o = rtklib_row(kind, systems, mode, variant, program, files, options, matrix.reference(base, date) if base else None)
                            limits = (window[0], window[1] - np.timedelta64(1, "s")) if window else (None, None)
                            sol = rtklib.solve(inputs, o, *limits, program=programs[program])
                            row = summary(sol.epochs, sol.xyz, (sol.quality != 5) | (kind == "spp"), sol.quality == 1, truth, static, n)
                except Exception as exc:  # noqa: BLE001 - a crash is a result of this study
                    row = dict(error=f"{type(exc).__name__}: {exc}"[:300])
                row = dict(key=key, place=place, date=date, seconds=round(time.time() - t0, 1), **row)
                with path.open("a") as file:
                    file.write(json.dumps(row) + "\n")
    return f"{kind} {place} {date}"


def run(out: Path, jobs: int, kinds, programs: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    tasks = []
    for k in (0, 1):
        for kind in kinds:
            table = matrix.BASELINES if kind == "relative" else matrix.STATIONS
            tasks += [(kind, p, days[k], out, programs) for p, days in table.items()]
    t0 = time.time()
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for i, name in enumerate(pool.imap_unordered(one_day, tasks, chunksize=1), 1):
            print(f"{i}/{len(tasks)} {name}  {(time.time() - t0) / 60:.0f} min", flush=True)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("run", "table"))
    a.add_argument("raw", type=Path)
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--only", nargs="*", default=["spp", "ppp", "relative"])
    a.add_argument("--ex", default="rnx2rtkp-ex", help="program of RTKLIB-EX; its name must end with -ex")
    args = a.parse_args()
    if args.step == "run":
        run(args.raw, args.jobs, args.only, {**PROGRAMS, "EX": args.ex})
