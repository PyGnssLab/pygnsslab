"""Accuracy of every engine with every constellation and signal, on the same data.

    python matrix.py run --out raw --jobs 4        # hours; can be stopped and started again
    python matrix.py table raw --json results/0.9.0.json
    python matrix.py compare results/0.8.0.json results/0.9.0.json

The table is made before every release and compared with the one of the release before.  Stations,
days, sessions and statistics are fixed: they were chosen by the rules in the README before any
result was known.  **No setting of the software may be chosen with these data**; use the other
studies for that, otherwise the table no longer tells how accurate the software is elsewhere.

Every solution uses the default settings except for what the row says.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import time
import traceback
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

import pygnsslab  # noqa: E402
from pygnsslab import pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io import read_as  # noqa: E402
from pygnsslab.positioning.ppp import PPPConfig  # noqa: E402
from pygnsslab.positioning.ppp_uc import UCPPPConfig  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig  # noqa: E402
from pygnsslab.positioning.spp import SPPConfig, spp  # noqa: E402

#: every station is used on two of the four days
WINTER_SUMMER, SPRING_AUTUMN = ("2026-01-21", "2026-07-29"), ("2026-04-08", "2026-10-21")
STATIONS = {
    "KIR0": WINTER_SUMMER, "ARHT": SPRING_AUTUMN, "DLF1": WINTER_SUMMER, "BBYS": SPRING_AUTUMN,
    "BREW": WINTER_SUMMER, "MIZU": SPRING_AUTUMN, "DGAR": WINTER_SUMMER, "GUAM": SPRING_AUTUMN,
    "ACRG": WINTER_SUMMER, "AREG": SPRING_AUTUMN, "ALIC": WINTER_SUMMER, "HAL1": SPRING_AUTUMN,
}
#: rover-base, each on two of the four days: 15 m, 32 m, 1.0 km, 1.9 km, 9.6 km, 25 km and 92 km
BASELINES = {
    "AREG-AREQ": WINTER_SUMMER, "GRAC-GRAS": SPRING_AUTUMN, "ARHT-MCM4": WINTER_SUMMER, "CHPG-CHPI": SPRING_AUTUMN,
    "STR2-TID1": WINTER_SUMMER, "KOUG-KOUR": SPRING_AUTUMN, "BBYS-GANP": WINTER_SUMMER,
}
#: start of the one-hour sessions [h]
SESSIONS = (2, 10, 18)

L15, E17, B1C2A = {"G": ("1", "5")}, {"E": ("1", "7")}, {"C": ("1", "5")}
AR = dict(ambiguity_resolution=True)
#: name: engine, settings, products
CELLS = {}
for _s in ("G", "R", "E", "C", "GE", "GREC"):
    CELLS[f"spp {_s} one frequency"] = ("spp", dict(systems=_s, ionosphere="klobuchar"), None)
    CELLS[f"spp {_s} two frequencies"] = ("spp", dict(systems=_s, ionosphere="iono-free"), None)
    CELLS[f"ppp {_s} float"] = ("ppp", dict(systems=_s), "WUM")
for _s in ("G", "E", "C", "GE", "GEC", "GREC"):
    CELLS[f"ppp {_s} fixed"] = ("ppp", dict(systems=_s, **AR), "WUM")
CELLS["ppp G L1/L5 fixed"] = ("ppp", dict(systems="G", bands=L15, **AR), "WUM")
CELLS["ppp E E1/E5b fixed"] = ("ppp", dict(systems="E", bands=E17, **AR), "WUM")
CELLS["ppp C B1C/B2a fixed"] = ("ppp", dict(systems="C", bands=B1C2A, **AR), "WUM")
CELLS["ppp GE float, CODE"] = ("ppp", dict(systems="GE"), "COD")
CELLS["ppp GE fixed, CODE"] = ("ppp", dict(systems="GE", **AR), "COD")
for _s in ("G", "E", "C", "GE", "GEC"):
    CELLS[f"ppp-uc {_s} three frequencies fixed"] = ("ppp-uc", dict(systems=_s, fix_final=True), "WUM")
CELLS["ppp-uc GE two frequencies fixed"] = ("ppp-uc", dict(systems="GE", frequencies=2, fix_final=True), "WUM")
CELLS["ppp-uc GE three frequencies float"] = ("ppp-uc", dict(systems="GE", ambiguity_resolution=False), "WUM")
CELLS["ppp-uc GE one frequency"] = ("ppp-uc-single", dict(systems="GE"), "WUM")
RELATIVE_CELLS = {}
for _s in ("G", "R", "E", "C", "GE", "GREC"):
    RELATIVE_CELLS[f"relative {_s} two frequencies"] = ("relative", dict(systems=_s), None)
for _s in ("G", "GE", "GREC"):
    RELATIVE_CELLS[f"relative {_s} one frequency"] = ("relative-single", dict(systems=_s), None)
MODES = ("static 24 h", "static 1 h", "kinematic 24 h")

_DATA: dict = {}


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------

def _once(key, make):
    """Objects of the current station and day are read once."""
    if key not in _DATA:
        _DATA[key] = make()
    return _DATA[key]


def _products(date: str, centre: str, dl: Downloader) -> dict:
    files, line = pipeline.resolve_products(date, "GREC" if centre == "WUM" else "GE", True, ac=centre, downloader=dl)
    assert line[0] == centre, line
    names = dict(sp3="orbits", clk="clocks", antex="antennas", satellite_antex="antennas", bias="biases", erp="earth rotation",
                 attitude="attitude")
    out = {}
    for k, content in names.items():
        f = files.get(k)
        out[k] = read_as(content, *(f if isinstance(f, (list, tuple)) else [f])) if f else None
    return out


def _observations(station: str, date: str, dl: Downloader):
    data = read_as("observations", dl.obs(station, date))
    pipeline._fill_glonass_channels(data, date, dl)
    return data


def solve(engine: str, settings: dict, centre, mode: str, place: str, date: str, window=None):
    """One solution with the public functions of :mod:`pygnsslab.pipeline`."""
    dl = _once("dl", Downloader)
    rover, _, base = place.partition("-")
    cut = (lambda o: o.select(start=window[0], end=window[1])) if window else (lambda o: o)
    obs = cut(_once(("obs", rover, date), lambda: _observations(rover, date, dl)))
    if engine == "spp":
        nav = _once(("nav", date), lambda: pipeline._broadcast(dl.nav(date)))
        return spp(obs, nav[0], nav[1], SPPConfig(**settings))
    gpt = _once(("vmf3", date), lambda: pipeline.troposphere_model("vmf3", date, dl))
    if engine.startswith("relative"):
        cfg = (RelativeConfig.single if engine.endswith("single") else RelativeConfig)(mode=mode, **settings)
        return pipeline.relative_files(
            obs, cut(_once(("obs", base, date), lambda: _observations(base, date, dl))),
            nav=_once(("nav data", date), lambda: read_as("navigation", dl.nav(date))),
            base_position=reference(base, date), antex=_once(("antex", date), lambda: read_as("antennas", dl.antex(date))),
            config=cfg, gpt=gpt, ionex=_map(date, dl) if cfg.frequencies == 1 else None)
    prod = _once(("products", centre, date), lambda: _products(date, centre, dl))
    blq = _once("blq", lambda: read_as("ocean loading", dl.ocean_loading()))
    if engine == "ppp":
        return pipeline.ppp_files(obs, config=PPPConfig(mode=mode, **settings), gpt=gpt, blq=blq, **prod)
    make = UCPPPConfig.single if engine.endswith("single") else UCPPPConfig
    cfg = make(mode=mode, **settings)
    return pipeline.ppp_uc_files(obs, config=cfg, gpt=gpt, blq=blq, ionex=_map(date, dl) if cfg.frequencies == 1 else None, **prod)


def _map(date, dl):
    return _once(("map", date), lambda: read_as("ionosphere maps", dl.ionex(date)))


def reference(station: str, date: str) -> np.ndarray:
    return _once(("reference", station, date), lambda: pipeline.reference_position(station, date, _once("dl", Downloader)))


# ---------------------------------------------------------------------------
# one station and day
# ---------------------------------------------------------------------------

def measure(name: str, place: str, date: str) -> list:
    """All modes of one row of the table for one station (or baseline) and day; errors in millimetres."""
    engine, settings, centre = {**CELLS, **RELATIVE_CELLS}[name]
    rover = place.partition("-")[0]
    truth = reference(rover, date)
    lat, lon, _ = ecef_to_geodetic(truth)
    out = []
    windows = [("static 24 h", None), ("kinematic 24 h", None)]
    windows += [("static 1 h", tuple(np.datetime64(date) + np.timedelta64(60 * h + m, "m") for m in (0, 60))) for h in SESSIONS]
    if engine == "spp":
        windows = [("kinematic 24 h", None)]
    for mode, window in windows:
        row = dict(cell=name, mode=mode, place=place, date=date, start=str(window[0])[11:16] if window else "")
        t0 = time.time()
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                sol = solve(engine, settings, centre, mode.split()[0], place, date, window)
            row["warnings"] = sorted({str(w.message)[:160] for w in caught if issubclass(w.category, UserWarning)})
            fixed = sol.extra.get("fixed")
            if mode.startswith("static"):
                if sol.final_xyz is not None:
                    row["enu"] = [round(float(v), 2) for v in 1e3 * ecef_to_enu(sol.final_xyz - truth, lat, lon)]
                    row["fixed"] = bool(fixed is not None and np.any(fixed) and np.asarray(fixed)[sol.valid][-1])
            else:
                ok = sol.valid
                e = 1e3 * ecef_to_enu(sol.xyz[ok] - truth, lat, lon)
                row["epochs"] = round(float(ok.mean()), 4)
                if ok.any():
                    row["rms"] = [round(float(v), 2) for v in np.sqrt(np.mean(e ** 2, axis=0))]
                    row["mean"] = [round(float(v), 2) for v in e.mean(axis=0)]
                    row["p95"] = [round(float(np.percentile(np.hypot(e[:, 0], e[:, 1]), 95)), 2),
                                  round(float(np.percentile(np.abs(e[:, 2]), 95)), 2)]
                    row["fixed"] = round(float(np.asarray(fixed)[ok].mean()), 4) if fixed is not None else None
        except Exception as exc:  # noqa: BLE001 - a crash is a result of this study
            row["error"] = f"{type(exc).__name__}: {exc}"[:300]
            row["traceback"] = traceback.format_exc()[-1500:]
        row["seconds"] = round(time.time() - t0, 1)
        out.append(row)
    return out


def _task(args):
    place, date, names, path = args
    _DATA.clear()
    done = {json.loads(line)["cell"] for line in path.open()} if path.exists() else set()
    for name in names:
        if name in done:
            continue
        rows = measure(name, place, date)
        with path.open("a") as fh:
            fh.write("".join(json.dumps(r) + "\n" for r in rows))
    return place, date


def run(out: Path, jobs: int, only=None, places=None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    tasks = []
    for table, cells in ((STATIONS, CELLS), (BASELINES, RELATIVE_CELLS)):
        names = [n for n in cells if only is None or any(o in n for o in only)]
        tasks += [(p, d, names, out / f"{p}_{d}.jsonl") for i in (0, 1) for p, days in table.items()
                  for d in days[i:i + 1] if names and (places is None or p in places)]
    t0 = time.time()
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for k, (place, date) in enumerate(pool.imap_unordered(_task, tasks, chunksize=1), 1):
            print(f"{k}/{len(tasks)} {place} {date}  {(time.time() - t0) / 60:.0f} min", flush=True)


# ---------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------

def collect(raw: Path) -> dict:
    """Raw results in a compact form: row and mode -> place, day and start -> values.

    Static: errors east, north, up [mm] and 1 if fixed.  Kinematic: RMS east, north, up [mm], share of
    fixed epochs and share of the epochs with a position.  ``None`` stands for a solution that failed.
    """
    out: dict = {}
    for path in sorted(raw.glob("*.jsonl")):
        for line in path.open():
            r = json.loads(line)
            key = " ".join(x for x in (r["place"], r["date"], r["start"]) if x)
            value = None
            if r["mode"].startswith("static") and "enu" in r:
                value = r["enu"] + [int(r["fixed"])]
            elif "rms" in r:
                value = r["rms"] + [r["fixed"], r["epochs"]]
            out.setdefault(r["cell"], {}).setdefault(r["mode"], {})[key] = value
    names = [n for n in (*CELLS, *RELATIVE_CELLS) if n in out]
    return {"version": pygnsslab.__version__, "results": {n: {m: out[n][m] for m in MODES if m in out[n]} for n in names}}


def _statistics(runs: dict) -> dict:
    v = [x for x in runs.values() if x is not None]
    if not v:
        return dict(n=0, failed=len(runs))
    e = np.array([x[:3] for x in v], dtype=float)
    fixed = [x[3] for x in v if x[3] is not None]
    return dict(n=len(v), failed=len(runs) - len(v), rms=np.sqrt(np.mean(e ** 2, axis=0)),
                fixed=float(np.mean(fixed)) if fixed else None, epochs=float(np.mean([x[4] for x in v])) if len(v[0]) > 4 else None)


def table(data: dict) -> str:
    """The table in Markdown."""
    show = lambda q: " / ".join(f"{x:.0f}" if x >= 99.5 else f"{x:.1f}" for x in q)  # noqa: E731
    lines = ["| | static, 24 h | static, 1 h | fixed | as if moving, 24 h | fixed | epochs |", "|---|---:|---:|---:|---:|---:|---:|"]
    for name, modes in data["results"].items():
        s = {m: _statistics(modes[m]) if m in modes else None for m in MODES}
        cells = []
        for m in MODES:
            q = s[m]
            text = "" if q is None else "failed" if q["n"] == 0 else show(q["rms"])
            if q and q["n"] and q["failed"]:
                text += f" ({q['failed']} of {q['n'] + q['failed']} failed)"
            cells.append(text)
        pct = lambda q, k: "" if not q or q.get(k) is None or ("fixed" not in name and "relative" not in name and k == "fixed") \
            else f"{100 * q[k]:.0f} %"  # noqa: E731
        lines.append(f"| {name} | {cells[0]} | {cells[1]} | {pct(s[MODES[1]], 'fixed')} | {cells[2]} | "
                     f"{pct(s[MODES[2]], 'fixed')} | {pct(s[MODES[2]], 'epochs')} |")
    return "\n".join(lines)


def compare(old: dict, new: dict, relative: float = 0.05, absolute: float = 1.0) -> list:
    """Rows that changed by more than 5 % and 1 mm, from the solutions that both tables have.

    Solutions are compared in pairs: ``better`` and ``worse`` count the stations and days whose error
    became smaller or larger by more than 0.1 mm.
    """
    out = []
    for name, modes in new["results"].items():
        for mode, runs in modes.items():
            before = old["results"].get(name, {}).get(mode)
            if before is None:
                continue
            lost = [k for k in runs if runs[k] is None and before.get(k) is not None]
            both = [k for k in runs if runs[k] is not None and before.get(k) is not None]
            if lost:
                out.append(dict(row=name, mode=mode, part="failed", old=0, new=len(lost), better=0, worse=len(lost)))
            if not both:
                continue
            a, b = (np.array([t[k][:3] for k in both], dtype=float) for t in (before, runs))
            for part, f in (("horizontal", lambda e: np.hypot(e[:, 0], e[:, 1])), ("up", lambda e: np.abs(e[:, 2]))):
                x, y = f(a), f(b)
                rx, ry = np.sqrt(np.mean(x ** 2)), np.sqrt(np.mean(y ** 2))
                if abs(ry - rx) > max(relative * rx, absolute):
                    out.append(dict(row=name, mode=mode, part=part, old=round(float(rx), 1), new=round(float(ry), 1),
                                    better=int(np.sum(y < x - 0.1)), worse=int(np.sum(y > x + 0.1))))
    return out


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    a = sub.add_parser("run", help="compute the solutions")
    a.add_argument("--out", type=Path, required=True, help="folder for the raw results; rows that are there are not computed again")
    a.add_argument("--jobs", type=int, default=os.cpu_count())
    a.add_argument("--only", nargs="*", help="only rows whose name contains one of these texts")
    a.add_argument("--places", nargs="*", help="only these stations or baselines")
    a = sub.add_parser("table", help="write the table")
    a.add_argument("raw", type=Path)
    a.add_argument("--json", type=Path)
    a = sub.add_parser("compare", help="what changed between two tables")
    a.add_argument("old", type=Path)
    a.add_argument("new", type=Path)
    args = ap.parse_args(argv)
    if args.command == "run":
        run(args.out, args.jobs, args.only, args.places)
    elif args.command == "table":
        data = collect(args.raw)
        if args.json:
            args.json.write_text(json.dumps(data, separators=(",", ":")).replace("},", "},\n") + "\n")
        print(table(data))
    else:
        rows = compare(*(json.loads(p.read_text()) for p in (args.old, args.new)))
        print("\n".join(f"{r['row']:40s} {r['mode']:15s} {r['part']:10s} {r['old']:8} -> {r['new']:8}  better {r['better']}, worse {r['worse']}"
                        for r in rows) or "no row changed by more than 5 % and 1 mm")


if __name__ == "__main__":
    main()
