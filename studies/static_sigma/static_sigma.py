"""Errors of static PPP against the standard deviations that are given with the positions.

    python static_sigma.py measure development --out raw      # 20 minutes with four processes; continues where it was stopped
    python static_sigma.py measure validation --out raw
    python static_sigma.py table development --out raw        # writes results/development.txt

See the rules in README.md.
"""

import argparse
import json
import multiprocessing as mp
import os
import sys
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "accuracy_matrix"))

import matrix  # noqa: E402
import numpy as np  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic, enu_rotation  # noqa: E402
from pygnsslab.download import DownloadError  # noqa: E402
from pygnsslab.io.sinex import read_sinex  # noqa: E402
from pygnsslab.positioning.realistic import ErrorModel  # noqa: E402

GROUPS = {
    "development": {
        "2026-06-15": "ASIR AXPV BRST COCO FAA1 GOPE HELG HOB2 JOZE KERG KRGG METG MNKW NRC1 NYA1 PALB PASA PTVL ROVE SCOA SUTH TREU VIS0 WSRT WUHN ZIM2",
        "2025-01-15": "ABMF CEDU COCO FRDN HOB2 INEG MAS1 MERS NRMD NTUS PTVL RAEG STR1 USUD",
    },
    "validation": {
        "2026-10-13": "BIK0 BRUX HARB HOFN ISTA JOG2 KIRU KOUR LPGS MATE MGUE NKLG OUS2 POTS PTBB REYK RIO2 TASH TIT2 UNSA URUM VOIM WARN WTZR",
        "2026-11-20": "BIK0 BRUX HARB HOFN ISTA JOG2 KIRU KOUR LPGS MATE MGUE NKLG OUS2 POTS PTBB REYK RIO2 TASH TIT2 UNSA URUM VOIM WARN WTZR",
    },
}
#: length of a session [h]: starts [h]
#: other sampling intervals [s]: the sessions computed with them
THINNED = {120: {4: (0, 8, 16), 24: (0,)}, 300: {4: (0, 8, 16), 24: (0,)}}
#: other settings, only looked at in the validation: engine, settings, products
OTHER = {
    "G": ("ppp", dict(systems="G", ambiguity_resolution=True), "COD"),
    "GREC": ("ppp", dict(systems="GREC", ambiguity_resolution=True), "WUM"),
    "uncombined": ("ppp-uc", dict(systems="GE", fix_final=True), "COD"),
}
SHORT = {1: (1, 13), 4: (0, 12), 24: (0,)}
SESSIONS = {1: range(1, 24, 3), 2: range(1, 24, 4), 4: range(0, 24, 4), 8: range(0, 24, 8), 24: (0,)}


def reference(station: str, date: str):
    """Position of the station in the daily solution of CODE, else in that of the European network, else None.

    Not ``pipeline.reference_position``: that one falls back to the reference frame IGS20, extrapolated for years, which is wrong by
    6 cm for ISTA."""
    dl = matrix._once("dl", matrix.Downloader)
    for source in (dl.sinex, dl.euref_sinex):
        try:
            xyz = read_sinex(source(date)).coordinates(station)
        except (DownloadError, ValueError):
            continue
        if xyz is not None:
            return xyz
    return None


def measure(task) -> str:
    """All sessions of one station and day: errors and covariances (east, north, up) in millimetres."""
    station, date, out, special = task
    if out.exists():
        return f"{out.stem} (done)"
    warnings.simplefilter("ignore")
    matrix._DATA.clear()
    rows = []
    try:
        truth = reference(station, date)
        if truth is None:
            raise ValueError("no daily solution")
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(truth))
        r = enu_rotation(lat, lon)
        for hours, starts in (THINNED[special] if special in THINNED else SHORT if special in OTHER else SESSIONS).items():
            for h in starts:
                window = tuple(np.datetime64(date) + np.timedelta64(int(60 * m), "m") for m in (h, h + hours)) if hours < 24 else None
                engine, settings, centre = OTHER.get(special, ("ppp", dict(systems="GE", ambiguity_resolution=True, interval=special), "COD"))
                sol = matrix.solve(engine, settings, centre, "static", station, date, window)
                if sol.final_xyz is None:
                    rows.append(dict(hours=hours, start=h, failed=True))
                    continue
                row = dict(hours=hours, start=h, epochs=int(sol.valid.sum()), satellites=float(np.mean(sol.n_sat[sol.valid])), rms=float(np.nanmedian(sol.rms)))
                row["fixed"] = bool(sol.info.get("final_fixed", False))
                for name, xyz, cov in (("float", sol.info.get("float_final_xyz"), sol.info.get("float_final_cov")), ("final", sol.final_xyz, sol.final_cov)):
                    if xyz is None:
                        continue
                    row[name] = [round(float(v), 3) for v in 1e3 * ecef_to_enu(xyz - truth, lat, lon)]
                    if cov is not None:
                        row[name + "_cov"] = [[float(f"{v:.5g}") for v in line] for line in 1e6 * r @ cov @ r.T]
                rows.append(row)
    except Exception as exc:  # noqa: BLE001 - a station without data or products is named, not hidden
        rows.append(dict(error=f"{type(exc).__name__}: {exc}"[:200]))
    out.write_text(json.dumps(dict(station=station, date=date, sessions=rows)))
    return f"{out.stem} {len(rows)}" + (f" {rows[-1]['error']}" if "error" in rows[-1] else "")


def load(group: str, raw: Path, special=None) -> list:
    out = []
    for date, names in GROUPS[group].items():
        for s in names.split():
            f = raw / f"{s}_{date}{f'_{special}' if special else ''}.json"
            if f.exists():
                d = json.loads(f.read_text())
                out += [dict(r, station=s, date=date) for r in d["sessions"]]
    return out


def ratios(use, interval: float, hours: float) -> tuple:
    """Errors [mm], formal and realistic standard deviations [mm] of sessions of one length."""
    m = ErrorModel()
    e, v = np.array([u[0] for u in use]), np.array([np.diag(u[1]) for u in use])
    slow = 1e6 * np.array(m.slow) ** 2 / (1.0 + min(3600.0 * hours, m.longest) / m.slow_time)
    return e, np.sqrt(v), np.sqrt(max(1.0, m.correlation_time / interval) * v + slow)


def table(group: str, raw: Path) -> str:
    rows = load(group, raw)
    lines = [f"{group}: {len({(r['station'], r['date']) for r in rows if 'hours' in r})} station-days.  RMS of the errors [mm], errors divided by the formal and by the realistic standard deviation (RMS), and the share",
             "within two realistic standard deviations; east / north / up", ""]
    for special in (None, *(THINNED if group == "development" else OTHER)):
        rows, name = load(group, raw, special), f"every {special} s" if special in THINNED else special or "GPS+Galileo"
        for kind in ("integers", "float"):
            for hours in SESSIONS:
                use = [r for r in rows if r.get("hours") == hours and "final" in r]
                if kind == "integers":
                    use = [(r["final"], r["final_cov"]) for r in use if r["fixed"]]
                else:
                    use = [(r["float"], r["float_cov"]) for r in use if "float_cov" in r]
                if len(use) < 5:
                    continue
                e, formal, real = ratios(use, float(special) if special in THINNED else 30.0, hours)
                f = lambda v, w: " / ".join(f"{x:{w}}" for x in v)  # noqa: E731
                rms = lambda v: np.sqrt(np.mean(v ** 2, axis=0))  # noqa: E731
                lines.append(f"{name:12s} {kind:8s} {hours:2d} h  n {len(use):4d}   RMS {f(rms(e), '5.1f')}   formal {f(rms(e / formal), '4.1f')}   realistic {f(rms(e / real), '4.2f')}"
                             f"   within {f(100 * np.mean(np.abs(e / real) < 2, axis=0), '3.0f')} %  (formal {f(100 * np.mean(np.abs(e / formal) < 2, axis=0), '3.0f')} %)")
        lines.append("")
    bad = sorted({f"{r['station']} {r['date']}: {r['error']}" for r in load(group, raw) if "error" in r})
    return "\n".join(lines + bad).rstrip()


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("measure", "table"))
    a.add_argument("group", choices=list(GROUPS))
    a.add_argument("--out", type=Path, default=Path("raw"))
    a.add_argument("--jobs", type=int, default=4)
    args = a.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.step == "measure":
        tasks = [(s, d, args.out / f"{s}_{d}{f'_{i}' if i else ''}.json", i) for i in (None, *(THINNED if args.group == "development" else OTHER))
                 for d, names in GROUPS[args.group].items() if i not in OTHER or d == "2026-10-13" for s in names.split()]
        with mp.get_context("fork").Pool(args.jobs, maxtasksperchild=4) as pool:
            for k, name in enumerate(pool.imap_unordered(measure, tasks, chunksize=1), 1):
                print(f"{k}/{len(tasks)} {name}", flush=True)
    else:
        text = table(args.group, args.out)
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / f"{args.group}.txt").write_text(text + "\n")
        print(text)
