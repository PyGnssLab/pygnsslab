"""The online service CSRS-PPP (Natural Resources Canada) compared with pygnsslab and RTKLIB.

    python csrs.py prepare DIR                    the 12 observation files, unchanged; they are uploaded by hand, once static and once kinematic
    python csrs.py run DIR --raw raw --jobs 4     solutions of pygnsslab and RTKLIB for the same files (minutes; continues where it was stopped)
    python csrs.py table DIR --raw raw            writes results/csrs.md and results/csrs.json

``DIR`` holds the results as they come from the service: the folders ``static`` and ``kinematic`` with the unpacked files, in any depth.
"""

import argparse
import json
import multiprocessing as mp
import os
import shutil
import sys
import time
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "accuracy_matrix"))

import numpy as np  # noqa: E402

import compare  # noqa: E402
import matrix  # noqa: E402
import rtklib  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic, geodetic_to_ecef  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io.sinex import read_sinex  # noqa: E402

SERVICE = "CSRS-PPP"
#: name of the row: systems, integers, products, other settings
OWN = {
    "pygnsslab GRE, integers": ("GRE", True, "WUM", {}),
    "pygnsslab GREC, integers": ("GREC", True, "WUM", {}),
    "pygnsslab GE, integers, CODE products": ("GE", True, "COD", {}),
    "pygnsslab GE, float, CODE products": ("GE", False, "COD", {}),
}
#: computed later, to find the reason of the difference; they changed no setting (../kinematic_troposphere)
LATER = {
    "pygnsslab GRE, integers, troposphere as chosen in ../kinematic_troposphere": ("GRE", True, "WUM", dict(zwd_noise=5e-5, estimate_gradients=True)),
    "pygnsslab G, integers, NRCan products": ("G", True, "EMR", {}),
    "pygnsslab G, integers, Wuhan products": ("G", True, "WUM", {}),
    "pygnsslab G, integers, CODE products": ("G", True, "COD", {}),
}
OWN.update(LATER)
RTKLIB = {"RTKLIB 2.4.3 GE, float, CODE products": ("2.4.3", "float"), "RTKLIB-EX GE, float, CODE products": ("EX", "float"),
          "RTKLIB-EX GE, float, CODE products, BIA file": ("EX", "float" + compare.BIA),
          "RTKLIB-EX 2.5.1 GE, float, CODE products": ("EX 2.5.1", "float"), "RTKLIB-EX 2.5.1 GE, float, CODE products, BIA file": ("EX 2.5.1", "float" + compare.BIA)}
MAIN = "pygnsslab GRE, integers"
MODES = {"static": "static 24 h", "kinematic": "smoothed"}


# ---------------------------------------------------------------------------
# files for the service, and its results
# ---------------------------------------------------------------------------

def prepare(folder: Path) -> None:
    dl = Downloader()
    folder.mkdir(parents=True, exist_ok=True)
    for station, days in matrix.STATIONS.items():
        source = Path(dl.obs(station, days[0]))
        shutil.copy(source, folder / source.name)
        print(source.name, f"{source.stat().st_size / 1e6:.1f} MB")


def _degrees(d: str, m: str, s: str) -> float:
    """The sign stands at the degrees, also at ``-0``."""
    return (-1.0 if d.startswith("-") else 1.0) * (abs(float(d)) + float(m) / 60.0 + float(s) / 3600.0)


def read_service(path: Path, kind: str) -> tuple:
    """Epochs, positions [m] and standard deviations north, east, up [m] of a ``.pos`` file: rows ``SCA`` (static, one position) or ``FIN``."""
    wanted, t, xyz, sigma = {"static": "SCA", "kinematic": "FIN"}[kind], [], [], []
    names = None
    for line in path.read_text(encoding="latin1").splitlines():
        f = line.split()
        if line.startswith("DIR"):
            names = f
        elif f and f[0] == wanted:
            v = dict(zip(names, f))
            t.append(np.datetime64(f"{v['YEAR-MM-DD']}T{v['HR:MN:SS.SS']}", "ns"))
            lat, lon = (_degrees(v[f"{c}DD"], v[f"{c}MN"], v[f"{c}SS"]) for c in ("LAT", "LON"))
            xyz.append(geodetic_to_ecef(np.radians(lat), np.radians(lon), float(v["HGT(m)"])))
            sigma.append([float(v[k]) / 1.96 for k in ("SDLAT(95%)", "SDLON(95%)", "SDHGT(95%)")])
    if not t:
        raise ValueError(f"no rows {wanted} in {path}")
    return np.array(t), np.array(xyz), np.array(sigma)


def references(station: str, date: str) -> dict:
    """Coordinates of the day: combination of the IGS, and CODE."""
    dl = matrix._once("dl", Downloader)
    day = np.datetime64(date)
    doy = int((day - day.astype("datetime64[Y]")).astype(int)) + 1
    week = int((day - np.datetime64("1980-01-06")).astype(int)) // 7
    name = f"IGS0OPSSNX_{date[:4]}{doy:03d}0000_01D_01D_CRD.SNX.gz"
    path = dl.http.fetch(f"https://cddis.nasa.gov/archive/gnss/products/{week}/{name}", Path(dl.cache_dir) / "products" / f"{week}" / name)
    return {"IGS": read_sinex(path).coordinates(station), "CODE": matrix.reference(station, date)}


# ---------------------------------------------------------------------------
# solutions
# ---------------------------------------------------------------------------

def solution(row: str, kind: str, station: str, date: str, files: Path) -> tuple:
    """Epochs, positions, standard deviations north, east, up of the other programs."""
    if row in RTKLIB:
        inputs, options = compare.rtklib_files(files, station, date, matrix._once("dl", Downloader))
        version, variant = RTKLIB[row]
        inputs, o = compare.rtklib_row("ppp", "GE", MODES[kind], variant, version, inputs, options, None)
        s = rtklib.solve(inputs, o, program=compare.PROGRAMS[version])
        good = s.quality != 5
        return (s.epochs[good][-1:], s.xyz[good][-1:], None) if kind == "static" else (s.epochs[good], s.xyz[good], None)
    systems, integers, centre, settings = OWN[row]
    s = matrix.solve("ppp", dict(systems=systems, ambiguity_resolution=integers, **settings), centre, kind, station, date)
    lat, lon, _ = ecef_to_geodetic(matrix.reference(station, date))
    turn = np.array([ecef_to_enu(v, lat, lon) for v in np.eye(3)]).T
    if kind == "static":
        return s.epochs[-1:], s.final_xyz[None], np.sqrt(np.diag(turn @ s.final_cov @ turn.T))[None, [1, 0, 2]]
    cov = np.einsum("ij,njk,lk->nil", turn, s.cov[s.valid], turn)
    return s.epochs[s.valid], s.xyz[s.valid], np.sqrt(np.einsum("nii->ni", cov))[:, [1, 0, 2]]


def raw_name(station: str, date: str, row: str, kind: str) -> str:
    return f"{station}_{date}_{row.replace(' ', '_').replace(',', '').replace('../', '')}_{kind}.npz"


def one_station(task) -> str:
    station, date, raw = task
    matrix._DATA.clear()
    for row in (*OWN, *RTKLIB):
        for kind in MODES:
            path = raw / raw_name(station, date, row, kind)
            if path.exists():
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    t, xyz, sigma = solution(row, kind, station, date, raw / "files")
                except Exception as exc:  # noqa: BLE001 - a crash is a result of this study
                    print("FAILED", station, row, kind, f"{type(exc).__name__}: {exc}"[:300], flush=True)
                    continue
            np.savez_compressed(path, t=t, xyz=xyz, sigma=np.full(xyz.shape, np.nan) if sigma is None else sigma)
    return f"{station} {date}"


def run(raw: Path, jobs: int) -> None:
    raw.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=1) as pool:
        for name in pool.imap_unordered(one_station, [(s, d[0], raw) for s, d in matrix.STATIONS.items()], chunksize=1):
            print(name, f"{time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------------------
# evaluation
# ---------------------------------------------------------------------------

def load(folder: Path, raw: Path) -> dict:
    """row -> mode -> station -> epochs, positions, standard deviations."""
    out: dict = {}
    for kind in MODES:
        for station, days in matrix.STATIONS.items():
            found = [p for p in folder.glob(f"{kind}/**/*.pos") if p.name.startswith(station)]
            if len(found) != 1:
                raise SystemExit(f"{station} {kind}: {len(found)} results of the service")
            out.setdefault(SERVICE, {}).setdefault(kind, {})[station] = read_service(found[0], kind)
            for row in (*OWN, *RTKLIB):
                path = raw / raw_name(station, days[0], row, kind)
                if path.exists():
                    d = np.load(path)
                    out.setdefault(row, {}).setdefault(kind, {})[station] = (d["t"], d["xyz"], d["sigma"])
    return out


def errors(data: dict, centre: str) -> dict:
    """row -> mode -> station -> errors east, north, up [mm]."""
    out: dict = {}
    for row, kinds in data.items():
        for kind, stations in kinds.items():
            for station, (t, xyz, _) in stations.items():
                truth = references(station, matrix.STATIONS[station][0])[centre]
                lat, lon, _ = ecef_to_geodetic(truth)
                out.setdefault(row, {}).setdefault(kind, {})[station] = 1e3 * ecef_to_enu(xyz - truth, lat, lon)
    return out


def size(e: np.ndarray) -> np.ndarray:
    """Horizontal and vertical error, and the length of both; the RMS over the epochs if there are several."""
    h, u = np.sqrt(np.mean(e[:, 0] ** 2 + e[:, 1] ** 2)), np.sqrt(np.mean(e[:, 2] ** 2))
    return np.array([h, u, np.hypot(h, u)])


def table(folder: Path, raw: Path) -> tuple:
    data = load(folder, raw)
    lines, numbers = [], {}
    for centre, note in (("IGS", "combined daily solution of the IGS"), ("CODE", "daily solution of CODE")):
        e = errors(data, centre)
        for kind, title in (("static", "Station at rest, 24 hours"), ("kinematic", "A new position every 30 s, smoothed, 24 hours")):
            lines += [f"### {title}; reference: {note}", "",
                      "| | median H / U | RMS E / N / U | worst station H / U |" + ("" if kind == "static" else " half of the epochs below H / U | 95 % of the epochs below H / U | epochs |") + f" closer than {SERVICE} |",
                      "|---|---:|---:|---:|---:|" + ("" if kind == "static" else "---:|---:|---:|")]
            service = np.array([size(e[SERVICE][kind][s]) for s in matrix.STATIONS])
            for row in e:
                got = e[row].get(kind, {})
                s = np.array([size(got[x]) if x in got else [np.nan] * 3 for x in matrix.STATIONS])
                rms = np.sqrt(np.mean([np.mean(v ** 2, axis=0) for v in got.values()], axis=0))
                cells = [f"**{row}**" if row in (SERVICE, MAIN) else row, " / ".join(f"{v:.1f}" for v in np.nanmedian(s[:, :2], axis=0)),
                         " / ".join(f"{v:.1f}" for v in rms), " / ".join(f"{v:.1f}" for v in np.nanmax(s[:, :2], axis=0))]
                if kind == "kinematic":
                    for q in (50, 95):
                        part = np.median([[np.percentile(np.hypot(v[:, 0], v[:, 1]), q), np.percentile(np.abs(v[:, 2]), q)] for v in got.values()], axis=0)
                        cells.append(" / ".join(f"{v:.1f}" for v in part))
                    cells += [f"{100 * np.mean([len(v) for v in got.values()]) / 2880:.1f} %"]
                closer = [int(np.sum(s[:, i] < service[:, i])) for i in (0, 1)]
                cells.append("" if row == SERVICE else f"{closer[0]} / {closer[1]} of {len(got)}")
                lines.append("| " + " | ".join(cells) + " |")
                numbers.setdefault(centre, {}).setdefault(kind, {})[row] = {
                    x: dict(rms=[round(float(v), 2) for v in np.sqrt(np.mean(got[x] ** 2, axis=0))], mean=[round(float(v), 2) for v in got[x].mean(axis=0)], epochs=len(got[x])) for x in got}
            lines.append("")
    e = errors(data, "IGS")
    lines += [f"### Station by station, reference: IGS; {SERVICE} | {MAIN}, H / U [mm]", "", "| | static | | as if moving | |", "|---|---:|---:|---:|---:|"]
    for x in matrix.STATIONS:
        lines.append(f"| {x} | " + " | ".join(" / ".join(f"{v:.1f}" for v in size(e[r][k][x])[:2]) for k in MODES for r in (SERVICE, MAIN)) + " |")
    lines += ["", f"### Difference from {SERVICE}, without a reference [mm]", "", "| | static, RMS E / N / U | as if moving, RMS E / N / U | as if moving, without the mean of the day |", "|---|---:|---:|---:|"]
    for row in (*OWN, *RTKLIB):
        cells, free = [], []
        for kind in MODES:
            d2 = []
            for x in matrix.STATIONS:
                if x not in data[row].get(kind, {}):
                    continue
                (t1, p1, _), (t2, p2, _) = data[SERVICE][kind][x], data[row][kind][x]
                if kind == "static":
                    i = j = np.array([0])
                else:
                    _, i, j = np.intersect1d(t1.astype("datetime64[s]"), t2.astype("datetime64[s]"), return_indices=True)
                lat, lon, _ = ecef_to_geodetic(p1[0])
                d = 1e3 * ecef_to_enu(p2[j] - p1[i], lat, lon)
                d2.append(np.mean(d ** 2, axis=0))
                if kind == "kinematic":
                    free.append(d.var(axis=0))
            cells.append(" / ".join(f"{v:.1f}" for v in np.sqrt(np.mean(d2, axis=0))))
        lines.append(f"| {row} | " + " | ".join(cells) + " | " + " / ".join(f"{v:.1f}" for v in np.sqrt(np.mean(free, axis=0))) + " |")
    lines += ["", "### Errors divided by the standard deviation that the program states (1 would be right), RMS over E, N, U", "", "| | static | as if moving | as if moving: epochs beyond 3 sigma (0.3 % expected) |", "|---|---:|---:|---:|"]
    for row in (SERVICE, *OWN):
        cells, far = [], []
        for kind in MODES:
            q = np.concatenate([(e[row][kind][x] / (1e3 * data[row][kind][x][2][:, [1, 0, 2]])) for x in e[row][kind]])
            cells.append(f"{np.sqrt(np.mean(q ** 2)):.1f}")
            far = 100 * np.mean(np.abs(q) > 3)
        lines.append(f"| {row} | " + " | ".join(cells) + f" | {far:.1f} % |")
    return "\n".join(lines) + "\n", numbers


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("prepare", "run", "table"))
    a.add_argument("folder", type=Path)
    a.add_argument("--raw", type=Path, default=Path("raw_csrs"))
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--ex", default="rnx2rtkp-ex", help="program of RTKLIB-EX, development version; its name must end with -ex")
    a.add_argument("--ex-release", default="rnx2rtkp-2.5.1-ex", help="the same of the release 2.5.1")
    args = a.parse_args()
    compare.PROGRAMS.update({"EX": args.ex, "EX 2.5.1": args.ex_release})
    if args.step == "prepare":
        prepare(args.folder)
    elif args.step == "run":
        run(args.raw, args.jobs)
    else:
        text, numbers = table(args.folder, args.raw)
        (HERE / "results").mkdir(exist_ok=True)
        (HERE / "results" / "csrs.md").write_text(text)
        (HERE / "results" / "csrs.json").write_text(json.dumps(numbers, separators=(",", ":")) + "\n")
        print(text)
