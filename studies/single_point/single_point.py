"""Three questions about the position from the code (README.md).

    python single_point.py errors choice|check         a wrong code in real epochs: is it found?
    python single_point.py days                        real days to which no error was added
    python single_point.py drives --ppc DIR --austin DIR    drives through cities (folders of ../gnss_ins)
    python single_point.py antenna                     precise orbits with and without the offsets of the antennas
    python single_point.py orbits                      the offsets in the products, without any receiver
    python single_point.py beidou                      many wrong satellites: clocks of BeiDou-2 in products of Wuhan
    python single_point.py ionosphere                  the broadcast model without its coefficients

Each takes one to three minutes with four processes and prints the table that is kept in results/.
The products of Wuhan (``antenna``, last rows, ``orbits`` and ``beidou``) need an Earthdata login.
"""

import argparse
import multiprocessing as mp
import os
import sys
import warnings
from contextlib import contextmanager
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.constants import C  # noqa: E402
from pygnsslab.coords import ecef_to_geodetic, enu_rotation  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io.rinex_obs import ObsData, SystemObs  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning import spp as engine  # noqa: E402
from pygnsslab.positioning.spp import SPPConfig, spp  # noqa: E402

#: the rule was chosen with the first set and with the drives through Tokyo and Nagoya, and then tested with the second and with Austin
ERRORS = {"choice": {"2026-10-13": "HARB KOUR LPGS REYK", "2026-06-15": "HOB2 COCO"},
          "check": {"2026-11-16": "BRST MGUE RIO2 YEL2 REUN", "2025-01-15": "CEDU FRDN INEG NTUS USUD NRMD", "2026-12-09": "CUSV"}}
DAYS = {"2026-10-13": "HARB KOUR LPGS REYK BRUX MIZU TASH VOIM", "2026-06-15": "HOB2 COCO NKLG KIRU PTVL WSRT THTI GUAM"}
ANTENNA = [
    ("G", "COD0OPSFIN", "2026-10-13", "ACRG BRUX HARB HOFN ISTA JOG2 KIRU KOUR LPGS MATE MGUE MIZU NKLG NYA2 ONSA OUS2 POTS PTBB REYK RIO2 SPT0 SUTM TASH UNSA "
                                      "URUM VIS0 VOIM WARN WTZR"),
    ("G", "COD0OPSFIN", "2026-12-09", "CUSV SUTH BSHM HRAO GMSD NTUS DGAR ALIC KIRI LAUT"),
    ("GRE", "COD0OPSFIN", "2026-06-15", "BRST COCO DLF1 FAA1 HOB2 HOFN KERG KIRU KOUR NKLG NRC1 PTVL REYK SUTM THTI WTZR"),
    ("E", "COD0OPSFIN", "2026-10-13", "BRUX HARB KOUR MIZU NKLG OUS2 REYK TASH"),
    ("C", "WUM0MGXRAP", "2026-10-13", "BRUX HARB KOUR MIZU NKLG OUS2 REYK TASH"),
    ("GREC", "WUM0MGXRAP", "2026-10-13", "BRUX HARB KOUR MIZU NKLG OUS2 REYK TASH"),
]
BEIDOU = {"2026-01-21": "DLF1 KIR0 ALIC", "2026-04-08": "ARHT", "2026-07-29": "DLF1", "2026-10-13": "BRUX", "2026-10-21": "MIZU"}
IONOSPHERE = {"2026-10-13": "HARB KOUR REYK BRUX MIZU TASH VOIM NKLG", "2026-12-09": "CUSV NTUS LAUT ALIC", "2025-01-15": "CEDU FRDN INEG USUD"}
#: name, SPPConfig.outlier_test, minimum difference, limit in metres applied to the residual instead of the error
TESTS = [("residual", "residual", 1.0, False), ("standardised residual", "redundancy", -np.inf, True),
         ("the same, limit for the error", "redundancy", -np.inf, False), ("redundancy", "redundancy", 1.0, False)]


def places(table: dict) -> list:
    return [(s, d) for d, stations in table.items() for s in stations.split()]


def rms3(e) -> float:
    return float(np.sqrt(np.mean(np.sum(np.square(e), axis=1))))


def load(station: str, date: str, every: float, systems: str = "GREC"):
    """Observations, broadcast ephemerides and the position of the antenna reference point."""
    warnings.simplefilter("ignore")
    dl = Downloader()
    obs = io.read_rinex_obs(dl.obs(station, date)).select(interval=every, systems=systems)
    nav = io.read_rinex_nav(dl.nav(date))
    marker = pipeline.reference_position(station, date, dl)
    axes = enu_rotation(*(float(v) for v in ecef_to_geodetic(marker)[:2]))
    h, e, n = obs.header.antenna_delta
    return obs, nav, BroadcastEphemeris(nav), marker + np.array([e, n, h]) @ axes, axes


@contextmanager
def outlier_test(difference: float, limit_for_residual: bool):
    """Variants of the test that the software does not offer."""
    old = engine._SEPARATION, engine._standardised
    engine._SEPARATION = difference
    if limit_for_residual:
        engine._standardised = lambda v, *a: (old[1](v, *a)[0], v)
    yield
    engine._SEPARATION, engine._standardised = old


# ---------------------------------------------------------------------------
# a wrong code
# ---------------------------------------------------------------------------

def cases_as_epochs(obs: ObsData, cases: list) -> ObsData:
    """Observations whose epochs are the cases (epoch, satellites, {satellite: error of its codes})."""
    out = {}
    for s, t in obs.systems.items():
        row = {(int(k), str(t.sats[j])): i for i, (k, j) in enumerate(zip(t.epoch_idx, t.sat_idx))}
        which = [(n, row[k, x], err.get(x, 0.0)) for n, (k, sats, err) in enumerate(cases) for x in sats if x[0] == s]
        if not which:
            continue
        epoch, rows, error = (np.array(x) for x in zip(*which))
        values = t.values[rows].copy()
        values[:, [c[0] == "C" for c in t.codes]] += error[:, None]
        out[s] = SystemObs(s, t.codes, t.sats, epoch, t.sat_idx[rows], values, t.lli[rows], t.ssi[rows])
    k = [c[0] for c in cases]
    return ObsData(obs.header, obs.epochs[k], obs.epoch_flags[k], obs.clock_offsets[k], out)


def usable(obs, eph, position, mask: float = 10.0) -> list:
    """Satellites above the elevation mask at every epoch."""
    from pygnsslab.coords import azimuth_elevation

    out = [[] for _ in range(obs.n_epochs)]
    for s, t in obs.systems.items():
        two = [[j for j, c in enumerate(t.codes) if c[:2] == f"C{b}"] for b in {"G": "12", "R": "12", "E": "15", "C": "26"}[s]]
        good = np.all([np.isfinite(t.values[:, j]).any(axis=1) if j else np.zeros(len(t), bool) for j in two], axis=0)
        for k in range(obs.n_epochs):
            sats = [str(t.sats[j]) for j in t.sat_idx[good & (t.epoch_idx == k)]]
            if sats:
                pos, clk = eph.state(sats, obs.epochs[k], -0.075)
                up = np.degrees(azimuth_elevation(position, pos)[1])
                out[k] += [x for x, e, c in zip(sats, up, clk) if np.isfinite(c) and e > mask + 1.0]
    return out


def errors_task(task):
    station, date, systems, ionosphere, counts, sizes, n_bad = task
    obs, nav, eph, position, _ = load(station, date, 7200.0, systems)
    rng = np.random.default_rng([sum(map(ord, station)), int(date.replace("-", "")), n_bad])
    cases, meta = [], []
    for k, above in enumerate(usable(obs, eph, position)):
        for n in counts:
            if len(above) < n:
                continue
            sats = sorted(rng.choice(sorted(above), n, replace=False).tolist())
            bad = [(s,) for s in sats] if n_bad == 1 else [tuple(rng.choice(sats, n_bad, replace=False).tolist()) for _ in range(6)]
            clean = len(cases)
            cases.append((k, sats, {}))
            for b in bad:
                without = len(cases)
                cases.append((k, [s for s in sats if s not in b], {}))
                for size in sizes:
                    meta.append((n, size, clean, without, len(cases)))
                    cases.append((k, sats, {s: float(size * rng.choice([-1, 1])) for s in b}))
    data, rows = cases_as_epochs(obs, cases), []
    for name, test, difference, old_limit in TESTS:
        with outlier_test(difference, old_limit):
            sol = spp(data, eph, nav, SPPConfig(systems=systems, ionosphere=ionosphere, outlier_test=test), initial_position=position)
        error, flag = np.linalg.norm(sol.xyz - position, axis=1), sol.extra.get("unresolved_outlier", np.zeros(len(cases), bool))
        sigma = np.sqrt(np.sum(sol.sigma ** 2, axis=1))
        for n, size, clean, without, i in meta:
            if error[clean] < 8.0:                               # the epoch is good without the error
                same = np.linalg.norm(sol.xyz[i] - sol.xyz[without]) < 1e-3 and sol.n_sat[i] == sol.n_sat[without]
                rows.append((name, n, size, error[i], same, n - sol.n_sat[i] if sol.valid[i] else -1, flag[i], sigma[i]))
    return rows


def errors(which: str, jobs: int) -> None:
    plan = [("G", "iono-free", (5, 6, 7, 8, 9), (30.0, 60.0), 1), ("G", "klobuchar", (5, 6, 7, 8, 9), (15.0, 30.0), 1), ("G", "iono-free", (7, 8, 9), (60.0,), 2),
            ("R", "iono-free", (6, 7), (60.0,), 1), ("GE", "iono-free", (7, 8, 10, 12), (30.0, 60.0), 1), ("GREC", "iono-free", (10, 12, 16), (60.0,), 2)]
    print("'good': position within 8 m; 'right': exactly the bad satellites removed; 'wrong': another one removed; 'open': marked as unresolved [% of the cases]")
    print("'hidden': error above 10 m and above five times the standard deviation of the solution [%]")
    for systems, ionosphere, counts, sizes, n_bad in plan:
        with mp.get_context("fork").Pool(jobs) as pool:
            rows = [r for x in pool.imap_unordered(errors_task, [(s, d, systems, ionosphere, counts, sizes, n_bad) for s, d in places(ERRORS[which])]) for r in x]
        for size in sizes:
            print(f"\n{systems}, {ionosphere}, {n_bad} bad satellite{'s' * (n_bad > 1)}, {size:.0f} m")
            for n in counts:
                for name, *_ in TESTS:
                    x = [r for r in rows if r[:3] == (name, n, size)]
                    if not x:
                        continue
                    e, same, gone, flag, sigma = (np.array(v) for v in zip(*(r[3:] for r in x)))
                    ok = np.isfinite(e)
                    part = (np.where(ok, e, 1e9) < 8.0, same, (gone > 0) & ~same, flag, ok & (np.nan_to_num(e) > 10.0) & (np.nan_to_num(e) > 5 * np.nan_to_num(sigma)))
                    print(f"  {n:2d} satellites  {name:30s} cases {len(x):5d}  " + "  ".join(f"{w} {100 * np.mean(p):5.1f}" for w, p in zip(("good", "right", "wrong", "open", "hidden"), part)))


def days_task(task):
    station, date, systems, ionosphere = task
    obs, nav, eph, position, _ = load(station, date, 300.0, systems)
    sols = [spp(obs, eph, nav, SPPConfig(systems=systems, ionosphere=ionosphere, outlier_test=t)) for t in ("residual", "redundancy")]
    return [(np.linalg.norm(s.xyz - position, axis=1), s.n_sat, s.extra.get("unresolved_outlier", np.zeros(obs.n_epochs, bool))) for s in sols]


def days(jobs: int) -> None:
    for systems, ionosphere in (("G", "iono-free"), ("G", "klobuchar"), ("R", "iono-free"), ("GREC", "iono-free")):
        with mp.get_context("fork").Pool(jobs) as pool:
            rows = pool.map(days_task, [(s, d, systems, ionosphere) for s, d in places(DAYS)], chunksize=1)
        for i, name in enumerate(("residual", "redundancy")):
            e, n, flag = (np.concatenate([r[i][k] for r in rows]) for k in range(3))
            e = e[np.isfinite(e)]
            print(f"{systems:4s} {ionosphere:9s} {name:10s}  epochs {e.size}  3D error: RMS {np.sqrt(np.mean(e ** 2)):.3f}  median {np.median(e):.3f}  largest {e.max():.1f} m"
                  f"   satellites used {n.sum()}   unresolved {flag.sum()}")
        same = [np.array_equal(r[0][0], r[1][0], equal_nan=True) for r in rows]
        print(f"     station-days with the same positions: {sum(same)} of {len(same)}")


# ---------------------------------------------------------------------------
# drives
# ---------------------------------------------------------------------------

def drive_task(task):
    name, folder, systems, ionosphere, test = task
    warnings.simplefilter("ignore")
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "gnss_ins"))
    if name == "austin":
        import texcup
        d = texcup.load(Path(folder))
        obs, eph, nav, ref = d["rover"].select(interval=3.0), d["nav"], io.read_rinex_nav(Downloader().nav(texcup.DATE)), d["reference"]
    else:
        import ppc
        here = Path(folder) / name
        obs, nav, ref = io.read_rinex_obs(here / "rover.obs").select(interval=3.0), io.read_rinex_nav(here / "base.nav"), ppc.reference(here)
        eph = BroadcastEphemeris(nav)
    _, test, difference, old_limit = next(t for t in TESTS if t[0] == test)
    with outlier_test(difference, old_limit):
        sol = spp(obs, eph, nav, SPPConfig(systems=systems, ionosphere=ionosphere, outlier_test=test), initial_position=ref.xyz[0])
    at, seconds = np.empty((obs.n_epochs, 3)), lambda t: (t - ref.epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
    for k in range(3):
        at[:, k] = np.interp(seconds(sol.epochs), seconds(ref.epochs), ref.xyz[:, k], left=np.nan, right=np.nan)
    return np.linalg.norm(sol.xyz - at, axis=1), np.sqrt(np.sum(sol.sigma ** 2, axis=1)), sol.extra.get("unresolved_outlier", np.zeros(obs.n_epochs, bool))


def drives(ppc: Path, austin: Path, jobs: int) -> None:
    groups = {"Tokyo and Nagoya": [(f"{c}/run{r}", ppc) for c in ("tokyo", "nagoya") for r in (1, 2, 3)] if ppc else [], "Austin": [("austin", austin)] if austin else []}
    for group, runs in groups.items():
        for systems, ionosphere in (("G", "iono-free"), ("G", "klobuchar"), ("GRE", "iono-free"), ("GRE", "klobuchar")) if runs else ():
            print(f"\n{group}, {systems}, {ionosphere}")
            for name, *_ in TESTS:
                with mp.get_context("fork").Pool(jobs) as pool:
                    rows = pool.map(drive_task, [(r, str(f), systems, ionosphere, name) for r, f in runs], chunksize=1)
                e, s, flag = (np.concatenate(x) for x in zip(*rows))
                ok = np.isfinite(e)
                e, s, flag = e[ok], s[ok], flag[ok]
                print(f"  {name:30s} epochs {e.size:5d}  3D error: median {np.median(e):5.2f}  95 % {np.percentile(e, 95):6.1f}  RMS {np.sqrt(np.mean(e ** 2)):6.1f} m   above 30 m: "
                      f"{100 * np.mean(e > 30):4.1f} %, not marked {100 * np.mean((e > 30) & ~flag):4.1f} %   marked {100 * flag.mean():4.1f} %")


# ---------------------------------------------------------------------------
# antennas of the satellites
# ---------------------------------------------------------------------------

class FirstBand:
    """Calibrations in which the second band has the offset of the first."""

    def __init__(self, antex):
        self.antex = antex

    def satellite(self, sat, epoch):
        a = self.antex.satellite(sat, epoch)
        if a is None:
            return None
        first = {"G": "01", "R": "01", "E": "01", "C": "02"}[sat[0]]
        return type("Antenna", (), {"resolve": lambda s, c: c, "pco": lambda s, c: a.pco(sat[0] + first)})()


def products(date: str, line: str):
    dl = Downloader()
    f = pipeline.resolve_products(date, "GREC", True, line[:3], line[4:7], line[7:], dl)[0] if line.startswith("WUM") else dl.ppp_products(date, line[:3], line[4:7], line[7:], True)
    return pipeline.load_products(f["sp3"], f["clk"], f["antex"], f["bias"])


def antenna_task(task):
    station, date, systems, line = task
    obs, nav, eph, position, axes = load(station, date, 300.0, systems)
    p, cfg = products(date, line), SPPConfig(systems=systems, ionosphere="iono-free")
    receiver = p.antex.receiver(obs.header.antenna_type)        # the position from the code belongs to its phase centre
    if receiver is not None:
        north, east, up = 2.546 * receiver.pco("G01") - 1.546 * receiver.pco("G02")
        position = position + np.array([east, north, up]) @ axes
    sols = [spp(obs, eph, nav, cfg), spp(obs, p.ephemeris, nav, cfg, bias=p.bias)]
    sols += [spp(obs, p.ephemeris, nav, cfg, bias=p.bias, antex=a) for a in (FirstBand(p.antex), p.antex)]
    good = np.all([s.valid for s in sols], axis=0)
    return station, [(s.xyz[good] - position) @ axes.T for s in sols]


def antenna(jobs: int) -> None:
    names = ("broadcast", "precise, no offsets", "precise, offsets of the first band", "precise, offsets (antex=)")
    for systems, line, date, stations in ANTENNA:
        with mp.get_context("fork").Pool(jobs) as pool:
            rows = pool.map(antenna_task, [(s, date, systems, line) for s in stations.split()], chunksize=1)
        print(f"\n{systems}, {line}, {date}, {len(rows)} stations, ionosphere-free, RMS of the 3D error [m]")
        each = np.array([[rms3(e) for e in r[1]] for r in rows])
        for i, name in enumerate(names):
            e = np.concatenate([r[1][i] for r in rows])
            e, n, u = np.sqrt(np.mean(e ** 2, axis=0))
            print(f"  {name:35s} all {np.sqrt(np.mean(np.concatenate([np.sum(r[1][i] ** 2, axis=1) for r in rows]))):5.2f}   E {e:4.2f} N {n:4.2f} U {u:4.2f}   median station {np.median(each[:, i]):4.2f}")
        print(f"  better with the offsets than without: {np.sum(each[:, 3] < each[:, 1])} of {len(rows)};  better than broadcast: without {np.sum(each[:, 1] < each[:, 0])}, with {np.sum(each[:, 3] < each[:, 0])}")
        if len(rows) <= 10 and systems == "G":
            for r, x in zip(rows, each):
                print(f"    {r[0]}  " + "  ".join(f"{v:4.2f}" for v in x))


def orbits() -> None:
    """Distance from the products minus distance from the broadcast message, mean of a day for every satellite."""
    date = "2026-10-13"
    nav, epochs = BroadcastEphemeris(io.read_rinex_nav(Downloader().nav(date))), np.datetime64(date, "ns") + np.arange(4, 92) * np.timedelta64(900, "s")
    bands = {"G": (1575.42e6, 1227.60e6, "C1W", "C2W", "G01", "G02"), "E": (1575.42e6, 1176.45e6, "C1C", "C5Q", "E01", "E05"), "C": (1561.098e6, 1268.52e6, "C2I", "C6I", "C02", "C06")}
    for system, line in (("G", "COD0OPSFIN"), ("E", "COD0OPSFIN"), ("G", "WUM0MGXRAP"), ("C", "WUM0MGXRAP")):
        p, (f1, f2, c1, c2, a1, a2) = products(date, line), bands[system]
        a = f1 ** 2 / (f1 ** 2 - f2 ** 2)
        sats = [s for s in (f"{system}{i:02d}" for i in range(1, 64)) if nav.has(s) and p.ephemeris.has(s) and p.antex.satellite(s, epochs[0]) is not None]
        d, n = np.full((epochs.size, len(sats)), np.nan), len(sats)
        for k, t in enumerate(epochs):
            (xb, cb), (xp, cp) = nav.state(sats, t), p.ephemeris.state(sats, t)
            delay = a * nav.group_delays(sats, t, np.full(n, f1), np.array([c1] * n)) + (1 - a) * nav.group_delays(sats, t, np.full(n, f2), np.array([c2] * n))
            d[k] = np.linalg.norm(xp, axis=1) - np.linalg.norm(xb, axis=1) - C * (cp - cb + delay)     # of a user below the satellite
        osb = [[p.bias.code_osb(s, c, epochs[0], "lenient") for c in (c1, c2)] for s in sats]
        d += [np.nan if None in o else a * o[0] + (1 - a) * o[1] for o in osb]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                       # satellites without a bias
            d = np.nanmean(d - np.nanmedian(d, axis=1)[:, None], axis=0)
        antennas = [p.antex.satellite(s, epochs[0]) for s in sats]
        z = np.array([a * x.pco(a1)[2] + (1 - a) * x.pco(a2)[2] for x in antennas])
        ok, kind = np.isfinite(d) & (np.abs(d) < 15), np.array([x.type.strip() for x in antennas])
        print(f"\n{system}, {line}, {date}: {ok.sum()} satellites, standard deviation of the differences {d[ok].std():.2f} m, after subtracting the offsets {np.std((d - z)[ok]):.2f} m, "
              f"correlation with the offsets {np.corrcoef(d[ok], z[ok])[0, 1]:.2f}")
        for t in sorted(set(kind)):
            m = ok & (kind == t)
            if m.any():
                first = np.array([x.pco(a1)[2] for x in antennas])[m]
                print(f"  {t:20s} {m.sum():2d} satellites  offset, first band {first.min():.2f} to {first.max():.2f}, ionosphere-free {z[m].min():.2f} to {z[m].max():.2f} m   "
                      f"difference {d[m].mean():+.2f} (satellites {d[m].min():+.2f} to {d[m].max():+.2f}), after subtracting {np.mean((d - z)[m]) - np.mean((d - z)[ok]):+.2f} m")


# ---------------------------------------------------------------------------
# many wrong satellites
# ---------------------------------------------------------------------------

def beidou_task(task):
    from pygnsslab.coords import azimuth_elevation
    from pygnsslab.models.satellite import sagnac_rotate
    from pygnsslab.positioning.observables import select_signals

    station, date = task
    obs, _, _, position, _ = load(station, date, 600.0)
    p, sig = products(date, "WUM0MGXRAP"), select_signals(obs, "C")
    a = sig.freq[:, 0] ** 2 / (sig.freq[:, 0] ** 2 - sig.freq[:, 1] ** 2)
    sats, code, offset = [str(s) for s in sig.sats], a * sig.code[:, :, 0] + (1 - a) * sig.code[:, :, 1], []
    second = np.array([int(s[1:]) <= 16 for s in sats])                     # C01 to C16: BeiDou-2
    for k, t in enumerate(obs.epochs):
        way = -np.nan_to_num(code[k], nan=2.4e7) / C
        pos, clk = p.ephemeris.state(sats, t, way)
        pos = sagnac_rotate(pos, np.linalg.norm(pos - position, axis=1) / C)
        v = code[k] - np.linalg.norm(pos - position, axis=1) + C * clk
        v[np.nan_to_num(azimuth_elevation(position, pos)[1]) < np.radians(20)] = np.nan
        if np.isfinite(v[second]).any() and np.isfinite(v[~second]).any():
            offset.append(np.nanmedian(v[second]) - np.nanmedian(v[~second]))
    out = [f"{station} {date}  BeiDou-2 minus BeiDou-3 {np.median(offset):+6.1f} m"]
    for systems in ("C", "GREC"):
        for test in ("residual", "redundancy"):
            sol = spp(obs.select(systems=systems), p.ephemeris, config=SPPConfig(systems=systems, outlier_test=test), bias=p.bias, antex=p.antex)
            e = np.linalg.norm(sol.xyz - position, axis=1)
            marked = 100 * np.mean(sol.extra["unresolved_outlier"]) if test == "redundancy" else 0.0
            out.append(f"   {systems:4s} {test:10s}  3D error: median {np.nanpercentile(e, 50):6.1f}  95 % {np.nanpercentile(e, 95):6.1f} m   marked {marked:3.0f} %")
    return "\n".join(out)


def beidou(jobs: int) -> None:
    with mp.get_context("fork").Pool(jobs) as pool:
        print("\n".join(pool.imap(beidou_task, places(BEIDOU))))


# ---------------------------------------------------------------------------
# ionosphere
# ---------------------------------------------------------------------------

def ionosphere_task(task):
    station, date = task
    obs, nav, eph, position, axes = load(station, date, 300.0, "G")
    out = []
    for given, option in ((nav, "klobuchar"), (None, "klobuchar"), (nav, "none")):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            sol = spp(obs, eph, given, SPPConfig(systems="G", ionosphere=option))
        e = (sol.xyz[sol.valid] - position) @ axes.T
        out.append((rms3(e), e[:, 2].mean(), sol.info["signals"]["G"][1], len(caught), sol.xyz))
    return station, date, out


def ionosphere(jobs: int) -> None:
    with mp.get_context("fork").Pool(jobs) as pool:
        rows = pool.map(ionosphere_task, places(IONOSPHERE), chunksize=1)
    print("GPS L1, RMS of the 3D error and mean error of the height [m]; info: what sol.info['signals'] says")
    for station, date, out in rows:
        print(f"{station} {date}  " + "   ".join(f"{n}: {o[0]:5.2f} {o[1]:+6.2f} (info {o[2]}, {o[3]} warning{'s' * (o[3] != 1)})" for n, o in zip(("coefficients", "without", "option none"), out)))
    for i, n in enumerate(("coefficients", "without")):
        v = [r[2][i][0] for r in rows]
        print(f"{n:12s} median {np.median(v):.2f}, {min(v):.1f} to {max(v):.1f} m")
    print("without coefficients the same positions as with the option 'none':", all(np.array_equal(r[2][1][4], r[2][2][4], equal_nan=True) for r in rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("part", choices=("errors", "days", "drives", "antenna", "orbits", "beidou", "ionosphere"))
    ap.add_argument("which", nargs="?", choices=("choice", "check"), default="check")
    ap.add_argument("--ppc", type=Path)
    ap.add_argument("--austin", type=Path)
    ap.add_argument("--jobs", type=int, default=4)
    o = ap.parse_args()
    {"errors": lambda: errors(o.which, o.jobs), "days": lambda: days(o.jobs), "drives": lambda: drives(o.ppc, o.austin, o.jobs), "antenna": lambda: antenna(o.jobs),
     "orbits": orbits, "beidou": lambda: beidou(o.jobs), "ionosphere": lambda: ionosphere(o.jobs)}[o.part]()
