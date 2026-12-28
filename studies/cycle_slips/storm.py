"""Cycle slips during geomagnetic storms: the detectors "geometry-free" and "ionosphere-free".

Stations near the auroral zone and near the equator, and some in middle latitudes, on disturbed days.  The settings were chosen with
the DEVELOPMENT days, the VALIDATION days were processed once at the end.  None of the days belongs to
`studies/accuracy_matrix`.

--detection: what is a slip and what is not follows from the ionosphere-free phase, computed here independently of the package
detector with the known position of the station: its change from epoch to epoch minus the median of all satellites.  A slip is a
step of at least 7 cm between four epochs before and four after it.  A new arc is a false alarm if the phase changed by less than 4 cm.

Without --detection: precise point positioning with ambiguity resolution (products of CODE) against the coordinates of CODE.

    python storm.py --set development --detection --jobs 4 > results/storm_detection.txt
    python storm.py --set validation --detection --jobs 4 > results/storm_detection_validation.txt
    python storm.py --set validation --systems E --mode kinematic --jobs 4 > results/storm_kinematic_E_validation.txt
    python storm.py --set development --interval 300 --full-rate --jobs 4 > results/storm_300s_full_rate.txt
"""

import argparse
import os
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab import pipeline  # noqa: E402
from pygnsslab.constants import C  # noqa: E402
from pygnsslab.coords import azimuth_elevation, ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.io import read_rinex_obs  # noqa: E402
from pygnsslab.models import troposphere  # noqa: E402
from pygnsslab.models.satellite import nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay  # noqa: E402
from pygnsslab.orbits.sunmoon import sun_moon_ecef  # noqa: E402
from pygnsslab.positioning.observables import select_signals  # noqa: E402
from pygnsslab.positioning.ppp import PPPConfig  # noqa: E402
from pygnsslab.positioning.ppp_uc import UCPPPConfig  # noqa: E402
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips  # noqa: E402
from pygnsslab.preprocess.phase_levels import PhaseLevels, ionosphere_free  # noqa: E402

DEVELOPMENT = {
    "2024-05-11": "KIRU REYK HOFN NYA2 YEL2 KOUR NKLG WTZR", "2024-10-11": "KIRU REYK TRO1 SCOR KOUR NKLG POTS",
    "2025-03-15": "KIRU KOUR NKLG WTZR", "2025-11-12": "KIRU THU2 NYA2 KOUR PTVL BRUX",
}
VALIDATION = {
    "2024-08-12": "KIRU THU2 REYK TRO1 PTVL KOUR POTS", "2025-06-01": "KIRU TRO1 REYK SCOR NKLG MATE",
    "2026-03-20": "KIRU NYA2 HOFN YEL2 KOUR COCO WTZR", "2026-10-05": "KIRU SCOR KELY NKLG KOUR BRUX",
}
DETECTORS = ("geometry-free", "ionosphere-free")


def residuals(obs, signals, ephemeris, xyz):
    """Ionosphere-free phase minus computed distance and delays [m], without the receiver clock, and elevation [deg]."""
    lat, lon, height = (float(v) for v in ecef_to_geodetic(xyz))
    sats = [str(s) for g in signals for s in g.sats]
    code = np.concatenate([ionosphere_free(g.code, g.freq) for g in signals], axis=1)
    phase = np.concatenate([ionosphere_free(g.phase, g.freq) for g in signals], axis=1)
    wave = np.concatenate([ionosphere_free(C / g.freq, g.freq) for g in signals])
    out, elevation, turns = np.full(phase.shape, np.nan), np.full(phase.shape, np.nan), np.zeros(len(sats))
    for k, t in enumerate(obs.epochs):
        j = np.where(np.isfinite(code[k]) & np.isfinite(phase[k]))[0]
        names = [sats[i] for i in j]
        pos, clk = ephemeris.state(names, t, -code[k, j] / C - np.nan_to_num(ephemeris.state(names, t, -code[k, j] / C)[1]))[:2]
        rot = sagnac_rotate(pos, np.linalg.norm(pos - xyz, axis=1) / C)
        az, el = azimuth_elevation(xyz, rot)
        ex, ey, _ = nominal_attitude(rot, sun_moon_ecef(t, 0.0)[0])
        w = phase_windup(xyz, rot, ex, ey, turns[j])
        turns[j] = np.where(np.isfinite(w), w, turns[j])
        trop = troposphere.model_delay(None, t, lat, lon, height, np.maximum(el, 0.05), az)
        out[k, j] = (phase[k, j] - np.linalg.norm(rot - xyz, axis=1) - shapiro_delay(xyz, rot) + C * clk - trop.a_priori
                     - 0.1 * trop.mw - wave[j] * turns[j])
        elevation[k, j] = np.degrees(el)
    return out, elevation


def slips(change, elevation, smallest=0.07, epochs=4):
    """Epoch and satellite of the steps; ``change`` (n_epochs, n_sats) [m]."""
    found = []
    for j in range(change.shape[1]):
        d = change[:, j]
        level = np.cumsum(np.nan_to_num(d))
        for k in np.where((np.abs(np.nan_to_num(d)) > smallest) & (np.nan_to_num(elevation[:, j]) > 10.0))[0]:
            if k < epochs or k + epochs > d.size or not np.isfinite(d[k - epochs + 1: k + epochs]).all():
                continue
            a, b = level[k - epochs: k], level[k: k + epochs]
            step = abs(np.median(b) - np.median(a))
            if step > smallest and max(np.ptp(a), np.ptp(b)) < 0.5 * step:
                found.append((k, j))
    return found


def detection(task):
    station, day = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    files, _ = pipeline.resolve_products(day, "GE", True, "COD", None, None, dl)
    ephemeris = pipeline.load_products(files["sp3"], files["clk"]).ephemeris
    obs = read_rinex_obs(dl.obs(station, day)).select(systems="GE", interval=30.0)
    xyz = pipeline.reference_position(station, day, dl)
    xyz = np.array(obs.header.approx_position if xyz is None else xyz, dtype=float)
    signals = []
    for system in "GE":
        g = select_signals(obs, system, None, require_phase=True)
        keep = np.array([ephemeris.has(str(s)) for s in g.sats])
        g.sats, g.freq = g.sats[keep], g.freq[keep][:, :2]
        g.code, g.phase, g.lli = (v[:, keep][:, :, :2] for v in (g.code, g.phase, g.lli))
        signals.append(g)
    r, elevation = residuals(obs, signals, ephemeris, xyz)
    change = np.full(r.shape, np.nan)
    change[1:] = np.diff(r, axis=0)
    change -= np.nanmedian(np.where(elevation > 15.0, change, np.nan), axis=1)[:, None]
    real = slips(change, elevation)
    watched = np.isfinite(change) & (elevation > 10.0) & np.concatenate([(g.lli & 1 == 0).all(axis=2) for g in signals], axis=1)
    counts = [int(watched.sum()), len(real)]
    for name in DETECTORS:
        cfg = SlipConfig(detector=name)
        # the detector does not get the known position: three metres off, and as if the station moved
        levels = PhaseLevels(obs.epochs, signals, ephemeris, xyz + 1.7, True, cfg) if name == "ionosphere-free" else None
        arcs = np.concatenate([
            detect_cycle_slips(obs.epochs, g.code, g.phase, g.lli, g.freq, cfg,
                               **({} if levels is None else {"level": levels.level(i), "piece": levels.piece}))[0]
            for i, g in enumerate(signals)], axis=1)
        counts += [sum(bool(arcs[k, j]) for k, j in real), int((arcs & watched & (np.abs(np.nan_to_num(change)) < 0.04)).sum())]
    return task, counts


def position(task):
    station, day, engine, mode, systems, interval, full_rate, detector = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    ref = pipeline.reference_position(station, day, dl)
    if ref is None:
        return task, None
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    slip = SlipConfig(detector=detector, full_rate=full_rate)
    if engine == "ppp":
        sol = pipeline.ppp_auto(station, day, ac="COD", downloader=dl, config=PPPConfig(
            systems=systems, mode=mode, interval=interval, ambiguity_resolution=True, slip=slip))
    else:
        sol = pipeline.ppp_uc_auto(station, day, downloader=dl, config=UCPPPConfig(
            systems=systems, mode=mode, interval=interval, slip=slip))
    if mode == "static":
        enu = 1e3 * ecef_to_enu(sol.final_xyz - ref, lat, lon)[None]
    else:
        enu = 1e3 * ecef_to_enu(sol.xyz[sol.valid] - ref, lat, lon)
    return task, enu, float(np.mean(sol.extra["fixed"][sol.valid]))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--set", choices=("development", "validation"), default="development")
    parser.add_argument("--detection", action="store_true")
    parser.add_argument("--engine", choices=("ppp", "ppp-uc"), default="ppp")
    parser.add_argument("--mode", choices=("static", "kinematic"), default="kinematic")
    parser.add_argument("--systems", default="GE")
    parser.add_argument("--interval", type=float, default=None, help="thin the data to one epoch in so many seconds")
    parser.add_argument("--full-rate", action="store_true", help="search the slips before thinning")
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    days = [(s, d) for d, names in (DEVELOPMENT if a.set == "development" else VALIDATION).items() for s in names.split()]
    with ProcessPoolExecutor(a.jobs) as pool:
        if a.detection:
            print(f"{a.set} days, GPS and Galileo, 30 s")
            print("                       steps   slips | geometry-free: found  false alarms | ionosphere-free: found  false alarms")
            total = np.zeros(6, dtype=int)
            for (station, day), c in pool.map(detection, days):
                total += c
                print(f"{station} {day}   {c[0]:8d} {c[1]:7d} | {c[2]:21d} {c[3]:13d} | {c[4]:23d} {c[5]:13d}", flush=True)
            print(f"all               {total[0]:8d} {total[1]:7d} | {total[2]:21d} {total[3]:13d} | {total[4]:23d} {total[5]:13d}")
            return
        tasks = [(s, d, a.engine, a.mode, a.systems, a.interval, a.full_rate, name) for s, d in days for name in DETECTORS]
        results = [r for r in pool.map(position, tasks) if r[1] is not None]
    thinned = f", one epoch in {a.interval:.0f} s" + (", slips searched in all epochs" if a.full_rate else "") if a.interval else ""
    print(f"{a.set} days, {a.engine}, {a.mode}, {a.systems}{thinned}: errors against CODE, east / north / up [mm]"
          + (", RMS of the day; farther off than 20 cm [%]" if a.mode == "kinematic" else "") + "; fixed epochs [%]")
    both = {name: [] for name in DETECTORS}
    for old, new in zip(results[::2], results[1::2]):
        text = []
        for name, (_, enu, fixed) in zip(DETECTORS, (old, new)):
            rms = np.sqrt(np.mean(enu ** 2, axis=0)) if a.mode == "kinematic" else enu[0]
            far = 100.0 * np.mean(np.linalg.norm(enu, axis=1) > 200.0)
            both[name].append([*rms, far, 100.0 * fixed])
            text.append(" ".join(f"{v:6.1f}" for v in rms) + (f"  {far:5.1f}" if a.mode == "kinematic" else "") + f"  {100.0 * fixed:5.1f}")
        print(f"{old[0][0]} {old[0][1]}  {DETECTORS[0]}: {text[0]}   {DETECTORS[1]}: {text[1]}")
    for name, rows in both.items():
        rows = np.array(rows)
        error = np.linalg.norm(rows[:, :3], axis=1)
        print(f"{name}: RMS of all {' / '.join(f'{v:.1f}' for v in np.sqrt(np.mean(rows[:, :3] ** 2, axis=0)))} mm, median of the days "
              f"{np.median(error):.1f} mm (3D)" + (f", farther off than 20 cm {rows[:, 3].mean():.2f} %" if a.mode == "kinematic" else "")
              + f", fixed {rows[:, 4].mean():.1f} %")
    x, y = (np.linalg.norm(np.array(both[n])[:, :3], axis=1) for n in DETECTORS)
    print(f"ionosphere-free better by more than 1 mm: {(y < x - 1).sum()}, worse by more than 1 mm: {(y > x + 1).sum()}, of {x.size} station days")


if __name__ == "__main__":
    main()
