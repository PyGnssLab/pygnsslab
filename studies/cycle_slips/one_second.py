"""Slips and ionosphere with one observation per second: which arcs of the 30-second detectors have a reason?

Four stations of storm.py whose one-second observations are in the archive of BKG (130 MB per day).  Between two epochs of
the 30-second data every satellite was observed 30 times, and one can see what happened in between.  No orbits, clocks or positions are
used here: the distance is a polynomial of degree 4 over 150 seconds, the receiver clock is the median of the other satellites.
The step of the ionosphere-free phase between the 60 seconds before and after the interval is estimated together with the
polynomial, that of the wide lane is the difference of the means.

"without a step": ionosphere-free phase below 4 cm and wide lane below 0.6 cycles, also in the two intervals before and after.
"clear slip": ionosphere-free phase above 15 cm and six times the noise of the fit, wide lane within 0.3 cycles of a whole number other
than zero.  It is found if a new arc starts within two intervals, or if the observation is left out (jump out and back again).

    python one_second.py --jobs 4 > results/one_second.txt
"""

import argparse
import os
import tarfile
import tempfile
import urllib.request
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab import pipeline  # noqa: E402
from pygnsslab.coords import azimuth_elevation  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.gtime import to_datetime64  # noqa: E402
from pygnsslab.io import read_rinex_obs  # noqa: E402
from pygnsslab.positioning.observables import SystemSignals, select_signals  # noqa: E402
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips, melbourne_wubbena  # noqa: E402
from pygnsslab.preprocess.phase_levels import PhaseLevels, ionosphere_free  # noqa: E402

DAYS = {"YEL200CAN": "2024-05-11", "SCOR00GRL": "2024-10-11", "THU200GRL": "2025-11-12", "NKLG00GAB": "2025-03-15"}
ARCHIVE = "https://igs.bkg.bund.de/root_ftp/IGS/highrate/{y}/{d:03d}/{s}_R_{y}{d:03d}0000_01D_01S_MO.crx.tar.gz"
BANDS = {"G": ("1", "2"), "E": ("1", "5")}


def quarter(path):
    warnings.simplefilter("ignore")
    obs = read_rinex_obs(path).select(systems="GE")
    out = []
    for system, bands in BANDS.items():
        g = select_signals(obs, system, bands, require_phase=True)
        out += [(str(s), g.freq[i], g.code[:, i], g.phase[:, i]) for i, s in enumerate(g.sats)] if g is not None else []
    return obs.epochs, out


def read(station, day, folder, pool):
    """``second, satellites, frequencies, code, phase`` of the day, one row per second."""
    d = to_datetime64(day)
    year, doy = int(day[:4]), int((d.astype("datetime64[D]") - np.datetime64(day[:4])).astype(int)) + 1
    name = Path(folder) / f"{station}.tar.gz"
    urllib.request.urlretrieve(ARCHIVE.format(y=year, d=doy, s=station), name)
    where = Path(folder) / station
    with tarfile.open(name) as tar:
        tar.extractall(where, filter="data")
    name.unlink()
    parts = list(pool.map(quarter, sorted(where.rglob("*.crx"))))
    sats = sorted({s for _, out in parts for s, *_ in out})
    freq = np.full((len(sats), 2), np.nan)
    code, phase = np.full((2, 86400, len(sats), 2), np.nan)
    for epochs, out in parts:
        k = np.round((epochs - d.astype(epochs.dtype)).astype(np.int64) / 1e9).astype(int)
        for s, f, c, p in out:
            j = sats.index(s)
            freq[j], code[k, j], phase[k, j] = f, c, p
    return sats, freq, code, phase


def steps(freq, code, phase):
    """Step of the ionosphere-free phase [m], its noise [m] and step of the wide lane [cycles] for every 30-second interval."""
    second = np.arange(-90, 61)
    poly = np.vander(second / 90.0, 5)
    outside = (second <= -30) | (second >= 0)
    model = np.column_stack([poly, second >= 0]).astype(float)
    solve, detrend = np.linalg.pinv(model[outside]), np.linalg.pinv(poly)
    level, wide = ionosphere_free(phase, freq), melbourne_wubbena(code, phase, freq)
    out = np.full((3, 2880, freq.shape[0]), np.nan)
    for k in range(3, 2878):
        rows = slice(30 * k - 90, 30 * k + 61)
        ok = np.isfinite(level[rows]).all(axis=0)
        if ok.sum() < 6:
            continue
        y = level[rows][:, ok]
        y = y - np.median(y - poly @ (detrend @ y), axis=1)[:, None]
        x = solve @ y[outside]
        m = wide[rows][:, ok]
        out[:, k, ok] = x[5], (y[outside] - model[outside] @ x).std(axis=0), m[second >= 0].mean(axis=0) - m[second <= -30].mean(axis=0)
    return out


def near(v, n=2):
    out = v.copy()
    for i in range(1, n + 1):
        out[i:] |= v[:-i]
        out[:-i] |= v[i:]
    return out


def station_day(station, day, folder, pool):
    sats, freq, code, phase = read(station, day, folder, pool)
    step, noise, wide = steps(freq, code, phase)
    epochs = to_datetime64(day).astype("datetime64[ns]") + np.arange(2880) * np.timedelta64(30, "s")
    dl = Downloader()
    files, _ = pipeline.resolve_products(day, "GE", True, "COD", None, None, dl)
    ephemeris = pipeline.load_products(files["sp3"], files["clk"]).ephemeris
    xyz = np.array(read_rinex_obs(dl.obs(station, day)).header.approx_position, dtype=float)
    signals = []
    for system, bands in BANDS.items():
        i = np.array([j for j, s in enumerate(sats) if s[0] == system and ephemeris.has(s)])
        none = np.full((i.size, 2), "")
        signals.append(SystemSignals(system, np.array(sats)[i], bands, freq[i], none, none, code[::30][:, i], phase[::30][:, i],
                                     np.zeros((2880, i.size, 2), dtype=int), np.full((2880, i.size, 2), np.nan)))
    order = np.concatenate([[sats.index(str(s)) for s in g.sats] for g in signals])
    step, noise, wide = (v[:, order] for v in (step, noise, wide))
    names = [str(s) for g in signals for s in g.sats]
    pos = np.stack([ephemeris.state(names, t, -0.075)[0] for t in epochs[::10]]).repeat(10, axis=0)
    high = np.degrees([azimuth_elevation(xyz, p)[1] for p in pos]) > 10.0
    known = np.isfinite(step) & high
    size, wl = np.where(known, np.abs(step), 0.0), np.where(known, wide, 0.0)
    calm = known & ~near((size > 0.04) | (np.abs(wl) > 0.6))
    largest = np.max([np.roll(size, i, axis=0) for i in range(-2, 3)], axis=0)
    clear = (size > 0.15) & (size >= largest) & (size > 6.0 * noise) & (np.abs(wl - np.rint(wl)) < 0.3) & (np.abs(np.rint(wl)) >= 1)
    row = [int(calm.sum()), int(clear.sum())]
    for name in ("geometry-free", "ionosphere-free"):
        cfg = SlipConfig(detector=name)
        levels = PhaseLevels(epochs, signals, ephemeris, xyz, True, cfg) if name == "ionosphere-free" else None
        both = [detect_cycle_slips(epochs, g.code, g.phase, g.lli, g.freq, cfg, **(
            {} if levels is None else {"level": levels.level(i), "piece": levels.piece})) for i, g in enumerate(signals)]
        arcs, usable = (np.concatenate([b[i] for b in both], axis=1) for i in (0, 1))
        left_out = np.concatenate([np.isfinite(g.phase).all(axis=2) & np.isfinite(g.code).all(axis=2) for g in signals], axis=1) & ~usable
        row += [int((arcs & calm).sum()), int((near(arcs | left_out) & clear).sum())]
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    warnings.simplefilter("ignore")
    print("                       intervals  clear | geometry-free: new arcs   clear slips | ionosphere-free: new arcs   clear slips")
    print("                  without a step  slips |   without any step              found |     without any step              found")
    with ProcessPoolExecutor(a.jobs) as pool:
        for station, day in DAYS.items():
            with tempfile.TemporaryDirectory() as folder:
                n, clear, a1, b1, a2, b2 = station_day(station, day, folder, pool)
            print(f"{station[:4]} {day}   {n:16d} {clear:6d} | {a1:18d} {b1:18d} | {a2:20d} {b2:18d}", flush=True)


if __name__ == "__main__":
    main()
