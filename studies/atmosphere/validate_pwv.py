"""Water vapour of PPP against ERA5, zenith delays against CODE.

For stations with a barometer the zenith delay is estimated once and
converted with the measured pressure and with the pressure of VMF3.  ERA5
(hourly column water vapour and surface pressure, public copy on Google
Cloud) does not use ground-based GNSS.  Needs ``pip install numcodecs``::

    python validate_pwv.py 2026-10-13 2026-11-20 --jobs 4
"""

import argparse
import multiprocessing as mp
import os
import urllib.request
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numcodecs
import numpy as np

from pygnsslab import pipeline
from pygnsslab.atmosphere import water_vapour
from pygnsslab.coords import ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.sinex import read_sinex_tro

STATIONS = ("POTS JOG2 REYK SUTM NYA2 HOFN ISTA UNSA LPGS TASH RIO2 MIZU OUS2 PTBB WARN BIK0 ACRG VOIM URUM TIT2").split()
ERA5 = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"


def field(name, t, cache):
    """One global field (0.25 degrees) at a full hour."""
    k = int((np.datetime64(t, "h") - np.datetime64("1900-01-01T00", "h")).astype(int))
    path = cache / f"{name}_{k}.npy"
    if not path.exists():
        raw = urllib.request.urlopen(f"{ERA5}/{name}/{k}.0.0", timeout=60).read()
        cache.mkdir(parents=True, exist_ok=True)
        np.save(path, np.frombuffer(numcodecs.get_codec({"id": "blosc"}).decode(raw), "<f4").reshape(721, 1440))
    return np.load(path, mmap_mode="r")


def era5(day, lat, lon, h_ell, undulation, cache):
    """Water vapour [mm] and pressure [hPa] every three hours, moved to the
    height of the station, and the height above the model surface [m]."""
    height = h_ell - undulation
    fi, fj = (90.0 - np.degrees(lat)) / 0.25, (np.degrees(lon) % 360.0) / 0.25
    i, j = int(fi), int(fj)
    wi, wj = fi - i, fj - j
    nodes = [((i + a, (j + b) % 1440), (wi if a else 1 - wi) * (wj if b else 1 - wj)) for a in (0, 1) for b in (0, 1)]
    epochs = [np.datetime64(day, "h") + np.timedelta64(k, "h") for k in range(0, 24, 3)]
    ground = {ij: field("geopotential_at_surface", epochs[0], cache)[ij] / 9.80665 for ij, _ in nodes}
    pwv = [sum(w * field("total_column_water_vapour", t, cache)[ij] * np.exp(-(height - ground[ij]) / 2000.0)
               for ij, w in nodes) for t in epochs]
    pressure = [sum(w * field("surface_pressure", t, cache)[ij] / 100.0
                    * (1.0 - 2.26e-5 * (height - ground[ij])) ** 5.225 for ij, w in nodes) for t in epochs]
    return (np.array(epochs, "datetime64[ns]"), np.array(pwv), np.array(pressure),
            height - sum(w * ground[ij] for ij, w in nodes))


def around(wv, epochs):
    """Means over 30 minutes."""
    out = []
    for t in epochs:
        k = np.abs(wv.epochs - t) <= np.timedelta64(900, "s")
        out.append((np.nanmean(wv.pwv[k]), np.nanmean(wv.pressure[k])) if k.any() else (np.nan, np.nan))
    return np.array(out).T


def one(task):
    station, day, cache = task
    warnings.simplefilter("ignore")
    dl = Downloader()
    try:
        measured, sol = pipeline.water_vapour_auto(station, day, downloader=dl, met=True)
        gpt3 = pipeline.troposphere_model("gpt3", day, dl)
        model = water_vapour(sol, pipeline.troposphere_model("vmf3", day, dl), gpt3)
        lat, lon, h = (float(v) for v in ecef_to_geodetic(sol.position))
        epochs, pwv, pressure, dh = era5(day, lat, lon, h, gpt3.at(np.datetime64(day, "ns"), lat, lon, h).undulation, cache)
        tro = read_sinex_tro(dl.tropo(day))
        ztd = [np.nan]
        if station in tro.stations:
            ztd = 1e3 * (measured.ztd[::60] - np.array([tro.ztd(station, t) for t in measured.epochs[::60]]))
        a, b = around(measured, epochs), around(model, epochs)
        return station, day, dh, np.array(ztd), a[0] - pwv, b[0] - pwv, a[1] - pressure, b[1] - pressure
    except Exception as exc:
        return station, day, f"{type(exc).__name__}: {exc}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("days", nargs="+")
    ap.add_argument("--stations", nargs="+", default=STATIONS)
    ap.add_argument("--jobs", type=int, default=mp.cpu_count())
    args = ap.parse_args()
    cache = Path(os.environ.get("PYGNSSLAB_DATA", "data")) / "era5"
    dl = Downloader()
    for day in args.days:                          # files shared by all processes
        pipeline.troposphere_model("vmf3", day, dl)
        pipeline.troposphere_model("gpt3", day, dl)
        pipeline.resolve_products(day, "GE", False, downloader=dl)
        dl.tropo(day)
        for h in range(0, 24, 3):
            for name in ("total_column_water_vapour", "surface_pressure"):
                field(name, np.datetime64(day, "h") + np.timedelta64(h, "h"), cache)
        field("geopotential_at_surface", np.datetime64(day, "h"), cache)
    with mp.get_context("fork").Pool(args.jobs) as pool:
        rows = pool.map(one, [(s, d, cache) for d in args.days for s in args.stations], chunksize=1)
    print("station  day         height above ERA5 [m] | ZTD - CODE [mm] | PWV - ERA5 [mm]: barometer, VMF3 | pressure - ERA5 [hPa]: barometer, VMF3")
    good = [r for r in rows if len(r) > 3]
    for r in rows:
        if len(r) == 3:
            print(*r)
        else:
            print(f"{r[0]}  {r[1]}  {r[2]:6.0f}   " + "  ".join(f"{np.nanmean(v) if np.isfinite(v).any() else np.nan:7.2f}" for v in r[3:]))
    for label, sel in (("all", good), ("within 100 m of the ERA5 surface", [r for r in good if abs(r[2]) < 100.0])):
        names = ("ZTD", "PWV barometer", "PWV VMF3", "pressure barometer", "pressure VMF3")
        v = [np.concatenate([r[3 + k] for r in sel]) for k in range(5)]
        print(f"{label} ({len(sel)} station-days), RMS / median: "
              + ", ".join(f"{n} {np.sqrt(np.nanmean(x ** 2)):.2f} / {np.nanmedian(x):.2f}" for n, x in zip(names, v)))


if __name__ == "__main__":
    main()
