"""Stations, days, signals and data access of the Po Valley study.

Data: EPN daily RINEX 3 files (30 s) from BKG, broadcast ephemeris (IGS
BRDC), Wuhan rapid multi-GNSS products with all-frequency OSB
(WUM0MGXRAP, CDDIS: needs an Earthdata login in ~/.netrc), CODE final
global ionosphere maps and the EPN daily combined SINEX (EUR0OPSSNX) as
reference coordinates.
"""

from __future__ import annotations

import datetime as dt
import os
import urllib.request
from functools import lru_cache
from pathlib import Path

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.io.sinex import read_sinex
from pygnsslab.models.gpt import GPT2w
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.network import restrict_signals

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"
CACHE = Path(os.environ.get("PYGNSSLAB_STUDY_CACHE", Path.home() / ".pygnsslab" / "study_po_valley"))

#: the user station in the middle of the network
ROVER = "MOPS"
#: nearest reference station: the master of the network
MASTER = "BOLG"
#: auxiliary stations of the network (PAD1 would close the north-east, but
#: its compact RINEX files of these days cannot be decompressed)
AUX = ["CIMO", "MSEL", "PRAT", "VLFR", "ENZA", "GARI"]
BASES = [MASTER] + AUX
#: 2025-11-25 ... 2025-11-27
DOYS = (329, 330, 331)
YEAR = 2025
SESSION_HOURS = 2
#: one tracking mode per band (a single ambiguity group per band)
SIGNALS = {
    "G": ["C1C", "L1C", "C2W", "L2W", "C5Q", "L5Q"],
    "E": ["C1C", "L1C", "C5Q", "L5Q", "C7Q", "L7Q", "C1X", "L1X", "C5X", "L5X", "C7X", "L7X"],
}
SYSTEMS = "GE"
DUAL_BANDS = {"G": ("1", "2"), "E": ("1", "5")}
ELEVATION_MASK = 10.0

dl = Downloader(None)


def date(doy: int) -> dt.date:
    return dt.date(YEAR, 1, 1) + dt.timedelta(doy - 1)


@lru_cache(maxsize=None)
def observations(station: str, doy: int):
    return restrict_signals(io.read_rinex_obs(dl.obs(station, date(doy))), SIGNALS)


@lru_cache(maxsize=None)
def reference(doy: int) -> dict:
    """EPN daily combined coordinates of all study stations."""
    CACHE.mkdir(parents=True, exist_ok=True)
    name = f"EUR0OPSSNX_{YEAR}{doy:03d}0000_01D_01D_SOL.SNX.gz"
    path = CACHE / name
    if not path.exists():
        week = (date(doy) - dt.date(1980, 1, 6)).days // 7
        urllib.request.urlretrieve(f"https://igs.bkg.bund.de/root_ftp/EUREF/products/{week}/{name}", path)
    s = read_sinex(path)
    return {k: s.coordinates(k) for k in [ROVER] + BASES}


@lru_cache(maxsize=None)
def broadcast(doy: int):
    return BroadcastEphemeris(io.read_rinex_nav(dl.nav(date(doy))))


@lru_cache(maxsize=None)
def precise(doy: int):
    pf = dl.ppp_products(date(doy), "WUM", "MGX", "RAP", ambiguity_resolution=True)
    return pipeline.load_products(pf["sp3"], pf["clk"], pf["antex"], pf["bias"], pf["erp"],
                                  pf.get("attitude"), pf.get("satellite_antex"))


@lru_cache(maxsize=None)
def ionosphere_map(doy: int):
    return io.read_ionex(dl.ionex(date(doy)))


@lru_cache(maxsize=None)
def gpt():
    return GPT2w.read(dl.gpt_grid())


@lru_cache(maxsize=None)
def antex():
    return io.read_antex(dl.antex(date(DOYS[-1])))


def sessions(doy: int):
    """Start and end of the sessions of a day."""
    t0 = np.datetime64(date(doy).isoformat())
    for h in range(0, 24, SESSION_HOURS):
        a = t0 + np.timedelta64(h, "h")
        yield a, a + np.timedelta64(SESSION_HOURS * 3600 - 30, "s")
