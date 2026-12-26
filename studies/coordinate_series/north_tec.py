"""North component of the daily positions minus CODE, against the electron
content above the station (daily mean of the global ionosphere maps of CODE).

    python north_tec.py results/positions > results/north_tec.txt
"""

import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from code_tro import load_days

from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.ionex import read_ionex
from pygnsslab.timeseries import CoordinateSeries


def main():
    warnings.simplefilter("ignore")
    dl = Downloader()
    series = [CoordinateSeries.read_csv(p) for p in sorted(Path(sys.argv[1]).glob("*.csv"))]
    days = sorted({str(e)[:10] for s in series for e in s.epochs})
    code = load_days(dl, days)
    with ThreadPoolExecutor(4) as pool:
        maps = dict(zip(days, pool.map(lambda d: read_ionex(dl.ionex(d)), days)))
    print("station  latitude  mean TEC [TECU]  north minus CODE [mm]  per 10 TECU [mm]  correlation")
    for s in series:
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(s.reference))
        north, tec = [], []
        for e, x in zip(s.epochs, s.xyz):
            d = str(e)[:10]
            if s.station in code[d][0]:
                north.append(1e3 * ecef_to_enu(x - code[d][0][s.station], lat, lon)[1])
                hours = np.datetime64(d, "ns") + np.arange(0, 24, 2) * np.timedelta64(3600, "s")
                tec.append(np.mean([float(np.squeeze(maps[d].vtec(t, lat, lon))) for t in hours]))
        if len(north) > 20:
            print(f"{s.station:7s}  {np.degrees(lat):8.0f}  {np.mean(tec):15.0f}  {np.mean(north):21.1f}  "
                  f"{10 * np.polyfit(tec, north, 1)[0]:16.2f}  {np.corrcoef(tec, north)[0, 1]:11.2f}")


if __name__ == "__main__":
    main()
