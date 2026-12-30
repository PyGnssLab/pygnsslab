"""North shift of static positions: with and without the second-order effect of the ionosphere.

    python second_order.py        # two minutes with four processes; writes results/second_order.txt

Twelve station-days of the development data, GPS and Galileo, CODE products, integers, 24 hours, one epoch every 120 s.
"""

import multiprocessing as mp
import warnings

import static_sigma as study  # first: it sets the number of threads and the paths
import matrix
import numpy as np
from pygnsslab import pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ppp import PPPConfig

PLACES = {"2026-06-15": "COCO WUHN ZIM2 SUTH GOPE HOB2 METG", "2025-01-15": "PTVL NTUS USUD ABMF MAS1"}


def errors(task) -> tuple:
    station, date = task
    warnings.simplefilter("ignore")
    matrix._DATA.clear()
    dl = matrix._once("dl", matrix.Downloader)
    truth = study.reference(station, date)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(truth))
    obs = matrix._observations(station, date, dl).select(interval=120)
    files = matrix._products(date, "COD", dl)
    out = []
    for tec in (None, dl.ionex(date)):
        sol = pipeline.ppp_files(obs, config=PPPConfig(systems="GE", ambiguity_resolution=True, mode="static"), troposphere=pipeline.troposphere_model("vmf3", date, dl),
                                 blq=matrix.read_as("ocean loading", dl.ocean_loading()), second_order=tec, **files)
        out.append(1e3 * ecef_to_enu(sol.final_xyz - truth, lat, lon))
    return station, date, float(np.degrees(lat)), out


if __name__ == "__main__":
    with mp.get_context("fork").Pool(4) as pool:
        rows = sorted(pool.imap_unordered(errors, [(s, d) for d, names in PLACES.items() for s in names.split()]), key=lambda r: abs(r[2]))
    f = lambda v: " / ".join(f"{x:5.1f}" for x in v)  # noqa: E731
    lines = ["Errors of the position [mm], east / north / up; stations sorted by the distance from the equator", "", "station  date        latitude   without                 with the second-order correction"]
    lines += [f"{s}     {d}   {lat:6.1f}   {f(o[0])}   {f(o[1])}" for s, d, lat, o in rows]
    e = np.array([r[3] for r in rows])
    lines += ["", f"mean                            {f(e[:, 0].mean(0))}   {f(e[:, 1].mean(0))}", f"RMS                             {f(np.sqrt((e[:, 0] ** 2).mean(0)))}   {f(np.sqrt((e[:, 1] ** 2).mean(0)))}"]
    text = "\n".join(lines)
    (study.HERE / "results" / "second_order.txt").write_text(text + "\n")
    print(text)
