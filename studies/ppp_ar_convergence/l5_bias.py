"""Do the bias products contain the varying L5 phase bias of GPS Block IIF?

The difference between the ionosphere-free phase combinations L1/L2 and L1/L5 contains no
geometry, clock, troposphere or first-order ionosphere, only constant ambiguities and the biases.
Its change within an arc is compared before and after the phase biases of the product are applied.

    python l5_bias.py > results/l5_bias.txt
"""

import argparse

import numpy as np

from pygnsslab import io
from pygnsslab.constants import C
from pygnsslab.download import Downloader

F1, F2, F5 = 1575.42e6, 1227.60e6, 1176.45e6
A12, A15 = F1 ** 2 / (F1 ** 2 - F2 ** 2), F1 ** 2 / (F1 ** 2 - F5 ** 2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--day", default="2026-10-13")
    ap.add_argument("--stations", nargs="+", default="BRUX KIRU WTZR".split())
    args = ap.parse_args()
    dl = Downloader()
    bias = io.read_bias(dl.product("bia", args.day, ac="WUM", campaign="MGX", solution="RAP"))
    antex = io.read_antex(dl.antex(args.day))
    block_iif = [f"G{n:02d}" for n in range(1, 33) if (a := antex.satellite(f"G{n:02d}", np.datetime64(args.day))) is not None
                 and str(a.type).startswith("BLOCK IIF")]
    print(f"{args.day}: change of (L1/L2 - L1/L5) within the longest arc, range of half-hour means [cm]")
    print("station  satellite  hours  observed  with the bias of the product  values per day")
    for station in args.stations:
        obs = io.read_rinex_obs(dl.obs(station, args.day))
        sats = [str(s) for s in obs.systems["G"].sats]
        l1, l2, l5 = (obs.grid("G", c) * C / f for c, f in (("L1C", F1), ("L2W", F2), ("L5Q", F5)))
        diff = (A12 * l1 + (1 - A12) * l2) - (A15 * l1 + (1 - A15) * l5)
        t = (obs.epochs - obs.epochs[0]) / np.timedelta64(3600, "s")
        for s in sorted(sats, key=lambda q: (q not in block_iif, q)):
            d = diff[:, sats.index(s)]
            k = np.where(np.isfinite(d))[0]
            if k.size < 300:
                continue
            arc = max(np.split(k, np.where((np.diff(k) > 10) | (np.abs(np.diff(d[k])) > 0.03))[0] + 1), key=len)
            if t[arc][-1] - t[arc][0] < 3.0:
                continue
            series = bias.phase_osb_series(s, "L5Q", obs.epochs)
            left = d + (1 - A15) * (series if series is not None else 0.0)

            def change(v):
                return 100.0 * np.ptp([np.mean(v[arc][(t[arc] >= q) & (t[arc] < q + 0.5)]) for q in np.arange(t[arc][0], t[arc][-1] - 0.4, 0.5)])

            print(f"{station}     {s}{' IIF' if s in block_iif else '    '}   {t[arc][-1] - t[arc][0]:5.1f}  {change(d):8.1f}  {change(left):28.1f}"
                  f"  {len(bias.osb.get((s, 'L5Q'), [])):14d}")


if __name__ == "__main__":
    main()
