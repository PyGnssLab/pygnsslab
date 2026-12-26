"""Errors of the raw observations of the development stations.

* Code errors (noise and multipath) of every signal from the
  code-minus-carrier combination, by elevation.
* Accuracy of Melbourne-Wuebbena means against the averaging time.
* Variation of the third-frequency phase bias (inter-frequency clock bias)
  from the difference of two ionosphere-free phase combinations.

::

    python observation_errors.py
"""

import multiprocessing as mp
import warnings
from pathlib import Path

import benchmark as bm
import numpy as np

from pygnsslab.constants import C
from pygnsslab.coords import azimuth_elevation
from pygnsslab.positioning.observables import select_signals
from pygnsslab.positioning.weighting import code_minus_carrier
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips

BANDS = {"G": ("1", "2", "5"), "E": ("1", "5", "7"), "C": ("2", "6", "5")}
ELEVATION = (7, 15, 25, 40, 60, 90)
MEANS = (4, 10, 20, 40, 60)              # epochs of 30 s


def station(key):
    """Code errors, errors of the wide-lane means and L5/E5b/B2a bias variations."""
    warnings.simplefilter("ignore")
    obs, ref = bm._DATA["stations"][key]
    prod, _ = bm._DATA["days"][key[1]]
    n = obs.epochs.size
    code, mw, third = {}, {}, []
    for system, bands in BANDS.items():
        sig = select_signals(obs, system, bands, require_phase=True)
        if sig is None:
            continue
        slip, use = detect_cycle_slips(obs.epochs, sig.code[:, :, :2], sig.phase[:, :, :2], sig.lli[:, :, :2],
                                       sig.freq[:, :2], SlipConfig())
        el = np.full((n, sig.n_sats), np.nan)
        for k in range(0, n, 4):
            pos, _ = prod.ephemeris.state(list(sig.sats), obs.epochs[k], np.full(sig.n_sats, 0.075))
            el[k] = np.degrees(azimuth_elevation(ref, pos)[1])
        for j, sat in enumerate(sig.sats):
            known = np.where(np.isfinite(el[:, j]))[0]
            if known.size < 3 or (system == "C" and int(str(sat)[1:]) < 19):
                continue
            e = np.interp(np.arange(n), known, el[known, j])
            f1, f2, f3 = sig.freq[j]
            p, ph = sig.code[:, j], sig.phase[:, j]
            m = code_minus_carrier(p, ph, np.tile((f1 / sig.freq[j]) ** 2, (n, 1)))
            w = ((f1 * ph[:, 0] - f2 * ph[:, 1]) / (f1 - f2) - (f1 * p[:, 0] + f2 * p[:, 1]) / (f1 + f2)) * (f1 - f2) / C
            a12, a13 = f1 ** 2 / (f1 ** 2 - f2 ** 2), f1 ** 2 / (f1 ** 2 - f3 ** 2)
            dif = (a12 - a13) * ph[:, 0] + (1 - a12) * ph[:, 1] - (1 - a13) * ph[:, 2]
            ok = use[:, j] & np.isfinite(m[:, 1]) & (e > ELEVATION[0])
            arc = np.cumsum(slip[:, j] | (np.diff(np.r_[0, ok.astype(int)]) == 1))
            for a in np.unique(arc[ok]):
                i = np.where(ok & (arc == a))[0]
                if i.size < 120:
                    continue
                for b in range(3):
                    v = m[i, b] - np.nanmedian(m[i, b])
                    g = np.abs(v) < 8.0
                    code.setdefault(system + bands[b], []).append(np.c_[e[i][g], v[g] - v[g].mean()])
                if i.size >= 240:
                    for t in MEANS:
                        k = i.size // t * t
                        mw.setdefault(t, []).append(np.c_[e[i][:k].reshape(-1, t).mean(1),
                                                          w[i][:k].reshape(-1, t).mean(1) - w[i].mean()])
            k = np.where(np.isfinite(dif))[0]
            for i in np.split(k, np.where((np.diff(k) > 10) | (np.abs(np.diff(dif[k])) > 0.04))[0] + 1):
                if i.size >= 240:
                    smooth = np.convolve(dif[i], np.full(20, 0.05), "valid")
                    ant = prod.antex.satellite(str(sat), obs.epochs[0])
                    third.append((str(sat), " ".join(str(getattr(ant, "type", "?")).split()[:2]), float(np.ptp(smooth))))
    return key, code, mw, third


def main():
    cache = Path(bm.os.environ.get("PYGNSSLAB_DATA", "data")) / "benchmark"
    bm._DATA.update(bm.load_inputs("dev", cache))
    with mp.get_context("fork").Pool() as pool:
        out = pool.map(station, list(bm._DATA["stations"]), chunksize=1)
    bins = list(zip(ELEVATION, ELEVATION[1:]))
    head = " ".join(f"{lo:>4d}-{hi:<3d}" for lo, hi in bins)
    print(f"code error RMS [cm] by elevation, mean of {len(out)} stations\n      {head}")
    for s in [k + b for k, bs in BANDS.items() for b in bs]:
        r = [[np.sqrt(np.mean(a[(a[:, 0] >= lo) & (a[:, 0] < hi), 1] ** 2)) for lo, hi in bins]
             for _, code, _, _ in out if s in code for a in [np.vstack(code[s])]]
        print(f"  {s}  " + " ".join(f"{100 * v:7.0f} " for v in np.mean(r, axis=0)))
    print(f"\nerror of Melbourne-Wuebbena means [cycles], 68 % value\n      {head}")
    for t in MEANS:
        a = np.vstack([np.vstack(mw[t]) for _, _, mw, _ in out])
        print(f"{t / 2:4.0f} min" + " ".join(f"{np.percentile(np.abs(a[(a[:, 0] >= lo) & (a[:, 0] < hi), 1]), 68):8.3f}" for lo, hi in bins))
    print("\nvariation of IF(1,2) - IF(1,3) phase within an arc, peak to peak of 10-minute means [cm]")
    rows = [r for _, _, _, third in out for r in third]
    for block in sorted({r[1] for r in rows}):
        v = np.array([100 * r[2] for r in rows if r[1] == block])
        print(f"  {block:16s} {v.size:4d} arcs   median {np.median(v):5.1f}   largest {v.max():5.1f}")


if __name__ == "__main__":
    main()
