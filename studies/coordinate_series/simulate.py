"""Simulated series: do the stated uncertainties hold, and how many days are needed?

Four years with a velocity of 12 mm/yr, seasonal motion, a known step of
10 mm, one outlier, white noise (2 mm) and flicker noise (1.5 mm per
innovation), sampled monthly, weekly and daily.

    python simulate.py --jobs 4 > results/simulation.txt
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab.timeseries import fit_component  # noqa: E402


def flicker_noise(n, rng):
    psi = np.ones(n)
    for i in range(1, n):
        psi[i] = psi[i - 1] * (i - 0.5) / i
    return np.convolve(psi, rng.normal(size=n))[:n]


def one(task):
    every, seed = task
    rng = np.random.default_rng(seed)
    n = int(4 * 365.25)
    t = 22.95 + np.arange(n) / 365.25
    y = 0.0015 * flicker_noise(n + 2000, rng)[2000:] + rng.normal(0.0, 0.002, n)
    y += 0.012 * (t - t[0]) + 0.003 * np.cos(2 * np.pi * (t - 0.2)) + 0.001 * np.sin(4 * np.pi * t) + 0.010 * (t >= 24.6)
    t, y = t[::every], y[::every].copy()
    y[5] += 0.05
    fit = fit_component(t, y, [24.6])
    white = fit_component(t, y, [24.6], flicker=0.0)
    return [1e3 * v for v in (fit.velocity - 0.012, fit.velocity_sigma, white.velocity_sigma, fit.robust - 0.012, fit.robust_sigma,
                              fit.steps[0] - 0.010, fit.step_sigmas[0], fit.amplitudes[1.0] - 0.003,
                              fit.amplitude_sigmas[1.0], fit.rms)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    print("RMS error / median of the stated standard deviation (velocity in brackets: with white noise only)")
    with ProcessPoolExecutor(args.jobs) as pool:
        for name, every, runs in (("monthly", 30, 400), ("weekly", 7, 200), ("daily", 1, 40)):
            r = np.array(list(pool.map(one, [(every, s) for s in range(runs)])))
            e = np.sqrt(np.mean(r ** 2, axis=0))
            m = np.median(r, axis=0)
            print(f"{name:8s} {runs:3d} runs | velocity {e[0]:.2f} / {m[1]:.2f} ({m[2]:.2f}) mm/yr | robust {e[3]:.2f} / {m[4]:.2f} mm/yr | "
                  f"step {e[5]:.1f} / {m[6]:.1f} mm | annual {e[7]:.2f} / {m[8]:.2f} mm | scatter {m[9]:.1f} mm")


if __name__ == "__main__":
    main()
