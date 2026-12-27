"""Simulated series: do the stated uncertainties hold, and how many days are needed?

A velocity of 12 mm/yr, seasonal motion, a known step of 10 mm, one outlier, white noise and flicker
noise that began 64 years before the first position, sampled daily, weekly and on the 15th of every month.
First four years with a white noise of 2 mm and a flicker noise of 1.5 mm per innovation; then other
mixtures of the noise and ten years, without the step.

    python simulate.py --jobs 4 > results/simulation.txt
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402

from pygnsslab.timeseries import fit_component  # noqa: E402

PAST = 23376                                           # days


def flicker_noise(n, rng):
    """``n`` daily values of flicker noise with innovations of variance 1."""
    m = n + PAST
    k = np.arange(1, m)
    psi = np.cumprod(np.concatenate([[1.0], (k - 0.5) / k]))
    return np.fft.irfft(np.fft.rfft(psi, 2 * m) * np.fft.rfft(rng.normal(size=m), 2 * m), 2 * m)[PAST:m]


def one(task):
    every, years, white, flicker, step, seed = task
    rng = np.random.default_rng([seed, every, years])
    n = int(years * 365.25)
    t = 22.95 + np.arange(n) / 365.25
    y = 1e-3 * (flicker * flicker_noise(n, rng) + rng.normal(0.0, white, n))
    y += 0.012 * (t - t[0]) + 0.003 * np.cos(2 * np.pi * (t - 0.2)) + 0.001 * np.sin(4 * np.pi * t)
    steps = [24.6] if step else []
    if step:
        y += 0.010 * (t >= 24.6)
    day = np.round(14 + 30.4375 * np.arange(12 * years)).astype(int) if every == 30 else np.arange(0, n, every)
    t, y = t[day], y[day]
    y[5] += 0.05
    fit = fit_component(t, y, steps)
    ols = fit_component(t, y, steps, flicker=0.0)
    return [1e3 * v for v in (fit.velocity - 0.012, fit.velocity_sigma, ols.velocity_sigma, fit.robust - 0.012, fit.robust_sigma,
                              fit.steps[0] - 0.010 if step else 0.0, fit.step_sigmas[0] if step else 0.0,
                              fit.amplitudes[1.0] - 0.003, fit.amplitude_sigmas[1.0], fit.rms, 1e-3 * fit.flicker)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--part", choices=("samplings", "mixtures"), help="only one of the two tables")
    args = ap.parse_args()
    names = {30: "monthly", 7: "weekly", 1: "daily"}

    def series(pool, *task, runs):
        r = np.array(list(pool.map(one, [(*task, s) for s in range(runs)], chunksize=4)))
        return r, np.sqrt(np.mean(r ** 2, axis=0)), np.median(r, axis=0)

    with ProcessPoolExecutor(args.jobs) as pool:
        if args.part != "mixtures":
            print("RMS error / median of the stated standard deviation (velocity in brackets: with white noise only)")
            for every, runs in ((30, 1200), (7, 600), (1, 160)):
                r, e, m = series(pool, every, 4, 2.0, 1.5, True, runs=runs)
                print(f"{names[every]:8s} {runs:4d} runs | velocity {e[0]:.2f} / {m[1]:.2f} ({m[2]:.2f}) mm/yr | robust {e[3]:.2f} / {m[4]:.2f} mm/yr | "
                      f"step {e[5]:.1f} / {m[6]:.1f} mm | annual {e[7]:.2f} / {m[8]:.2f} mm | scatter {m[9]:.1f} mm", flush=True)
        if args.part != "samplings":
            print("\nother mixtures, no step: velocity [mm/yr], RMS error / RMS of the stated standard deviation, and how often the error is within one and two of them")
            for every, years, runs in ((30, 4, 1200), (7, 4, 400), (30, 10, 600)):
                for white, flicker in ((2.0, 0.0), (2.0, 0.75), (2.0, 1.5), (1.0, 1.5)):
                    r, e, m = series(pool, every, years, white, flicker, False, runs=runs)
                    z = np.abs(r[:, 0] / r[:, 1])
                    print(f"{names[every]:8s} {years:2d} years, white {white:.1f} mm, flicker {flicker:.2f} mm, {runs:4d} runs | {e[0]:.2f} / {e[1]:.2f} | "
                          f"{100 * np.mean(z < 1):.0f} %  {100 * np.mean(z < 2):.0f} % | estimated share of flicker noise {m[10]:.2f}", flush=True)


if __name__ == "__main__":
    main()
