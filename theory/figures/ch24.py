"""Figures of chapter 24 (coordinates over the years)."""

from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

from pygnsslab.timeseries import CoordinateSeries

SERIES = Path(__file__).parents[2] / "studies" / "coordinate_series" / "results" / "positions" / "PTVL.csv"


def coefficients(kappa, n):
    h = np.ones(n)
    for i in range(1, n):
        h[i] = h[i - 1] * (i - 1 + kappa / 2) / i
    return h


def port_vila():
    s = CoordinateSeries.read_csv(SERIES)
    motion = s.fit(["2024-12-17"])
    dense = np.arange(s.epochs[0], s.epochs[-1], np.timedelta64(5, "D"))
    model = 1e3 * motion.predict(dense)
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7.0, 5.2))
    quake = np.datetime64("2024-12-17")
    for ax, i, name in zip(axes, range(3), ("east", "north", "up")):
        for part in (dense < quake, dense >= quake):
            ax.plot(dense[part], model[part, i], color=GREY, lw=1.4)
        ax.plot(s.epochs, 1e3 * s.enu[:, i], "o", color=BLUE, ms=4)
        ax.axvline(quake, color=ORANGE, lw=1.1, ls="--")
        ax.set_ylabel(f"{name} [mm]")
        ax.margins(y=0.12)
    axes[0].annotate("earthquake", (quake, 1.0), xycoords=("data", "axes fraction"), xytext=(6, -12), textcoords="offset points", color=ORANGE)
    fig.align_ylabels()
    fig.tight_layout(h_pad=0.6)
    save(fig, "ch24-port-vila")


def annual_bias():
    T = np.linspace(0.6, 6, 900)
    error = 6 / (np.pi * T ** 2) * np.abs(np.cos(np.pi * T) - np.sin(np.pi * T) / (np.pi * T))
    fig, ax = plt.subplots(figsize=(7.0, 3.2))
    ax.plot(T, 6 / (np.pi * T ** 2), color=GREY, ls="--", lw=1.2)
    ax.plot(T, error, color=BLUE)
    ax.axvline(2.5, color=ORANGE, lw=1.2)
    ax.text(2.56, 1.72, "2.5 years", color=ORANGE)
    ax.set(xlabel="length of the series [years]", ylabel="largest velocity error [mm/yr]", xlim=(0.6, 6), ylim=(0, 2))
    save(fig, "ch24-annual-bias")


def noise():
    rng = np.random.default_rng(12)
    n = 4 * 365
    t = np.arange(n) / 365
    fig, axes = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(7.0, 4.8))
    for ax, kappa, name, color in zip(axes, (0, 1, 2), ("white noise", "flicker noise", "random walk"), (GREY, BLUE, GREEN)):
        x = np.convolve(coefficients(kappa, 2 * n), rng.normal(size=2 * n))[n:2 * n]
        x = (x - x.mean()) / x.std()
        ax.plot(t, x, color=color, lw=0.7)
        line = np.polyfit(t, x, 1)
        ax.plot(t, np.polyval(line, t), color=ORANGE, lw=1.6)
        ax.text(0.012, 1.02, name, transform=ax.transAxes, color=INK, weight="bold", fontsize=9.5)
        ax.text(0.995, 1.02, f"fitted: {line[0]:+.2f} mm/yr".replace("-", "\u2212"), transform=ax.transAxes, color=ORANGE, ha="right", fontsize=9.5)
        ax.set(ylabel="[mm]", ylim=(-3.6, 3.6), xlim=(0, 4))
    axes[-1].set_xlabel("time [years]")
    fig.tight_layout(h_pad=0.8)
    save(fig, "ch24-noise")


def velocities():
    """The test of section 24.7."""
    rng = np.random.default_rng(24)
    n, past = 4 * 365, 4000
    t = 20 + np.arange(n) / 365.25
    A = np.column_stack([np.ones(n), t - t.mean()] + [f(2 * np.pi * t / p) for p in (1, 0.5) for f in (np.cos, np.sin)])
    h = coefficients(1, n + past)
    Y = np.column_stack([1.5 * np.convolve(h, rng.normal(size=n + past))[past:n + past] + rng.normal(0, 2.0, n) for _ in range(300)])
    lag = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])                         # (24.21), (24.22)
    D = np.concatenate([[0.0], 4 / np.pi * np.cumsum(1 / (2.0 * np.arange(1, n) - 1))])[lag]
    J = -0.5 * (D - D.mean(axis=0) - D.mean(axis=1)[:, None] + D.mean())
    WA = np.linalg.solve(4 * np.eye(n) + 2.25 * J, A)
    Q = np.linalg.inv(A.T @ WA)
    v = 12 + (Q @ WA.T @ Y)[1]
    white = 3.0 * np.sqrt(np.linalg.inv(A.T @ A)[1, 1])
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ax.hist(v, bins=np.arange(10.25, 13.8, 0.25), color="#c9d6e4", edgecolor="white", density=True)
    x = np.linspace(10.2, 13.8, 1500)
    for s, color in ((np.sqrt(Q[1, 1]), BLUE), (white, ORANGE)):
        ax.plot(x, np.exp(-0.5 * ((x - 12) / s) ** 2) / s / np.sqrt(2 * np.pi), color=color)
    ax.set(xlabel="velocity [mm/yr]", ylabel="probability density", xlim=(10.2, 13.8), ylim=(0, 1.9))
    ax.text(12.24, 1.62, "promised with white noise\n(peak at 5.7, cut off)", color=ORANGE, va="center")
    ax.text(12.72, 0.52, "promised with white\nand flicker noise", color=BLUE, va="center")
    ax.text(10.28, 0.42, "300 simulated\nvelocities", color=INK, va="center")
    print(f"white {white:.3f}, peak {1 / white / np.sqrt(2 * np.pi):.1f}, flicker {np.sqrt(Q[1, 1]):.3f}, real {v.std():.3f}")
    save(fig, "ch24-velocities")


if __name__ == "__main__":
    port_vila()
    annual_bias()
    noise()
    velocities()
