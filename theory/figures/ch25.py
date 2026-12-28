"""Figures of chapter 25 (satellites and inertial sensors)."""

import contextlib
import csv
import io
import re
from pathlib import Path

import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from style import BLUE, GREEN, GREY, INK, ORANGE, plt, save

from pygnsslab.inertial import allan_deviation
from pygnsslab.io import ImuData

CHAPTER = Path(__file__).parents[1] / "25-inertial-sensors.md"
RESULTS = Path(__file__).parents[2] / "studies" / "gnss_ins" / "results"


def allan():
    """Two hours at rest: white noise and a slowly changing bias."""
    rng = np.random.default_rng(25)
    dt, n = 0.05, 144000
    noise, sigma, tau = 0.3, 8.0, 400.0                       # deg/sqrt(h), deg/h, s
    phi = np.exp(-dt / tau)
    steps = rng.normal(size=n) * sigma * np.sqrt(1 - phi**2)
    bias = np.empty(n)
    value = sigma * rng.normal()
    for k in range(n):
        value = phi * value + steps[k]
        bias[k] = value
    rate = bias + rng.normal(size=n) * noise * 60 / np.sqrt(dt)     # deg/h
    gyro = np.radians(np.column_stack([rate, rate, rate])) / 3600
    epochs = np.datetime64("2026-01-01T00:00:00", "ns") + (np.arange(n) * dt * 1e9).astype("timedelta64[ns]")
    times, g, _ = allan_deviation(ImuData(epochs, np.zeros((n, 3)), gyro))
    g = np.degrees(g[:, 0]) * 3600
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    ax.loglog(times, g, color=BLUE)
    ax.loglog(times, noise * 60 / np.sqrt(times), color=ORANGE, ls="--", lw=1.3)
    ax.plot(1.0, noise * 60, "o", color=ORANGE, ms=6)
    ax.annotate(r"$N_g$ at 1 s", (1.0, noise * 60), xytext=(8, 6), textcoords="offset points", color=INK)
    k = int(np.argmin(g))
    ax.annotate("lowest value", (times[k], g[k]), xytext=(0, 12), textcoords="offset points", ha="center", color=INK)
    ax.set(xlabel="length of the intervals [s]", ylabel="Allan deviation [deg/h]")
    save(fig, "ch25-allan")


def plane():
    """The program of the chapter."""
    code = re.findall(r"```python\n(.*?)```", CHAPTER.read_text(encoding="utf-8"), flags=re.S)
    names = {"np": np}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(next(c for c in code if "def navigate" in c), names)
    t = names["t"][1:]
    seen, gap = names["navigate"](lambda s: True), names["navigate"](lambda s: not 200 < s <= 260)
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(7.0, 4.8))
    axes[0].fill_between(t, 1e-3, np.degrees(seen[:, 1]), color=BLUE, alpha=0.15, lw=0)
    axes[0].semilogy(t, np.degrees(seen[:, 1]), color=BLUE, label="standard deviation")
    axes[0].semilogy(t, np.abs(np.degrees(seen[:, 0])), color=ORANGE, lw=1.0, label="error")
    axes[0].set(ylabel="heading [deg]", ylim=(0.005, 60))
    axes[0].yaxis.set_major_formatter("{x:g}")
    axes[0].legend(loc="upper right", ncols=2)
    for x, name in ((10, "start"), (60, "curves")):
        axes[0].axvline(x, color=GREY, lw=1.0, ls=":")
        axes[0].annotate(name, (x, 0.0075), xytext=(4, 0), textcoords="offset points", color=INK)
    axes[1].axvspan(200, 260, color=GREY, alpha=0.18, lw=0)
    axes[1].plot(t, gap[:, 3], color=BLUE)
    axes[1].plot(t, gap[:, 2], color=ORANGE, lw=1.2)
    axes[1].text(230, 1.12, "no satellites", ha="center", color=INK)
    axes[1].set(xlabel="time [s]", ylabel="position [m]", ylim=(0, 1.3), xlim=(0, 300))
    fig.align_ylabels()
    fig.tight_layout(h_pad=0.6)
    save(fig, "ch25-plane")


def coupling():
    fig, axes = plt.subplots(2, 1, figsize=(7.0, 4.2))
    def box(ax, x, y, w, text, color):
        ax.add_patch(FancyBboxPatch((x, y - 0.13), w, 0.26, boxstyle="round,pad=0.01,rounding_size=0.03", fc=color + "22", ec=color, lw=1.3))
        ax.text(x + w / 2, y, text, ha="center", va="center", color=INK, fontsize=9)

    def arrow(ax, a, b, text="", where=(0, 0.06), **more):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12, color=INK, lw=1.2, **more))
        if text:
            ax.text((a[0] + b[0]) / 2 + where[0], (a[1] + b[1]) / 2 + where[1], text, ha="center", va="bottom", color=INK, fontsize=8.5)

    for ax in axes:
        ax.set(xlim=(0, 2.4), ylim=(0, 1.02))
        ax.axis("off")
        box(ax, 0.02, 0.80, 0.34, "receiver", BLUE)
        box(ax, 0.02, 0.22, 0.34, "IMU", ORANGE)
        arrow(ax, (2.10, 0.50), (2.36, 0.50))
    top, low = axes
    box(top, 0.86, 0.80, 0.46, "GNSS filter", BLUE)
    box(top, 1.64, 0.50, 0.46, "filter of the\nerrors", GREEN)
    box(top, 0.86, 0.22, 0.46, "strapdown", ORANGE)
    arrow(top, (0.37, 0.80), (0.85, 0.80), "observations")
    arrow(top, (1.33, 0.80), (1.64, 0.60), "positions", (0.10, 0.03))
    arrow(top, (0.37, 0.22), (0.85, 0.22), "rate, force")
    arrow(top, (1.33, 0.25), (1.64, 0.43), "trajectory", (-0.09, 0.05))
    arrow(top, (1.84, 0.36), (1.33, 0.15), "errors", (0.17, -0.14), connectionstyle="arc3,rad=-0.3")
    box(low, 1.44, 0.50, 0.66, "one filter: errors,\nclock, ambiguities", GREEN)
    box(low, 0.76, 0.22, 0.42, "strapdown", ORANGE)
    arrow(low, (0.37, 0.80), (1.44, 0.60), "observations", (0.06, 0.05))
    arrow(low, (0.37, 0.22), (0.75, 0.22), "rate, force")
    arrow(low, (1.19, 0.25), (1.44, 0.41), "trajectory", (-0.10, 0.05))
    arrow(low, (1.72, 0.36), (1.19, 0.15), "errors", (0.18, -0.14), connectionstyle="arc3,rad=-0.3")
    fig.tight_layout(h_pad=0.4)
    save(fig, "ch25-coupling")


def gaps():
    """Measured: medians of 17 interruptions of 60 s (studies/gnss_ins)."""
    with open(RESULTS / "texcup_interruptions.csv") as file:
        rows = list(csv.DictReader(file))
    t = np.array([float(r["second"]) for r in rows])
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.0, 3.4))
    for ax, imu, title in zip(axes, ("LORD", "Bosch"), ("industrial IMU", "consumer IMU")):
        for name, color, label in ((f"{imu} tight", GREY, "filter"), (f"{imu} tight car", BLUE, "with vehicle constraint"),
                                   (f"{imu} tight smoothed car", ORANGE, "and smoothed")):
            ax.semilogy(t, [float(r[name]) for r in rows], color=color, label=label)
        ax.set(xlabel="seconds without satellites", xlim=(0, 61), title=title)
        ax.yaxis.set_major_formatter("{x:g}")
    axes[0].set_ylabel("horizontal error [m]")
    axes[0].legend(loc="upper left", fontsize=8.5)
    axes[0].set_ylim(0.008, 60)
    fig.tight_layout()
    save(fig, "ch25-gaps")


if __name__ == "__main__":
    gaps()
    allan()
    plane()
    coupling()
