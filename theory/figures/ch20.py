"""Figures of chapter 20 (GLONASS and other special cases)."""

from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

from pygnsslab import io
from pygnsslab.models.beidou import code_variation_correction
from pygnsslab.positioning.glonass import channel_table

DATA = Path(__file__).parents[2] / "tests" / "data"
C, DELTA = 299792458.0, 1 / 2848
LAM0 = C / 1602e6


def linear_errors():
    fig, ax = plt.subplots()
    dk = np.arange(0, 14)
    for rate, text, color, at, below in ((5 * LAM0 * DELTA, "datum wrong by 5 cycles", GREEN, 12.9, False), (0.0059, "bias of 6 mm per channel", ORANGE, 13.2, True),
                                         (0.0245, "bias of 24 mm per channel", BLUE, 7.6, False)):
        ax.plot(dk, 1e3 * rate * dk, "o-", color=color, ms=4)
        ax.annotate(text, (at, 1e3 * rate * at), xytext=(-6 if not below else 0, -31 if below else 9), textcoords="offset points", ha="right", color=color)
    ax.axhline(500 * LAM0, color=RED, lw=1.2, ls="--")
    ax.text(13, 500 * LAM0 + 5, "half a wavelength", color=RED, ha="right", va="bottom")
    ax.set(xlabel="difference of the channel numbers", ylabel="error of the double difference [mm]", xlim=(-0.2, 13.2), ylim=(-8, 235))
    save(fig, "ch20-linear-errors")


def zero_baseline():
    """Double differences [cycles] at rate zero, channel differences, wavelengths (as in the example of section 20.5)."""
    rover = io.read_rinex_obs(DATA / "WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
    base = io.read_rinex_obs(DATA / "WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
    channel = channel_table(rover, base, io.read_rinex_nav(DATA / "BRDC00IGS_R_20262850400_04H_GR.rnx.gz"))
    k = np.array([channel[str(s)] for s in rover.systems["R"].sats])
    lam = LAM0 / (1 + k * DELTA)
    x = (rover.grid("R", "L1C") - base.grid("R", "L1C")) * lam
    code = rover.grid("R", "C1C") - base.grid("R", "C1C")
    dd = x - x[:, [0]]
    use = (np.isfinite(dd).sum(axis=0) > 60) & (np.nanmax(np.abs(np.diff(dd, axis=0)), axis=0) < 0.05)
    use[0] = False
    datum = np.round(np.nanmean(x[:, 0] - code[:, 0]) / lam[0])
    return (np.nanmean(dd[:, use], axis=0) + lam[0] * datum) / lam[use], k[use], k[0], lam[use]


def fractions():
    a0, k, kr, lam = zero_baseline()
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.0, 3.2))
    for ax, rate, title in zip(axes, (0.0, -0.02455), ("no bias rate", "rate of $-$24.55 mm per channel")):
        a = a0 - rate * (k - kr) / lam
        ax.axhline(0, color=GREY, lw=1)
        ax.vlines(k, 0, a - np.round(a), color=BLUE, lw=1.5)
        ax.plot(k, a - np.round(a), "o", color=BLUE, ms=6)
        ax.plot([kr], [0], "s", color=ORANGE, ms=7)
        ax.text(0.03, 0.96, title, transform=ax.transAxes, va="top", color=INK)
        ax.set(xlabel="channel number", ylim=(-0.55, 0.62), xlim=(-7.8, 6.8), xticks=range(-7, 7, 2))
    axes[0].annotate("reference", (kr, 0), xytext=(4, 6), textcoords="offset points", color=ORANGE)
    axes[0].set_ylabel("distance from the integer [cycles]")
    fig.tight_layout()
    save(fig, "ch20-fractions")


def scan():
    a0, k, kr, lam = zero_baseline()
    grid = np.arange(-0.0936, 0.0936, 0.0001)

    def rms(sel):
        a = a0[sel] - grid[:, None] * (k[sel] - kr) / lam[sel]
        return np.sqrt(np.mean((a - np.round(a)) ** 2, axis=1))

    fig, ax = plt.subplots()
    few = np.isin(k, [-7, -4, 6])
    ax.axhline(12 ** -0.5, color=GREY, lw=1.2)
    ax.plot(1e3 * grid, rms(few), color=ORANGE, lw=1.1, ls="--")
    ax.plot(1e3 * grid, rms(np.ones(k.size, bool)), color=BLUE)
    ax.annotate("all satellites", (-24.5, 0.012), xytext=(-29, 0.028), color=BLUE, ha="right", va="center")
    ax.annotate("four satellites", (64, 0.05), xytext=(82, 0.05), color=ORANGE, ha="right", va="center")
    ax.set(xlabel="trial rate [mm per channel]", ylabel="RMS distance from integers [cycles]", xlim=(-94, 94), ylim=(0, 0.47))
    save(fig, "ch20-scan")


def beidou():
    el = np.arange(0, 91.0)
    f1, f3 = 1561.098e6, 1268.52e6
    a = f1 ** 2 / (f1 ** 2 - f3 ** 2)
    b1, b3 = (code_variation_correction("M", b, np.radians(el)) for b in "26")
    fig, ax = plt.subplots()
    for v, text, color, dy in ((a * b1 + (1 - a) * b3, "ionosphere-free", ORANGE, 0), (b1, "B1I", BLUE, 0), (b3, "B3I", GREEN, 0)):
        ax.plot(el, v, color=color)
        ax.text(91, v[-1] + dy, text, color=color, va="center")
    ax.set(xlabel="elevation [degrees]", ylabel="correction to be added [m]", xlim=(0, 90), xticks=range(0, 91, 10))
    save(fig, "ch20-beidou-code")


if __name__ == "__main__":
    linear_errors()
    fractions()
    scan()
    beidou()
