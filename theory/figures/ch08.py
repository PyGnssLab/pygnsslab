"""Figures of chapter 8 (observation equations)."""

import sys
from pathlib import Path

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "src"))
C = 299792458.0
F1, F2 = 1575.42e6, 1227.60e6
L1, L2 = C / F1, C / F2
DATA = ROOT / "tests/data"


def magnitudes():
    terms = [  # name, smallest and largest typical size [m], group
        ("distance", 1.9e7, 4.2e7, 0), ("clocks", 1e1, 3e5, 1), ("Earth rotation", 1, 40, 0), ("ionosphere", 1, 100, 2),
        ("troposphere", 2.3, 25, 2), ("relativity, periodic", 1, 14, 1), ("satellite antenna", 0.5, 3, 3), ("code biases", 0.3, 10, 3),
        ("solid Earth tides", 0.03, 0.3, 0), ("code multipath, noise", 0.1, 3, 4), ("receiver antenna", 0.01, 0.15, 3), ("wind-up", 0.01, 0.3, 3),
        ("ocean loading", 0.002, 0.06, 0), ("relativistic delay", 0.0127, 0.0187, 1), ("phase multipath, noise", 0.001, 0.03, 4),
    ]
    colours = [BLUE, ORANGE, GREEN, GREY, RED]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for y, (name, lo, hi, g) in enumerate(terms[::-1]):
        if hi / lo < 2.3:
            lo, hi = lo / 1.25, hi * 1.25
        ax.barh(y, np.log10(hi / lo), left=np.log10(lo), height=0.58, color=colours[g])
        ax.text(np.log10(hi) + 0.15, y, name, va="center", fontsize=9.5)
    ticks = range(-3, 9, 1)
    names = {-3: "1 mm", -2: "1 cm", -1: "1 dm", 0: "1 m", 1: "10 m", 2: "100 m", 3: "1 km", 4: "10 km", 5: "100 km", 6: "1000 km", 7: r"$10^4$ km", 8: r"$10^5$ km"}
    ax.set_xticks(list(ticks)[::1], [names[k] if k % 2 else "" for k in ticks])
    ax.set(yticks=[], xlim=(-3.1, 9.6), ylim=(-0.7, len(terms) - 0.3))
    ax.spines["left"].set_visible(False)
    ax.grid(axis="y", visible=False)
    for k, (label, colour) in enumerate((("geometry", BLUE), ("clocks, relativity", ORANGE), ("atmosphere", GREEN), ("antennas, electronics", GREY), ("measurement", RED))):
        ax.text(5.6, 4.6 - k * 0.95, label, color=colour if colour != GREY else INK, fontsize=9.5, fontweight="bold", va="center")
    save(fig, "ch08-magnitudes")


def combinations():
    from pygnsslab import io

    obs = io.read_rinex_obs(DATA / "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
    p1, p2, l1, l2 = (obs.series("G07", k) for k in ("C1C", "C2W", "L1C", "L2W"))
    l1, l2, t = l1 * L1, l2 * L2, (obs.epochs - obs.epochs[0]) / np.timedelta64(1, "h")
    mw = ((F1 * l1 - F2 * l2) / (F1 - F2) - (F1 * p1 + F2 * p2) / (F1 + F2)) / (C / (F1 - F2))
    mu = (F1 / F2) ** 2
    pgf, lgf = p2 - p1, l1 - l2
    mp = p1 - l1 - 2 / (mu - 1) * lgf
    fig, ax = plt.subplots(3, 1, figsize=(7.2, 5.6), sharex=True, gridspec_kw={"hspace": 0.28})
    ax[0].plot(t, mw, ".", color=BLUE, ms=3)
    ax[0].axhline(np.nanmean(mw), color=ORANGE, lw=1.3)
    ax[0].set(ylabel="wide-lane cycles", ylim=(np.nanmean(mw) - 1.05, np.nanmean(mw) + 1.05))
    ax[0].text(0.01, 0.93, "Melbourne-Wübbena", transform=ax[0].transAxes, va="top", fontweight="bold", fontsize=9.5)
    ax[1].plot(t, pgf, ".", color=GREY, ms=3)
    ax[1].plot(t, lgf + np.nanmean(pgf - lgf), color=BLUE)
    ax[1].set(ylabel="metres", ylim=(1.6, 6.6))
    ax[1].text(0.01, 0.93, "geometry-free", transform=ax[1].transAxes, va="top", fontweight="bold", fontsize=9.5)
    ax[1].text(0.56, 0.18, "code: grey dots", transform=ax[1].transAxes, color=INK, fontsize=9.5)
    ax[1].text(0.77, 0.18, "phase: blue line", transform=ax[1].transAxes, color=BLUE, fontsize=9.5)
    ax[2].plot(t, mp - np.nanmean(mp), ".", color=GREEN, ms=3)
    ax[2].axhline(0, color=GREY, lw=0.9)
    ax[2].set(ylabel="metres", ylim=(-1.6, 1.6), xlabel="time after 00:00 [h]", xlim=(0, 3))
    ax[2].text(0.01, 0.93, r"code error $MP_1$", transform=ax[2].transAxes, va="top", fontweight="bold", fontsize=9.5)
    fig.align_ylabels()
    save(fig, "ch08-combinations")


def differences():
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), gridspec_kw={"wspace": 0.12})
    a, b, s, k = (0.0, 0.0), (2.6, 0.0), (0.45, 3.0), (2.7, 3.0)
    for ax, double in zip(axes, (False, True)):
        t = np.linspace(-1.0, 3.6, 50)
        ax.fill_between(t, -0.12 - 0.02 * (t - 1.3) ** 2, -0.75, color="#eef1f4", lw=0)
        for sat, colour in ((s, BLUE), (k, ORANGE)) if double else ((s, BLUE),):
            for r in (a, b):
                ax.plot(*zip(sat, r), color=colour, lw=1.6)
            ax.plot(*sat, "s", color=colour, ms=11)
        for r, name in ((a, "a"), (b, "b")):
            ax.plot(*r, "^", color=INK, ms=10)
            ax.text(r[0], r[1] - 0.42, f"receiver {name}", ha="center", va="center", fontsize=9.5)
        ax.text(s[0], s[1] + 0.33, "satellite s", ha="center", color=BLUE, fontsize=9.5)
        if double:
            ax.text(k[0], k[1] + 0.33, "satellite k", ha="center", color=ORANGE, fontsize=9.5)
            ax.text(1.3, -1.25, "double difference: the receiver\nclocks and biases cancel, too", ha="center", va="center", fontsize=9.5)
        else:
            ax.text(1.3, -1.25, "single difference: the clock and the\nbiases of the satellite cancel", ha="center", va="center", fontsize=9.5)
        ax.set(xlim=(-1.0, 3.6), ylim=(-1.6, 3.6))
        ax.axis("off")
    save(fig, "ch08-differences")


def zero_baseline():
    from pygnsslab import io

    a = io.read_rinex_obs(DATA / "WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
    b = io.read_rinex_obs(DATA / "WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
    names = [s for s in map(str, a.systems["G"].sats) if s in set(map(str, b.systems["G"].sats))]
    code, phase = (np.array([b.series(s, k) - a.series(s, k) for s in names]) for k in ("C1C", "L1C"))
    ok = np.isfinite(code + phase).all(axis=1)
    code, phase = code[ok], phase[ok]
    dc, dl = code[1:] - code[0], phase[1:] - phase[0]
    dl = (dl - np.round(np.median(dl, axis=1))[:, None]) * L1 * 1000
    t = np.arange(code.shape[1]) * 0.5
    fig, (x, y) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"wspace": 0.3})
    x.plot(t, dc.T, ".", color=GREY, ms=2.5)
    y.plot(t, dl.T, ".", color=BLUE, ms=2.5)
    x.set(xlabel="time [min]", ylabel="code [m]", ylim=(-2, 2), xlim=(0, 60))
    y.set(xlabel="time [min]", ylabel="phase minus integer [mm]", ylim=(-20, 20), xlim=(0, 60))
    save(fig, "ch08-zero-baseline")


if __name__ == "__main__":
    magnitudes()
    combinations()
    differences()
    zero_baseline()
