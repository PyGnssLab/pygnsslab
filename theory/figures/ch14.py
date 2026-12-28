"""Figures of chapter 14 (cycle slips, clock jumps and outliers).

The figure of the code noise reads a file of the test data with pygnsslab.
"""

from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save

C = 299_792_458.0
F1, F2 = 1575.42e6, 1227.60e6


def pairs():
    n1, n2 = (a.ravel() for a in np.meshgrid(np.arange(-12, 13), np.arange(-12, 13)))
    keep = (n1 != 0) | (n2 != 0)
    n1, n2 = n1[keep], n2[keep]
    gf, mw = np.abs(C / F1 * n1 - C / F2 * n2) > 0.043, np.abs(n1 - n2) > 1.8
    fig, ax = plt.subplots(figsize=(5.6, 5.0))
    ax.plot([-12.6, 12.6], [-12.6 * 60 / 77, 12.6 * 60 / 77], color=GREY, lw=1)
    for m, color, size in ((gf, BLUE, 9), (~gf & mw, GREEN, 55), (~gf & ~mw, RED, 55)):
        ax.scatter(n1[m], n2[m], s=size, color=color, lw=0, zorder=3)
    for a, b, dx, dy in ((4, 3, 1.0, -2.2), (5, 4, -3.4, 2.0), (9, 7, 1.2, -2.2)):
        ax.annotate(f"({a}, {b})", (a, b), (a + dx, b + dy), color=GREEN if a == 9 else RED, fontsize=10, zorder=4,
                    bbox=dict(fc="white", ec="none", pad=1.2), arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
    ax.set_xlabel("slip on L1 [cycles]")
    ax.set_ylabel("slip on L2 [cycles]")
    ax.set_aspect("equal")
    ax.set_xlim(-12.6, 12.6)
    ax.set_ylim(-12.6, 12.6)
    ax.set_xticks(range(-12, 13, 4))
    ax.set_yticks(range(-12, 13, 4))
    save(fig, "ch14-pairs")


def combinations():
    """The simulated satellite of the example in section 14.5."""
    l1, l2, mu2 = C / F1, C / F2, (F1 / F2) ** 2
    t = np.arange(120) * 30.0
    rng = np.random.default_rng(14)
    rho = 2.2e7 - 450.0 * t + 0.045 * t ** 2
    iono = 4.0 + 1.2 * np.sin(t / 1500.0)
    phase = np.column_stack([rho - iono, rho - mu2 * iono]) + 0.002 * rng.normal(size=(120, 2))
    code = np.column_stack([rho + iono, rho + mu2 * iono]) + 0.2 * rng.normal(size=(120, 2))
    slips = ((40, 1, 0), (70, 9, 7), (100, 4, 3))
    for k, n1, n2 in slips:
        phase[k:] += (l1 * n1, l2 * n2)
    gf = phase[:, 0] - phase[:, 1]
    d = 1e3 * (gf[2:] - 2 * gf[1:-1] + gf[:-2])
    mw = ((F1 * phase[:, 0] - F2 * phase[:, 1]) / (F1 - F2) - (F1 * code[:, 0] + F2 * code[:, 1]) / (F1 + F2)) / (C / (F1 - F2))
    mw -= mw[:40].mean()
    k = np.arange(120)
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.0), sharex=True)
    axes[0].plot(k, 1e-3 * (phase[:, 0] - phase[0, 0]), color=INK)
    axes[0].set_ylabel("phase L1 [km]")
    axes[1].axhspan(-43, 43, color=GREY, alpha=0.18, lw=0)
    axes[1].plot(k[2:], d, ".-", color=BLUE, lw=1, ms=4)
    axes[1].set_ylabel("geometry-free,\n2nd difference [mm]")
    axes[1].set_ylim(-250, 290)
    axes[2].plot(k, mw, ".", color=GREEN, ms=5)
    for a, b, level in ((0, 40, 0), (40, 70, 1), (70, 100, 3), (100, 120, 4)):
        axes[2].plot([a, b], [level, level], color=INK, lw=1.2, ls="--")
    axes[2].set_ylabel("Melbourne-W.\n[cycles]")
    axes[2].set_xlabel("epoch (30 s)")
    axes[2].set_xlim(0, 119)
    axes[2].set_ylim(-1, 5)
    for epoch, n1, n2 in slips:
        for ax in axes:
            ax.axvline(epoch - 0.5, color=ORANGE, lw=1, zorder=0)
        axes[0].text(epoch + 0.8, -20, f"({n1}, {n2})", color=ORANGE, va="center")
    axes[1].text(2, 62, "limit", color=INK, fontsize=9)
    fig.align_ylabels(axes)
    fig.tight_layout()
    save(fig, "ch14-combinations")


def masking():
    """The nine satellites of the example in section 14.7."""
    lam = C / F1
    az, el = np.radians([15, 60, 95, 140, 180, 215, 260, 300, 340]), np.radians([55, 20, 70, 35, 25, 60, 15, 45, 30])
    a = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el), np.ones(9)])
    limit = np.full(9, 0.085)
    limit[4] = 0.8
    y = 0.4 + 0.005 * np.random.default_rng(3).normal(size=9)
    y[4] += 100 * lam

    def misfit(use):
        q, _ = np.linalg.qr(a[use])
        r = y[use] - q @ (q.T @ y[use])
        return np.abs(r) / np.sqrt(np.maximum(1 - np.sum(q ** 2, axis=1), 1e-9))

    use = np.arange(9)
    while use.size >= 6:
        use = np.delete(use, np.argmax(misfit(use) / limit[use]))
    wrong = y - a @ np.linalg.lstsq(a[use], y[use], rcond=None)[0]
    good = np.delete(np.arange(9), 4)
    right = y - a @ np.linalg.lstsq(a[good], y[good], rcond=None)[0]
    n = np.arange(1, 10)
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.2))
    axes[0].bar(n, misfit(np.arange(9)) / limit, color=[ORANGE if i == 5 else BLUE for i in n], width=0.65)
    axes[0].axhline(1, color=INK, lw=1, ls="--")
    axes[0].set_ylabel("misfit / limit")
    axes[0].text(0.4, 112, "all satellites", va="center")
    for ax, v, title, taken in ((axes[1], wrong, "one by one", [i for i in range(9) if i not in use]), (axes[2], right, "smallest group", [4])):
        ax.bar(n, v, color=[RED if i - 1 in taken and i != 5 else ORANGE if i == 5 else BLUE for i in n], width=0.65)
        ax.axhline(0, color=INK, lw=0.8)
        ax.set_ylim(-30, 30)
        ax.text(0.4, 27.5, title, va="center")
        for i in taken:
            ax.text(i + 1, v[i] + (1.5 if v[i] > 0 else -1.5), "out", ha="center", va="bottom" if v[i] > 0 else "top", fontsize=9)
    axes[1].set_ylabel("disagreement with the others [m]")
    axes[0].set_ylim(0, 118)
    for ax in axes:
        ax.set_xticks(n)
        ax.set_xlabel("satellite")
        ax.grid(axis="x", visible=False)
    fig.tight_layout()
    save(fig, "ch14-masking")


def code_noise():
    from pygnsslab import io
    from pygnsslab.positioning.observables import select_signals
    from pygnsslab.preprocess.cycle_slip import detect_cycle_slips

    data = Path(__file__).resolve().parents[2] / "tests" / "data" / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
    obs = io.read_rinex_obs(data)
    sig = select_signals(obs, "G", require_phase=True)
    slip, _ = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq)
    k = 2.0 / ((F1 / F2) ** 2 - 1.0)
    mp = sig.code[:, :, 0] - (1 + k) * sig.phase[:, :, 0] + k * sig.phase[:, :, 1]
    arc = np.cumsum(slip, axis=0)
    for s in range(mp.shape[1]):
        for a in np.unique(arc[:, s]):
            m = (arc[:, s] == a) & np.isfinite(mp[:, s])
            mp[m, s] = mp[m, s] - mp[m, s].mean() if m.sum() >= 20 else np.nan
    snr = sig.snr[:, :, 0]
    ok = np.isfinite(mp) & np.isfinite(snr)
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    ax.plot(snr[ok], mp[ok], ".", color=BLUE, ms=2.5, alpha=0.45)
    centre, rms = [], []
    for low in np.arange(30, 54, 2.0):
        m = ok & (snr >= low) & (snr < low + 2)
        if m.sum() > 20:
            centre.append(low + 1)
            rms.append(np.sqrt(np.mean(mp[m] ** 2)))
    x = np.linspace(31, 54, 60)
    law = np.interp(40, centre, rms) * 10 ** ((40 - x) / 20)
    for sign in (-1, 1):
        ax.plot(centre, sign * np.array(rms), "o-", color=ORANGE, ms=4)
        ax.plot(x, sign * law, color=INK, lw=1.2, ls="--")
    ax.set_xlabel("signal strength $C/N_0$ [dB-Hz]")
    ax.set_ylabel("error of the L1 code [m]")
    ax.set_ylim(-2, 2)
    ax.set_xlim(29, 54.5)
    ax.text(46.8, 0.55, "RMS", color=ORANGE)
    ax.text(31.3, 1.12, "noise law", color=INK)
    save(fig, "ch14-code-noise")


def seconds():
    """Two real events with one observation per second, ``ch14_seconds.csv``."""
    v = np.loadtxt(Path(__file__).parent / "ch14_seconds.csv", delimiter=",")
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True)
    for i, title in enumerate(("Yellowknife, E13: the ionosphere", "Scoresbysund, G04: a slip")):
        for ax, column, color in ((axes[0, i], 1 + 3 * i, BLUE), (axes[1, i], 2 + 3 * i, ORANGE)):
            for x in (-60, -30, 0, 30, 60):
                ax.axvline(x, color=GREY, lw=0.6, alpha=0.6)
            ax.plot(v[:, 0], 1e-3 * v[:, column], color=color, lw=1.4)
        axes[0, i].set_title(title, fontsize=11)
        axes[1, i].set_ylim(-0.65, 0.25)
        axes[1, i].set_xlabel("time [s]")
    axes[0, 0].set_ylabel("geometry-free\nphase [m]")
    axes[1, 0].set_ylabel("ionosphere-free\nlevel [m]")
    save(fig, "ch14-seconds")


if __name__ == "__main__":
    pairs()
    combinations()
    masking()
    code_noise()
    seconds()
