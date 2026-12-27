"""Figures of chapter 6 (signals and observations)."""

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save


def frequencies():
    rows = [  # system, colour, [(name, MHz, half width drawn)]
        ("GPS, QZSS", BLUE, [("L5", 1176.45), ("L2", 1227.60), ("L6 (QZSS)", 1278.75), ("L1", 1575.42)]),
        ("GLONASS", RED, [("G3", 1202.025), ("G2", (1242.9375, 1248.625)), ("G1", (1598.0625, 1605.375))]),
        ("Galileo", GREEN, [("E5a", 1176.45), ("E5b", 1207.14), ("E6", 1278.75), ("E1", 1575.42)]),
        ("BeiDou", ORANGE, [("B2a", 1176.45), ("B2b", 1207.14), ("B3I", 1268.52), ("B1I", 1561.098), ("B1C", 1575.42)]),
    ]
    fig, (a, b) = plt.subplots(1, 2, sharey=True, figsize=(7.4, 3.3), gridspec_kw={"width_ratios": [130, 75], "wspace": 0.05})
    a.set_xlim(1165, 1295)
    b.set_xlim(1545, 1620)
    for y, (system, colour, bands) in enumerate(rows[::-1]):
        for name, f in bands:
            ax = a if np.mean(f) < 1400 else b
            lo, hi = f if isinstance(f, tuple) else (f - 0.7, f + 0.7)
            ax.bar((lo + hi) / 2, 0.42, width=hi - lo, bottom=y, color=colour)
            ax.text((lo + hi) / 2, y + 0.47, name, ha="center", va="bottom", fontsize=9, color=INK,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8})
    for f, ax in ((1176.45, a), (1207.14, a), (1575.42, b)):
        ax.axvline(f, color=GREY, lw=0.8, ls=":", zorder=0)
    a.set_yticks([y + 0.21 for y in range(4)], [r[0] for r in rows[::-1]])
    a.set_ylim(-0.15, 3.85)
    for ax in (a, b):
        ax.grid(False)
        ax.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    a.set_xticks([1180, 1200, 1220, 1240, 1260, 1280])
    b.set_xticks([1560, 1580, 1600])
    fig.supxlabel("frequency [MHz]", y=-0.02, fontsize=10)
    save(fig, "ch06-frequencies")


def signal_structure():
    chips = np.array([1, -1, -1, 1, 1, 1, -1, 1, -1, -1, 1, -1])
    data = np.array([1] * 6 + [-1] * 6)
    per = 200
    t = np.arange(chips.size * per) / per
    x, d = np.repeat(chips, per), np.repeat(data, per)
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    carrier = np.cos(2 * np.pi * 2 * t)
    for y, sig, colour, name in ((6.6, d, ORANGE, "data"), (4.4, x, BLUE, "code"), (2.2, carrier, GREY, "carrier"), (0, d * x * carrier, INK, "signal")):
        ax.plot(t, y + 0.75 * sig, color=colour, lw=1.6 if name != "signal" else 1.4)
        ax.text(-0.25, y, name, ha="right", va="center", color=colour if colour != GREY else INK)
    for k in np.nonzero(np.diff(chips * data))[0] + 1:
        ax.plot([k, k], [-1.0, 0.95], color=RED, lw=0.9, ls=":")
    ax.annotate("", (0, 5.42), (1, 5.42), arrowprops={"arrowstyle": "<->", "color": INK, "lw": 0.9})
    ax.text(1.12, 5.42, "one chip", va="center", fontsize=9)
    ax.text(6.05, 7.75, "change of the data bit", fontsize=9, ha="center", va="center")
    ax.text(12.0, -1.45, "red: the carrier flips by half a cycle", color=RED, fontsize=9, ha="right")
    ax.set(xlim=(-1.6, 12.2), ylim=(-1.8, 8.1))
    ax.axis("off")
    save(fig, "ch06-signal-structure")


def ca_code(a, b):
    g1, g2, out = [1] * 10, [1] * 10, []
    for _ in range(1023):
        out.append(g1[9] ^ g2[a - 1] ^ g2[b - 1])
        g1 = [g1[2] ^ g1[9]] + g1[:9]
        g2 = [g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]] + g2[:9]
    return 1 - 2 * np.array(out)


def correlation():
    rng = np.random.default_rng(6)
    per, periods = 4, 10
    n = 1023 * per
    codes = {5: np.repeat(ca_code(1, 9), per), 7: np.repeat(ca_code(1, 8), per), 9: np.repeat(ca_code(3, 10), per)}
    delay = {5: 611.25, 7: 87.5, 9: 300.75}
    one = {p: np.roll(codes[p], int(delay[p] * per)) for p in codes}
    y = np.tile(sum(one.values()), periods) + 5.0 * rng.standard_normal(n * periods)
    r = np.fft.ifft(np.fft.fft(y.reshape(periods, n).mean(0)) * np.conj(np.fft.fft(codes[5]))).real / n
    chips = np.arange(n) / per
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 4.6), gridspec_kw={"hspace": 0.55})
    m = slice(0, 60 * per)
    a.plot(chips[m], y[:n][m], color=GREY, lw=0.8)
    a.step(chips[m], one[5][m], color=BLUE, lw=1.6, where="post")
    a.set(xlabel="time [chips]", ylabel="amplitude", xlim=(0, 60), ylim=(-19, 19), yticks=[-10, 0, 10])
    b.plot(chips, r, color=BLUE, lw=0.7)
    b.annotate("611.25 chips", (611.25, 0.96), (560, 0.86), ha="right", va="center", arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.8})
    b.set(xlabel="delay of the replica [chips]", ylabel="correlation", xlim=(0, 1023), ylim=(-0.25, 1.15), yticks=[0, 0.5, 1])
    ins = b.inset_axes([0.76, 0.42, 0.22, 0.62])
    k = np.abs(chips - 611.25) < 3
    ins.plot(chips[k], r[k], color=BLUE, marker="o", ms=2.5, lw=1.0)
    e = np.linspace(-3, 3, 200)
    ins.plot(611.25 + e, np.clip(1 - np.abs(e), 0, None), color=ORANGE, lw=1.0, ls="--")
    ins.set(xticks=[609, 611, 613], yticks=[])
    ins.tick_params(labelsize=8)
    ins.set_facecolor("white")
    save(fig, "ch06-correlation")


def ambiguity():
    t = np.linspace(0, 60, 601)
    rho = 40 - 1.15 * t + 0.017 * t**2          # distance in wavelengths, minus a large constant
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    ax.plot(t, rho, color=GREY)
    ax.text(4.5, 41.5, r"distance $\rho/\lambda$", color=INK, va="center")
    one, two = t <= 34, t >= 40
    ax.plot(t[one], rho[one] - 27, color=BLUE)
    ax.plot(t[two], rho[two] - 11, color=BLUE)
    ax.axvspan(34, 40, color="#f1f3f5", lw=0)
    ax.text(37, 47.5, "signal\ninterrupted", ha="center", va="center", fontsize=9)
    for x, shift, name in ((10, 27, r"$N_1$"), (54, 11, r"$N_2$")):
        y = np.interp(x, t, rho)
        ax.annotate("", (x, y - shift), (x, y), arrowprops={"arrowstyle": "<->", "color": ORANGE, "lw": 1.4})
        ax.text(x + 0.9, y - shift / 2, name, color=ORANGE, va="center", fontsize=12)
    ax.text(3.0, -9.5, r"phase observation $\phi$", color=BLUE, ha="left")
    ax.set(xlabel="time [s]", ylabel="cycles (minus a constant)", xlim=(0, 60), ylim=(-14, 52))
    save(fig, "ch06-ambiguity")


if __name__ == "__main__":
    frequencies()
    signal_structure()
    correlation()
    ambiguity()
