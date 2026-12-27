"""Figures of chapter 4 (least squares)."""

import math

import numpy as np
from style import BLUE, GREEN, GREY, INK, ORANGE, RED, plt, save


def projection():
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    ax.set_axis_off()
    ax.set_aspect("equal")
    plane = np.array([[0.0, 0.0], [5.6, 0.0], [7.6, 1.9], [2.0, 1.9]])
    ax.fill(plane[:, 0], plane[:, 1], color="#e4eefb", ec=GREY, lw=1)
    o, foot, y = np.array([1.5, 0.45]), np.array([4.9, 1.05]), np.array([4.9, 3.5])
    arrow = dict(arrowstyle="-|>", lw=2.0, shrinkA=0, shrinkB=0, mutation_scale=15)
    ax.annotate("", y, o, arrowprops=dict(arrow, color=BLUE))
    ax.annotate("", foot, o, arrowprops=dict(arrow, color=GREEN))
    ax.annotate("", y, foot, arrowprops=dict(arrow, color=ORANGE))
    for end, name, off in ((np.array([3.5, 0.2]), "$\\mathbf{a}_1$", (0.12, -0.05)), (np.array([2.25, 1.55]), "$\\mathbf{a}_2$", (-0.12, 0.17))):
        ax.annotate("", end, o, arrowprops=dict(arrow, color=GREY, lw=1.4))
        ax.text(*(end + off), name, color=INK, ha="left", va="center")
    ax.plot([4.9, 4.65, 4.65], [1.33, 1.286, 1.006], color=INK, lw=1)
    ax.text(3.0, 2.35, "observations $\\mathbf{y}$", color=BLUE, ha="right")
    ax.text(5.05, 2.3, "residuals $\\hat{\\mathbf{v}}$", color=ORANGE)
    ax.text(4.3, 0.62, "adjusted $\\mathbf{A}\\hat{\\mathbf{x}}$", color=GREEN, va="center")
    ax.text(7.65, 1.72, "all values $\\mathbf{A}\\mathbf{x}$\nthat the model\ncan produce", color=INK, va="top", fontsize=9)
    ax.set_xlim(-0.1, 9.6)
    ax.set_ylim(-0.1, 3.7)
    save(fig, "ch04-projection")


def line():
    t = np.arange(4.0)
    a = np.column_stack([np.ones(4), t])
    y = np.array([3.0, 5.0, 6.0, 10.0])
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True)
    s = np.array([-0.3, 3.4])
    x = np.linalg.lstsq(a, y, rcond=None)[0]
    for ax, obs in zip(axes, (y, y + [10.0, 0, 0, 0])):
        xh = np.linalg.lstsq(a, obs, rcond=None)[0]
        if obs is not y:
            ax.plot(s, x[0] + x[1] * s, color=GREY, ls="--", lw=1.4)
            ax.text(3.42, 10.2, "without\nthe error", color=GREY, fontsize=9, va="center")
        ax.plot(s, xh[0] + xh[1] * s, color=BLUE)
        ax.vlines(t, a @ xh, obs, color=ORANGE, lw=2)
        ax.plot(t, obs, "o", color=INK, ms=6)
        ax.set_xlabel("time [min]")
        ax.set_xticks(t)
        ax.set_xlim(-0.4, 4.25 if obs is not y else 3.5)
        ax.set_ylim(0, 14.5)
    axes[0].set_ylabel("clock error [m]")
    axes[0].annotate("residual $-1.1$ m", (2.0, 6.55), (1.75, 4.1), color=ORANGE, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    axes[0].text(0.35, 8.3, "$\\hat x_1 + \\hat x_2 t$", color=BLUE)
    axes[0].annotate("", (1.9, 6.95), (1.25, 8.2), arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    v = 13.0 - (np.linalg.lstsq(a, y + [10.0, 0, 0, 0], rcond=None)[0][0])
    axes[1].annotate(f"residual {v:.1f} m\n(0.3 m before)", (0.0, 11.6), (0.3, 12.3), color=ORANGE, va="center",
                     arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    fig.tight_layout()
    save(fig, "ch04-line")


def weights():
    e = np.linspace(4, 90, 400)
    s = np.sin(np.radians(e))
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
    m1, m2 = 1 / s, np.sqrt(1 + 1 / s ** 2) / np.sqrt(2.0)
    axes[0].plot(e, m1, color=BLUE)
    axes[0].plot(e, m2, color=ORANGE)
    axes[0].text(14, 5.6, "$1/\\sin E$", color=BLUE)
    axes[0].annotate("$\\sqrt{(1+1/\\sin^2E)/2}$", (38, np.sqrt((1 + 1 / np.sin(np.radians(38)) ** 2) / 2)), (40, 3.3), color=ORANGE,
                     fontsize=9, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    axes[0].set_ylim(0, 12)
    axes[0].set_ylabel("standard deviation / zenith value")
    axes[1].plot(e, 100 / m1 ** 2, color=BLUE)
    axes[1].plot(e, 100 / m2 ** 2, color=ORANGE)
    axes[1].text(50, 47, "$1/\\sin E$", color=BLUE)
    axes[1].text(7, 76, "$\\sqrt{(1+1/\\sin^2E)/2}$", color=ORANGE, fontsize=9)
    axes[1].set_ylabel("weight / zenith value [%]")
    axes[1].set_ylim(0, 104)
    for ax in axes:
        ax.set_xlabel("elevation [°]")
        ax.set_xlim(0, 90)
        ax.set_xticks(range(0, 91, 15))
    fig.tight_layout()
    save(fig, "ch04-weights")


def power():
    phi = np.vectorize(lambda z: 0.5 * math.erfc(-z / math.sqrt(2.0)))
    err = np.linspace(0, 25, 500)
    fig, ax = plt.subplots(figsize=(6.6, 3.5))
    for r, color, x_text in ((0.8, BLUE, 5.6), (0.5, GREEN, 7.0), (0.2, ORANGE, 11.0), (0.05, RED, 20.4)):
        shift = err * np.sqrt(r)
        p = 100 * (1 - phi(3.29 - shift) + phi(-3.29 - shift))
        ax.plot(err, p, color=color)
        ax.plot(4.13 / np.sqrt(r), 80, "o", color=color, ms=5)
    for text, pos, color in (("$r=0.8$", (1.2, 58), BLUE), ("0.5", (5.15, 40), GREEN), ("0.2", (8.6, 48), ORANGE), ("0.05", (16.6, 50), RED)):
        ax.text(*pos, text, color=color)
    ax.axhline(80, color=GREY, lw=0.9, ls=":")
    ax.text(24.9, 82, "80 %", color=INK, ha="right", fontsize=9)
    ax.set_xlabel("size of the error / standard deviation of the observation")
    ax.set_ylabel("probability of detection [%]")
    ax.set_xlim(0, 25)
    ax.set_ylim(0, 103)
    save(fig, "ch04-power")


if __name__ == "__main__":
    projection()
    line()
    weights()
    power()
