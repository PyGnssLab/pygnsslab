"""Figures of appendix A: python theory/figures/chA.py"""

from math import erf, sqrt

import numpy as np

from style import BLUE, GREEN, GREY, INK, ORANGE, plt, save


def newton():
    fig, ax = plt.subplots(figsize=(7.0, 3.9))
    x = np.linspace(0.6, 3.3, 200)
    ax.axhline(0, color=GREY, lw=1.0)
    ax.plot(x, x * x - 2, color=BLUE)
    guess = 3.0
    for k, col in enumerate((ORANGE, GREEN)):
        f, new = guess * guess - 2, guess - (guess * guess - 2) / (2 * guess)
        ax.plot([guess, guess], [0, f], color=GREY, lw=1.0, ls=":")
        ax.plot([new, guess], [0, f], color=col)
        ax.plot(guess, f, "o", color=col, ms=6)
        ax.plot(guess, 0, "o", color=INK, ms=4)
        ax.text(guess, -0.55, f"$x_{k}$", ha="center")
        guess = new
    ax.plot(guess, 0, "o", color=INK, ms=4)
    ax.text(guess + 0.05, -0.55, "$x_2$", ha="center")
    ax.text(1.62, 4.6, "$f(x)=x^2-2$", color=BLUE, ha="right")
    ax.annotate("", (2.36, 3.57), (1.66, 4.6), arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    ax.text(2.44, 2.1, "tangent at $x_0$", color=ORANGE, ha="left")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$f(x)$")
    ax.set_xlim(0.6, 3.4)
    ax.set_ylim(-1.9, 8.2)
    save(fig, "chA-newton")


def normal():
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    x = np.linspace(-4, 4, 801)
    p = np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)
    for k, alpha in ((3, 0.13), (2, 0.22), (1, 0.40)):
        m = np.abs(x) <= k + 1e-9
        ax.fill_between(x[m], p[m], color=BLUE, alpha=alpha, lw=0)
    ax.plot(x, p, color=BLUE)
    for k, y in ((1, 0.435), (2, 0.475), (3, 0.515)):
        ax.annotate("", (-k, y), (k, y), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0, shrinkA=0, shrinkB=0))
        ax.plot([-k, -k], [0, y], color=GREY, lw=0.8, ls=":")
        ax.plot([k, k], [0, y], color=GREY, lw=0.8, ls=":")
        ax.text(0, y, f"{100 * erf(k / sqrt(2)):.{2 if k == 3 else 1}f} %", ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.5))
    ax.set_xticks(range(-4, 5), [r"$-4\sigma$", r"$-3\sigma$", r"$-2\sigma$", r"$-\sigma$", r"$\mu$", r"$\sigma$", r"$2\sigma$", r"$3\sigma$", r"$4\sigma$"])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(0, 0.55)
    ax.set_xlabel("value")
    save(fig, "chA-normal")


def correlation():
    rng = np.random.default_rng(11)
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.1), sharey=True)
    z = rng.standard_normal((2, 300))
    for ax, r in zip(axes, (0.0, 0.8, -0.95)):
        ax.plot(z[0], r * z[0] + np.sqrt(1 - r * r) * z[1], ".", color=BLUE, ms=3, alpha=0.7)
        ax.set_aspect("equal")
        ax.set_xlim(-3.7, 3.7)
        ax.set_ylim(-3.7, 3.7)
        ax.set_xlabel("$x$")
        ax.text(0.0, 1.03, f"$r$ = {r:.2f}".replace("-", "−"), transform=ax.transAxes, weight="bold")
    axes[0].set_ylabel("$y$")
    save(fig, "chA-correlation")


newton()
normal()
correlation()
