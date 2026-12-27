"""Figures of chapter 16.  The simulations are the examples of the chapter."""

import contextlib
import io
import re
from pathlib import Path

import numpy as np
from style import BLUE, GREEN, GREY, ORANGE, RED, plt, save

# the functions of the chapter: directions, mapping, run, single
text = (Path(__file__).parents[1] / "16-uncombined-ppp.md").read_text(encoding="utf-8")
blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
space: dict = {}
with contextlib.redirect_stdout(io.StringIO()):
    for block in blocks:
        if "pygnsslab" in block:
            continue
        if any(name in block for name in ("signals =", "m, mu2 =", "def run", "def single")):
            exec(block, space)
run, directions, METRES, mapping, mu2 = (space[k] for k in ("run", "directions", "METRES", "mapping", "mu2"))


def iono_noise():
    q = np.array([1, 2, 3, 4, 6, 10, 20, 50]) * 1e-3
    fig, ax = plt.subplots(figsize=(7.0, 3.7))
    for step, colour, place in ((300.0, ORANGE, (4.6, 95)), (30.0, BLUE, (1.08, 7.5))):
        up = [1e3 * np.sqrt(np.mean([run(s, 240, step=step, q=v, vtec=40.0, noise=0.0)[0][-1, 2] ** 2 for s in range(0, 86164, 21600)])) for v in q]
        ax.loglog(1e3 * q, up, "o-", color=colour, ms=5)
        ax.text(*place, f"one epoch every {step:.0f} s", color=colour if colour == BLUE else "#b36b08")
    for v, name in ((4, "earlier default"), (20, "present default")):
        ax.axvline(v, color=GREY, lw=1.0, ls="--")
        ax.text(v * 1.05, 0.045, name, color="#5d6872", fontsize=8.5)
    ax.set_xticks([1, 2, 4, 10, 20, 50])
    ax.set_xticklabels(["1", "2", "4", "10", "20", "50"])
    ax.set_yticks([0.1, 1, 10, 100, 1000])
    ax.set_yticklabels(["0.1", "1", "10", "100", "1000"])
    ax.minorticks_off()
    ax.set_ylim(0.03, 1500)
    ax.set_xlabel("random walk of the slant delay [mm/√s]")
    ax.set_ylabel("height error after 4 h [mm]")
    fig.tight_layout()
    save(fig, "ch16-iono-noise")


def information():
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    t = np.arange(61) * 0.5
    for tecu, colour, name, x, dy in ((None, GREY, "no information", 7.2, 6), (3.0, BLUE, "3 TECU (49 cm)", 0, 0),
                                      (0.5, ORANGE, "0.5 TECU (8 cm)", 0, 0), (0.1, GREEN, "0.1 TECU (1.6 cm)", 0, 0)):
        s = np.sqrt(np.mean([run(start, 30, map_sigma=tecu)[1] ** 2 for start in range(0, 86164, 14400)], axis=0))
        h = 100 * np.hypot(s[:, 0], s[:, 1])
        ax.semilogy(t[1:], h[1:], color=colour)
    ax.set_xlim(0, 30)
    ax.set_ylim(2, 300)
    ax.set_yticks([3, 10, 30, 100])
    ax.set_yticklabels(["3", "10", "30", "100"])
    ax.minorticks_off()
    ax.set_xlabel("time [min]")
    ax.set_ylabel("horizontal standard deviation [cm]")
    for y, name, colour in ((180, "no information about the ionosphere", "#5d6872"), (130, "3 TECU (49 cm)", BLUE),
                            (94, "0.5 TECU (8 cm)", "#b36b08"), (68, "0.1 TECU (1.6 cm)", GREEN)):
        ax.text(13.5, y, name, color=colour)
    ax.annotate("", xy=(13.0, 62), xytext=(13.0, 210), arrowprops=dict(arrowstyle="-|>", color=GREY))
    ax.text(12.6, 112, "from top\nto bottom", color="#5d6872", fontsize=8.5, ha="right", va="center")
    fig.tight_layout()
    save(fig, "ch16-information")


def code_error():
    single = space["single"]
    hours = [0.5, 1, 1.5, 2, 3, 4, 6, 9, 12, 16, 20, 24]
    err = lambda u: 0.10 * u[:, 0]  # noqa: E731
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    for two, colour in ((False, RED), (True, BLUE)):
        e = [single(h, err, two_frequencies=two)[0][0] for h in hours]
        ax.plot(hours, e, "o-", color=colour, ms=4)
    ax.axhline(-50, color=GREY, ls="--", lw=1.0)
    ax.text(23.8, -46.5, "half of the code error", color="#5d6872", ha="right", va="bottom", fontsize=9)
    ax.text(12, -7, "two frequencies", color=BLUE, va="top")
    ax.text(12, -56, "one frequency", color=RED, va="top")
    ax.set_xlim(0, 24.3)
    ax.set_xticks(range(0, 25, 4))
    ax.set_xlabel("length of the session [h]")
    ax.set_ylabel("error in east [mm]")
    fig.tight_layout()
    save(fig, "ch16-code-error")


iono_noise()
information()
code_error()
