"""Figure of docs/troposphere.md from the CSV tables in results/.

    python studies/troposphere_vmf3/figure.py docs/images/troposphere_validation.png
"""
import csv
import os
import sys
from collections import defaultdict

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
NAMES = {"vmf3": "VMF3 grid\n+ GRAD", "vmf3-site": "VMF3 site-wise\n+ GRAD", "gpt3": "GPT3",
         "gpt2w": "GPT2w + VMF1\n(default ≤ 0.3)", "niell": "Std. atm.\n+ Niell"}
M = list(NAMES)
INK, INK2, GRID, C1, C2 = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"


def experiment_a():
    acc = defaultdict(lambda: defaultdict(float))
    n = defaultdict(float)
    stations = defaultdict(set)
    for r in csv.DictReader(open(f"{RES}/a_ztd_station_days.csv")):
        season = "Nov" if r["day"].startswith("2025-11") else "Jul"
        k = float(r["n"])
        n[season] += k
        stations[season].add(r["station"])
        for m in M:
            acc[season][m] += k * float(r[f"rms_{m}_mm"]) ** 2
    out = {s: {m: np.sqrt(acc[s][m] / n[s]) for m in M} for s in acc}
    return out, {s: len(v) for s, v in stations.items()}


def experiment_b():
    rows = list(csv.DictReader(open(f"{RES}/b_static_sessions.csv")))
    have = defaultdict(set)
    for r in rows:
        have[(r["day"], r["station"])].add((float(r["mask_deg"]), r["model"]))
    full = {k for k, v in have.items() if len(v) == 2 * len(M)}
    h = defaultdict(list)
    z = defaultdict(list)
    for r in rows:
        if (r["day"], r["station"]) not in full:
            continue
        key = (float(r["mask_deg"]), r["model"])
        h[key].append(float(r["dU_mm"]))
        if r["ztd_minus_code_rms_mm"]:
            z[key].append((float(r["ztd_minus_code_rms_mm"]) ** 2, int(r["ztd_minus_code_n"])))
    hr = {k: np.sqrt(np.mean(np.square(v))) for k, v in h.items()}
    zr = {k: np.sqrt(sum(a * b for a, b in v) / sum(b for _, b in v)) for k, v in z.items()}
    return hr, zr, len(full)


def main(path):
    a, nst = experiment_a()
    hr, zr, nsess = experiment_b()
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.0), dpi=150, sharey=True)
    y = np.arange(len(M))[::-1]
    panels = [
        (axs[0], a["Nov"], a["Jul"], "Nov 24-30", "Jul 14-20", "a priori ZTD minus CODE final [mm RMS]",
         f"(a) model only, {nst['Nov']}/{nst['Jul']} stations, hourly"),
        (axs[1], {m: hr[(7.0, m)] for m in M}, {m: hr[(3.0, m)] for m in M}, "7° mask", "3° mask",
         "height minus IGS/CODE [mm RMS]", f"(b) static daily PPP, {nsess} sessions"),
        (axs[2], {m: zr[(7.0, m)] for m in M}, {m: zr[(3.0, m)] for m in M}, "7° mask", "3° mask",
         "estimated ZTD minus CODE [mm RMS]", "(c) static daily PPP, hourly ZTD"),
    ]
    for ax, s1, s2, l1, l2, xl, title in panels:
        for yy, m in zip(y, M):
            ax.plot([s1[m], s2[m]], [yy + 0.1, yy - 0.1], color="#cccccc", lw=1.2, zorder=1)
        ax.scatter([s1[m] for m in M], y + 0.1, s=46, color=C1, zorder=3, label=l1, edgecolor="white", linewidth=1.5)
        ax.scatter([s2[m] for m in M], y - 0.1, s=46, color=C2, zorder=3, label=l2, edgecolor="white", linewidth=1.5)
        ax.set_xlabel(xl, color=INK2, fontsize=8.5)
        ax.set_title(title, loc="left", fontsize=9, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_xlim(0, 1.12 * max(max(s1.values()), max(s2.values())))
        ax.tick_params(colors=INK2, labelsize=8, length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    axs[0].set_yticks(y)
    axs[0].set_yticklabels([NAMES[m] for m in M], color=INK, fontsize=8.5)
    fig.text(0.01, 0.98, "Troposphere models against the CODE final troposphere and station coordinates",
             fontsize=11, weight="bold", color=INK, va="top")
    fig.text(0.01, 0.925, "VMF3 / GRAD files of TU Wien (operational, 1° grid); PPP: GPS+Galileo, CODE final "
             "products, float, 5 min sampling, 12 IGS stations, 14 days of 2025", fontsize=8, color=INK2, va="top")
    fig.subplots_adjust(top=0.80, bottom=0.14, left=0.11, right=0.99, wspace=0.12)
    fig.savefig(path, facecolor="white")
    for s in a:
        print(s, {m: round(v, 1) for m, v in a[s].items()})
    for mask in (3.0, 7.0):
        print(mask, {m: round(hr[(mask, m)], 1) for m in M}, {m: round(zr[(mask, m)], 1) for m in M})


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "troposphere_validation.png")
