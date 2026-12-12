"""Print the tables of docs/troposphere.md section 8 from the CSV files."""
import csv
import os
from collections import defaultdict

import numpy as np

RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
M = ["vmf3", "vmf3-site", "gpt3", "gpt2w", "niell"]


def static_by_station():
    rows = list(csv.DictReader(open(f"{RES}/b_static_sessions.csv")))
    have = defaultdict(set)
    for r in rows:
        have[(r["day"], r["station"])].add((r["mask_deg"], r["model"]))
    full = {k for k, v in have.items() if len(v) == 10}
    u = defaultdict(list)
    for r in rows:
        if (r["day"], r["station"]) in full:
            u[(r["station"], float(r["mask_deg"]), r["model"])].append(float(r["dU_mm"]))
            u[("all", float(r["mask_deg"]), r["model"])].append(float(r["dU_mm"]))
    print("height minus reference, RMS [mm]: station, sessions, VMF3 3deg, GPT2w 3deg, VMF3 7deg, GPT2w 7deg")
    for st in sorted({k[0] for k in u}):
        r = lambda mask, m: np.sqrt(np.mean(np.square(u[(st, mask, m)])))
        print(f"| {st} | {len(u[(st, 3.0, 'vmf3')])} | {r(3.0, 'vmf3'):.1f} | {r(3.0, 'gpt2w'):.1f} | {r(7.0, 'vmf3'):.1f} | {r(7.0, 'gpt2w'):.1f} |")
    for mask in (3.0, 7.0):
        a, b = np.abs(u[("all", mask, "vmf3")]), np.abs(u[("all", mask, "gpt2w")])
        print(f"mask {mask}: VMF3 closer than GPT2w in {100 * np.mean(a < b):.0f} % of {a.size} sessions")


def kinematic():
    acc = defaultdict(lambda: np.zeros(3))
    n = defaultdict(float)
    rows = list(csv.DictReader(open(f"{RES}/c_kinematic_sessions.csv")))
    have = defaultdict(set)
    for r in rows:
        have[(r["day"], r["station"], r["mask_deg"])].add(r["model"])
    for r in rows:
        if len(have[(r["day"], r["station"], r["mask_deg"])]) < 5:
            continue
        k = (float(r["mask_deg"]), r["model"])
        e = float(r["epochs"])
        acc[k] += e * np.array([float(r["rmsE_mm"]), float(r["rmsN_mm"]), float(r["rmsU_mm"])]) ** 2
        n[k] += e
    sessions = {mask: sum(1 for key in have if key[2] == str(mask) and len(have[key]) == 5) for mask in (3.0, 7.0)}
    for mask in (7.0, 3.0):
        print(f"kinematic, mask {mask}, {sessions[mask]} station-days, RMS E N U [mm] after the first hour")
        for m in ["vmf3", "vmf3-nograd", "gpt3", "gpt2w", "niell"]:
            if (mask, m) in n:
                print(f"  {m:12s}", np.round(np.sqrt(acc[(mask, m)] / n[(mask, m)]), 1))


if __name__ == "__main__":
    static_by_station()
    kinematic()
