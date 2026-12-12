"""Write the results of the three experiments as small CSV tables (the
pickles of a_ztd.py, b_static_ppp.py and c_kinematic_ppp.py are large)."""
import csv
import glob
import os
import pickle

import numpy as np

RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
M = ["vmf3", "vmf3-site", "gpt3", "gpt2w", "niell"]

# A: per station and day, RMS of the a priori ZTD minus CODE [mm]
with open(f"{RES}/a_ztd_station_days.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["day", "station", "lat", "lon", "h_ell", "n"] + [f"rms_{m}_mm" for m in M] + [f"bias_{m}_mm" for m in M])
    for f in sorted(glob.glob(f"{RES}/ztd_*.pkl")):
        rows = pickle.load(open(f, "rb"))
        groups = {}
        for r in rows:
            groups.setdefault((r["day"], r["st"]), []).append(r)
        for (day, st), g in sorted(groups.items()):
            z = np.array([r["ztd"] for r in g])
            d = {m: (np.array([r[m] for r in g]) - z) * 1000 for m in M}
            w.writerow([day, st, g[0]["lat"], g[0]["lon"], g[0]["h"], len(g)]
                       + [f"{np.sqrt(np.nanmean(d[m] ** 2)):.2f}" for m in M] + [f"{np.nanmean(d[m]):.2f}" for m in M])

# A: a priori gradients (hydrostatic + wet) against the CODE estimates
with open(f"{RES}/a_gradients_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["file", "model", "n", "correlation", "rms_difference_mm", "rms_code_mm"])
    for f in sorted(glob.glob(f"{RES}/ztd_*.pkl")):
        rows = pickle.load(open(f, "rb"))
        gn = np.array([r["gn"] for r in rows]) * 1000
        ge = np.array([r["ge"] for r in rows]) * 1000
        for m in ("vmf3", "gpt3"):
            an = np.array([r[m + "_gn"] for r in rows]) * 1000
            ae = np.array([r[m + "_ge"] for r in rows]) * 1000
            ok = np.isfinite(gn) & np.isfinite(ge) & np.isfinite(an)
            c, a = np.r_[gn[ok], ge[ok]], np.r_[an[ok], ae[ok]]
            w.writerow([os.path.basename(f), m, ok.sum(), f"{np.corrcoef(c, a)[0, 1]:.3f}",
                        f"{np.sqrt(np.mean((c - a) ** 2)):.3f}", f"{np.sqrt(np.mean(c ** 2)):.3f}"])

# B: static sessions
with open(f"{RES}/b_static_sessions.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["day", "station", "mask_deg", "model", "dE_mm", "dN_mm", "dU_mm", "ztd_minus_code_rms_mm", "ztd_minus_code_n"])
    for f in sorted(glob.glob(f"{RES}/pos_*.pkl")):
        day = os.path.basename(f).split("_")[1]
        for (st, mask, m), v in sorted(pickle.load(open(f, "rb")).items()):
            dz = v["dztd"] * 1000
            w.writerow([day, st, mask, m] + [f"{x * 1000:.2f}" for x in v["enu"]]
                       + [f"{np.sqrt(np.mean(dz ** 2)):.2f}" if dz.size else "", dz.size])

# C: kinematic sessions, RMS after the first hour
with open(f"{RES}/c_kinematic_sessions.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["day", "station", "mask_deg", "model", "epochs", "rmsE_mm", "rmsN_mm", "rmsU_mm"])
    for f in sorted(glob.glob(f"{RES}/kin_*_m*.pkl")):
        day = os.path.basename(f).split("_")[1]
        for (st, mask, m), v in sorted(pickle.load(open(f, "rb")).items()):
            t = (v["epochs"] - v["epochs"][0]) / np.timedelta64(1, "h")
            ok = v["valid"] & (t >= 1.0)
            r = np.sqrt(np.nanmean(v["enu"][ok] ** 2, axis=0)) * 1000
            w.writerow([day, st, mask, m, int(ok.sum())] + [f"{x:.2f}" for x in r])
print("written to", RES)
