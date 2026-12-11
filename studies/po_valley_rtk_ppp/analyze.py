"""Convergence and accuracy statistics, figures.

Reads ``results/epochs_<doy>_<group>.npz`` (``run_solutions.py``) and the
network solutions (``run_network.py``) and writes

* ``results/summary.csv``: one row per solution,
* ``results/sessions.csv``: one row per solution and session,
* ``results/network_interpolation.csv``: errors of the interpolated
  network corrections at the user station,
* the figures in ``figures/``.

Definitions (per two-hour session, cold start, kinematic, 30 s):

* time to first fix (TTFF): first epoch with fixed ambiguities,
* convergence time: first epoch from which on the horizontal error stays
  below 5 cm and the vertical error below 10 cm until the end of the
  session (a session that never gets there counts as not converged),
* accuracy: RMS of the errors after convergence, and of the fixed epochs,
* wrong fix: a fixed epoch whose error exceeds 5 cm horizontally or 10 cm
  vertically.
"""

import csv
import pickle

import numpy as np

import study as S

H_LIM, U_LIM = 0.05, 0.10
DT_MIN = 0.5
FAMILY_COLOR = {"RTK": "#257de0", "NRTK": "#f47230", "PPP": "#00b894"}
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"


def family(m: str) -> str:
    return "NRTK" if m.startswith("NRTK") else ("RTK" if m.startswith("RTK") else "PPP")


def load():
    data = {}
    for doy in S.DOYS:
        for group in ("rtk", "nrtk", "ppp"):
            path = S.RESULTS / f"epochs_{doy}_{group}.npz"
            if not path.exists():
                continue
            z = np.load(path)
            for m in z["methods"]:
                m = str(m)
                d = data.setdefault(m, {"enu": [], "fixed": [], "nsat": [], "doy": [], "start": []})
                d["enu"].append(z[f"{m}|enu"])
                d["fixed"].append(z[f"{m}|fixed"])
                d["nsat"].append(z[f"{m}|nsat"])
                d["doy"] += [doy] * z[f"{m}|enu"].shape[0]
                d["start"] += [str(s) for s in z["session_start"]]
    for d in data.values():
        for k in ("enu", "fixed", "nsat"):
            d[k] = np.concatenate(d[k])
    order = [m for m in _order() if m in data]
    return {m: data[m] for m in order}


def _order():
    from run_solutions import METHODS

    return METHODS


def session_stats(enu, fixed):
    h = np.hypot(enu[:, 0], enu[:, 1])
    u = np.abs(enu[:, 2])
    ok = np.isfinite(h)
    good = (h < H_LIM) & (u < U_LIM)
    bad_after = np.cumsum((~good & ok)[::-1])[::-1]          # bad epochs from k to the end
    conv = np.where(ok & (bad_after == 0))[0]
    t_conv = conv[0] * DT_MIN if conv.size else np.nan
    ff = np.where(fixed & ok)[0]
    ttff = ff[0] * DT_MIN if ff.size else np.nan
    after = np.zeros_like(ok)
    if conv.size:
        after[conv[0]:] = ok[conv[0]:]
    fx = fixed & ok
    return {
        "ttff_min": ttff,
        "convergence_min": t_conv,
        "fix_rate": float(fx.sum() / max(ok.sum(), 1)),
        "wrong_fix_rate": float((fx & ~good).sum() / fx.sum()) if fx.any() else np.nan,
        "n_epochs": int(ok.sum()),
        "after": after,
        "fixed": fx,
    }


def summarize(data):
    rows, srows = [], []
    for m, d in data.items():
        st = [session_stats(d["enu"][i], d["fixed"][i]) for i in range(d["enu"].shape[0])]
        enu = d["enu"]
        after = np.array([s["after"] for s in st])
        fx = np.array([s["fixed"] for s in st])
        ar = family(m) != "PPP" or "AR" in m
        conv = np.array([s["convergence_min"] for s in st])
        ttff = np.array([s["ttff_min"] for s in st])
        n = len(st)

        def rms(mask, c):
            v = enu[mask][:, c]
            return float(np.sqrt(np.nanmean(v ** 2))) * 100 if mask.any() else np.nan

        def rms_h(mask):
            v = enu[mask]
            return float(np.sqrt(np.nanmean(v[:, 0] ** 2 + v[:, 1] ** 2))) * 100 if mask.any() else np.nan

        nf = np.sum(fx)
        row = {
            "solution": m,
            "family": family(m),
            "sessions": n,
            "converged_pct": 100.0 * np.isfinite(conv).mean(),
            "conv_median_min": float(np.nanmedian(conv)) if np.isfinite(conv).any() else np.nan,
            "conv_p90_min": _censored_p90(conv),
            "ttff_median_min": float(np.nanmedian(ttff)) if ar and np.isfinite(ttff).any() else np.nan,
            "ttff_p90_min": _censored_p90(ttff) if ar else np.nan,
            "fix_rate_pct": 100.0 * float(nf / max(np.isfinite(enu[..., 0]).sum(), 1)) if ar else np.nan,
            "wrong_fix_pct": 100.0 * float(np.sum(fx & ~_good(enu)) / nf) if ar and nf else np.nan,
            "rms_e_cm": rms(after, 0), "rms_n_cm": rms(after, 1), "rms_u_cm": rms(after, 2),
            "rms_h_cm": rms_h(after),
            "fixed_rms_h_cm": rms_h(fx) if ar else np.nan,
            "fixed_rms_u_cm": rms(fx, 2) if ar else np.nan,
            "h95_all_cm": float(np.nanpercentile(np.hypot(enu[..., 0], enu[..., 1]), 95)) * 100,
            "mean_sats": float(np.nanmean(np.where(d["nsat"] > 0, d["nsat"], np.nan))),
        }
        rows.append(row)
        for i, s in enumerate(st):
            srows.append({"solution": m, "doy": d["doy"][i], "start": d["start"][i],
                          "ttff_min": s["ttff_min"], "convergence_min": s["convergence_min"],
                          "fix_rate": s["fix_rate"], "wrong_fix_rate": s["wrong_fix_rate"]})
    return rows, srows


def _good(enu):
    return (np.hypot(enu[..., 0], enu[..., 1]) < H_LIM) & (np.abs(enu[..., 2]) < U_LIM)


def _censored_p90(v):
    """90th percentile with sessions that never got there counted as the
    session length (NaN if more than 10 % never did)."""
    if np.mean(~np.isfinite(v)) > 0.1:
        return np.nan
    return float(np.percentile(np.where(np.isfinite(v), v, S.SESSION_HOURS * 60.0), 90))


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in r.items()})


# ---------------------------------------------------------------------------
# network interpolation errors
# ---------------------------------------------------------------------------

def interpolation_errors():
    from pygnsslab.positioning.network import NetworkCorrections

    rows = []
    acc = {}
    for doy in S.DOYS:
        path = S.CACHE / f"network_{doy}.pkl"
        if not path.exists():
            continue
        with open(path, "rb") as fh:
            nc = pickle.load(fh)
        i_u = nc.stations.index(S.ROVER)
        truth = nc.values[i_u]
        keep = [i for i in range(len(nc.stations)) if i != i_u]
        net = NetworkCorrections(nc.master, nc.master_xyz, [nc.stations[i] for i in keep], nc.xyz[keep],
                                 nc.epochs, nc.sats, nc.bands, nc.freq, nc.values[keep])
        x = S.reference(doy)[S.ROVER]
        for meth in ("none", "vrs", "fkp", "mac"):
            est = np.zeros_like(truth) if meth == "none" else net.at(x, meth)
            d = truth - est
            nd, ion = net.split(d)
            a = acc.setdefault(meth, {"l1": [], "ion": [], "nd": [], "avail": []})
            a["l1"].append(np.abs(d[..., 0][np.isfinite(d[..., 0])]))
            a["ion"].append(np.abs(ion[np.isfinite(ion)]))
            a["nd"].append(np.abs(nd[np.isfinite(nd)]))
            have = np.isfinite(truth[..., 0])
            a["avail"].append(float((np.isfinite(est[..., 0]) & have).sum() / max(have.sum(), 1)))
    for meth, a in acc.items():
        l1, ion, nd = (np.concatenate(a[k]) for k in ("l1", "ion", "nd"))
        rows.append({
            "method": meth,
            "availability_pct": 100.0 * float(np.mean(a["avail"])),
            "l1_p50_cm": 100 * float(np.percentile(l1, 50)), "l1_p95_cm": 100 * float(np.percentile(l1, 95)),
            "iono_p50_cm": 100 * float(np.percentile(ion, 50)), "iono_p95_cm": 100 * float(np.percentile(ion, 95)),
            "nondisp_p50_cm": 100 * float(np.percentile(nd, 50)), "nondisp_p95_cm": 100 * float(np.percentile(nd, 95)),
        })
    return rows, acc


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------

def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.xaxis.label.set_color(INK2)
    ax.yaxis.label.set_color(INK2)


def _legend(fig):
    from matplotlib.patches import Patch

    names = {"RTK": "single-baseline RTK", "NRTK": "network RTK", "PPP": "PPP"}
    fig.legend(handles=[Patch(color=c, label=names[f]) for f, c in FAMILY_COLOR.items()],
               loc="upper center", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.0))


def fig_times(rows, data, path):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 6), sharey=True, dpi=150)
    names = [r["solution"] for r in rows][::-1]
    y = np.arange(len(names))
    for ax, key, title in ((axes[0], "ttff_min", "time to first fix [min]"),
                           (axes[1], "convergence_min", "convergence time (5 cm H, 10 cm U) [min]")):
        for yi, m in zip(y, names):
            st = [session_stats(data[m]["enu"][i], data[m]["fixed"][i]) for i in range(data[m]["enu"].shape[0])]
            v = np.array([s[key] for s in st])
            if key == "ttff_min" and m == "PPP float":
                continue
            col = FAMILY_COLOR[family(m)]
            fin = v[np.isfinite(v)]
            jitter = (np.random.default_rng(1).random(fin.size) - 0.5) * 0.35
            ax.scatter(fin, yi + jitter, s=9, color=col, alpha=0.45, linewidths=0)
            if fin.size:
                ax.plot([np.median(fin)] * 2, [yi - 0.32, yi + 0.32], color=INK, lw=2)
            miss = int((~np.isfinite(v)).sum())
            if miss:
                ax.text(S.SESSION_HOURS * 60 + 2, yi, f"{miss} never", fontsize=7, color=INK2, va="center")
        ax.set_xlim(-2, S.SESSION_HOURS * 60 + 18)
        ax.set_title(title, fontsize=9, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        _style(ax)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(names, fontsize=8)
    fig.text(0.99, 0.01, "dots: sessions (36 x 2 h, cold start); bar: median", ha="right", fontsize=7, color=INK2)
    _legend(fig)
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    fig.savefig(path)
    plt.close(fig)


def fig_accuracy(rows, path):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 6), sharey=True, dpi=150)
    names = [r["solution"] for r in rows][::-1]
    by = {r["solution"]: r for r in rows}
    y = np.arange(len(names))
    for ax, key, title in ((axes[0], "rms_h_cm", "horizontal RMS after convergence [cm]"),
                           (axes[1], "rms_u_cm", "vertical RMS after convergence [cm]")):
        vals = [by[m][key] for m in names]
        ax.barh(y, vals, height=0.6, color=[FAMILY_COLOR[family(m)] for m in names])
        for yi, v in zip(y, vals):
            if np.isfinite(v):
                ax.text(v + 0.05, yi, f"{v:.1f}", va="center", fontsize=7, color=INK)
        ax.set_title(title, fontsize=9, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        _style(ax)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(names, fontsize=8)
    _legend(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path)
    plt.close(fig)


def fig_curves(data, path):
    """Median horizontal and vertical error against time since the start."""
    import matplotlib.pyplot as plt

    pick = ["RTK BOLG", "RTK VLFR", "NRTK MAC", "PPP float", "PPP-AR", "UC-PPP-AR 3f+GIM"]
    styles = ["-", "--", "-", "-", "--", ":"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), dpi=150)
    t = np.arange(S.SESSION_HOURS * 120) * DT_MIN
    for m, ls in zip(pick, styles):
        if m not in data:
            continue
        enu = data[m]["enu"]
        col = FAMILY_COLOR[family(m)]
        h = np.nanmedian(np.hypot(enu[..., 0], enu[..., 1]), axis=0)
        u = np.nanmedian(np.abs(enu[..., 2]), axis=0)
        axes[0].plot(t, h * 100, color=col, ls=ls, lw=1.6)
        axes[1].plot(t, u * 100, color=col, ls=ls, lw=1.6, label=m)
    for ax, title in zip(axes, ("median horizontal error [cm]", "median |vertical error| [cm]")):
        ax.set_yscale("log")
        ax.set_xlabel("time since start of session [min]")
        ax.set_title(title, fontsize=9, color=INK)
        ax.axhline(5 if "horiz" in title else 10, color=INK2, lw=0.8, ls=":")
        ax.grid(color=GRID, lw=0.6)
        ax.set_xlim(0, 60)
        _style(ax)
    axes[1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_network(path):
    import matplotlib.pyplot as plt
    from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic

    crd = S.reference(S.DOYS[-1])
    xm = crd[S.MASTER]
    lat, lon, _ = ecef_to_geodetic(xm)
    fig, ax = plt.subplots(figsize=(5.5, 5.5), dpi=150)
    for s in S.BASES + [S.ROVER]:
        e = ecef_to_enu(crd[s] - xm, lat, lon) / 1e3
        if s == S.ROVER:
            ax.scatter(e[0], e[1], marker="*", s=160, color=FAMILY_COLOR["PPP"], zorder=3)
        else:
            ax.scatter(e[0], e[1], marker="^", s=60, color=FAMILY_COLOR["NRTK"] if s == S.MASTER else FAMILY_COLOR["RTK"], zorder=3)
            eu = ecef_to_enu(crd[s] - crd[S.ROVER], lat, lon) / 1e3
            ax.plot([e[0], e[0] - eu[0]], [e[1], e[1] - eu[1]], color=GRID, lw=0.8, zorder=1)
            ax.text(e[0] - eu[0] / 2, e[1] - eu[1] / 2, f"{np.hypot(eu[0], eu[1]):.0f}", fontsize=6, color=INK2)
        dy = -9 if s == "MSEL" else 3
        ax.text(e[0] + 3, e[1] + dy, s + (" (master)" if s == S.MASTER else " (user)" if s == S.ROVER else ""), fontsize=8, color=INK)
    ax.set_aspect("equal")
    ax.set_xlabel("east of BOLG [km]")
    ax.set_ylabel("north of BOLG [km]")
    ax.grid(color=GRID, lw=0.6)
    _style(ax)
    ax.set_title("Reference stations and user station (distances to MOPS in km)", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_rtk_length(rows, path):
    import matplotlib.pyplot as plt

    crd = S.reference(S.DOYS[-1])
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), dpi=150)
    for r in rows:
        if r["family"] != "RTK":
            continue
        b = r["solution"].split()[1]
        L = np.linalg.norm(crd[b] - crd[S.ROVER]) / 1e3
        for ax, key in zip(axes, ("ttff_median_min", "fix_rate_pct")):
            ax.scatter(L, r[key], color=FAMILY_COLOR["RTK"], s=30)
            ax.text(L + 1.5, r[key], b, fontsize=7, color=INK2, va="center")
    for r in rows:
        if r["family"] == "NRTK":
            for ax, key in zip(axes, ("ttff_median_min", "fix_rate_pct")):
                ax.axhline(r[key], color=FAMILY_COLOR["NRTK"], lw=0.8, ls="--")
                ax.text(2, r[key], r["solution"], fontsize=6, color=INK2, va="bottom")
    axes[0].set_ylabel("median time to first fix [min]")
    axes[1].set_ylabel("fixed epochs [%]")
    for ax in axes:
        ax.set_xlabel("baseline length [km]")
        ax.grid(color=GRID, lw=0.6)
        _style(ax)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    data = load()
    rows, srows = summarize(data)
    write_csv(S.RESULTS / "summary.csv", rows)
    write_csv(S.RESULTS / "sessions.csv", srows)
    irows, _ = interpolation_errors()
    if irows:
        write_csv(S.RESULTS / "network_interpolation.csv", irows)
    S.FIGURES.mkdir(exist_ok=True)
    fig_network(S.FIGURES / "network.png")
    fig_times(rows, data, S.FIGURES / "convergence_times.png")
    fig_accuracy(rows, S.FIGURES / "accuracy.png")
    fig_curves(data, S.FIGURES / "error_vs_time.png")
    fig_rtk_length(rows, S.FIGURES / "rtk_vs_baseline_length.png")
    for r in rows:
        print("  ".join(f"{k}={v:.1f}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    for r in irows:
        print(r)


if __name__ == "__main__":
    main()
