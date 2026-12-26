"""Benchmark of the convergence of PPP with ambiguity resolution.

One-hour sessions with a cold start, cut from the daily files of several
stations, are processed with one or more *variants* of the engines and
compared with the coordinates of the CODE daily SINEX solution::

    python benchmark.py --group dev --out dev.pkl \\
        "IF=if:systems=GE" "UC=uc:systems=GEC,iono_noise=0.01,ar.hold=1" "F=if:fast=1"

A variant is ``NAME=engine:option=value,...``: the engine is ``if``
(ionosphere-free, :mod:`pygnsslab.positioning.ppp`) or ``uc`` (uncombined,
:mod:`pygnsslab.positioning.ppp_uc`), the options are fields of its
configuration, with the prefix ``ar.`` fields of
:class:`~pygnsslab.positioning.ambiguity.ARConfig`.  ``fast=1`` starts from the
settings of ``ARConfig.fast`` and ``UCPPPConfig.fast`` (with BeiDou-3) instead
of the defaults.

Settings were chosen with the group ``dev`` only; ``val`` has other
stations and other days and was used to confirm them.
"""

from __future__ import annotations

import argparse
import ast
import csv
import multiprocessing as mp
import os
import pickle
import time
import warnings
from dataclasses import fields
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

from pygnsslab import io, pipeline  # noqa: E402
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402
from pygnsslab.positioning.ambiguity import ARConfig  # noqa: E402
from pygnsslab.positioning.network import common_signals, restrict_signals  # noqa: E402
from pygnsslab.positioning.ppp import PPPConfig, ppp  # noqa: E402
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc  # noqa: E402

#: (station, day) of the groups
GROUPS = {
    "dev": [(s, "2026-11-16") for s in ("BRUX", "WTZR", "KOUR", "HARB")],
    "val": [(s, d) for d in ("2026-10-13", "2026-11-20") for s in ("POTS", "KIRU", "NKLG", "MGUE")],
}
THRESHOLDS = {"h": (0.10, 0.05, 0.01), "u": (0.10, 0.05, 0.02)}
#: the error must stay below the threshold for this long [s] (or to the end)
WINDOW = 1200.0
#: a fixed epoch is wrong if it differs by more than this [m] from the
#: position that the whole day gives for the epoch (see :func:`day_tracks`)
WRONG_H, WRONG_U = 0.05, 0.10

_DATA: dict = {}


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------

def load_inputs(group: str, cache: Path) -> dict:
    """Products, observations and references of a group (pickled once)."""
    path = cache / f"benchmark_{group}.pkl"
    if path.exists():
        with open(path, "rb") as fh:
            return pickle.load(fh)
    dl = Downloader()
    data = {"days": {}, "stations": {}}
    for sta, day in GROUPS[group]:
        if day not in data["days"]:
            files, line = pipeline.resolve_products(day, "GEC", True, downloader=dl)
            if line[0] != "WUM":
                raise SystemExit("the benchmark needs the Wuhan products (NASA Earthdata login)")
            data["days"][day] = (
                pipeline.load_products(files["sp3"], files["clk"], files["antex"], files["bias"], files["erp"],
                                       files["attitude"], files["satellite_antex"]),
                pipeline.troposphere_model("vmf3", day, dl),
            )
        obs = io.read_rinex_obs(dl.obs(sta, day)).select(interval=30)
        data["stations"][sta, day] = (obs, pipeline.reference_position(sta, day, dl))
    cache.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(data, fh)
    return data


def _day_track(key):
    obs, ref = _DATA["stations"][key]
    prod, tropo = _DATA["days"][key[1]]
    ar = ARConfig.fast() if hasattr(ARConfig, "fast") else ARConfig()
    cfg = PPPConfig(systems="GEC", mode="kinematic", ambiguity_resolution=True, ar=ar)       # with smoother
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, None, cfg, None, tropo, attitude=prod.attitude)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    enu = ecef_to_enu(sol.xyz - ref, lat, lon)
    enu[~(sol.extra["fixed"] & sol.valid)] = np.nan
    return key, (sol.epochs, enu)


def day_tracks(group: str, cache: Path, jobs: int) -> dict:
    """Kinematic positions of every station-day with all ambiguities of the
    24 hours resolved and smoothed.

    They contain the same unmodelled effects as the sessions (troposphere,
    ocean loading), so a session that differs from them has wrong integers.
    """
    path = cache / f"benchmark_{group}_tracks.pkl"
    if path.exists():
        with open(path, "rb") as fh:
            return pickle.load(fh)
    with mp.get_context("fork").Pool(jobs) as pool:
        tracks = dict(pool.map(_day_track, list(_DATA["stations"]), chunksize=1))
    with open(path, "wb") as fh:
        pickle.dump(tracks, fh)
    return tracks


def track_at(key, epochs, mode) -> np.ndarray:
    """East, north and up of the day track at the epochs; in static mode the
    mean since the start of the session."""
    t, enu = _DATA["tracks"][key]
    out = np.column_stack([np.interp((epochs - t[0]).astype(float), (t - t[0]).astype(float)[g], enu[g, i])
                           for i in range(3) for g in [np.isfinite(enu[:, i])]])
    if mode == "static":
        out = np.cumsum(out, axis=0) / np.arange(1, len(out) + 1)[:, None]
    return out


# ---------------------------------------------------------------------------
# variants
# ---------------------------------------------------------------------------

def parse_variant(text: str):
    """``NAME=engine:option=value,...`` -> (name, engine, options, AR options)."""
    name, spec = text.split("=", 1)
    engine, _, rest = spec.partition(":")
    opts, ar = {}, {}
    for item in filter(None, rest.split(",")):
        key, value = item.split("=", 1)
        try:
            value = ast.literal_eval(value.replace(";", ","))
        except (ValueError, SyntaxError):
            pass
        (ar if key.startswith("ar.") else opts)[key.removeprefix("ar.")] = value
    return name, engine, opts, ar


def make_config(engine: str, mode: str, opts: dict, ar: dict):
    opts = dict(opts)
    if opts.pop("fast", False):
        if engine == "if":
            cfg = PPPConfig(systems="GEC", mode=mode, ambiguity_resolution=True, smoothing=False, ar=ARConfig.fast())
        else:
            cfg = UCPPPConfig.fast(mode=mode)
    elif engine == "if":
        cfg = PPPConfig(systems="GE", mode=mode, ambiguity_resolution=True, smoothing=False)
    else:
        cfg = UCPPPConfig(systems="GE", mode=mode, ambiguity_resolution=True)
    known, known_ar = {f.name for f in fields(cfg)}, {f.name for f in fields(ARConfig)}
    unknown = (set(opts) - known) | (set(ar) - known_ar)
    if unknown:
        raise SystemExit(f"unknown options: {sorted(unknown)}")
    for k, v in opts.items():
        setattr(cfg, k, v)
    for k, v in ar.items():
        setattr(cfg.ar, k, v)
    return cfg


def run_session(task):
    variant, key, mode, start, hours = task
    name, engine, opts, ar = variant
    obs, ref = _DATA["stations"][key]
    prod, tropo = _DATA["days"][key[1]]
    t0 = np.datetime64(key[1], "s") + np.timedelta64(int(start * 3600), "s")
    obs = obs.select(start=t0, end=t0 + np.timedelta64(int(hours * 3600) - 1, "s"))
    cfg = make_config(engine, mode, opts, ar)
    clock = time.process_time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if engine == "if":
            sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, None, cfg, None, tropo,
                      attitude=prod.attitude)
        else:
            codes = common_signals([obs], pipeline._uc_bands(cfg))[0]
            try:
                data = restrict_signals(obs, codes, strength=True)
            except TypeError:                    # an older version of the package under test
                data = restrict_signals(obs, codes)
            sol = ppp_uc(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, cfg, None, tropo,
                         attitude=prod.attitude)
    clock = time.process_time() - clock
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    enu = lambda x: ecef_to_enu(np.atleast_2d(x) - ref, lat, lon)  # noqa: E731
    t = (sol.epochs - t0).astype("timedelta64[ms]").astype(float) / 1e3
    fixed = np.asarray(sol.extra.get("fixed", np.zeros(t.size, bool)), dtype=bool) & sol.valid
    rec = dict(variant=name, station=key[0], day=key[1], mode=mode, start=start, hours=hours, t=t.astype(np.float32),
               valid=sol.valid, fixed=fixed, enu=enu(sol.xyz).astype(np.float32),
               enu_float=enu(sol.info.get("float_xyz", sol.xyz)).astype(np.float32),
               n_fixed=sol.extra.get("n_fixed"), held=sol.extra.get("held"), n_sat=sol.n_sat, seconds=clock,
               ratio=sol.extra.get("ratio"), misfit=sol.extra.get("misfit"), sigma=sol.sigma.astype(np.float32),
               final=enu(sol.final_xyz)[0] if sol.final_xyz is not None else None,
               final_fixed=bool(sol.info.get("final_fixed", False)))
    rec["track"] = track_at(key, sol.epochs, mode).astype(np.float32)
    rec["metrics"] = session_metrics(rec)
    return rec


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------

def convergence_time(t, err, thr, window=WINDOW):
    """First time [s] from which the error stays below ``thr`` for
    ``window`` seconds or to the end of the session; NaN if there is none."""
    ok = np.isfinite(err) & (err <= thr)
    bad = np.append(t[~ok], np.inf)
    for i in np.where(ok)[0]:
        following = bad[np.searchsorted(bad, t[i])]
        if following - t[i] >= window:
            return float(t[i])
    return np.nan


def session_metrics(r) -> dict:
    t, v, f = r["t"].astype(float), r["valid"], r["fixed"]
    out = {}
    for name, e in (("ar", r["enu"]), ("float", r["enu_float"])):
        err = {"h": np.where(v, np.hypot(e[:, 0], e[:, 1]), np.nan), "u": np.where(v, np.abs(e[:, 2]), np.nan)}
        for c, thrs in THRESHOLDS.items():
            for thr in thrs:
                out[f"{name}_{c}{round(thr * 100)}"] = convergence_time(t, err[c], thr)
    nv = max(int(v.sum()), 1)
    out["n_epochs"], out["n_fixed_epochs"] = int(v.sum()), int(f.sum())
    out["fix_rate"] = f.sum() / nv
    out["ttff"] = float(t[np.argmax(f)]) if f.any() else np.nan
    d = r["enu"] - r["track"]
    out["wrong"] = int((f & ((np.hypot(d[:, 0], d[:, 1]) > WRONG_H) | (np.abs(d[:, 2]) > WRONG_U))).sum())
    if f.any():
        a = f[int(np.argmax(f)):] | ~v[int(np.argmax(f)):]
        out["losses"] = int(np.sum(a[:-1] & ~a[1:]))
        out["lost_epochs"] = int((~a).sum())
    else:
        out["losses"] = out["lost_epochs"] = 0
    return out


def summarise(results) -> list:
    """One row per variant and mode, pooled over all sessions."""
    rows = []
    keys = list(dict.fromkeys((r["mode"], r["variant"]) for r in results))
    for mode, name in keys:
        rs = [r for r in results if r["variant"] == name and r["mode"] == mode]
        m = {k: np.array([r["metrics"][k] for r in rs], dtype=float) for k in rs[0]["metrics"]}
        # a session that never gets there counts as longer than the session
        q = lambda k, p: float(np.percentile(np.where(np.isfinite(m[k]), m[k], 1e9), p, method="higher")) / 60  # noqa
        e = np.vstack([r["enu"][r["fixed"]] for r in rs]).astype(float)
        rms = np.sqrt(np.mean(e ** 2, axis=0)) * 1e3 if e.size else np.full(3, np.nan)
        row = dict(mode=mode, variant=name, sessions=len(rs), fix_rate=100 * m["n_fixed_epochs"].sum() / m["n_epochs"].sum(),
                   ttff_med=q("ttff", 50), ttff_p90=q("ttff", 90), never_fixed=int(np.isnan(m["ttff"]).sum()),
                   loss_sessions=int((m["losses"] > 0).sum()), lost_min=m["lost_epochs"].sum() / 2,
                   wrong_epochs=int(m["wrong"].sum()), wrong_sessions=int((m["wrong"] > 0).sum()),
                   rms_e=rms[0], rms_n=rms[1], rms_u=rms[2])
        for k in ("ar_h5", "ar_h1", "ar_u5", "float_h10", "float_h5", "float_u10"):
            row[k + "_med"], row[k + "_p90"] = q(k, 50), q(k, 90)
        if mode == "static":
            fin = np.array([r["final"] for r in rs if r["final"] is not None]) * 1e3
            row["final_h_med"] = float(np.median(np.hypot(fin[:, 0], fin[:, 1])))
            row["final_u_med"] = float(np.median(np.abs(fin[:, 2])))
        row["seconds"] = float(np.mean([r["seconds"] for r in rs]))
        rows.append(row)
    return rows


def print_table(rows, header: bool = True) -> None:
    lim = lambda v: "  >60" if v > 60 else f"{v:5.1f}"  # noqa: E731
    if header:
        print(f"{'mode':9s} {'variant':22s} {'n':>4s} {'fix%':>5s} {'TTFF med/p90':>12s} {'losses':>6s} {'min':>6s} "
              f"{'wrong ep(ses)':>13s} {'RMS E/N/U [mm]':>17s} {'h5 med/p90':>12s} {'h1 med/p90':>12s} "
              f"{'float h10 med/p90':>17s} {'s':>4s}")
    for r in rows:
        print(f"{r['mode']:9s} {r['variant']:22s} {r['sessions']:4d} {r['fix_rate']:5.1f} {lim(r['ttff_med'])}/{lim(r['ttff_p90'])} "
              f"{r['loss_sessions']:6d} {r['lost_min']:6.1f} {r['wrong_epochs']:7d}({r['wrong_sessions']:3d}) "
              f"{r['rms_e']:5.1f}/{r['rms_n']:4.1f}/{r['rms_u']:5.1f} {lim(r['ar_h5_med'])}/{lim(r['ar_h5_p90'])} "
              f"{lim(r['ar_h1_med'])}/{lim(r['ar_h1_p90'])} {lim(r['float_h10_med'])}/{lim(r['float_h10_p90'])}     {r['seconds']:4.1f}"
              + (f"  final h/u {r['final_h_med']:.1f}/{r['final_u_med']:.1f} mm" if "final_h_med" in r else ""), flush=True)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variants", nargs="+", help="NAME=engine:option=value,...")
    ap.add_argument("--group", choices=sorted(GROUPS), default="dev")
    ap.add_argument("--modes", default="static,kinematic")
    ap.add_argument("--hours", type=float, default=1.0, help="session length")
    ap.add_argument("--every", type=int, default=1, help="use only every n-th session")
    ap.add_argument("--stations", help="use only these stations of the group")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--cache", type=Path, default=Path(os.environ.get("PYGNSSLAB_DATA", "data")) / "benchmark")
    ap.add_argument("--out", type=Path, help="pickle with the results of all sessions")
    ap.add_argument("--csv", type=Path, help="summary table")
    args = ap.parse_args(argv)
    variants = [parse_variant(v) for v in args.variants]
    for _, engine, opts, ar in variants:
        make_config(engine, "static", opts, ar)
    _DATA.update(load_inputs(args.group, args.cache))
    _DATA["tracks"] = day_tracks(args.group, args.cache, args.jobs)
    want = args.stations.split(",") if args.stations else None
    starts = np.arange(0.0, 24.0 - args.hours + 1e-6, args.hours)[:: args.every]
    tasks = [(v, key, mode, float(s), args.hours) for v in variants for mode in args.modes.split(",")
             for key in _DATA["stations"] if want is None or key[0] in want for s in starts]
    results, rows = [], []
    with mp.get_context("fork").Pool(args.jobs) as pool:
        for rec in pool.imap(run_session, tasks, chunksize=2):
            results.append(rec)
            if len(results) % (len(tasks) // len(variants)) == 0:        # a variant is complete
                new = summarise([r for r in results if r["variant"] == rec["variant"]])
                print_table(new, header=not rows)
                rows += new
                if args.out:
                    with open(args.out, "wb") as fh:
                        pickle.dump(results, fh)
    if args.csv:
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            w.writeheader()
            w.writerows({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()} for r in rows)


if __name__ == "__main__":
    main()
