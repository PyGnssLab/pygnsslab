"""BeiDou-2 in PPP: the effect of the separate inter-system bias and of the
Wanninger & Beer code correction (see docs/beidou.md).

A day (2025-11-27, 30 s) of the EPN/IGS station JOZE (Józefosław, Poland)
is processed BeiDou-only in kinematic mode (forward filter, no smoother, so
that the convergence is visible) with four settings:

    BeiDou-3 only                     PPPConfig()                       (default)
    BeiDou-2+3, one BeiDou clock      beidou2=True, beidou2_isb=False, beidou2_code_correction=False
    BeiDou-2+3, own BeiDou-2 ISB      beidou2=True, beidou2_code_correction=False
    BeiDou-2+3, own ISB + W&B         beidou2=True                      (all BeiDou-2 options on)

and the position errors against the IGS20 coordinate of JOZE are printed,
together with the elevation dependence of the BeiDou-2 code residuals.

    python examples/beidou2_comparison.py              # Wuhan WUM products (Earthdata login)
    python examples/beidou2_comparison.py --ac COD     # CODE MGEX final products
    python examples/beidou2_comparison.py --plot beidou2_joze.png

The Wuhan University rapid products come from NASA CDDIS and need an
Earthdata login (``~/.netrc`` or ``EARTHDATA_USERNAME`` /
``EARTHDATA_PASSWORD``); with them the BeiDou-2 clocks have a code datum
about 15 m off from the BeiDou-3 clocks, which is what the separate
inter-system bias absorbs.  The CODE products do not have this offset.
"""

import argparse

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.models.beidou import classify
from pygnsslab.models.gpt import GPT2w
from pygnsslab.positioning.ppp import PPPConfig, ppp

DATE = "2025-11-27"
STATION = "JOZE00POL"
#: BeiDou B1I/B3I, the signals of the clock products
SIGNALS = {"C2I", "L2I", "C6I", "L6I"}

RUNS = {
    "BeiDou-3 only": {},
    "BeiDou-2+3, one BeiDou clock": dict(beidou2=True, beidou2_isb=False, beidou2_code_correction=False),
    "BeiDou-2+3, own BeiDou-2 ISB": dict(beidou2=True, beidou2_code_correction=False),
    "BeiDou-2+3, own ISB + W&B": dict(beidou2=True),
}


def keep_signals(obs, codes):
    """Blank all BeiDou code / phase observations except ``codes``."""
    s = obs.systems["C"]
    for j, c in enumerate(s.codes):
        if c[0] in "CL" and c not in codes:
            s.values[:, j] = np.nan
    return obs


def statistics(sol, ref):
    """Convergence time and errors after three hours [cm]."""
    lat, lon, _ = ecef_to_geodetic(ref)
    err = np.full(sol.epochs.size, np.nan)
    v = sol.valid
    err[v] = np.linalg.norm(ecef_to_enu(sol.xyz[v] - ref, float(lat), float(lon)), axis=1) * 100.0
    hours = (sol.epochs - sol.epochs[0]).astype("timedelta64[s]").astype(float) / 3600.0
    below = err < 10.0
    window = int(round(1800.0 / max(np.median(np.diff(hours)) * 3600.0, 1.0)))   # 30 minutes
    conv = next((hours[i] for i in range(err.size - window) if below[i:i + window].all()), np.nan)
    late = err[hours >= 3.0]
    return hours, err, conv, np.nanmedian(late), np.nanpercentile(late, 95), np.nanmax(late)


def code_residuals_by_elevation(sol, antex):
    """Mean ionosphere-free code residual of the BeiDou-2 MEO / IGSO satellites per elevation band."""
    r = sol.residuals
    sats = [str(s) for s in r["satellites"]]
    el = np.degrees(r["elevation"])
    out = {}
    for orbit in ("M", "I"):
        cols = [i for i, s in enumerate(sats)
                if (b := classify(s, antex, sol.epochs[0])) is not None and b.generation == 2 and b.orbit == orbit]
        if not cols:
            continue
        c, e = r["code"][:, cols].ravel(), el[:, cols].ravel()
        m = np.isfinite(c) & np.isfinite(e)
        c, e = c[m], e[m]
        bands = [np.mean(c[(e >= lo) & (e < lo + 15)]) if ((e >= lo) & (e < lo + 15)).any() else np.nan
                 for lo in (10, 25, 40, 55, 70)]
        out[orbit] = (float(np.sqrt(np.mean(c ** 2))), bands)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ac", default="WUM", help="analysis centre: WUM (default) or COD")
    ap.add_argument("--plot", help="write a figure of the position errors")
    args = ap.parse_args()

    dl = Downloader(None)
    obs = keep_signals(io.read_rinex_obs(dl.obs(STATION, DATE, "30S")), SIGNALS)
    campaign, solution = ("MGX", "RAP") if args.ac == "WUM" else ("MGX", "FIN")
    pf = dl.ppp_products(DATE, args.ac, campaign, solution, ambiguity_resolution=True)
    prod = pipeline.load_products(pf["sp3"], pf["clk"], pf["antex"], pf["bias"], pf["erp"],
                                  pf.get("attitude"), pf.get("satellite_antex"))
    gpt = GPT2w.read(dl.gpt_grid())
    ref = pipeline.reference_position("JOZE", DATE, dl)

    print(f"JOZE {DATE}, BeiDou only, kinematic forward filter, {args.ac} products")
    print(f"{'setting':32s} {'sats':>4s} {'converged':>9s} | after 3 h: {'median':>6s} {'95%':>6s} {'max':>6s} [cm]")
    curves = {}
    for name, kw in RUNS.items():
        cfg = PPPConfig(systems="C", mode="kinematic", smoothing=False, **kw)
        sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=cfg, troposphere=gpt, attitude=prod.attitude)
        hours, err, conv, med, p95, mx = statistics(sol, ref)
        curves[name] = (hours, err)
        print(f"{name:32s} {len(sol.info['satellites']):4d} {conv:8.2f}h | {med:16.1f} {p95:6.1f} {mx:6.1f}")
        if kw.get("beidou2"):
            for orbit, (rms, bands) in code_residuals_by_elevation(sol, prod.antex).items():
                label = {"M": "MEO", "I": "IGSO"}[orbit]
                print(f"    BeiDou-2 {label:4s} IF code residuals: RMS {rms:.2f} m, mean at 10-25-40-55-70-85 deg: "
                      + " ".join(f"{b:+.2f}" for b in bands))
            if "C2" in sol.clock:
                print(f"    BeiDou-2 inter-system bias: {np.nanmedian(sol.clock['C2'] - sol.clock['C']):+.2f} m")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8, 3.6), dpi=150)
        for (name, (h, e)), col in zip(curves.items(), ("#00b894", "#f47230", "#f2a600", "#257de0")):
            ax.plot(h, e, lw=1.1, color=col, label=name)
        ax.set_ylim(0, 40)
        ax.set_xlabel("hours (UTC)")
        ax.set_ylabel("3D position error [cm]")
        ax.legend(fontsize=7, frameon=False)
        ax.grid(color="#e6e6e6", lw=0.6)
        fig.tight_layout()
        fig.savefig(args.plot)
        print("figure written to", args.plot)


if __name__ == "__main__":
    main()
