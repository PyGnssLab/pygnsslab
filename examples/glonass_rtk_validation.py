"""GLONASS ambiguity resolution in relative positioning: validation.

Short and zero baselines between EPN stations whose receivers are of
different makes (Septentrio, Leica, Javad, Trimble) are processed in
kinematic mode, in four 6-hour windows of one day, with GPS alone, GPS +
GLONASS, GPS + Galileo and GPS + Galileo + GLONASS, at elevation masks of
10 and 30 degrees (the latter as a stand-in for an obstructed sky).  The
reference is the static GPS + Galileo solution of the whole day with all
ambiguities fixed.

For every run the script reports the share of epochs with fixed
ambiguities, the share of epochs whose fixed solution includes GLONASS,
the number of fixed epochs more than 5 cm from the reference (wrong
fixes) and the inter-frequency phase bias rate used, and it writes all of
it to a JSON file per baseline.  ``docs/glonass.md`` shows the results for
2026-10-12.

    python examples/glonass_rtk_validation.py                     # all baselines, 2026-10-12
    python examples/glonass_rtk_validation.py --date 2026-10-13 --pairs WTZS00DEU:WTZ200DEU
    python examples/glonass_rtk_validation.py --summary results/  # table of earlier runs

The daily 30 s files and the broadcast navigation data come from the BKG
GNSS Data Center (``Downloader.obs``, ``Downloader.nav``); one baseline
takes a few minutes.
"""

import argparse
import collections
import json
import time
from pathlib import Path

import numpy as np

from pygnsslab import io
from pygnsslab.download import Downloader
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.relative import RelativeConfig, relative

#: rover:base pairs (receivers of different makes, and two of the same make)
PAIRS = [
    "WTZS00DEU:WTZ200DEU",   # Septentrio - Leica, zero baseline
    "WTZA00DEU:WTZR00DEU",   # Septentrio - Leica, 3 m
    "WTZZ00DEU:WTZR00DEU",   # Javad - Leica
    "WTZZ00DEU:WTZA00DEU",   # Javad - Septentrio
    "WTZS00DEU:WTZ300DEU",   # Septentrio - Javad, zero baseline
    "WTZ300DEU:WTZ200DEU",   # Javad - Leica, zero baseline
    "WTZL00DEU:WTZR00DEU",   # Leica - Leica
    "GOP600CZE:GOP700CZE",   # Septentrio - Trimble, zero baseline
    "ZIM200CHE:ZIM300CHE",   # Leica - Trimble, zero baseline
    "VIS000SWE:VIS600SWE",   # Septentrio - Trimble
    "ONSA00SWE:ONS100SWE",   # Septentrio - Trimble
    "MATE00ITA:MAT100ITA",   # Leica - Leica
]


def run_pair(date, rover, base, dl, out_dir: Path):
    ro = io.read_rinex_obs(dl.obs(rover, date))
    bo = io.read_rinex_obs(dl.obs(base, date))
    eph = BroadcastEphemeris(io.read_rinex_nav(dl.nav(date)))
    xb = bo.header.approx_position
    ref = relative(ro, bo, eph, base_position=xb, config=RelativeConfig(systems="GE", mode="static"))
    xref = ref.final_xyz
    out = {"date": str(date), "rover": rover, "base": base, "rec_rover": ro.header.receiver_type,
           "rec_base": bo.header.receiver_type, "length": float(np.linalg.norm(xref - xb)),
           "ref_fixed": bool(ref.info.get("final_fixed")), "runs": []}
    t0 = ro.epochs[0]
    for w in range(4):
        a = t0 + np.timedelta64(6 * 3600 * w, "s")
        b = t0 + np.timedelta64(6 * 3600 * (w + 1) - 30, "s")
        r6, b6 = ro.select(start=a, end=b), bo.select(start=a, end=b)
        for systems in ("G", "GR", "GE", "GER"):
            for mask in (10.0, 30.0):
                modes = ("auto",)
                if "R" in systems:
                    modes = ("auto", "estimate", "zero") if mask == 10.0 else ("auto", "estimate")
                for ifb in modes:
                    cfg = RelativeConfig(systems=systems, mode="kinematic", elevation_mask=mask, glonass_ifb=ifb)
                    tt = time.time()
                    s = relative(r6, b6, eph, base_position=xb, config=cfg)
                    v = s.valid
                    fx = s.extra.get("fixed", np.zeros(v.size, bool)) & v
                    gfx = s.extra.get("glonass_fixed", np.zeros(v.size, bool)) & v
                    err = np.linalg.norm(s.xyz - xref, axis=1)
                    idx = np.where(fx)[0]
                    ttff = float((s.epochs[idx[0]] - s.epochs[0]) / np.timedelta64(1, "s")) if idx.size else None
                    gl = s.info.get("glonass", {})
                    out["runs"].append({
                        "window": w, "systems": systems, "mask": mask, "ifb": ifb if "R" in systems else "-",
                        "valid": int(v.sum()), "fix": float(fx.sum() / max(v.sum(), 1)),
                        "glofix": float(gfx.sum() / max(v.sum(), 1)), "wrong": int(np.sum(err[fx] > 0.05)),
                        "rms3d_fixed": float(np.sqrt(np.mean(err[fx] ** 2))) if fx.any() else None,
                        "ttff": ttff, "rejected": int(s.info.get("glonass_rejected_epochs", 0)),
                        "rates": {k: (g.get("rate"), g.get("a_priori"), g.get("source")) for k, g in gl.items()},
                        "seconds": round(time.time() - tt, 1)})
                    r = out["runs"][-1]
                    print(f"{rover[:4]}-{base[:4]} w{w} {systems:4s} {mask:4.0f} {r['ifb']:8s} "
                          f"fix {100 * r['fix']:5.1f} GLONASS {100 * r['glofix']:5.1f} wrong {r['wrong']:4d}",
                          flush=True)
    path = out_dir / f"glonass_{rover[:4]}_{base[:4]}_{date}.json"
    path.write_text(json.dumps(out, indent=1))
    return path


def summary(out_dir: Path) -> None:
    """Table of all result files in a directory (mean over the windows)."""
    for f in sorted(out_dir.glob("glonass_*.json")):
        d = json.loads(f.read_text())
        print(f"\n{d['rover'][:4]} ({d['rec_rover']}) - {d['base'][:4]} ({d['rec_base']}), {d['length']:.1f} m")
        agg = collections.defaultdict(list)
        for r in d["runs"]:
            agg[(r["systems"], r["mask"], r["ifb"])].append(r)
        print("  systems mask  ifb       fix %  GLONASS %  wrong  median TTFF [s]  rate G1 / G2 [mm/ch]")
        for (sy, mask, ifb), rs in agg.items():
            ttff = [r["ttff"] for r in rs if r["ttff"] is not None]
            rates = rs[-1]["rates"]
            rtxt = " / ".join("-" if v[0] is None else f"{1000 * v[0]:+.1f}" for v in rates.values())
            print(f"  {sy:7s} {mask:4.0f}  {ifb:8s} {100 * np.mean([r['fix'] for r in rs]):6.1f}"
                  f"  {100 * np.mean([r['glofix'] for r in rs]):8.1f}  {sum(r['wrong'] for r in rs):5d}"
                  f"  {np.median(ttff) if ttff else float('nan'):15.0f}  {rtxt}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--date", default="2026-10-12")
    ap.add_argument("--pairs", nargs="+", default=PAIRS, help="rover:base station ids (9 characters)")
    ap.add_argument("--out", default=".", help="directory of the JSON result files")
    ap.add_argument("--summary", metavar="DIR", help="only print the table of the result files in DIR")
    args = ap.parse_args()
    if args.summary:
        summary(Path(args.summary))
        return
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    dl = Downloader()
    for pair in args.pairs:
        rover, base = pair.split(":")
        run_pair(args.date, rover, base, dl, out)
    summary(out)


if __name__ == "__main__":
    main()
