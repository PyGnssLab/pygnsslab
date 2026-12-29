"""Kinematic test with open data: a car in Warsaw (Zenodo record 19347614).

A Septentrio receiver on a car (WUT0, 1 Hz, 50 minutes on 2025-11-27) drives
from the city centre to the EPN station JOZE, which serves as the base.  The
script downloads the data, computes the kinematic baseline solution and a
kinematic PPP solution with integer ambiguity resolution (PPP-AR,
GPS+Galileo+BeiDou-3 with the Wuhan University all-frequency products, or
the CODE final products without an Earthdata login), and compares the float and the fixed PPP epochs with the fixed baseline
solution.  If an RTKLIB solution of the
same data is given (``--rtklib file.pos``, XYZ output with time as GPS week
and seconds) the fixed epochs are compared with it as well.

    python examples/kinematic_zenodo.py
    python examples/kinematic_zenodo.py --systems G --iono-ppm 1 --rtklib rtk.pos
    python examples/kinematic_zenodo.py --no-ppp --map route.png
    python examples/kinematic_zenodo.py --ppp-plot ppp_minus_baseline.png
    python examples/kinematic_zenodo.py --no-ppp --uc --uc-gim
    python examples/kinematic_zenodo.py --troposphere vmf3

``--uc`` adds the uncombined PPP-AR engine (``pipeline.ppp_uc_files``,
three frequencies where the receiver tracks them, optionally constrained by
the CODE global ionosphere map with ``--uc-gim``) with the same products
and compares it with the baseline solution as well.

``--map`` draws the route on OpenStreetMap tiles (needs matplotlib and access
to tile.openstreetmap.org; the few tiles are cached).  Map data
© OpenStreetMap contributors, available under the Open Database Licence.

Data: D. Borio, K. Węzka, M. Susi (2026), Zenodo, doi:10.5281/zenodo.19347614
(CC BY 4.0).
"""

import argparse
import math
import time
import urllib.request
from pathlib import Path

import numpy as np

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.models.troposphere import model_name
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.ambiguity import ARConfig
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.relative import RelativeConfig, relative

RECORD = 19347614
ROVER = "WUT000XXX_R_20253310800_50M_01S_MO.rnx"
BASE = "JOZE00XXX_R_20253310800_50M_01S_MO.rnx"
NAV = "JOZE3310.25P"
DATE = "2025-11-27"

# PPP-AR: the same signals for all satellites of a constellation.  Left to
# itself the signal selection picks per satellite (C1C/C2L for some, C1W/C2W
# for others), which splits the satellites into groups with different
# receiver biases, each too small for ambiguity resolution in the city.
PPP_SIGNALS = {"G": ("C1C", "L1C", "C2W", "L2W"), "E": ("C1C", "L1C", "C5Q", "L5Q"),
               "C": ("C2I", "L2I", "C6I", "L6I")}
# arcs in the city are short (median 76 s between blockages), so arcs from
# two minutes on are considered; at least six narrow-lane integers keep the
# few wrong fixes of a weaker solution out
PPP_AR = ARConfig(min_arc_time=120.0, min_fixed=6)


OSM_TILES = "https://tile.openstreetmap.org/{z}/{x}/{y}.png"
TILE_AGENT = "gnss-track-figure/1.0 (static documentation figure)"
EARTH = 6378137.0                       # radius of the Web Mercator sphere [m]


def mercator(lat_deg, lon_deg):
    """Web Mercator coordinates [m] of geographic coordinates [deg]."""
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    return EARTH * lon, EARTH * np.log(np.tan(np.pi / 4.0 + lat / 2.0))


def osm_background(xmin, xmax, ymin, ymax, zoom, cache):
    """Stitched OSM tiles covering a Web Mercator box; (image, extent)."""
    import matplotlib.image as mpimg

    size = 2.0 * math.pi * EARTH / 2 ** zoom                 # tile edge [m]
    origin = math.pi * EARTH
    tx0, tx1 = int((xmin + origin) // size), int((xmax + origin) // size)
    ty0, ty1 = int((origin - ymax) // size), int((origin - ymin) // size)
    rows = []
    for ty in range(ty0, ty1 + 1):
        row = []
        for tx in range(tx0, tx1 + 1):
            path = Path(cache) / str(zoom) / str(tx) / f"{ty}.png"
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                req = urllib.request.Request(OSM_TILES.format(z=zoom, x=tx, y=ty), headers={"User-Agent": TILE_AGENT})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    path.write_bytes(resp.read())
            row.append(mpimg.imread(path)[:, :, :3])
        rows.append(np.hstack(row))
    image = np.vstack(rows)
    extent = (tx0 * size - origin, (tx1 + 1) * size - origin, origin - (ty1 + 1) * size, origin - ty0 * size)
    return image, extent


SYSTEM_NAMES = {"G": "GPS", "R": "GLONASS", "E": "Galileo", "C": "BeiDou", "J": "QZSS"}


def _route(ax, x, y, ok, fixed, colours, width):
    """Route segments between consecutive epochs, coloured by the status."""
    from matplotlib.collections import LineCollection

    idx = np.where(ok)[0]
    keep = np.diff(idx) <= 3
    a, b = idx[:-1][keep], idx[1:][keep]
    segs = np.stack([np.column_stack([x[a], y[a]]), np.column_stack([x[b], y[b]])], axis=1)
    ax.add_collection(LineCollection(segs, colors="white", linewidths=width + 2.2, capstyle="round", zorder=3))
    ax.add_collection(LineCollection(segs, colors=np.where(fixed[b], colours[0], colours[1]),
                                     linewidths=width, capstyle="round", zorder=4))


def _background(ax, box, zoom, cache):
    image, extent = osm_background(*box, zoom, cache)
    grey = image @ np.array([0.299, 0.587, 0.114])
    ax.imshow(0.5 + 0.5 * grey, extent=extent, cmap="gray", vmin=0, vmax=1, interpolation="lanczos", zorder=0)
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_xticks([])
    ax.set_yticks([])


def _scale_bar(ax, box, metres, scale, label, ink, halo, right=False):
    width, height = box[1] - box[0], box[3] - box[2]
    x0 = box[1] - 0.06 * width - metres * scale if right else box[0] + 0.05 * width
    y0 = box[2] + 0.05 * height
    ax.plot([x0, x0 + metres * scale], [y0, y0], color=ink, lw=2.5, solid_capstyle="butt", zorder=6)
    ax.text(x0 + metres * scale / 2, y0 + 0.015 * height, label, ha="center", va="bottom", fontsize=8,
            color=ink, zorder=6, path_effects=halo)


def draw_map(sol, base_xyz, base_name, path, cache, zoom=13):
    """The route of a kinematic solution on OSM tiles, coloured by the
    ambiguity status of each epoch, with an enlarged view of the end near
    the base station."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import patheffects
    from matplotlib.lines import Line2D

    ink, ink2, fixed_c, float_c = "#191919", "#555555", "#257de0", "#f47230"
    halo = [patheffects.withStroke(linewidth=3, foreground="white")]
    lat, lon = sol.geodetic()[:2]
    blat, blon = (float(np.degrees(v)) for v in ecef_to_geodetic(base_xyz)[:2])
    x, y = mercator(lat, lon)
    bx, by = mercator(blat, blon)
    fixed = sol.extra["fixed"].astype(bool) if "fixed" in sol.extra else np.zeros(sol.epochs.size, bool)
    ok = sol.valid
    idx = np.where(ok)[0]
    scale = 1.0 / math.cos(math.radians(blat))          # Mercator metres per metre on the ground

    fig = plt.figure(figsize=(6.4, 8.4), dpi=160, facecolor="white")
    ax_pos = [0.02, 0.02, 0.96, 0.86]
    ax = fig.add_axes(ax_pos)
    xs, ys = np.r_[x[ok], bx], np.r_[y[ok], by]
    cx, cy = 0.5 * (xs.min() + xs.max()), 0.5 * (ys.min() + ys.max())
    aspect = (ax_pos[2] * 6.4) / (ax_pos[3] * 8.4)
    height = (ys.max() - ys.min()) * 1.12
    width = max((xs.max() - xs.min()) * 1.3, height * aspect)
    height = width / aspect
    box = (cx - width / 2, cx + width / 2, cy - height / 2, cy + height / 2)
    _background(ax, box, zoom, cache)
    for side in ax.spines.values():
        side.set_color("#bbbbbb")

    # distance rings around the base
    for r_km in (2, 5, 10, 15):
        r = r_km * 1000.0 * scale
        ax.add_patch(plt.Circle((bx, by), r, fill=False, color=ink2, lw=0.8, ls=(0, (4, 3)), alpha=0.7, zorder=1))
        if box[2] < by + r < box[3]:
            ax.text(bx, by + r, f"{r_km} km", ha="center", va="bottom", fontsize=7.5, color=ink2, zorder=2,
                    path_effects=[patheffects.withStroke(linewidth=2.5, foreground="white")])
    _route(ax, x, y, ok, fixed, (fixed_c, float_c), 2.4)
    ax.plot(bx, by, marker="^", ms=9, color=ink, mec="white", mew=1.2, zorder=6, ls="none")
    for k in (idx[0], idx[-1]):
        ax.plot(x[k], y[k], marker="o", ms=6.5, color=ink, mec="white", mew=1.2, zorder=6, ls="none")
    k0 = idx[0]
    ax.text(x[k0] + 350, y[k0], f"start {str(sol.epochs[k0])[11:16]}", fontsize=8.5, color=ink, va="center",
            zorder=6, path_effects=halo)
    _scale_bar(ax, box, 2000.0, scale, "2 km", ink, halo)
    ax.text(box[1] - 0.012 * width, box[2] + 0.012 * height, "© OpenStreetMap contributors", ha="right",
            va="bottom", fontsize=7, color=ink2, zorder=7,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.85))

    # enlarged view of the last part, near the base
    radius_km = 2.0
    near = ok & (np.hypot(x - bx, y - by) < radius_km * 1000.0 * scale)
    n_idx = np.where(near)[0]
    zx, zy = np.r_[x[near], bx], np.r_[y[near], by]
    zc = (0.5 * (zx.min() + zx.max()), 0.5 * (zy.min() + zy.max()))
    inset_pos = [0.585, 0.475, 0.395, 0.425]      # upper right, away from the route
    in_aspect = (inset_pos[2] * 6.4) / (inset_pos[3] * 8.4)
    zh = max(zy.max() - zy.min(), (zx.max() - zx.min()) / in_aspect) * 1.18
    zw = zh * in_aspect
    zbox = (zc[0] - zw / 2, zc[0] + zw / 2, zc[1] - zh / 2, zc[1] + zh / 2)
    ax.add_patch(plt.Rectangle((zbox[0], zbox[2]), zw, zh, fill=False, color=ink, lw=1.0, zorder=5))
    axi = fig.add_axes([ax_pos[0] + inset_pos[0] * ax_pos[2], ax_pos[1] + inset_pos[1] * ax_pos[3],
                        inset_pos[2] * ax_pos[2], inset_pos[3] * ax_pos[3]])
    _background(axi, zbox, min(zoom + 1, 17), cache)
    for side in axi.spines.values():
        side.set_color(ink)
        side.set_linewidth(1.0)
    _route(axi, x, y, ok, fixed, (fixed_c, float_c), 2.0)
    axi.plot(bx, by, marker="^", ms=9, color=ink, mec="white", mew=1.2, zorder=6, ls="none")
    axi.text(bx - 0.035 * zw, by, f"{base_name} (base)", fontsize=8, color=ink, ha="right", va="center",
             zorder=6, path_effects=halo)
    ke = idx[-1]
    axi.plot(x[ke], y[ke], marker="o", ms=6.5, color=ink, mec="white", mew=1.2, zorder=6, ls="none")
    axi.text(x[ke] - 0.035 * zw, y[ke] + 0.02 * zh, f"end {str(sol.epochs[ke])[11:16]}", fontsize=8, color=ink,
             ha="right", va="bottom", zorder=6, path_effects=halo)
    _scale_bar(axi, zbox, 500.0, scale, "500 m", ink, halo, right=True)
    fix_near = 100.0 * fixed[n_idx].mean() if n_idx.size else 0.0
    axi.text(zbox[1] - 0.04 * zw, zbox[3] - 0.04 * zh, f"enlarged: within {radius_km:g} km\nof {base_name}, "
             f"{fix_near:.0f} % fixed",
             fontsize=7.5, color=ink, ha="right", va="top", zorder=7,
             bbox=dict(boxstyle="square,pad=0.3", fc="white", ec="none", alpha=0.85))

    share = 100.0 * fixed[ok].mean()
    handles = [
        Line2D([], [], color=fixed_c, lw=2.4, label=f"ambiguities fixed ({share:.0f} % of epochs)"),
        Line2D([], [], color=float_c, lw=2.4, label="float"),
        Line2D([], [], color=ink, marker="^", ms=8, mec="white", ls="none", label=f"base station {base_name}"),
        Line2D([], [], color=ink, marker="o", ms=6, mec="white", ls="none", label="start and end"),
    ]
    leg = ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 0.1), fontsize=8, frameon=True,
                    framealpha=0.9, edgecolor="none", borderpad=0.6, handlelength=1.8)
    for txt in leg.get_texts():
        txt.set_color(ink)
    systems = "+".join(SYSTEM_NAMES.get(c, c) for c in str(sol.info.get("systems", "")))
    day = str(sol.epochs[k0])[:10]
    fig.text(0.02, 0.965, f"Car drive in Warsaw, {day}: kinematic baseline solution", fontsize=11.5,
             color=ink, ha="left", va="top", weight="bold")
    fig.text(0.02, 0.928, f"rover {sol.info.get('station')} relative to {base_name}, {systems}, 1 Hz, "
             "broadcast orbits; colour = ambiguity status per epoch", fontsize=8.5, color=ink2, ha="left", va="top")
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)


def keep_signals(obs, signals):
    """Blank all code and phase observations except the given ones."""
    for system, names in signals.items():
        s = obs.systems.get(system)
        if s is None:
            continue
        for j, c in enumerate(s.codes):
            if c[0] in "CL" and c not in names:
                s.values[:, j] = np.nan
    return obs


def enu_cm(dxyz: np.ndarray, ref: np.ndarray) -> np.ndarray:
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(dxyz, float(lat), float(lon)) * 1e2


def difference_stats(label: str, d: np.ndarray) -> None:
    """Median / RMS of east, north, up and horizontal / 3D statistics [cm]."""
    rms = np.sqrt(np.mean(d ** 2, axis=0))
    med = np.median(d, axis=0)
    h, d3 = np.hypot(d[:, 0], d[:, 1]), np.linalg.norm(d, axis=1)
    print(f"  {label:<38s} {d.shape[0]:5d} epochs  E {med[0]:5.1f}/{rms[0]:4.1f}  N {med[1]:5.1f}/{rms[1]:4.1f}  "
          f"U {med[2]:5.1f}/{rms[2]:4.1f}  horizontal {np.median(h):4.1f}/{np.percentile(h, 95):4.1f}  "
          f"3D {np.median(d3):4.1f}/{np.percentile(d3, 95):4.1f}")


def draw_ppp_differences(kin, rel, fixed_rel, ref, path, products="CODE final"):
    """East, north and up of the float and fixed PPP minus the baseline solution."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    ink, ink2 = "#191919", "#666666"
    minutes = (kin.epochs - kin.epochs[0]).astype("timedelta64[ms]").astype(float) / 6e4
    fixed = kin.extra["fixed"].astype(bool)
    d_float = enu_cm(kin.info["float_xyz"] - rel.xyz, ref)
    d_fixed = enu_cm(kin.xyz - rel.xyz, ref)
    fig, axes = plt.subplots(3, 1, figsize=(7.5, 6.6), sharex=True, dpi=150)
    edges = np.diff(np.r_[0, fixed_rel.astype(int), 0])
    for i, (ax, name) in enumerate(zip(axes, ("east", "north", "up"))):
        for a, b in zip(np.where(edges == 1)[0], np.where(edges == -1)[0]):
            ax.axvspan(minutes[a], minutes[b - 1], color="#e8f0fb", lw=0, zorder=0)
        ax.axhline(0.0, color="#bbbbbb", lw=0.8, zorder=1)
        ax.plot(minutes, np.where(kin.valid, d_float[:, i], np.nan), color="#9c9c9c", lw=1.0, zorder=2,
                label="PPP float (smoothed)")
        ax.plot(minutes, np.where(fixed, d_fixed[:, i], np.nan), color="#257de0", lw=1.8, zorder=3,
                label="PPP ambiguities fixed")
        ax.set_ylim(-50, 50)
        ax.set_ylabel(f"{name} [cm]", color=ink)
        ax.grid(axis="y", color="#eeeeee", lw=0.6)
        ax.tick_params(colors=ink2, labelsize=8)
        for side in ax.spines.values():
            side.set_visible(False)
    axes[2].set_xlabel(f"minutes from {str(kin.epochs[0])[:16].replace('T', ' ')} UTC", color=ink2, fontsize=8.5)
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(Patch(color="#e8f0fb"))
    labels.append("baseline solution fixed (reference)")
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.08, 0.935), ncol=3, fontsize=7.5, frameon=False)
    fig.text(0.08, 0.985, "Car drive in Warsaw: kinematic PPP minus baseline solution", fontsize=11,
             weight="bold", color=ink, va="top")
    systems = "+".join(SYSTEM_NAMES.get(c, c) for c in str(kin.info.get("systems", "")))
    fig.text(0.08, 0.955, f"PPP {systems}, {products} orbits, clocks and phase biases, 1 Hz; "
             "baseline to JOZE with broadcast orbits", fontsize=8, color=ink2, va="top")
    fig.subplots_adjust(top=0.86, bottom=0.08, left=0.1, right=0.98, hspace=0.12)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def horizontal_up(dxyz: np.ndarray, ref: np.ndarray) -> np.ndarray:
    lat, lon, _ = ecef_to_geodetic(ref)
    enu = ecef_to_enu(dxyz, float(lat), float(lon))
    return np.column_stack([np.linalg.norm(enu[:, :2], axis=1), enu[:, 2]]) * 1e3


def gps_seconds(epochs: np.ndarray) -> np.ndarray:
    return (epochs.astype("datetime64[s]") - np.datetime64("1980-01-06T00:00:00", "s")).astype(np.int64)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", default="GE")
    ap.add_argument("--iono-ppm", type=float, default=3.0, help="ionosphere constraint [ppm of the baseline]")
    ap.add_argument("--no-ppp", action="store_true", help="skip the PPP solution")
    ap.add_argument("--ppp-systems", default="GEC", help="constellations of the PPP-AR solution")
    ap.add_argument("--ppp-ac", default=None,
                    help="products of the PPP-AR solution (default: WUM with an Earthdata login, else COD)")
    ap.add_argument("--ppp-plot", help="plot the PPP minus baseline differences into this image file")
    ap.add_argument("--uc", action="store_true", help="also compute the uncombined PPP-AR solution")
    ap.add_argument("--uc-systems", default="GEC", help="constellations of the uncombined solution")
    ap.add_argument("--uc-frequencies", type=int, default=3, choices=(2, 3), help="frequencies of the uncombined solution")
    ap.add_argument("--uc-gim", action="store_true", help="constrain the uncombined solution with the CODE GIM")
    ap.add_argument("--rtklib", help="RTKLIB .pos file (XYZ) of the same data to compare with")
    ap.add_argument("--map", help="draw the route on OpenStreetMap tiles into this image file")
    ap.add_argument("--map-zoom", type=int, default=13, help="zoom level of the map tiles")
    ap.add_argument("--troposphere", default="vmf3", choices=pipeline.TROPOSPHERE_MODELS,
                    help="a priori troposphere of all solutions (see docs/troposphere.md)")
    ap.add_argument("--cache", default=None)
    args = ap.parse_args()

    dl = Downloader(args.cache)
    files = dl.zenodo(RECORD, [ROVER, BASE, NAV])
    rover, base = io.read_rinex_obs(files[ROVER]), io.read_rinex_obs(files[BASE])
    nav = io.read_rinex_nav(files[NAV])
    base_xyz = pipeline.reference_position("JOZE", DATE, dl)
    antex = io.read_antex(dl.antex(DATE))
    gpt = pipeline.troposphere_model(args.troposphere, DATE, dl)
    print(f"troposphere: {model_name(gpt)}")

    t0 = time.time()
    cfg = RelativeConfig(systems=args.systems, mode="kinematic", iono_sigma_ppm=args.iono_ppm)
    rel = relative(rover, base, BroadcastEphemeris(nav), base_xyz, antex, cfg, gpt)
    fixed = rel.extra["fixed"].astype(bool)
    length = np.linalg.norm(rel.xyz - base_xyz, axis=1) / 1e3
    print(f"baseline solution ({time.time() - t0:.0f} s): {rel.valid.sum()} epochs, "
          f"{100 * fixed[rel.valid].mean():.0f} % with fixed ambiguities")
    for start in range(0, 3000, 600):
        m = slice(start, start + 600)
        print(f"  minutes {start // 60:2d}-{(start + 600) // 60:2d}: baseline {np.nanmean(length[m]):5.1f} km, "
              f"fixed {100 * fixed[m].mean():5.1f} %")

    if args.map:
        draw_map(rel, base_xyz, "JOZE", args.map, dl.cache_dir / "tiles" / "osm", args.map_zoom)
        print(f"map written to {args.map}")

    if not args.no_ppp:
        t0 = time.time()
        prod_files, line = pipeline.resolve_products(DATE, args.ppp_systems, True, args.ppp_ac, downloader=dl)
        products = {"WUM": "Wuhan all-frequency rapid", "COD": "CODE final"}.get(line[0], " ".join(line))
        print(f"PPP products: {' '.join(line)}")
        prod = pipeline.load_products(
            prod_files["sp3"], prod_files["clk"], prod_files["antex"], prod_files["bias"], prod_files["erp"],
            prod_files.get("attitude"), prod_files.get("satellite_antex"),
        )
        rover_ppp = keep_signals(io.read_rinex_obs(files[ROVER]), PPP_SIGNALS)
        cfg = PPPConfig(systems=args.ppp_systems, mode="kinematic", ambiguity_resolution=True, ar=PPP_AR)
        kin = ppp(rover_ppp, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=cfg, troposphere=gpt,
                  attitude=prod.attitude)
        kin_fixed = kin.extra["fixed"].astype(bool)
        print(f"kinematic PPP ({time.time() - t0:.0f} s): {kin.valid.sum()} epochs, "
              f"{100 * kin_fixed[kin.valid].mean():.0f} % with fixed ambiguities")
        print("  minus the fixed baseline solution, median/RMS [cm] (horizontal, 3D: median/95 %):")
        kin_float = kin.info["float_xyz"]
        both = fixed & kin.valid
        difference_stats("float, all commonly valid epochs", enu_cm(kin_float[both] - rel.xyz[both], base_xyz))
        both = fixed & kin_fixed
        if both.any():
            difference_stats("float, epochs fixed in both", enu_cm(kin_float[both] - rel.xyz[both], base_xyz))
            difference_stats("fixed, epochs fixed in both", enu_cm(kin.xyz[both] - rel.xyz[both], base_xyz))
        if args.ppp_plot:
            draw_ppp_differences(kin, rel, fixed, base_xyz, args.ppp_plot, products)
            print(f"plot written to {args.ppp_plot}")

    if args.uc:
        from pygnsslab.positioning.ppp_uc import UCPPPConfig

        t0 = time.time()
        prod_files, line = pipeline.resolve_products(DATE, args.uc_systems, True, args.ppp_ac, downloader=dl)
        cfg = UCPPPConfig(systems=args.uc_systems, mode="kinematic", frequencies=args.uc_frequencies, ar=PPP_AR)
        # one signal per band and constellation is chosen by the pipeline
        uc = pipeline.ppp_uc_files(
            io.read_rinex_obs(files[ROVER]), prod_files["sp3"], prod_files["clk"], prod_files["antex"],
            prod_files["bias"], prod_files["erp"], cfg, troposphere=gpt, attitude=prod_files.get("attitude"),
            satellite_antex=prod_files.get("satellite_antex"), ionex=dl.ionex(DATE) if args.uc_gim else None,
        )
        uc_fixed = uc.extra.get("fixed", np.zeros(uc.epochs.size, bool)).astype(bool)
        bands = " ".join(f"{k}:{''.join(v)}" for k, v in uc.info["frequencies"].items())
        print(f"uncombined PPP ({time.time() - t0:.0f} s, {' '.join(line)}, bands {bands}, "
              f"map {'yes' if args.uc_gim else 'no'}): {uc.valid.sum()} epochs, "
              f"{100 * uc_fixed[uc.valid].mean():.0f} % with fixed ambiguities (forward filter, no smoother)")
        print("  minus the fixed baseline solution, median/RMS [cm] (horizontal, 3D: median/95 %):")
        both = fixed & uc.valid
        difference_stats("float, all commonly valid epochs", enu_cm(uc.info["float_xyz"][both] - rel.xyz[both], base_xyz))
        both = fixed & uc_fixed
        if both.any():
            difference_stats("fixed, epochs fixed in both", enu_cm(uc.xyz[both] - rel.xyz[both], base_xyz))

    if args.rtklib:
        rows = np.array([line.split()[:6] for line in open(args.rtklib) if not line.startswith("%")], dtype=float)
        sec = (rows[:, 0] * 604800 + rows[:, 1]).round().astype(np.int64)
        quality = rows[:, 5].astype(int)
        common, i_ours, i_rtk = np.intersect1d(gps_seconds(rel.epochs), sec, return_indices=True)
        m = fixed[i_ours] & (quality[i_rtk] == 1)
        d = horizontal_up(rel.xyz[i_ours[m]] - rows[i_rtk[m], 2:5], base_xyz)
        print(f"RTKLIB fixed: {100 * np.mean(quality == 1):.0f} % of its epochs; both fixed: {m.sum()} epochs, "
              f"horizontal median {np.median(d[:, 0]):.1f} mm, 95 % {np.percentile(d[:, 0], 95):.1f} mm, "
              f"more than 5 cm: {(d[:, 0] > 50).sum()}; height median {np.median(d[:, 1]):.1f} mm")


if __name__ == "__main__":
    main()
