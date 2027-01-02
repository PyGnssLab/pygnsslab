"""Plots of positioning results (needs matplotlib: ``pip install pygnsslab[plot]``).

Every function returns a :class:`matplotlib.figure.Figure` and, if ``path``
is given, also writes it to a file.  ``theme`` is ``"light"`` or ``"dark"``.

* :func:`position_series`  east / north / up time series
* :func:`residuals`        post-fit residuals against elevation
* :func:`skyplot`          satellite tracks, one panel per constellation
* :func:`troposphere`      zenith total delay
* :func:`report`           one-page overview of a solution
* :func:`water_vapour`     precipitable water vapour
* :func:`electron_content` slant and station TEC
* :func:`roti`             rate of TEC index of every satellite
* :func:`coordinate_series` motion of a station over the years

The colours are a colour-blind-safe categorical palette; a constellation
always has the same colour.
"""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from .coords import ecef_to_geodetic, enu_rotation
from .gnss import SYSTEMS

_THEMES: Dict[str, dict] = {
    "light": {
        "surface": "#ffffff", "text": "#191919", "text2": "#666666", "grid": "#e6e6e6", "muted": "#b5b5b5",
        "series": ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"],
    },
    "dark": {
        "surface": "#191919", "text": "#efefef", "text2": "#9c9c9c", "grid": "#333333", "muted": "#5c5c5c",
        "series": ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"],
    },
}
#: fixed colour slot of each constellation
_SYSTEM_SLOT = {"G": 0, "R": 1, "E": 2, "C": 3, "J": 4, "I": 5, "S": 6}
_LINE = 1.5       # line width in points (2 px at 96 dpi)


def _figure(width: float, height: float, theme: str):
    try:
        from matplotlib.figure import Figure
    except ImportError as exc:  # pragma: no cover
        raise ImportError("plotting needs matplotlib: pip install pygnsslab[plot]") from exc
    th = _THEMES[theme]
    fig = Figure(figsize=(width, height), dpi=150, facecolor=th["surface"])
    return fig, th


def _style(ax, th, grid_axis: str = "y") -> None:
    ax.set_facecolor(th["surface"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(th["grid"])
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=th["text2"], labelsize=8, length=3, width=0.8, color=th["grid"])
    ax.grid(True, axis=grid_axis, color=th["grid"], linewidth=0.6)
    ax.set_axisbelow(True)


def _time_axis(ax, epochs: np.ndarray, th) -> None:
    import matplotlib.dates as mdates

    span_h = float((epochs[-1] - epochs[0]).astype("timedelta64[s]").astype(np.int64)) / 3600.0 if epochs.size > 1 else 1.0
    if span_h > 48:
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
    else:
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=9))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    day0, day1 = str(epochs[0])[:10], str(epochs[-1])[:10]
    label = f"GPS time, {day0}" if day0 == day1 else f"GPS time, {day0} to {day1}"
    ax.set_xlabel(label, color=th["text2"], fontsize=8)


def _dates(epochs: np.ndarray):
    return epochs.astype("datetime64[ms]").astype(object)


def _save(fig, path) -> None:
    if path is not None:
        fig.savefig(str(path), facecolor=fig.get_facecolor())


def _label(sol) -> str:
    station = sol.info.get("station", "")
    kind = {"spp": "SPP", "ppp-static": "static PPP", "ppp-kinematic": "kinematic PPP"}.get(sol.kind, sol.kind)
    day = str(sol.epochs[0])[:10] if sol.epochs.size else ""
    return " ".join(x for x in (station, day, kind) if x)


def _enu_sigma(sol, lat: float, lon: float) -> np.ndarray:
    rot = enu_rotation(lat, lon)
    cov = np.einsum("ij,njk,lk->nil", rot, sol.cov, rot)
    return np.sqrt(np.maximum(np.einsum("nii->ni", cov), 0.0))


def _enu_panels(axes, sol, reference, th):
    ref = np.asarray(reference, dtype=float) if reference is not None else sol.position
    lat, lon, _ = ecef_to_geodetic(ref)
    enu = sol.enu(ref)
    sig = _enu_sigma(sol, float(lat), float(lon))
    spread = np.nanpercentile(np.abs(enu), 95) if np.isfinite(enu).any() else 1.0
    scale, unit = (1e3, "mm") if spread < 0.5 else (1.0, "m")
    t = _dates(sol.epochs)
    color = th["series"][0]
    # ambiguity-resolved solutions: the float solution of the same run as context
    flt = sol.info.get("float_xyz")
    if flt is not None and np.shape(flt) == sol.xyz.shape:
        flt = (np.asarray(flt) - ref) @ enu_rotation(float(lat), float(lon)).T
    else:
        flt = None
    for ax, j, name in zip(axes, range(3), ("East", "North", "Up")):
        v = enu[:, j] * scale
        s = sig[:, j] * scale
        _style(ax, th)
        ax.axhline(0.0, color=th["muted"], linewidth=0.8)
        ok = np.isfinite(v) & np.isfinite(s)
        if ok.any() and np.nanmedian(s[ok]) < 5 * np.nanstd(v[ok]) + 1e-9:
            ax.fill_between(t, np.where(ok, v - s, np.nan), np.where(ok, v + s, np.nan), color=color, alpha=0.12, linewidth=0)
        if flt is not None:
            ax.plot(t, flt[:, j] * scale, color=th["muted"], linewidth=_LINE, solid_joinstyle="round",
                    solid_capstyle="round", label="float")
        ax.plot(t, v, color=color, linewidth=_LINE, solid_joinstyle="round", solid_capstyle="round",
                label="ambiguities fixed" if flt is not None else None)
        if flt is not None and j == 0:
            leg = ax.legend(loc="upper right", fontsize=7.5, frameon=False, ncol=2, handlelength=1.6,
                            handletextpad=0.5, columnspacing=1.2, borderaxespad=0.2)
            for txt in leg.get_texts():
                txt.set_color(th["text2"])
        fin = v[np.isfinite(v)]
        stats = f"mean {round(float(fin.mean()), 1) + 0.0:.1f}, RMS {np.sqrt((fin ** 2).mean()):.1f} {unit}" if fin.size else ""
        ax.set_title(f"{name} [{unit}]", loc="left", fontsize=9, color=th["text"], pad=4)
        ax.set_title(stats, loc="right", fontsize=8, color=th["text2"], pad=4)
        if fin.size:
            # nearly the whole series, but not the convergence period of a forward filter
            lim = min(np.percentile(np.abs(fin), 99.5), 3.0 * np.percentile(np.abs(fin), 95.0)) * 1.25 + 1e-9
            ax.set_ylim(-lim, lim)
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)
    _time_axis(axes[-1], sol.epochs, th)
    return "reference coordinates" if reference is not None else "the solution's own position"


def position_series(sol, reference=None, path=None, theme: str = "light"):
    """East, north and up components over time.

    The components are relative to ``reference`` (ECEF) or, without it, to
    the solution's own best position.  The shaded band is the formal
    one-sigma uncertainty.
    """
    fig, th = _figure(7.5, 5.6, theme)
    axes = fig.subplots(3, 1, sharex=True)
    rel = _enu_panels(axes, sol, reference, th)
    fig.suptitle(f"{_label(sol)}: position relative to {rel}", x=0.01, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.08, right=0.985, top=0.90, bottom=0.09, hspace=0.32)
    _save(fig, path)
    return fig


def _residual_panel(ax, sol, kind: str, th) -> bool:
    res = sol.residuals
    if not res or kind not in res:
        return False
    el = np.degrees(res["elevation"])
    r = res[kind]
    scale, unit = (1e3, "mm") if kind == "phase" else (1.0, "m")
    ok = np.isfinite(el) & np.isfinite(r)
    if not ok.any():
        return False
    x, y = el[ok], r[ok] * scale
    _style(ax, th)
    step = max(1, x.size // 6000)
    ax.scatter(x[::step], y[::step], s=3, color=th["muted"], alpha=0.35, linewidths=0, rasterized=True)
    # legend entry with a readable marker (the plotted dots are tiny and translucent)
    ax.scatter([], [], s=14, color=th["muted"], linewidths=0, label="residuals")
    edges = np.arange(0.0, 90.1, 5.0)
    centre, rms = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x >= a) & (x < b)
        if m.sum() >= 20:
            centre.append(0.5 * (a + b))
            rms.append(np.sqrt(np.mean(y[m] ** 2)))
    color = th["series"][0]
    if centre:
        ax.plot(centre, rms, color=color, linewidth=_LINE + 0.3, marker="o", markersize=4.5,
                markeredgecolor=th["surface"], markeredgewidth=1.0, label="RMS per 5° bin")
    lim = np.percentile(np.abs(y), 99.5) * 1.15 + 1e-9
    ax.set_ylim(-lim, lim)
    ax.set_xlim(0, 90)
    ax.set_xticks(np.arange(0, 91, 15))
    ax.set_xlabel("elevation [deg]", color=th["text2"], fontsize=8)
    ax.set_title(f"{kind.capitalize()} residuals [{unit}]", loc="left", fontsize=9, color=th["text"], pad=4)
    ax.set_title(f"overall RMS {np.sqrt(np.mean(y ** 2)):.1f} {unit}", loc="right", fontsize=8, color=th["text2"], pad=4)
    leg = ax.legend(loc="upper right", fontsize=7.5, frameon=False, handletextpad=0.4, borderaxespad=0.2)
    for txt in leg.get_texts():
        txt.set_color(th["text2"])
    return True


def residuals(sol, kind: str = "phase", path=None, theme: str = "light"):
    """Post-fit residuals of a PPP solution against elevation.

    ``kind`` is ``"phase"`` or ``"code"``.  Grey dots are the individual
    residuals (thinned for large data sets), the line their RMS per 5-degree
    bin.
    """
    fig, th = _figure(6.0, 3.8, theme)
    ax = fig.subplots()
    if not _residual_panel(ax, sol, kind, th):
        raise ValueError("the solution carries no residuals (only PPP solutions do)")
    fig.suptitle(f"{_label(sol)}: ionosphere-free {kind} residuals", x=0.015, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.10, right=0.98, top=0.84, bottom=0.14)
    _save(fig, path)
    return fig


def skyplot(sol, path=None, theme: str = "light"):
    """Tracks of the satellites used, one polar panel per constellation
    (north up, east to the right, zenith in the centre)."""
    res = sol.residuals
    if not res:
        raise ValueError("the solution carries no satellite geometry (only PPP solutions do)")
    sats = np.asarray(res["satellites"])
    systems = [s for s in "GRECJIS" if np.any(np.char.startswith(sats, s))]
    fig, th = _figure(3.1 * len(systems) + 0.3, 3.7, theme)
    axes = fig.subplots(1, len(systems), subplot_kw={"projection": "polar"}, squeeze=False)[0]
    for ax, system in zip(axes, systems):
        ax.set_facecolor(th["surface"])
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_ylim(0, 90)
        ax.set_yticks([30, 60, 90])
        ax.set_yticklabels(["60°", "30°", ""], fontsize=7, color=th["text2"])
        ax.set_xticks(np.radians([0, 90, 180, 270]))
        ax.set_xticklabels(["N", "E", "S", "W"], fontsize=8, color=th["text2"])
        ax.grid(True, color=th["grid"], linewidth=0.6)
        ax.spines["polar"].set_color(th["grid"])
        color = th["series"][_SYSTEM_SLOT.get(system, 7)]
        n = 0
        for j in np.where(np.char.startswith(sats, system))[0]:
            az, el = res["azimuth"][:, j], res["elevation"][:, j]
            if np.isfinite(el).any():
                ax.plot(az, 90.0 - np.degrees(el), color=color, linewidth=_LINE * 0.8, solid_capstyle="round")
                n += 1
        ax.set_title(f"{SYSTEMS.get(system, system)}  ({n} satellites)", fontsize=9, color=th["text"], pad=10)
    fig.suptitle(f"{_label(sol)}: satellite tracks above the elevation mask", x=0.01, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.04, right=0.96, top=0.80, bottom=0.06, wspace=0.25)
    _save(fig, path)
    return fig


def _line_panel(ax, sol, values, title: str, th, step: bool = False) -> None:
    _style(ax, th)
    t = _dates(sol.epochs)
    if step:
        ax.step(t, values, where="mid", color=th["series"][0], linewidth=_LINE)
    else:
        ax.plot(t, values, color=th["series"][0], linewidth=_LINE, solid_joinstyle="round")
    ax.set_title(title, loc="left", fontsize=9, color=th["text"], pad=4)
    _time_axis(ax, sol.epochs, th)


def troposphere(sol, path=None, theme: str = "light"):
    """Estimated zenith total delay over time."""
    ztd = sol.extra.get("ztd")
    if ztd is None or not np.isfinite(ztd).any():
        raise ValueError("the solution has no zenith delay estimates (only PPP solutions do)")
    fig, th = _figure(6.5, 3.0, theme)
    ax = fig.subplots()
    _line_panel(ax, sol, ztd * 1e3, "Zenith total delay [mm]", th)
    fig.suptitle(f"{_label(sol)}: troposphere", x=0.015, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.10, right=0.98, top=0.80, bottom=0.17)
    _save(fig, path)
    return fig


def _title(fig, ax, result, text: str, unit: str, th) -> None:
    ax.set_title(unit, loc="left", fontsize=9, color=th["text"], pad=4)
    name = result.info.get("station") if hasattr(result, "info") else None
    fig.suptitle(": ".join(x for x in (name, text) if x), x=0.015, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.08, right=0.98, top=0.83, bottom=0.15)


def water_vapour(wv, path=None, theme: str = "light"):
    """Precipitable water vapour with its uncertainty
    (:class:`~pygnsslab.atmosphere.WaterVapour`)."""
    fig, th = _figure(6.5, 3.0, theme)
    ax = fig.subplots()
    _style(ax, th)
    t = _dates(wv.epochs)
    ax.fill_between(t, wv.pwv - wv.sigma, wv.pwv + wv.sigma, color=th["series"][0], alpha=0.18, linewidth=0)
    ax.plot(t, wv.pwv, color=th["series"][0], linewidth=_LINE)
    _time_axis(ax, wv.epochs, th)
    _title(fig, ax, wv, "precipitable water vapour", "[mm], band: standard deviation", th)
    _save(fig, path)
    return fig


def electron_content(tec, path=None, theme: str = "light"):
    """Vertical TEC of every satellite at its pierce point and of the station
    (:class:`~pygnsslab.atmosphere.TotalElectronContent`)."""
    fig, th = _figure(6.5, 3.4, theme)
    ax = fig.subplots()
    _style(ax, th)
    t = _dates(tec.epochs)
    seen = set()
    for j, sat in enumerate(tec.satellites):
        s = str(sat)[0]
        if np.isfinite(tec.vertical[:, j]).any():
            ax.plot(t, tec.vertical[:, j], color=th["series"][_SYSTEM_SLOT.get(s, 7)], linewidth=0.7, alpha=0.55,
                    label=None if s in seen else f"{SYSTEMS.get(s, s)} satellites")
            seen.add(s)
    ax.plot(t, tec.vtec, color=th["text"], linewidth=_LINE + 0.5, label="above the station")
    ax.legend(loc="upper left", fontsize=8, frameon=False, labelcolor=th["text2"], ncol=3)        # "ncols" needs matplotlib 3.6
    ax.margins(y=0.16)
    _time_axis(ax, tec.epochs, th)
    _title(fig, ax, tec, "total electron content", "vertical TEC [TECU]", th)
    _save(fig, path)
    return fig


def roti(result, path=None, theme: str = "light"):
    """ROTI of every satellite and the mean of the station
    (:class:`~pygnsslab.atmosphere.Roti`)."""
    fig, th = _figure(6.5, 3.0, theme)
    ax = fig.subplots()
    _style(ax, th)
    t = _dates(result.epochs)
    for s in dict.fromkeys(str(x)[0] for x in result.satellites):
        cols = [j for j, x in enumerate(result.satellites) if str(x)[0] == s]
        v = result.roti[:, cols]
        i, _ = np.where(np.isfinite(v))
        ax.scatter(np.asarray(t)[i], v[np.isfinite(v)], s=5, color=th["series"][_SYSTEM_SLOT.get(s, 7)], alpha=0.5,
                   linewidths=0, label=SYSTEMS.get(s, s))
    ax.plot(t, result.station(), color=th["text"], linewidth=_LINE, label="mean")
    ax.set_ylim(0.0, max(0.5, 1.15 * float(np.nanmax(result.roti))))
    ax.legend(loc="upper left", fontsize=8, frameon=False, labelcolor=th["text2"], ncol=4)        # "ncols" needs matplotlib 3.6
    _time_axis(ax, result.epochs, th)
    _title(fig, ax, result, "rate of TEC index", "ROTI [TECU/min]", th)
    _save(fig, path)
    return fig


def coordinate_series(series, motion=None, path=None, theme: str = "light"):
    """East, north and up of a :class:`~pygnsslab.timeseries.CoordinateSeries`
    with the motion model (``series.fit()``) and its velocities."""
    motion = motion or series.fit()
    fig, th = _figure(6.5, 5.4, theme)
    axes = fig.subplots(3, 1, sharex=True)
    t = _dates(series.epochs)
    enu = 1e3 * series.enu
    days = np.arange(series.epochs[0], series.epochs[-1] + np.timedelta64(1, "D"), np.timedelta64(1, "D"))
    curve = 1e3 * motion.predict(days)
    for e in motion.step_epochs:                       # no line across a step
        k = np.searchsorted(days, e)
        if 0 < k < days.size:
            curve[k] = np.nan
    for i, (ax, (name, c)) in enumerate(zip(axes, motion.components.items())):
        _style(ax, th)
        ok = ~c.outlier
        ax.plot(_dates(days), curve[:, i], color=th["muted"], linewidth=_LINE)
        ax.scatter(t[ok], enu[ok, i], s=11, color=th["series"][0], linewidths=0, zorder=3)
        if c.outlier.any():
            ax.scatter(t[c.outlier], enu[c.outlier, i], s=16, color=th["series"][1], marker="x", linewidths=1.0, zorder=3)
        for e in motion.step_epochs:
            ax.axvline(_dates(np.array([e]))[0], color=th["series"][1], linewidth=0.9, linestyle="--")
        ax.set_title(f"{name}   {1e3 * c.velocity:+.1f} ± {1e3 * c.velocity_sigma:.1f} mm/yr   scatter {1e3 * c.rms:.1f} mm",
                     loc="left", fontsize=9, color=th["text"], pad=4)
        ax.set_ylabel("[mm]", fontsize=8, color=th["text2"])
    fig.suptitle(f"{series.station}: {len(series)} daily positions", x=0.015, ha="left", fontsize=10, color=th["text"])
    fig.subplots_adjust(left=0.10, right=0.98, top=0.89, bottom=0.07, hspace=0.38)
    _save(fig, path)
    return fig


def report(sol, reference=None, path=None, theme: str = "light"):
    """One-page overview: position components, number of satellites and, for
    PPP solutions, phase residuals and the zenith delay."""
    has_res = bool(sol.residuals) and np.isfinite(sol.residuals["phase"]).any()
    ztd = sol.extra.get("ztd")
    has_ztd = ztd is not None and np.isfinite(ztd).any()
    fig, th = _figure(11.0, 6.2, theme)
    grid = fig.add_gridspec(3, 2, width_ratios=[1.35, 1.0], hspace=0.55, wspace=0.16,
                            left=0.055, right=0.985, top=0.90, bottom=0.08)
    left = [fig.add_subplot(grid[0, 0])]
    left += [fig.add_subplot(grid[k, 0], sharex=left[0]) for k in (1, 2)]
    rel = _enu_panels(left, sol, reference, th)
    ax_sat = fig.add_subplot(grid[2, 1])
    _line_panel(ax_sat, sol, np.where(sol.n_sat > 0, sol.n_sat, np.nan), "Satellites used", th, step=True)
    if has_res:
        _residual_panel(fig.add_subplot(grid[0, 1]), sol, "phase", th)
    if has_ztd:
        ax = fig.add_subplot(grid[1, 1])
        _line_panel(ax, sol, ztd * 1e3, "Zenith total delay [mm]", th)
        ax.set_xlabel("")
        ax.tick_params(labelbottom=False)
    if not has_res and not has_ztd:
        # code-only solutions: geometry and fit instead
        for row, values, title in ((0, sol.pdop, "PDOP"), (1, sol.rms, "RMS of the code residuals [m]")):
            if np.isfinite(values).any():
                ax = fig.add_subplot(grid[row, 1])
                _line_panel(ax, sol, values, title, th)
                ax.set_xlabel("")
                ax.tick_params(labelbottom=False)
    extra = []
    if sol.info.get("systems"):
        extra.append(f"constellations {sol.info['systems']}")
    if sol.info.get("products"):
        extra.append(f"products {sol.info['products']}")
    if sol.info.get("smoothed"):
        extra.append("smoothed")
    tail = f"   ({', '.join(extra)})" if extra else ""
    fig.suptitle(f"{_label(sol)}: position relative to {rel}{tail}", x=0.01, ha="left", fontsize=10.5, color=th["text"])
    _save(fig, path)
    return fig
