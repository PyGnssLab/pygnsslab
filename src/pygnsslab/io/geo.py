"""Positions for maps: KML (Google Earth), GPX and GeoJSON.

A moving receiver gives a track, a fixed one a point.  Times are converted from
GPS time to UTC.

Heights: pygnsslab computes heights above the ellipsoid.  GeoJSON expects
these (RFC 7946, section 4).  Altitudes in KML refer to the geoid (OGC 12-007r2,
section 16.1.1), and GPX does not say what its elevations refer to (they are
usually taken as heights above sea level).  With a geoid model
(:mod:`pygnsslab.geoid`) both get heights above the geoid.  Without one the track
lies on the ground (KML) or has no elevation (GPX), and the ellipsoidal height
of a point is given in the description.
Longitude and latitude refer to the frame of the solution (IGS20 for present
products); maps in ETRS89 differ from it by about one metre in Europe,
see :mod:`pygnsslab.frames`.

References
----------
* Butler et al. (2016), https://www.rfc-editor.org/info/rfc7946/
* OGC 12-007r2, https://docs.ogc.org/is/12-007r2/12-007r2.html
* GPX 1.1, https://www.topografix.com/GPX/1/1/

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import List, Optional
from xml.sax.saxutils import escape

import numpy as np

from .. import gtime
from ..coords import ecef_to_geodetic

FORMATS = (".kml", ".gpx", ".geojson")

_COLORS = {"fixed": "ffd87b2a", "float": "ff1390ee", "track": "ffd87b2a"}       # KML: alpha, blue, green, red


def _utc(epoch) -> str:
    return gtime.format_epoch(gtime.gpst_to_utc(epoch), 3).replace(" ", "T") + "Z"


def _points(solution):
    """Index, longitude, latitude [deg] and height [m] of the solved epochs."""
    k = np.where(solution.valid)[0]
    lat, lon, h = ecef_to_geodetic(solution.xyz[k])
    return k, np.degrees(lon), np.degrees(lat), h


def _moving(solution) -> bool:
    return solution.final_xyz is None


def _status(solution, k: np.ndarray) -> np.ndarray:
    """``"fixed"`` / ``"float"`` per epoch, ``"track"`` without ambiguity resolution."""
    fixed = solution.extra.get("fixed")
    return np.full(k.size, "track") if fixed is None else np.where(np.asarray(fixed)[k].astype(bool), "fixed", "float")


def _segments(solution, k: np.ndarray, status: np.ndarray) -> List[np.ndarray]:
    """Positions in ``k`` that are connected: same status, no gap of more than
    three sampling intervals.  A segment starts at the last point of the one
    before it, unless there is a gap."""
    if k.size < 2:
        return [np.arange(k.size)]
    dt = np.diff(solution.epochs[k]).astype("timedelta64[ns]").astype(np.int64)
    gap = dt > 3 * np.median(dt)
    new = np.where(gap | (status[1:] != status[:-1]))[0] + 1
    out = []
    for a, b in zip(np.r_[0, new], np.r_[new, k.size]):
        first = a - 1 if a > 0 and not gap[a - 1] else a
        out.append(np.arange(first, b))
    return out


def _title(solution, name: Optional[str]) -> str:
    return name or str(solution.info.get("station") or "pygnsslab")


def _final(solution):
    lat, lon, h = (float(v) for v in ecef_to_geodetic(solution.position))
    return np.degrees(lon), np.degrees(lat), h


def _altitudes(geoid, lon, lat, h):
    """Heights above the geoid, ``None`` without a model or outside of it."""
    if geoid is None:
        return None
    from ..geoid import geoid_height, load_geoid

    out = h - geoid_height(load_geoid(geoid), lat, lon)
    return out if np.isfinite(out).all() else None


def write_kml(solution, path, name: Optional[str] = None, geoid=None) -> None:
    """Write a solution as KML 2.2 for Google Earth.

    With a ``geoid`` (:func:`pygnsslab.geoid.load_geoid`) at its true height,
    otherwise on the ground.

    Tracks are drawn in one colour for epochs with resolved ambiguities and in
    another for the others.
    """
    title = escape(_title(solution, name))
    out = ['<?xml version="1.0" encoding="UTF-8"?>', '<kml xmlns="http://www.opengis.net/kml/2.2">', "<Document>",
           f"<name>{title}</name>"]
    for key, color in _COLORS.items():
        out.append(f'<Style id="{key}"><LineStyle><color>{color}</color><width>4</width></LineStyle></Style>')
    if _moving(solution):
        k, lon, lat, h = _points(solution)
        status = _status(solution, k)
        alt = _altitudes(geoid, lon, lat, h)
        shape = "<tessellate>1</tessellate><altitudeMode>clampToGround</altitudeMode>" if alt is None else "<altitudeMode>absolute</altitudeMode>"
        for seg in _segments(solution, k, status) if k.size else []:
            kind = status[seg[-1]]
            label = {"fixed": "ambiguities resolved", "float": "float", "track": "track"}[kind]
            begin, end = (_utc(solution.epochs[k[seg[i]]]) for i in (0, -1))
            line = " ".join(f"{lon[i]:.9f},{lat[i]:.9f}" + ("" if alt is None else f",{alt[i]:.3f}") for i in seg)
            out.append(f"<Placemark><name>{label}</name><TimeSpan><begin>{begin}</begin><end>{end}</end></TimeSpan>"
                       f"<styleUrl>#{kind}</styleUrl><LineString>{shape}<coordinates>{line}</coordinates></LineString></Placemark>")
    else:
        lon, lat, h = _final(solution)
        alt = _altitudes(geoid, lon, lat, h)
        mode, z = ("clampToGround", "") if alt is None else ("absolute", f",{float(alt):.3f}")
        out.append(f"<Placemark><name>{title}</name><description>ellipsoidal height {h:.4f} m</description>"
                   f"<Point><altitudeMode>{mode}</altitudeMode><coordinates>{lon:.9f},{lat:.9f}{z}</coordinates></Point></Placemark>")
    out += ["</Document>", "</kml>"]
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")


def write_gpx(solution, path, name: Optional[str] = None, geoid=None) -> None:
    """Write a solution as GPX 1.1: a track, or a waypoint for a fixed station;
    with elevations if a ``geoid`` is given (:func:`pygnsslab.geoid.load_geoid`)."""
    title = escape(_title(solution, name))
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<gpx version="1.1" creator="pygnsslab" xmlns="http://www.topografix.com/GPX/1/1">']
    if _moving(solution):
        k, lon, lat, h = _points(solution)
        alt = _altitudes(geoid, lon, lat, h)
        ele = [""] * k.size if alt is None else [f"<ele>{v:.3f}</ele>" for v in alt]
        out.append(f"<trk><name>{title}</name>")
        for seg in _segments(solution, k, np.full(k.size, "track")) if k.size else []:
            out.append("<trkseg>")
            out += [f'<trkpt lat="{lat[i]:.9f}" lon="{lon[i]:.9f}">{ele[i]}<time>{_utc(solution.epochs[k[i]])}</time></trkpt>' for i in seg]
            out.append("</trkseg>")
        out.append("</trk>")
    else:
        lon, lat, h = _final(solution)
        alt = _altitudes(geoid, lon, lat, h)
        z = "" if alt is None else f"<ele>{float(alt):.3f}</ele>"
        out.append(f'<wpt lat="{lat:.9f}" lon="{lon:.9f}">{z}<name>{title}</name><desc>ellipsoidal height {h:.4f} m</desc></wpt>')
    out.append("</gpx>")
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")


def write_geojson(solution, path, name: Optional[str] = None) -> None:
    """Write a solution as GeoJSON (RFC 7946) with ellipsoidal heights: one
    line per part of the track, or a point for a fixed station."""
    title = _title(solution, name)
    features = []
    if _moving(solution):
        k, lon, lat, h = _points(solution)
        status = _status(solution, k)
        for seg in _segments(solution, k, status) if k.size else []:
            points = [[round(float(lon[i]), 9), round(float(lat[i]), 9), round(float(h[i]), 4)] for i in seg]
            geometry = {"type": "LineString", "coordinates": points} if len(points) > 1 else {"type": "Point", "coordinates": points[0]}
            features.append({"type": "Feature", "geometry": geometry, "properties": {
                "name": title, "status": str(status[seg[-1]]), "times": [_utc(solution.epochs[k[i]]) for i in seg]}})
    else:
        lon, lat, h = _final(solution)
        sigma = None
        if solution.final_cov is not None:
            sigma = [round(float(v), 5) for v in np.sqrt(np.diag(solution.final_cov))]
        features.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [round(lon, 9), round(lat, 9), round(h, 4)]},
                         "properties": {"name": title, "sigma_xyz": sigma, "epochs": int(solution.valid.sum())}})
    Path(path).write_text(json.dumps({"type": "FeatureCollection", "features": features}, separators=(",", ":")) + "\n",
                          encoding="utf-8")
