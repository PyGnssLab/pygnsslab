"""KML, GPX and GeoJSON files."""

import json
import xml.etree.ElementTree as ET

import numpy as np
import pytest

from pygnsslab.coords import ecef_to_geodetic, geodetic_to_ecef
from pygnsslab.positioning.solution import PositionSolution

KML = "{http://www.opengis.net/kml/2.2}"
GPX = "{http://www.topografix.com/GPX/1/1}"


def _track(n=20, fixed=True):
    t = np.datetime64("2024-04-09T10:00:00", "ns") + np.arange(n) * np.timedelta64(1, "s")
    t[15:] += np.timedelta64(60, "s")                                 # a gap
    sol = PositionSolution(t, "relative-kinematic")
    lat, lon = np.radians(52.0 + 1e-5 * np.arange(n)), np.radians(21.0 + 2e-5 * np.arange(n))
    sol.xyz = np.array([geodetic_to_ecef(a, b, 100.0 + i) for i, (a, b) in enumerate(zip(lat, lon))], dtype=float)
    sol.xyz[3] = np.nan                                               # an epoch without a solution
    sol.info["station"] = "A&B"
    if fixed:
        sol.extra["fixed"] = np.arange(n) >= 8
    return sol


def _coordinates(text):
    return [tuple(float(v) for v in p.split(",")) for p in text.split()]


def test_kml_track(tmp_path):
    _track().write(tmp_path / "a.kml")
    root = ET.parse(tmp_path / "a.kml").getroot()
    doc = root.find(KML + "Document")
    marks = doc.findall(KML + "Placemark")
    assert root.tag == KML + "kml" and doc.find(KML + "name").text == "A&B"
    assert [m.find(KML + "name").text for m in marks] == ["float", "ambiguities resolved", "ambiguities resolved"]
    lines = [_coordinates(m.find(f"{KML}LineString/{KML}coordinates").text) for m in marks]
    # epochs 0-7 without 3; from the last of them to 14; after the gap 15-19
    assert [len(v) for v in lines] == [7, 8, 5] and lines[0][-1] == lines[1][0] and lines[1][-1] != lines[2][0]
    assert lines[0][0] == pytest.approx((21.0, 52.0), abs=1e-8)       # longitude first
    assert all(m.find(f"{KML}LineString/{KML}altitudeMode").text == "clampToGround" for m in marks)
    # GPS time is 18 s ahead of UTC
    assert marks[0].find(f"{KML}TimeSpan/{KML}begin").text == "2024-04-09T09:59:42.000Z"
    styles = {s.get("id") for s in doc.findall(KML + "Style")}
    assert {m.find(KML + "styleUrl").text[1:] for m in marks} <= styles


def test_gpx_track(tmp_path):
    _track().write(tmp_path / "a.gpx")
    root = ET.parse(tmp_path / "a.gpx").getroot()
    segments = root.findall(f"{GPX}trk/{GPX}trkseg")
    assert root.get("version") == "1.1" and [len(s) for s in segments] == [14, 5]
    first = segments[0][0]
    assert float(first.get("lat")) == pytest.approx(52.0, abs=1e-8) and float(first.get("lon")) == pytest.approx(21.0, abs=1e-8)
    assert first.find(GPX + "time").text == "2024-04-09T09:59:42.000Z"
    assert first.find(GPX + "ele") is None                            # only the ellipsoidal height is known


def test_geojson_track(tmp_path):
    _track(fixed=False).write(tmp_path / "a.geojson")
    data = json.loads((tmp_path / "a.geojson").read_text())
    assert data["type"] == "FeatureCollection" and len(data["features"]) == 2
    f = data["features"][0]
    assert f["properties"]["status"] == "track" and len(f["properties"]["times"]) == len(f["geometry"]["coordinates"]) == 14
    assert f["geometry"]["coordinates"][0] == pytest.approx([21.0, 52.0, 100.0], abs=1e-4)


def test_fixed_station_is_a_point(tmp_path):
    sol = _track()
    sol.final_xyz, sol.final_cov = sol.xyz[0].copy(), np.eye(3) * 1e-6
    for ending in ("kml", "gpx", "geojson"):
        sol.write(tmp_path / f"a.{ending}")
    point = ET.parse(tmp_path / "a.kml").getroot().find(f"{KML}Document/{KML}Placemark")
    assert _coordinates(point.find(f"{KML}Point/{KML}coordinates").text)[0] == pytest.approx((21.0, 52.0), abs=1e-8)
    assert "100.0000 m" in point.find(KML + "description").text
    assert len(ET.parse(tmp_path / "a.gpx").getroot().findall(GPX + "wpt")) == 1
    f = json.loads((tmp_path / "a.geojson").read_text())["features"]
    assert len(f) == 1 and f[0]["geometry"]["type"] == "Point" and f[0]["properties"]["sigma_xyz"] == [0.001] * 3
    lat, lon, h = (float(v) for v in ecef_to_geodetic(sol.final_xyz))
    assert f[0]["geometry"]["coordinates"] == pytest.approx([np.degrees(lon), np.degrees(lat), h], abs=1e-4)


def test_nothing_solved_and_other_endings(tmp_path):
    sol = _track()
    sol.xyz[:] = np.nan
    for ending in ("kml", "gpx", "geojson"):
        sol.write(tmp_path / f"a.{ending}")
    assert json.loads((tmp_path / "a.geojson").read_text())["features"] == []
    ET.parse(tmp_path / "a.kml"), ET.parse(tmp_path / "a.gpx")
    _track().write(tmp_path / "a.txt")
    assert (tmp_path / "a.txt").read_text().startswith("epoch,x,y,z")
