"""Map coordinates and heights above the geoid."""

import struct

import numpy as np
import pytest

from pygnsslab.cli import main
from pygnsslab.coords import geodetic_to_ecef
from pygnsslab.geoid import Geoid, load_geoid, read_geoid
from pygnsslab.io.common import FormatError
from pygnsslab.positioning.solution import PositionSolution
from pygnsslab.projection import TransverseMercator, _series, get_projection, map_positions, tm, utm, utm_zone

GEOID = "egm2008_alps_sample.gtx"


def test_transverse_mercator_against_exact_values():
    """Points of TMcoords.dat of GeographicLib (computed with elliptic functions):
    latitude, longitude, easting, northing, convergence, scale."""
    exact = np.array([
        [40.552052236608, 3.10605643618, 263004.77098897164, 4493669.76245087, 2.020523080004669, 1.000451525375582],
        [84.986930137199, 2.067177857261, 20163.075221433013, 9438635.988849904, 2.059277291707588, 0.99960496589466],
        [19.376879758731, 0.344604702538, 36187.34241472381, 2142565.3248023055, 0.114334366652574, 0.99961618629428],
        [45.160355715851, 37.465284907696, 2928716.986008997, 5731835.058316729, 28.53855043811154, 1.106779920981772],
    ])
    p = TransverseMercator(0.0, 0.9996, 0.0, 0.0)
    e, n = p.forward(exact[:, 0], exact[:, 1])
    assert np.allclose(e, exact[:, 2], atol=1e-6, rtol=0) and np.allclose(n, exact[:, 3], atol=1e-6, rtol=0)
    lat, lon = p.inverse(exact[:, 2], exact[:, 3])
    assert np.allclose(lat, exact[:, 0], atol=1e-11, rtol=0) and np.allclose(lon, exact[:, 1], atol=1e-11, rtol=0)
    gamma, k = p.factors(exact[:, 0], exact[:, 1])
    assert np.allclose(gamma, exact[:, 4], atol=1e-10, rtol=0) and np.allclose(k, exact[:, 5], atol=1e-12, rtol=0)
    assert np.isnan(p.forward(10.0, 89.0)[0]) and np.isnan(p.inverse(9e6, 0.0)[0])      # too far away


def test_series_coefficients():
    """The coefficients found numerically agree with Krüger's series in the third flattening."""
    f = 1 / 298.257223563
    n = f / (2 - f)
    radius, alpha, beta = _series(f)
    assert radius == pytest.approx((1 + n ** 2 / 4 + n ** 4 / 64) / (1 + n), abs=1e-15)
    assert alpha[0] == pytest.approx(n / 2 - 2 / 3 * n ** 2 + 5 / 16 * n ** 3 + 41 / 180 * n ** 4, abs=1e-13)
    assert beta[0] == pytest.approx(n / 2 - 2 / 3 * n ** 2 + 37 / 96 * n ** 3 - n ** 4 / 360, abs=1e-13)


def test_zones_and_names():
    # computed with PROJ
    e, n = get_projection("utm", -22.9, -43.2).forward(-22.9, -43.2)
    assert get_projection("utm", -22.9, -43.2).name == "UTM zone 23S"
    assert (e, n) == (pytest.approx(684623.6732645986, abs=1e-6), pytest.approx(7466421.400670482, abs=1e-6))
    e, n = tm(30).forward(41.0, 29.0)
    assert (e, n) == (pytest.approx(415864.2112, abs=2e-4), pytest.approx(4541055.0113, abs=2e-4))
    assert [utm_zone(*p) for p in ((41, 29), (60.4, 5.3), (55, 5.3), (78.2, 15.6), (78, 21.5), (74, 34), (0, 180), (0, -180))] == [
        35, 32, 31, 33, 35, 37, 1, 1]
    assert get_projection("tm", 39.9, 32.8).name == "TM33" and get_projection("TM30").central_meridian == 30.0
    assert get_projection("utm35n") == utm(35) and get_projection("utm35", -10.0, 27.0) == utm(35, True)
    assert get_projection("tm:9,0.9999,600000,-5000000") == TransverseMercator(9.0, 0.9999, 600000.0, -5000000.0, "TM 9,0.9999,600000,-5000000")
    for name, where in (("utm", ()), ("utm35", ()), ("utm61n", ()), ("lambert", ()), ("tm:9,1", ()), ("tm3", (41.0, 29.0))):
        with pytest.raises(ValueError):
            get_projection(name, *where)


def test_convergence_is_the_direction_of_the_grid():
    p, lat, lon = utm(35), 41.0, 29.0
    gamma, k = p.factors(lat, lon)
    e, n = p.forward(np.array([lat, lat + 1e-5]), np.array([lon, lon]))
    # a step to the north is turned to the left of the grid by the convergence
    assert np.degrees(np.arctan2(e[1] - e[0], n[1] - n[0])) == pytest.approx(-gamma, abs=1e-4)
    m = 6378137.0 * (1 - 0.00669437999014) / (1 - 0.00669437999014 * np.sin(np.radians(lat)) ** 2) ** 1.5
    assert np.hypot(e[1] - e[0], n[1] - n[0]) / (m * np.radians(1e-5)) == pytest.approx(k, abs=1e-6)


def test_geoid_against_exact_values(data):
    """Part of EGM2008 against heights computed from the spherical harmonics (GeoidHeights.dat of GeographicLib)."""
    g = read_geoid(data / GEOID)
    exact = np.array([[47.2612, 8.32186, 48.0227], [46.595784, 6.780169, 50.314172], [46.542071, 7.77931, 52.217863],
                      [47.840876, 8.15362, 50.07417], [46.131718, 7.633098, 53.984514]])
    assert np.allclose(g.height(exact[:, 0], exact[:, 1]), exact[:, 2], atol=0.03)
    assert np.allclose(g.height(exact[:, 0], exact[:, 1], "linear"), exact[:, 2], atol=0.12)
    assert np.isnan(g.height(45.9, 7.0)) and np.isnan(g.height(47.0, 9.1)) and isinstance(g.height(47.0, 8.0), float)
    assert g.height(47.0, 8.0) == pytest.approx(g.values[12, 24], abs=1e-6)                # at a node
    assert g.orthometric(47.0, 8.0, 600.0) == pytest.approx(600.0 - g.values[12, 24], abs=1e-6)


def test_interpolation_across_poles_and_the_date_line():
    """A smooth function on the sphere, sampled every degree."""
    lat, lon = np.radians(np.arange(-90, 91)), np.radians(np.arange(0, 360))
    f = lambda la, lo: 30 * np.cos(la) * np.cos(lo - 0.3) + 20 * np.sin(la) + 10 * np.cos(la) ** 2 * np.sin(2 * lo)      # noqa: E731
    g = Geoid("test", -90.0, 0.0, 1.0, 1.0, f(lat[:, None], lon[None, :]))
    rng = np.random.default_rng(1)
    la = np.concatenate([rng.uniform(-90, 90, 500), rng.uniform(89, 90, 100), rng.uniform(-90, -89, 100), [90.0, -90.0]])
    lo = np.concatenate([rng.uniform(-360, 720, 500), rng.uniform(-180, 180, 200), [12.0, 200.0]])
    assert np.abs(g.height(la, lo) - f(np.radians(la), np.radians(lo))).max() < 2e-4
    assert g.height(10.0, 359.5) == pytest.approx(g.height(10.0, -0.5), abs=1e-9)


ISG = """comment
begin_of_head ================================================
model name     : TEST
{units}lat min        = {0}
lat max        = {1}
lon min        = {2}
lon max        = {3}
delta lat      = {4}
delta lon      = {4}
nrows          = 3
ncols          = 4
nodata         = -9999.0000
ISG format     = {5}
end_of_head ==================================================
 30.0 31.0 32.0 33.0
 29.0 30.0 31.0 -9999.0000
 28.0 29.0 30.0 31.0
"""


@pytest.mark.parametrize("head", [
    ("40.0", "40.5", "29.0", "29.75", "0.25", "2.0"),                                      # limits of the nodes
    ("39.875", "40.625", "28.875", "29.875", "0.25", "1.0"),                               # of the cells
    ("40°00'00\"", "40°30'00\"", "29°00'00\"", "29°45'00\"", "0°15'00\"", "2.0"),
])
def test_isg_files(tmp_path, head):
    """The two versions of the format mean different limits; checked with GDAL."""
    path = tmp_path / "test.isg"
    path.write_text(ISG.format(*head, units="data units     : meters\ndata ordering  : N-to-S, W-to-E\n"), encoding="utf-8")
    g = read_geoid(path)
    assert (g.name, g.lat, g.lon, g.dlat) == ("TEST", pytest.approx(40.0), pytest.approx(29.0), pytest.approx(0.25))
    assert g.height(40.5, 29.0) == pytest.approx(30.0) and g.height(40.0, 29.75) == pytest.approx(31.0)
    assert g.height(40.1, 29.1) == pytest.approx(28.0 + 4 * 0.1 + 4 * 0.1, abs=1e-5)
    assert np.isnan(g.height(40.2, 29.7)) and g.height(40.25, 29.5) == pytest.approx(31.0)      # next to the gap
    path.write_text(ISG.format(*head, units="data units     : feet\n"), encoding="utf-8")
    with pytest.raises(FormatError):
        read_geoid(path)


def test_pgm_files_and_wrong_files(tmp_path):
    values = (100 * np.arange(5 * 8)).reshape(5, 8).astype(">u2")
    text = b"P5\n# Geoid file\n# Offset -108\n# Scale 0.003\n8 5\n65535\n"
    (tmp_path / "g.pgm").write_bytes(text + values.tobytes())
    g = read_geoid(tmp_path / "g.pgm")
    assert g.periodic and g.height(90.0, 0.0) == pytest.approx(-108.0, abs=1e-4)
    assert g.height(0.0, 45.0) == pytest.approx(-108.0 + 0.003 * 1700, abs=1e-4)
    (tmp_path / "x.pgm").write_bytes(b"P5\n8 5\n255\n" + bytes(40))
    (tmp_path / "x.gtx").write_bytes(struct.pack(">4d2i", 40.0, 29.0, 0.25, 0.25, 100, 100))
    (tmp_path / "x.txt").write_text("nothing")
    for name in ("x.pgm", "x.gtx", "x.txt"):
        with pytest.raises(FormatError):
            read_geoid(tmp_path / name)
    with pytest.raises(FileNotFoundError):
        load_geoid(tmp_path / "missing.gtx")
    with pytest.raises(ValueError):
        load_geoid("egm1000")


def _track(moving=True):
    sol = PositionSolution(np.datetime64("2026-01-01T00:00:00", "ns") + np.arange(4) * np.timedelta64(30, "s"), "ppp")
    lat, lon = np.radians(47.0 + 1e-4 * np.arange(4)), np.radians(np.full(4, 8.0))
    sol.xyz[:] = geodetic_to_ecef(lat, lon, np.array([600.0, 601.0, 602.0, 603.0]))
    sol.xyz[2] = np.nan
    if not moving:
        sol.final_xyz = sol.xyz[0].copy()
    return sol


def test_solutions(data, tmp_path):
    g = load_geoid(data / GEOID)
    sol = _track()
    m = sol.map_positions("utm", g)
    e, n = utm(32).forward(47.0, 8.0)
    assert m.projection.name == "UTM zone 32N" and m.easting[0] == pytest.approx(e, abs=1e-6) and m.northing[0] == pytest.approx(n, abs=1e-6)
    assert np.isnan(m.easting[2]) and m.orthometric_height[0] == pytest.approx(600.0 - g.height(47.0, 8.0), abs=1e-6)
    sol.write(tmp_path / "t.csv", projection="utm32n", geoid=g)
    lines = (tmp_path / "t.csv").read_text().splitlines()
    head, first = lines[0].split(","), lines[1].split(",")
    assert float(first[head.index("easting")]) == pytest.approx(e, abs=1e-4)
    assert float(first[head.index("orthometric_height")]) == pytest.approx(600.0 - g.height(47.0, 8.0), abs=1e-4)
    # without the options the file is as before
    sol.write(tmp_path / "u.csv")
    assert "easting" not in (tmp_path / "u.csv").read_text() and "orthometric" not in (tmp_path / "u.csv").read_text()
    height = f"{600.0 - g.height(47.0, 8.0):.3f}"
    for moving in (True, False):
        s = _track(moving)
        s.write(tmp_path / "t.kml", geoid=g)
        s.write(tmp_path / "t.gpx", geoid=g)
        kml, gpx = (tmp_path / "t.kml").read_text(), (tmp_path / "t.gpx").read_text()
        assert "absolute" in kml and f",{height}" in kml and f"<ele>{height}</ele>" in gpx
        s.write(tmp_path / "t.kml")
        assert "clampToGround" in (tmp_path / "t.kml").read_text()
    text = _track(False).summary(None, "tm", g)
    assert "TM9   E" in text and "height above the geoid" in text
    with pytest.raises(ValueError):
        map_positions(sol.xyz, "tm30")


def test_commands(data, tmp_path, capsys):
    geoid = str(data / GEOID)
    assert main(["coords", "47", "8", "600", "--geodetic", "--map", "utm", "--geoid", geoid]) == 0
    out = capsys.readouterr().out
    e, n = utm(32).forward(47.0, 8.0)
    assert f"E {e:.4f}  N {n:.4f}" in out and f"H {600.0 - load_geoid(geoid).height(47.0, 8.0):.3f} m" in out
    # and back, with a height above the geoid
    assert main(["coords", f"{e:.5f}", f"{n:.5f}", "551", "--from-map", "utm32n", "--orthometric", "--geoid", geoid]) == 0
    out = capsys.readouterr().out
    assert "lat 47.0000000" in out and "lon 8.0000000" in out and "H 551.000 m" in out
    for wrong in (["1", "2", "3"], ["47", "8", "600", "--geodetic", "--orthometric"], ["47", "8", "1", "--geodetic", "--map", "tm30"]):
        assert main(["coords", *wrong]) != 0


def test_network_in_map_coordinates(data, tmp_path, capsys):
    from pygnsslab.positioning.adjustment import Baseline, adjust_network, write_baselines

    a = geodetic_to_ecef(np.radians(47.0), np.radians(8.0), 600.0)
    b = geodetic_to_ecef(np.radians(47.05), np.radians(8.02), 700.0)
    lines = [Baseline("A", "B", b - a, np.eye(3) * 1e-6), Baseline("B", "A", a - b, np.eye(3) * 1e-6)]
    net = adjust_network(lines, {"A": a})
    e, n = utm(32).forward(47.05, 8.02)
    rows = [r.split(",") for r in net.write_csv(tmp_path / "n.csv", "utm", data / GEOID).read_text().splitlines()]
    assert rows[0][-3:] == ["easting", "northing", "orthometric_height"]
    i = [r[0] for r in rows].index("B")
    assert float(rows[i][-3]) == pytest.approx(e, abs=1e-3) and float(rows[i][-2]) == pytest.approx(n, abs=1e-3)
    write_baselines(lines, tmp_path / "b.csv")
    assert main(["adjust", str(tmp_path / "b.csv"), "--fix", "A", *(f"{v:.4f}" for v in a), "--map", "utm", "--geoid", str(data / GEOID)]) == 0
    assert "UTM zone 32N, egm2008_alps_sample [m]" in capsys.readouterr().out


def test_transform_command_with_map(data, capsys):
    """Frame, epoch, zone and height in one step (TUREF: ITRF96 at 2005.0)."""
    x = ["4208830.0", "2334850.0", "4171267.0"]
    assert main(["transform", *x, "--from", "IGS20", "--to", "ITRF96", "--epoch", "2026.5", "--to-epoch", "2005.0",
                 "--velocity", "-0.0236", "-0.0054", "0.0126", "--map", "tm"]) == 0
    out = capsys.readouterr().out
    assert "ITRF96 at 2005.0000" in out and "TM30   E " in out
