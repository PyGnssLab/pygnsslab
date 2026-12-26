"""Second-order effect of the ionosphere: magnetic field, size and sign of the
effect, correction in both PPP engines."""

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.constants import C
from pygnsslab.coords import ecef_to_geodetic, enu_to_ecef, geodetic_to_ecef
from pygnsslab.models.geomagnetic import MagneticField
from pygnsslab.models.ionosphere import SecondOrderIonosphere
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

F1, F2 = 1575.42e6, 1227.60e6
GIM = "COD0OPSFIN_20241000000_GIM_sample.INX.gz"
OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
FILES = dict(
    sp3="COD0OPSFIN_20241000000_ORB_sample.SP3.gz", clk="COD0OPSFIN_20241000000_CLK_sample.CLK.gz", antex="igs20_sample.atx.gz",
    bias="COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz", erp="COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    attitude="COD0OPSFIN_20241000000_ATT_sample.OBX.gz", satellite_antex="igs20_2309_satellites_sample.atx.gz",
)


def _axes(lat, lon):
    """North, east and down (geocentric) unit vectors."""
    north = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
    east = np.array([-np.sin(lon), np.cos(lon), 0.0])
    return north, east, -np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


@pytest.mark.parametrize("date, lat, lon, height, field", [
    # north, east, down [nT] of the program ppigrf 2.2.0 with IGRF-14
    ("2024-07-01", 0.0, 0.0, 450e3, (22131.8, -1736.6, -11293.5)),
    ("2024-07-01", 47.0, 8.0, 450e3, (17874.4, 723.7, 34819.0)),
    ("2010-01-01", -54.0, -68.0, 400e3, (16479.3, 3270.4, -21746.9)),
    ("2020-01-01", 89.9, 30.0, 450e3, (1123.9, 443.4, 46875.8)),
])
def test_magnetic_field(date, lat, lon, height, field):
    axes = _axes(np.radians(lat), np.radians(lon))
    b = MagneticField(date)(-(6371.2e3 + height) * axes[2]) * 1e9
    assert np.allclose([b @ a for a in axes], field, atol=0.5)


def test_magnetic_field_at_the_pole_and_for_many_points():
    f = MagneticField("2024-07-01")
    pole = f(np.array([0.0, 0.0, 6821.2e3]))
    assert np.isfinite(pole).all() and np.allclose(pole, f(np.array([1.0, 1.0, 6821.2e3])), atol=1e-11)
    points = np.random.default_rng(0).normal(size=(5, 3)) * 1e7
    assert np.allclose(f(points), [f(p) for p in points])


def test_effect_follows_from_the_refractive_index(data):
    """Appleton-Hartree index of the right-hand circular wave along the ray."""
    maps = io.read_ionex(data / GIM)
    lat, lon = np.radians(5.0), np.radians(10.0)
    receiver = np.array(geodetic_to_ecef(lat, lon, 0.0))
    direction = np.array([enu_to_ecef(np.array(v), lat, lon) for v in ((0.0, 0.8, 0.6), (0.0, -0.8, 0.6), (0.0, 0.0, 1.0))])
    second = SecondOrderIonosphere(maps, maps.epochs[:1])
    s = second(maps.epochs[1], receiver, direction)
    for u, value in zip(direction, s):
        # point on the layer, electron content and field there
        a = np.linalg.norm(receiver)
        layer = maps.base_radius + maps.height
        d = np.max(np.roots([1.0, 2 * u @ receiver, a ** 2 - layer ** 2]).real)
        point = receiver + d * u
        vtec = float(maps.vtec(maps.epochs[1], np.arcsin(point[2] / layer), np.arctan2(point[1], point[0])))
        stec = vtec * 1e16 / (u @ point / layer)
        along = second.field(point) @ -u                       # field along the propagation
        for f in (F1, F2):
            density = 1e12
            x = density * 80.616 / f ** 2
            y = 2.7992e10 * along / f
            index = np.sqrt(1.0 - x / (1.0 - y))               # right-hand circular, quasi-longitudinal
            first = -40.308 * density / f ** 2
            effect = (index - 1.0 - first + x ** 2 / 8) * stec / density
            assert value / f ** 3 == pytest.approx(-effect, rel=0.01)
    # satellites without an orbit
    some = second(maps.epochs[1], receiver, np.vstack([[np.nan] * 3, direction]))
    assert some[0] == 0.0 and np.array_equal(some[1:], s)
    assert np.array_equal(second(maps.epochs[1], receiver, np.full((2, 3), np.nan)), [0.0, 0.0])
    # close to the equator the field points to the north: waves from the south
    # travel along it, those from the north against it
    assert s[0] < 0 < s[1] and 0.5e-3 < abs(s[1]) / F1 ** 3 < 0.05


def test_maps_must_cover_the_session(data):
    maps = io.read_ionex(data / GIM)
    with pytest.raises(ValueError, match="cover"):
        SecondOrderIonosphere(maps, np.array(["2024-04-10T12:00:00"], dtype="datetime64[ns]"))


@pytest.fixture(scope="module")
def session(data):
    products = pipeline.load_products(**{k: data / v for k, v in FILES.items()})
    maps = io.read_ionex(data / GIM)
    maps.tec = 10.0 * maps.tec                             # some centimetres instead of millimetres
    return products, io.read_rinex_obs(data / OBS), maps


def _run(engine, session, obs, mode="static", **kwargs):
    p = session[0]
    if engine is ppp:
        cfg = PPPConfig(systems="G", mode=mode, ambiguity_resolution=True)
        return ppp(obs, p.ephemeris, p.antex, p.bias, p.erp, config=cfg, attitude=p.attitude, **kwargs)
    cfg = UCPPPConfig(systems="G", mode=mode, frequencies=2)
    return ppp_uc(obs, p.ephemeris, p.antex, p.bias, p.erp, config=cfg, attitude=p.attitude, **kwargs)


def _add_effect(obs, sol, maps, xyz):
    """Observations with the effect at the directions of a solution added."""
    second = SecondOrderIonosphere(maps, obs.epochs)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(xyz))
    column = {str(v): j for j, v in enumerate(sol.residuals["satellites"])}
    out = obs.select()
    g = out.systems["G"]
    g.values = g.values.copy()
    names = np.asarray(g.sats)[g.sat_idx]
    for r, (i, name) in enumerate(zip(g.epoch_idx, names)):
        j = column.get(str(name))
        if j is None or not np.isfinite(sol.residuals["azimuth"][i, j]):
            continue
        az, el = sol.residuals["azimuth"][i, j], sol.residuals["elevation"][i, j]
        u = enu_to_ecef(np.array([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)]), lat, lon)
        s = float(second(obs.epochs[i], xyz, u)[0])
        for c, code in enumerate(g.codes):
            f = {"1": F1, "2": F2}.get(code[1])
            if f and code[0] == "C":
                g.values[r, c] += 2.0 * s / f ** 3
            elif f and code[0] == "L":
                g.values[r, c] -= s / f ** 3 * f / C
    return out


@pytest.mark.parametrize("engine", [ppp, ppp_uc])
def test_the_correction_removes_the_effect(session, engine, zimm_ref):
    _, obs, maps = session
    base = _run(engine, session, obs)
    disturbed = _add_effect(obs, base, maps, zimm_ref)
    plain = _run(engine, session, disturbed)
    corrected = _run(engine, session, disturbed, second_order=maps)
    assert corrected.info["second_order_ionosphere"] and not plain.info["second_order_ionosphere"]
    moved = np.linalg.norm(plain.final_xyz - base.final_xyz)
    assert moved > 0.003 and np.linalg.norm(corrected.final_xyz - base.final_xyz) < 0.03 * moved
    assert np.array_equal(corrected.extra["fixed"], base.extra["fixed"])


def test_cli_second_order(data, capsys, tmp_path):
    common = ["--sp3", FILES["sp3"], "--clk", FILES["clk"], "--antex", FILES["antex"], "--bias", FILES["bias"], "--erp", FILES["erp"],
              "--attitude", FILES["attitude"], "--sat-antex", FILES["satellite_antex"], "--second-order", GIM]
    common = [v if v.startswith("--") else str(data / v) for v in common]
    for command in (["ppp", str(data / OBS), "--ar"], ["ppp-uc", str(data / OBS), "--systems", "G", "--frequencies", "2"]):
        assert cli.main(command + common + ["--troposphere", "niell"]) == 0
        assert "second-order ionosphere: corrected" in capsys.readouterr().out


def test_pipeline_downloads_the_maps(data, monkeypatch, tmp_path):
    asked = []

    class Fake:
        def ionex(self, date):
            asked.append(date)
            return data / GIM

    maps = pipeline._tec_map(True, "2024-04-09", Fake())
    assert asked == ["2024-04-09"] and maps.epochs.size == 3
    assert pipeline._tec_map(maps) is maps and pipeline._tec_map(False) is None and pipeline._tec_map(None) is None
