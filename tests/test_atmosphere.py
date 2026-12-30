"""Water vapour, rate of TEC index and total electron content."""

from types import SimpleNamespace

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.atmosphere import conversion_factor, mean_temperature, roti, total_electron_content, water_vapour
from pygnsslab.atmosphere.ionosphere import _K_TECU, slant_factor
from pygnsslab.coords import ecef_to_geodetic, geodetic_to_ecef
from pygnsslab.io.rinex_met import MetData, MetHeader
from pygnsslab.models.ionosphere import pierce_point
from pygnsslab.models.troposphere import saastamoinen_zhd
from pygnsslab.models.vmf3 import VMF3Grid
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.positioning.solution import PositionSolution

T0 = np.datetime64("2024-04-09T00:00:00", "ns")


@pytest.fixture(scope="module")
def products(data):
    names = ("COD0OPSFIN_20241000000_ORB_sample.SP3.gz", "COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
             "igs20_sample.atx.gz", "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
             "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz", "COD0OPSFIN_20241000000_ATT_sample.OBX.gz",
             "igs20_2309_satellites_sample.atx.gz")
    f = [data / n for n in names]
    return pipeline.load_products([f[0]], *f[1:])


@pytest.fixture(scope="module")
def zimm(data):
    return io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")


@pytest.fixture(scope="module")
def broadcast(data):
    return BroadcastEphemeris(io.read_rinex_nav(data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz"))


# ---------------------------------------------------------------------------
# water vapour
# ---------------------------------------------------------------------------

def _solution(xyz, ztd, n=61):
    sol = PositionSolution(T0 + np.arange(n) * np.timedelta64(60, "s"), "ppp-static")
    sol.xyz[:] = xyz
    sol.extra["ztd"] = np.full(n, ztd) if np.ndim(ztd) == 0 else ztd
    sol.info["station"] = "TEST"
    return sol


def _met(hours, height=0.0, **series):
    head = MetHeader(marker_name="TEST", types=list(series), sensor_positions={"PR": (0.0, 0.0, 0.0, height)})
    return MetData(head, T0 + np.asarray(hours) * np.timedelta64(3600, "s"), np.column_stack(list(series.values())).astype(float))


def test_conversion_factor():
    # Bevis et al. 1994: about 0.15, growing with the mean temperature
    q = conversion_factor([255.0, 270.0, 285.0])
    assert np.all(np.diff(q) > 0) and q[1] == pytest.approx(0.154, abs=0.001)
    assert mean_temperature(288.15) == pytest.approx(277.7, abs=0.1)


def test_water_vapour_from_measured_pressure():
    lat, lon, h = np.radians(50.0), np.radians(10.0), 300.0
    xyz = np.array(geodetic_to_ecef(lat, lon, h))
    zhd = float(saastamoinen_zhd(980.0, lat, h))
    sol = _solution(xyz, zhd + 0.130)
    # the barometer is 20 m below the antenna: about 2.3 hPa more
    met = _met([0, 1], height=h - 20.0, PR=[980.0 / (1 - 2.26e-5 * 20.0) ** 5.225] * 2, TD=[15.0, 15.0])
    wv = water_vapour(sol, met=met)
    assert np.allclose(wv.pressure, 980.0, atol=0.01) and np.allclose(wv.zwd, 0.130, atol=1e-5)
    assert np.allclose(wv.pwv, 130.0 * conversion_factor(277.7), atol=0.02)
    assert wv.info["pressure"].startswith("measured") and np.all((wv.sigma > 0.8) & (wv.sigma < 1.3))
    # a given mean temperature replaces the one from the surface temperature
    assert np.allclose(water_vapour(sol, met=met, temperature=260.0).pwv, 130.0 * conversion_factor(260.0), atol=0.02)
    # no value where the pressure is unknown for more than an hour
    late = water_vapour(_solution(xyz, zhd + 0.130, n=300), met=met)
    assert np.isfinite(late.pwv[:120]).all() and np.isnan(late.pwv[125:]).all()


def test_water_vapour_average_and_output(tmp_path):
    xyz = np.array(geodetic_to_ecef(np.radians(50.0), np.radians(10.0), 0.0))
    sol = _solution(xyz, np.linspace(2.40, 2.46, 61))
    wv = water_vapour(sol, temperature=275.0)
    hourly = wv.average(30.0)
    assert hourly.epochs.size == 3 and str(hourly.epochs[0])[:16] == "2024-04-09T00:15"
    assert hourly.pwv[0] == pytest.approx(wv.pwv[:30].mean()) and "mean" in wv.summary()
    wv.write_csv(tmp_path / "pwv.csv")
    lines = (tmp_path / "pwv.csv").read_text().splitlines()
    assert len(lines) == 62 and lines[0].startswith("epoch,pwv_mm")
    sol.extra["ztd"] = np.full(61, np.nan)
    with pytest.raises(ValueError, match="zenith delay"):
        water_vapour(sol)


def test_water_vapour_of_a_ppp_solution(products, zimm, data):
    P = products
    grid = VMF3Grid.read([data / "V3GR_20240409.H00_sample.gz", data / "V3GR_20240409.H06_sample.gz"],
                         data / "orography_ell_1x1_sample.txt.gz")
    sol = ppp(zimm, P.ephemeris, P.antex, P.bias, P.erp, config=PPPConfig(mode="static", smoothing=True), troposphere=grid)
    wv = water_vapour(sol, grid)
    # CODE estimate of the zenith delay at the same time
    tro = io.read_sinex_tro(data / "COD0OPSFIN_20241000000_TRO_sample.TRO.gz")
    assert abs(np.nanmean(wv.ztd) - np.mean([tro.ztd("ZIMM", t) for t in wv.epochs[::20]])) < 0.012
    _, _, h = ecef_to_geodetic(sol.position)
    assert 890.0 < wv.pressure.mean() < 925.0 and h > 900.0                 # Zimmerwald, 956 m
    assert np.all((wv.pwv > 5.0) & (wv.pwv < 30.0)) and "VMF3" in wv.info["pressure"]


# ---------------------------------------------------------------------------
# ROTI
# ---------------------------------------------------------------------------

def test_roti_shows_added_fluctuations(zimm, broadcast):
    quiet = roti(zimm, broadcast, systems="G")
    assert quiet.roti.shape == (quiet.epochs.size, quiet.satellites.size)
    v = quiet.roti[np.isfinite(quiet.roti)]
    assert v.size > 100 and np.median(v) < 0.1 and np.nanmin(quiet.elevation[np.isfinite(quiet.roti)]) >= np.radians(30.0)
    # a random walk of the electron content on both phases of one satellite
    j = int(np.argmax(np.isfinite(quiet.roti).sum(axis=0)))
    sat = str(quiet.satellites[j])
    rng = np.random.default_rng(3)
    obs = zimm.select()
    s = obs.systems["G"]
    s.values = s.values.copy()
    rows = np.where(s.sat_idx == list(s.sats).index(sat))[0]
    tec = np.cumsum(rng.normal(0.0, 0.5, rows.size))                       # 0.5 TECU per 30 s = 1 TECU/min
    for code, f in (("L1C", 1575.42e6), ("L2W", 1227.60e6)):
        s.values[rows, s.codes.index(code)] -= _K_TECU * tec / f ** 2 / (299792458.0 / f)
    active = roti(obs, broadcast, systems="G")
    got = active.roti[:, j][np.isfinite(active.roti[:, j])]
    assert np.median(got) == pytest.approx(1.0, abs=0.25)
    others = np.delete(np.arange(quiet.satellites.size), j)
    assert np.allclose(active.roti[:, others], quiet.roti[:, others], equal_nan=True)
    assert "ZIMM" in active.summary() and np.nanmax(active.station()) < np.nanmax(got)


def test_roti_ignores_cycle_slips(zimm, broadcast):
    obs = zimm.select()
    s = obs.systems["G"]
    s.values = s.values.copy()
    before = roti(zimm, broadcast, systems="G")
    j = int(np.argmax(np.isfinite(before.roti).sum(axis=0)))
    rows = np.where(s.sat_idx == list(s.sats).index(str(before.satellites[j])))[0]
    s.values[rows[rows.size // 2:], s.codes.index("L1C")] += 7.0
    after = roti(obs, broadcast, systems="G")
    assert np.nanmax(after.roti[:, j]) < np.nanmax(before.roti[:, j]) + 0.02
    with pytest.raises(ValueError, match="sampling interval"):
        roti(zimm.select(interval=120), broadcast)


# ---------------------------------------------------------------------------
# TEC
# ---------------------------------------------------------------------------

def _tec_solution(lat_deg, vtec, bias, n=240, seed=1):
    """Artificial slant delays of a day (6-minute epochs) for a vertical TEC field."""
    rng = np.random.default_rng(seed)
    epochs = T0 + np.arange(n) * np.timedelta64(360, "s")
    xyz = np.array(geodetic_to_ecef(np.radians(lat_deg), np.radians(10.0), 100.0))
    lat = float(np.arcsin(xyz[2] / np.linalg.norm(xyz)))
    sats = [f"G{i:02d}" for i in range(1, 25)] + [f"E{i:02d}" for i in range(1, 21)]
    freq = {"G": (1575.42e6, 1227.60e6), "E": (1575.42e6, 1176.45e6)}
    t = np.arange(n) * 0.1
    el, az, delay = (np.full((n, len(sats)), np.nan) for _ in range(3))
    for j, sat in enumerate(sats):
        rise, top, a0 = rng.uniform(-4, 22), rng.uniform(30, 88), rng.uniform(0, 2 * np.pi)
        x = (t - rise) / 6.0
        up = (x > 0) & (x < 1)
        el[up, j] = np.radians(top * np.sin(np.pi * x[up]))
        az[up, j] = a0 + np.pi * x[up]
        plat, plon = pierce_point(lat, np.radians(10.0), az[up, j], el[up, j], 450e3, 6371e3)
        s = vtec(t[up], np.degrees(plat), np.degrees(plon)) * slant_factor(el[up, j]) + bias[sat[0]]
        delay[up, j] = s * _K_TECU / freq[sat[0]][0] ** 2
    rec = dict(satellites=np.array(sats), elevation=el, azimuth=az, ionosphere=delay,
               ionosphere_sigma=np.where(np.isfinite(delay), 0.01, np.nan))
    return SimpleNamespace(residuals=rec, epochs=epochs, position=xyz, info={"carrier_frequencies": freq, "station": "TEST"})


def _field(t, lat, lon):
    """Daily maximum at 14 h solar time, decrease towards the pole."""
    solar = t + lon / 15.0
    return 8.0 + 22.0 * np.exp(-(((solar - 14.0) / 5.0) ** 2)) * (1.0 - 0.02 * (lat - 48.0))


def test_tec_local_calibration_recovers_the_biases():
    bias = {"G": -31.0, "E": 14.0}
    sol = _tec_solution(48.0, _field, bias)
    tec = total_electron_content(sol, "local")
    assert abs(tec.bias["G"] - bias["G"]) < 1.0 and abs(tec.bias["E"] - bias["E"]) < 1.0
    t = np.arange(240) * 0.1
    assert np.sqrt(np.mean((tec.vtec - _field(t, 47.8, 10.0)) ** 2)) < 1.0
    assert tec.info["bias_ns"]["G"] == pytest.approx(-tec.bias["G"] / 2.854, abs=0.02)
    ok = np.isfinite(tec.slant)
    assert np.all(tec.elevation[ok] >= np.radians(20.0)) and "local" in tec.summary()


def test_tec_calibration_with_a_map(tmp_path):
    lats, lons = np.arange(87.5, -87.6, -2.5), np.arange(-180.0, 180.1, 5.0)
    epochs = T0 + np.arange(25) * np.timedelta64(3600, "s")
    lo, la = np.meshgrid(lons, lats)
    maps = np.stack([_field(h, la, lo) for h in range(25)])
    gim = io.ionex.Ionex(epochs, lats, lons, maps)
    bias = {"G": 25.0, "E": -7.0}
    tec = total_electron_content(_tec_solution(48.0, _field, bias), gim)
    assert abs(tec.bias["G"] - 25.0) < 0.4 and abs(tec.bias["E"] + 7.0) < 0.4
    tec.write_csv(tmp_path / "tec.csv")
    lines = (tmp_path / "tec.csv").read_text().splitlines()
    assert len(lines) == np.isfinite(tec.slant).sum() + 1
    empty = _tec_solution(48.0, _field, bias)
    empty.residuals = {}
    with pytest.raises(ValueError, match="uncombined"):
        total_electron_content(empty, gim)


def test_tec_of_an_uncombined_solution(products, zimm, data):
    P = products
    obs = zimm.select(end=zimm.epochs[0] + np.timedelta64(7199, "s"))
    sol = ppp_uc(obs, P.ephemeris, P.antex, P.bias, P.erp, attitude=P.attitude,
                 config=UCPPPConfig(systems="G", mode="static", frequencies=2, iono_noise=0.05))
    assert {"ionosphere", "ionosphere_sigma", "azimuth"} <= set(sol.residuals)
    gim = io.read_ionex(data / "COD0OPSFIN_20241000000_GIM_sample.INX.gz")
    tec = total_electron_content(sol, gim)
    ok = np.isfinite(tec.vertical)
    k, j = np.where(ok)
    model = np.array([gim.vtec(tec.epochs[a], tec.latitude[a, b], tec.longitude[a, b]) for a, b in zip(k[::7], j[::7])])
    d = tec.vertical[k[::7], j[::7]] - model
    assert np.std(d) < 3.0 and abs(np.median(d)) < 1.0 and np.corrcoef(tec.vertical[k[::7], j[::7]], model)[0, 1] > 0.7


# ---------------------------------------------------------------------------
# input and command line
# ---------------------------------------------------------------------------

def test_ionex_receiver_biases(tmp_path):
    head = ["     1.0            IONOSPHERE MAPS     GNSS                IONEX VERSION / TYPE",
            "    87.5 -87.5  -2.5                                        LAT1 / LAT2 / DLAT  ",
            "  -180.0 180.0   5.0                                        LON1 / LON2 / DLON  ",
            "DIFFERENTIAL CODE BIASES                                    START OF AUX DATA   ",
            "   G01    -7.117     0.050                                  PRN / BIAS / RMS    ",
            "   E03    -2.364     0.041                                  PRN / BIAS / RMS    ",
            "   G  ZIM3 14001M008         -13.746     0.097              STATION / BIAS / RMS",
            "   E  ZIM3 14001M008          -5.875     0.100              STATION / BIAS / RMS",
            "DIFFERENTIAL CODE BIASES                                    END OF AUX DATA     ",
            "                                                            END OF HEADER       ",
            "     1                                                      START OF TEC MAP    ",
            "  2024     4     9     0     0     0                        EPOCH OF CURRENT MAP",
            "    87.5-180.0 180.0   5.0 450.0                            LAT/LON1/LON2/DLON/H",
            "   10" * 16, "     1                                                      END OF TEC MAP      "]
    path = tmp_path / "x.inx"
    path.write_text("\n".join(head) + "\n")
    inx = io.read_ionex(path)
    assert inx.satellite_bias == {"G01": -7.117, "E03": -2.364}
    assert inx.receiver_bias == {("G", "ZIM3"): -13.746, ("E", "ZIM3"): -5.875}


def test_cli_roti(data, tmp_path, capsys):
    pytest.importorskip("matplotlib")
    out, fig = tmp_path / "roti.csv", tmp_path / "roti.png"
    rc = cli.main(["roti", str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), "--systems", "G",
                   "--nav", str(data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz"), "--out", str(out), "--plot", str(fig)])
    text = capsys.readouterr().out
    assert rc == 0 and "ROTI ZIMM" in text and fig.stat().st_size > 5000
    assert out.read_text().startswith("epoch,satellite,roti")


@pytest.mark.parametrize("command", ["pwv", "tec"])
def test_cli_needs_a_day(command, capsys):
    assert cli.main([command, "ZIMM"]) != 0
    assert "--date" in capsys.readouterr().err


def test_figures(products, zimm, tmp_path):
    pytest.importorskip("matplotlib")
    from pygnsslab import plot

    xyz = np.array(geodetic_to_ecef(np.radians(50.0), np.radians(10.0), 0.0))
    plot.water_vapour(water_vapour(_solution(xyz, 2.42)), tmp_path / "a.png")
    plot.electron_content(total_electron_content(_tec_solution(48.0, _field, {"G": 5.0, "E": 3.0})), tmp_path / "b.png", theme="dark")
    assert (tmp_path / "a.png").stat().st_size > 5000 and (tmp_path / "b.png").stat().st_size > 5000
