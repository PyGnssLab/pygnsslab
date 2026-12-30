"""VMF3 / GRAD / GPT3 troposphere models.

Test data (``tests/data``, see the README there): regional extracts (40-55 N,
0-20 E) of the TU Wien V3GR 1x1 grids of 2024-04-09 00 and 06 UT, the
orography of the same grid points, site-wise V3GR values of ZIMM and WTZR
for 2024-04-09 and their ``gnss.ell`` coordinates.
"""

from pathlib import Path

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.models import troposphere as tropo
from pygnsslab.models.gpt import GPT2w, GPT3, _day_of_year
from pygnsslab.models.vmf3 import (
    VMF3Grid,
    VMF3Sites,
    day_of_year,
    gradient_delay,
    read_orography,
    read_station_ell,
    read_vmf3_grid,
    read_vmf3_sites,
    vmf3_bc,
    vmf3_mapping,
)

DATA = Path(__file__).parent / "data"
GRIDS = [DATA / "V3GR_20240409.H00_sample.gz", DATA / "V3GR_20240409.H06_sample.gz"]
OROGRAPHY = DATA / "orography_ell_1x1_sample.txt.gz"
SITES = DATA / "2024100.v3gr_g_sample.gz"
ELL = DATA / "gnss_ell_sample.gz"
T0 = np.datetime64("2024-04-09T00:00:00", "ns")


def _rad(*deg):
    return [np.radians(d) for d in deg]


# ---------------------------------------------------------------------------
# mapping functions
# ---------------------------------------------------------------------------


def test_vmf3_mapping_is_one_at_zenith_and_grows_to_the_horizon():
    lat, lon = _rad(47.0, 15.0)
    mh, mw = vmf3_mapping(np.radians([90.0, 30.0, 10.0, 5.0, 3.0]), 0.00121, 0.00055, T0, lat, lon)
    assert mh[0] == pytest.approx(1.0, abs=1e-12)
    assert mw[0] == pytest.approx(1.0, abs=1e-12)
    assert np.all(np.diff(mh) > 0) and np.all(np.diff(mw) > 0)
    # 1/sin(e) is a rough upper bound at low elevation
    assert 9.9 < mh[3] < 1.0 / np.sin(np.radians(5.0))
    assert 14.0 < mh[4] < 1.0 / np.sin(np.radians(3.0))


def test_vmf3_bc_coefficients_are_close_to_the_vmf1_values():
    # VMF1 uses bh = 0.0029, ch ~ 0.062..0.069, bw = 0.00146, cw = 0.04391
    for lat, lon in ((0.0, 0.0), (47.0, 15.0), (-33.0, 151.0), (70.0, -50.0)):
        bh, bw, ch, cw = vmf3_bc(*_rad(lat, lon), T0)
        assert 0.0020 < bh < 0.0035
        assert 0.0005 < bw < 0.0025
        assert 0.04 < ch < 0.08
        assert 0.02 < cw < 0.07


def test_height_correction_is_added_for_zero_height_coefficients():
    lat, lon = _rad(47.0, 15.0)
    el = np.radians(5.0)
    mh0, mw0 = vmf3_mapping(el, 0.00121, 0.00055, T0, lat, lon)
    mh1, mw1 = vmf3_mapping(el, 0.00121, 0.00055, T0, lat, lon, h_ell=1000.0)
    assert mw1 == pytest.approx(mw0)
    assert 0.005 < float(mh1 - mh0) < 0.05     # ~1 cm of slant delay per 1000 m at 5 deg


def test_day_of_year_matches_the_reference_codes():
    assert day_of_year(np.datetime64("2024-01-01T00:00")) == pytest.approx(1.0)
    assert day_of_year(np.datetime64("2024-12-31T18:00")) == pytest.approx(366.75)
    mjd = 60409.25
    assert _day_of_year(mjd) == pytest.approx(day_of_year(np.datetime64("2024-04-09T06:00")))


def test_gradient_delay_follows_chen_herring():
    el, az = np.radians([90.0, 10.0, 10.0]), np.radians([0.0, 0.0, 90.0])
    g = gradient_delay(el, az, 0.001, 0.0, 0.0, 0.0)          # 1 mm north hydrostatic gradient
    assert abs(g[0]) < 1e-15                                   # nothing at the zenith (cos(90 deg) ~ 0)
    expect = 0.001 / (np.sin(el[1]) * np.tan(el[1]) + 0.0031)
    assert g[1] == pytest.approx(expect)
    assert abs(g[2]) < 1e-12                                   # an east satellite does not see a north gradient
    gw = gradient_delay(el[1:2], az[1:2], 0.0, 0.0, 0.001, 0.0)
    assert gw[0] == pytest.approx(0.001 / (np.sin(el[1]) * np.tan(el[1]) + 0.0007))


# ---------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------


def test_read_grid_epoch_header_and_values():
    g = read_vmf3_grid(GRIDS[0])
    assert g.data_type == "V3GR" and g.has_gradients and g.has_delays
    assert g.epoch == T0
    assert g.resolution == pytest.approx(1.0)
    assert g.lat[0] > g.lat[-1] and g.lon[0] < g.lon[-1]
    assert g.values["ah"].shape == (15, 20)
    assert np.all((g.values["zhd"] > 1.5) & (g.values["zhd"] < 2.4))


def test_read_orography_point_list_and_lookup():
    o = read_orography(OROGRAPHY)
    assert o.height.shape == (15, 20)
    h = o.at(46.5, 7.5)                 # Swiss Alps
    assert 1000.0 < float(h) < 3000.0
    with pytest.raises(ValueError):
        o.at(30.5, 7.5)


def test_read_sites_and_coordinates():
    rec = read_vmf3_sites(SITES)
    assert set(rec) == {"ZIMM", "WTZR"}
    assert rec["ZIMM"].shape == (4, 12)
    assert np.all(np.diff(rec["ZIMM"][:, 0]) > 0)
    ell = read_station_ell(ELL)
    assert ell["ZIMM"][0] == pytest.approx(46.877, abs=1e-2)


# ---------------------------------------------------------------------------
# models
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def grid():
    return VMF3Grid.read(GRIDS, OROGRAPHY)


@pytest.fixture(scope="module")
def sites(grid):
    return VMF3Sites.read(SITES, ELL, fallback=grid)


def test_grid_reproduces_a_grid_point_at_its_height(grid):
    e = read_vmf3_grid(GRIDS[0])
    o = read_orography(OROGRAPHY)
    i, j = 5, 7
    lat, lon = e.lat[i], e.lon[j]
    d = grid.delay(T0, *_rad(lat, lon), float(o.at(lat, lon)), np.radians([90.0]))
    assert d.zhd == pytest.approx(e.values["zhd"][i, j], abs=1e-9)
    assert d.zwd == pytest.approx(e.values["zwd"][i, j], abs=1e-9)


def test_grid_interpolates_linearly_in_time(grid):
    lat, lon = _rad(47.3, 8.6)
    a = grid.delay(T0, lat, lon, 500.0, np.radians([7.0]))
    b = grid.delay(T0 + np.timedelta64(6, "h"), lat, lon, 500.0, np.radians([7.0]))
    m = grid.delay(T0 + np.timedelta64(3, "h"), lat, lon, 500.0, np.radians([7.0]))
    assert m.zhd == pytest.approx((a.zhd + b.zhd) / 2.0, abs=1e-9)
    assert m.zwd == pytest.approx((a.zwd + b.zwd) / 2.0, abs=1e-9)
    with pytest.raises(ValueError):
        grid.delay(T0 + np.timedelta64(7, "h"), lat, lon, 500.0, np.radians([7.0]))


def test_grid_height_reduction(grid):
    lat, lon = _rad(47.3, 8.6)
    low = grid.delay(T0, lat, lon, 400.0, np.radians([90.0]))
    high = grid.delay(T0, lat, lon, 1400.0, np.radians([90.0]))
    # ~ 0.27 m of hydrostatic delay per 1000 m, wet decreases with 2 km scale height
    assert 0.2 < low.zhd - high.zhd < 0.32
    assert high.zwd == pytest.approx(low.zwd * np.exp(-0.5), rel=1e-6)


def test_grid_and_site_values_agree_at_zimm(grid, sites):
    lat, lon, h = read_station_ell(ELL)["ZIMM"]
    el, az = np.radians([5.0, 30.0, 90.0]), np.radians([45.0, 200.0, 0.0])
    for hours in (0, 3, 6):
        t = T0 + np.timedelta64(hours, "h")
        a = grid.delay(t, *_rad(lat, lon), h, el, az)
        b = sites.delay(t, *_rad(lat, lon), h, el, az)
        assert a.zhd == pytest.approx(b.zhd, abs=0.006)
        assert a.zwd == pytest.approx(b.zwd, abs=0.03)
        assert a.mh[0] == pytest.approx(b.mh[0], abs=0.01)
        assert np.all(np.abs(a.gradient - b.gradient) < 0.02)
    assert sites.used.get("ZIMM", 0) == 3


def test_sites_use_the_station_values_and_the_fallback(grid, sites):
    lat, lon, h = read_station_ell(ELL)["WTZR"]
    row = read_vmf3_sites(SITES)["WTZR"][0]
    d = sites.delay(T0, *_rad(lat, lon), h, np.radians([90.0]))
    assert d.zhd == pytest.approx(row[3], abs=1e-9)
    assert d.zwd == pytest.approx(row[4], abs=1e-9)
    # 20 km away: no station within 2 km -> grid
    far = sites.delay(T0, *_rad(lat + 0.2, lon), h, np.radians([90.0]))
    ref = grid.delay(T0, *_rad(lat + 0.2, lon), h, np.radians([90.0]))
    assert far.zhd == pytest.approx(ref.zhd)
    assert sites.used["fallback"] >= 1
    alone = VMF3Sites.read(SITES, ELL)
    with pytest.raises(ValueError):
        alone.delay(T0, *_rad(lat + 0.2, lon), h, np.radians([90.0]))


def test_gradients_can_be_switched_off():
    g = VMF3Grid.read(GRIDS, OROGRAPHY, apply_gradients=False)
    d = g.delay(T0, *_rad(47.3, 8.6), 500.0, np.radians([5.0]), np.radians([0.0]))
    assert d.gradient == 0.0
    assert "GRAD" not in g.name


def test_model_delay_interface():
    d = tropo.model_delay(None, T0, *_rad(47.0, 8.0), 500.0, np.radians([10.0, 90.0]))
    assert isinstance(d, tropo.TroposphereDelay)
    assert d.mh[1] == pytest.approx(1.0, abs=1e-6)
    assert np.allclose(d.total, d.mh * d.zhd + d.mw * d.zwd)
    assert tropo.model_name(None) == "standard atmosphere + Niell"


# ---------------------------------------------------------------------------
# GPT3
# ---------------------------------------------------------------------------


def _gpt3_table():
    """A tiny synthetic 5 deg GPT3 grid: constant fields with a known
    annual term, enough to check the column layout and the time argument."""
    lats = np.arange(87.5, -90.0, -5.0)
    lons = np.arange(2.5, 360.0, 5.0)
    rows = []
    for la in lats:
        for lo in lons:
            r = [la, lo]
            r += [101325.0, 0, 0, 0, 0]          # p [Pa]
            r += [288.15, 5.0, 0, 0, 0]          # T [K] with an annual cosine term
            r += [8.0, 0, 0, 0, 0]               # Q [g/kg]
            r += [-6.5, 0, 0, 0, 0]              # dT [K/km]
            r += [40.0, 0.0]                     # undulation, Hs
            r += [1.2, 0, 0, 0, 0]               # ah * 1000
            r += [0.6, 0, 0, 0, 0]               # aw * 1000
            r += [3.0, 0, 0, 0, 0]               # lambda
            r += [280.0, 0, 0, 0, 0]             # Tm
            r += [-50.0, 0, 0, 0, 0]             # Gn_h * 1e5 m
            r += [30.0, 0, 0, 0, 0]              # Ge_h
            r += [-10.0, 0, 0, 0, 0]             # Gn_w
            r += [5.0, 0, 0, 0, 0]               # Ge_w
            rows.append(r)
    return np.array(rows)


def test_gpt3_columns_season_and_delay(tmp_path):
    path = tmp_path / "gpt3_5_synthetic.grd"
    tab = _gpt3_table()
    np.savetxt(path, tab, fmt="%.5f", header="lat lon ...", comments="% ")
    m = GPT2w.read(path)                  # recognised as GPT3 by the column count
    assert isinstance(m, GPT3)
    t = np.datetime64("2024-01-01T00:00")
    met = m.at(t, *_rad(45.0, 10.0), 40.0)
    assert met.ah == pytest.approx(0.0012)
    assert met.gn_h == pytest.approx(-0.0005) and met.ge_w == pytest.approx(0.00005)
    # annual term with doy/365.25 as phase: cos(2 pi * 1/365.25) ~ 1
    assert met.temperature == pytest.approx(15.0 + 5.0 * np.cos(2 * np.pi / 365.25), abs=1e-6)
    d = m.delay(t, *_rad(45.0, 10.0), 40.0, np.radians([5.0, 90.0]), np.radians([0.0, 0.0]))
    assert 2.2 < d.zhd < 2.4
    assert d.gradient[0] < 0                    # southward-pointing hydrostatic gradient seen from the north
    assert m.name.startswith("GPT3")
    m2 = GPT3.read(path, apply_gradients=False)
    assert m2.delay(t, *_rad(45.0, 10.0), 40.0, np.radians([5.0]), np.radians([0.0])).gradient == 0.0


# ---------------------------------------------------------------------------
# engines, pipeline and command line
# ---------------------------------------------------------------------------

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
PRODUCTS = dict(
    sp3="IGS0OPSFIN_20241000000_ORB_sample.SP3.gz",
    clk="IGS0OPSFIN_20241000000_CLK_sample.CLK.gz",
    antex="igs20_sample.atx.gz",
    bias="CAS0OPSRAP_20241000000_01D_01D_DCB_sat.BIA.gz",
    erp="IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz",
)


def test_ppp_with_vmf3_grid_and_sites(grid, sites, zimm_ref):
    from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic

    lat, lon, _ = ecef_to_geodetic(zimm_ref)
    sols = {}
    for name, model in (("grid", grid), ("site", sites), ("niell", None)):
        sol = pipeline.ppp_files(DATA / OBS, troposphere=model, **{k: DATA / v for k, v in PRODUCTS.items()})
        assert sol.valid.all()
        d = ecef_to_enu(sol.final_xyz - zimm_ref, float(lat), float(lon))
        assert np.linalg.norm(d) < 0.05, (name, d)
        sols[name] = sol
    assert sols["grid"].info["troposphere"].startswith("VMF3 grid")
    assert sols["site"].info["troposphere"].startswith("VMF3 site-wise")
    tro = io.read_sinex_tro(DATA / "COD0OPSFIN_20241000000_TRO_sample.TRO.gz")
    t = sols["grid"].epochs[-1]
    assert sols["grid"].extra["ztd"][-1] == pytest.approx(tro.ztd("ZIMM", t), abs=0.02)


def test_relative_accepts_vmf3(grid):
    from pygnsslab.positioning.relative import _troposphere

    tr, mw = _troposphere(grid, T0, (np.radians(47.3), np.radians(8.6), 500.0), np.radians([10.0, 60.0]),
                          np.radians([0.0, 180.0]))
    assert 12.0 < tr[0] < 15.0 and 2.3 < tr[1] < 3.0
    assert mw[0] > mw[1]


def test_troposphere_model_selection():

    assert pipeline.troposphere_model("niell") is None
    obj = object()
    assert pipeline.troposphere_model(obj) is obj
    with pytest.raises(ValueError):
        pipeline.troposphere_model("saastamoinen")
    assert set(pipeline.TROPOSPHERE_MODELS) == {"vmf3", "vmf3-site", "gpt3", "gpt2w", "niell"}


def test_cli_with_vmf3_files(tmp_path, capsys):
    from pygnsslab import cli

    out = tmp_path / "sol.csv"
    args = ["ppp", str(DATA / OBS), "--sp3", str(DATA / PRODUCTS["sp3"]), "--clk", str(DATA / PRODUCTS["clk"]),
            "--antex", str(DATA / PRODUCTS["antex"]), "--bias", str(DATA / PRODUCTS["bias"]),
            "--erp", str(DATA / PRODUCTS["erp"]), "--vmf3", *map(str, GRIDS), "--orography", str(OROGRAPHY),
            "--interval", "300", "--out", str(out)]
    assert cli.main(args) == 0
    text = capsys.readouterr().out
    assert "VMF3 grid 1x1 + GRAD gradients" in text
    assert out.exists()


def test_downloader_vmf3_names_and_span(tmp_path):
    from pygnsslab.download import Downloader, DownloadError

    dl = Downloader(tmp_path, offline=True)
    sub = tmp_path / "vmf3" / "grid1x1_V3GR_OP"
    sub.mkdir(parents=True)
    for name in ("V3GR_20251127.H06", "V3GR_20251127.H12", "V3GR_20251127.H18", "V3GR_20251128.H00"):
        (sub / name).write_text("x")
    files = dl.vmf3_grids("2025-11-27T07:30:00", "2025-11-27T23:59:30")
    assert [f.name for f in files] == ["V3GR_20251127.H06", "V3GR_20251127.H12", "V3GR_20251127.H18", "V3GR_20251128.H00"]
    with pytest.raises(DownloadError, match="V3GR_20251127.H00"):
        dl.vmf3_grids("2025-11-27")
    with pytest.raises(ValueError):
        dl.vmf3_grid("2025-11-27T03:00:00")
    with pytest.raises(DownloadError, match="2025331.v3gr_g"):
        dl.vmf3_sites("2025-11-27")


def test_functions_with_files_accept_the_name_of_a_model(monkeypatch):
    """As in the functions that download everything; the days are those of the observations."""
    from pygnsslab.positioning.ppp import PPPConfig, ppp

    asked = []

    def model(kind, date=None, downloader=None, start=None, end=None, **_):
        asked.append((kind, str(date)[:10], start, end))
        return None

    monkeypatch.setattr(pipeline, "troposphere_model", model)
    files = {k: DATA / v for k, v in PRODUCTS.items()}
    cfg = PPPConfig(interval=600.0)
    named = pipeline.ppp_files(DATA / OBS, config=cfg, troposphere="VMF3", **files)
    assert asked == [("VMF3", "2024-04-09", None, None)]
    assert np.array_equal(named.final_xyz, pipeline.ppp_files(DATA / OBS, config=cfg, **files).final_xyz)
    two_days = np.array(["2024-04-09T22:00", "2024-04-10T02:00"], dtype="datetime64[ns]")
    pipeline._a_priori("gpt3", two_days)
    assert asked[-1] == ("gpt3", "2024-04-09", two_days[0], two_days[1])
    products = pipeline.load_products(files["sp3"], files["clk"], files["antex"])
    with pytest.raises(TypeError, match="pipeline.troposphere_model"):           # the engines do not download anything
        ppp(io.read_rinex_obs(DATA / OBS), products.ephemeris, products.antex, config=cfg, troposphere="vmf3")
