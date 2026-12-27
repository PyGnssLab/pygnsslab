import numpy as np
import pytest

from pygnsslab import gtime, io
from pygnsslab.constants import AU, C
from pygnsslab.coords import geodetic_to_ecef
from pygnsslab.models import ionosphere, tides, troposphere
from pygnsslab.models.satellite import (
    in_eclipse, nominal_attitude, phase_windup, sagnac_rotate, shapiro_delay,
)
from pygnsslab.orbits.broadcast import BroadcastEphemeris, solve_kepler
from pygnsslab.orbits.precise import PreciseEphemeris
from pygnsslab.orbits.sunmoon import sun_moon_ecef, sun_moon_inertial


@pytest.fixture(scope="module")
def nav(data):
    return io.read_rinex_nav(data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz")


@pytest.fixture(scope="module")
def precise(data):
    sp3 = io.read_sp3(data / "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz")
    clk = io.read_rinex_clk(data / "IGS0OPSFIN_20241000000_CLK_sample.CLK.gz")
    return PreciseEphemeris(sp3, clk)


def test_kepler_equation():
    m = np.linspace(-3.0, 3.0, 13)
    e = 0.3
    ecc = solve_kepler(m, e)
    assert np.allclose(ecc - e * np.sin(ecc), m, atol=1e-13)


def test_broadcast_vs_precise_gps(nav, precise):
    brd = BroadcastEphemeris(nav)
    t = np.datetime64("2024-04-09T01:07:30", "ns")
    sats = [f"G{p:02d}" for p in range(1, 33)]
    pb, cb = brd.state(sats, t)
    pp, cp = precise.state(sats, t)
    ok = np.isfinite(pb[:, 0]) & np.isfinite(pp[:, 0])
    assert ok.sum() >= 28
    d = np.linalg.norm(pb[ok] - pp[ok], axis=1)
    # broadcast orbits (antenna phase centre) vs precise (centre of mass)
    assert np.median(d) < 2.5 and d.max() < 6.0
    dc = (cb[ok] - cp[ok]) * C
    assert np.abs(np.median(dc)) < 1.5 and np.std(dc) < 1.0


def test_broadcast_all_systems(nav, data):
    brd = BroadcastEphemeris(nav)
    mgx = PreciseEphemeris(io.read_sp3(data / "COD0MGXFIN_20241000000_ORB_sample.SP3.gz"))
    t = np.datetime64("2024-04-09T00:32:30", "ns")
    sats = [str(s) for s in mgx.sp3.sats if s[0] in "REC"]
    pb, _ = brd.state(sats, t)
    pp, _ = mgx.state(sats, t)
    for system, limit in (("E", 3.0), ("C", 8.0), ("R", 12.0)):
        m = np.array([s[0] == system for s in sats]) & np.isfinite(pb[:, 0]) & np.isfinite(pp[:, 0])
        assert m.sum() >= 10, system
        assert np.median(np.linalg.norm(pb[m] - pp[m], axis=1)) < limit, system


def test_broadcast_velocity_consistent(nav):
    brd = BroadcastEphemeris(nav)
    t = np.datetime64("2024-04-09T01:00:00", "ns")
    sats = ["G05", "E11", "R05", "C20"]
    p, _, v = brd.state(sats, t, velocity=True)
    p1, _ = brd.state(sats, t, 0.5)
    p0, _ = brd.state(sats, t, -0.5)
    ok = np.isfinite(p[:, 0])
    assert ok.sum() >= 3
    assert np.allclose((p1 - p0)[ok], v[ok], atol=2e-3)


def test_precise_interpolation(data):
    sp3 = io.read_sp3(data / "COD0MGXFIN_20241000000_ORB_sample.SP3.gz")
    full = PreciseEphemeris(sp3)
    # drop every second node and predict it
    thin = PreciseEphemeris(io.sp3.SP3(sp3.header, sp3.epochs[::2], sp3.sats, sp3.pos[::2], sp3.clk[::2]), degree=6)
    sats = [str(s) for s in sp3.sats if s[0] == "G"]
    k = 5
    a, _ = thin.state(sats, sp3.epochs[k])
    cols = [full._sat_index[s] for s in sats]
    assert np.nanmax(np.linalg.norm(a - sp3.pos[k, cols], axis=1)) < 0.05
    # exactly reproduces a node
    b, _ = full.state(sats, sp3.epochs[4])
    assert np.allclose(b, sp3.pos[4, cols], atol=1e-6, equal_nan=True)
    assert np.isfinite(b).all(axis=1).sum() >= 28


def test_precise_clock_and_missing(precise):
    t = np.datetime64("2024-04-09T00:00:15", "ns")
    pos, clk = precise.state(["G01", "G99"], t)
    assert np.isfinite(clk[0]) and np.isnan(clk[1]) and np.isnan(pos[1, 0])
    assert not precise.has("G99") and precise.has("G01")
    # beyond the clock data
    _, late = precise.state(["G01"], np.datetime64("2024-04-09T05:00:00", "ns"))
    assert np.isnan(late[0])


def test_sun_moon():
    t = np.datetime64("2024-04-09T12:00:00", "ns")
    sun, moon = sun_moon_inertial(t)
    assert np.linalg.norm(sun) / AU == pytest.approx(1.0017, abs=2e-3)
    assert 3.56e8 < np.linalg.norm(moon) < 4.07e8
    # around the April equinox the solar declination is about +7.7 degrees
    assert np.degrees(np.arcsin(sun[2] / np.linalg.norm(sun))) == pytest.approx(7.7, abs=0.3)
    se, _ = sun_moon_ecef(t)
    assert np.linalg.norm(se) == pytest.approx(np.linalg.norm(sun))
    # local noon at Greenwich: Sun near the meridian
    assert abs(np.degrees(np.arctan2(se[1], se[0]))) < 2.0


def test_troposphere():
    zhd, zwd = troposphere.zenith_delays(np.radians(45.0), 0.0)
    assert zhd == pytest.approx(2.31, abs=0.02) and 0.05 < zwd < 0.25
    mh, mw = troposphere.niell_mapping(np.radians([90.0, 30.0, 5.0]), np.radians(45.0), 200.0, 100.0)
    assert mh[0] == pytest.approx(1.0, abs=1e-6) and mw[0] == pytest.approx(1.0, abs=1e-6)
    assert mh[1] == pytest.approx(1.995, abs=0.01)
    assert 9.8 < mh[2] < 10.5 and 10.3 < mw[2] < 11.2
    p, tk, e = troposphere.standard_atmosphere(1000.0)
    assert p == pytest.approx(898.7, abs=1.0)


def test_klobuchar_and_mapping():
    alpha = [2.142e-08, 1.49e-08, -1.192e-07, -5.96e-08]
    beta = [120800.0, 32770.0, -262100.0, 131100.0]
    t_day = np.datetime64("2024-04-09T11:00:00", "ns")   # early afternoon local time at 29 E
    t_night = np.datetime64("2024-04-09T23:00:00", "ns")
    args = (np.radians(41.0), np.radians(29.0), np.radians(180.0), np.radians(45.0), alpha, beta)
    day = float(ionosphere.klobuchar(t_day, *args))
    night = float(ionosphere.klobuchar(t_night, *args))
    assert day > night > 1.0 and day < 30.0
    l5 = float(ionosphere.klobuchar(t_day, *args, frequency=1176.45e6))
    assert l5 / day == pytest.approx((1575.42 / 1176.45) ** 2)
    assert ionosphere.slm_mapping(np.radians(90.0)) == pytest.approx(1.0)
    assert ionosphere.tec_to_delay(1.0, 1575.42e6) == pytest.approx(0.1624, abs=1e-4)


# examples of the programme DEHANTTIDEINEL of the IERS Conventions Centre: station, Sun, Moon [m], epoch (UTC), GPST - UTC [s], displacement [mm];
# recomputed with pyTMD 3.1.0
IERS_TIDES = [
    ((4075578.385, 931852.890, 4801570.154), (137859926952.015, 54228127881.4350, 23509422341.6960),
     (-179996231.920342, -312468450.131567, -169288918.592160), "2009-04-13", 15, (77.0042, 63.0406, 55.1657)),
    ((1112189.660, -4842955.026, 3985352.284), (-54537460436.2357, 130244288385.279, 56463429031.5996),
     (300396716.912, 243238281.451, 120548075.939), "2012-07-13", 16, (-20.3683, 56.5825, -75.9768)),
]


@pytest.mark.parametrize("xyz, sun, moon, day, leap, expected", IERS_TIDES)
def test_solid_tide_of_the_iers(xyz, sun, moon, day, leap, expected):
    t = np.datetime64(day) + np.timedelta64(leap, "s")
    full = 1e3 * tides.solid_earth_tide(xyz, sun, moon, t=t)
    assert np.abs(full - expected).max() < 0.06
    assert np.allclose(full, 1e3 * tides.solid_earth_tide(xyz, sun, moon, float(gtime.gmst(t)), t=t), atol=1e-9)
    # with the sidereal time only: the term K1
    k1 = 1e3 * tides.solid_earth_tide(xyz, sun, moon, float(gtime.gmst(t)))
    none = 1e3 * tides.solid_earth_tide(xyz, sun, moon)
    assert 0.06 < np.abs(k1 - expected).max() < 2.0 < np.abs(none - expected).max() < 13.0


def test_frequency_dependence_of_the_solid_tide():
    """The amplitude of K1 at 45 degrees, and the numbers of the tables against the Love numbers they come from."""
    t0 = np.datetime64("2026-01-01")
    k1 = [tides._frequency_dependence(None, float(gtime.gmst(t0 + np.timedelta64(600 * k, "s"))), 0.3, np.sqrt(0.5), np.sqrt(0.5)) for k in range(144)]
    up = 1e3 * np.array(k1)[:, 0]
    assert up.max() == pytest.approx(np.hypot(12.00, 0.78), abs=0.01) and up.min() == pytest.approx(-up.max(), abs=0.01)
    # K1: amplitude 0.36870 m of the potential, and near the resonance a Love number of about 0.524 instead of 0.6078
    assert 1.5e3 * np.sqrt(5.0 / (24.0 * np.pi)) * 0.36870 * (0.6078 - 0.524) == pytest.approx(tides._DIURNAL[7, 5], abs=0.1)


def test_solid_tide_and_pole_tide():
    xyz = geodetic_to_ecef(np.radians(47.0), np.radians(7.5), 900.0)
    amp = []
    for h in range(0, 24, 1):
        t = np.datetime64("2024-04-09T00:00:00", "ns") + np.timedelta64(h, "h")
        sun, moon = sun_moon_ecef(t)
        d = tides.solid_earth_tide(xyz, sun, moon, float(gtime.gmst(t)))
        amp.append(d @ (xyz / np.linalg.norm(xyz)))
    amp = np.array(amp)
    # radial tide of a few decimetres peak to peak, never absurd
    assert 0.15 < amp.max() - amp.min() < 0.6 and np.abs(amp).max() < 0.45
    arcsec = np.pi / 180 / 3600
    xm, ym = tides.mean_pole(np.datetime64("2024-04-09"))
    assert tides.pole_tide(xyz, np.datetime64("2024-04-09"), xm, ym) == pytest.approx(np.zeros(3), abs=1e-12)
    d = tides.pole_tide(xyz, np.datetime64("2024-04-09"), xm + 0.3 * arcsec, ym)
    assert 0.002 < np.linalg.norm(d) < 0.02


def test_ocean_loading():
    xyz = geodetic_to_ecef(np.radians(47.0), np.radians(7.5), 900.0)
    amp = np.zeros((3, 11))
    amp[0, 0] = 0.01  # 1 cm radial M2
    pha = np.zeros((3, 11))
    up = xyz / np.linalg.norm(xyz)
    vals = []
    for m in range(0, 750, 15):
        t = np.datetime64("2024-04-09T00:00:00", "ns") + np.timedelta64(m, "m")
        vals.append(tides.ocean_loading(xyz, t, amp, pha) @ up)
    vals = np.array(vals)
    assert vals.max() == pytest.approx(0.01, abs=5e-4) and vals.min() == pytest.approx(-0.01, abs=5e-4)


def test_satellite_models():
    sat = np.array([[2.6e7, 0.0, 0.0], [-2.6e7, 1.0e6, 0.0]])
    sun = np.array([AU, 0.0, 0.0])
    ex, ey, ez = nominal_attitude(sat, sun)
    # the first satellite is exactly on the Sun line: still a valid frame
    assert np.isfinite(ex).all()
    assert np.allclose(np.cross(ex, ey), ez, atol=1e-12)
    assert np.allclose(ez[0], [-1.0, 0.0, 0.0])
    # body x points to the hemisphere of the Sun
    assert ex[1] @ (sun - sat[1]) > 0
    assert in_eclipse(sat, sun).tolist() == [False, True]
    rcv = np.array([6.37e6, 0.0, 0.0])
    assert 0.01 < shapiro_delay(rcv, sat[:1])[0] < 0.03
    rot = sagnac_rotate(np.array([[0.0, 2.6e7, 0.0]]), 0.07)
    assert rot[0, 0] == pytest.approx(7.2921151467e-5 * 0.07 * 2.6e7, rel=1e-6)
    sat2 = np.array([[1.5e7, 1.5e7, 1.3e7]])
    ex, ey, ez = nominal_attitude(sat2, sun)
    w = phase_windup(rcv, sat2, ex, ey)
    assert -0.5 <= w[0] <= 0.5
    # continuity: a previous value one turn away is honoured
    assert phase_windup(rcv, sat2, ex, ey, w + 1.0)[0] == pytest.approx(w[0] + 1.0)


def _synthetic_gpt_grid():
    """A uniform 5-degree GPT2w grid (no seasonal terms)."""
    from pygnsslab.models.gpt import GPT2w

    rows = []
    for lat in np.arange(87.5, -90.0, -5.0):
        for lon in np.arange(2.5, 360.0, 5.0):
            lon_f = lon if lon < 180.0 else lon - 360.0      # as in the published files
            rows.append(
                [lat, lon_f, 101325.0, 0, 0, 0, 0, 288.15, 0, 0, 0, 0, 5.0, 0, 0, 0, 0, -6.5, 0, 0, 0, 0, 30.0, 100.0]
                + [1.25, 0, 0, 0, 0, 0.57, 0, 0, 0, 0, 2.5, 0, 0, 0, 0, 280.0, 0, 0, 0, 0]
            )
    return GPT2w(np.array(rows))


def test_gpt2w_reduction_and_interpolation():
    from pygnsslab.models.gpt import askne_nordius_zwd, vmf1_mapping

    g = _synthetic_gpt_grid()
    t = np.datetime64("2024-04-09T00:00:00", "ns")
    # ellipsoidal height 130 m = orthometric 100 m = grid height: no reduction
    m = g.at(t, np.radians(47.0), np.radians(7.5), 130.0)
    assert m.pressure == pytest.approx(1013.25) and m.temperature == pytest.approx(15.0)
    assert m.undulation == pytest.approx(30.0) and m.ah == pytest.approx(0.00125)
    assert m.e == pytest.approx(0.005 * 1013.25 / (0.622 + 0.378 * 0.005))
    # 1000 m higher: barometric decrease and lapse rate
    up = g.at(t, np.radians(47.0), np.radians(7.5), 1130.0)
    assert up.pressure == pytest.approx(1013.25 * np.exp(-9.80665 * 28.965e-3 / (8.3143 * 288.15 * (1 + 0.6077 * 0.005)) * 1000.0))
    assert up.temperature == pytest.approx(15.0 - 6.5)
    assert up.e < m.e
    # the same everywhere, including the poles and across the date line
    for lat, lon in ((89.9, 0.0), (-89.9, 359.9), (0.0, -0.1), (10.0, 179.99), (-45.0, 181.0)):
        assert g.at(t, np.radians(lat), np.radians(lon), 130.0).pressure == pytest.approx(1013.25)
    mh, mw = vmf1_mapping(np.radians([90.0, 30.0, 10.0]), m.ah, m.aw, t, np.radians(47.0), 130.0)
    nh, nw = troposphere.niell_mapping(np.radians([90.0, 30.0, 10.0]), np.radians(47.0), 100.0, 100.0)
    assert mh[0] == pytest.approx(1.0) and mw[0] == pytest.approx(1.0)
    assert np.allclose(mh, nh, rtol=5e-3) and np.allclose(mw, nw, rtol=5e-3)
    assert 0.05 < askne_nordius_zwd(m.e, m.tm, m.la) < 0.15


@pytest.mark.network
def test_gpt2w_published_example(tmp_path):
    """Example of the GPT2w reference documentation (Vienna, 2 August 2012)."""
    from pygnsslab import gtime
    from pygnsslab.download import Downloader
    from pygnsslab.models.gpt import GPT2w

    g = GPT2w.read(Downloader(tmp_path).gpt_grid())
    m = g.at(gtime.from_mjd(56141.0), np.radians(48.20), np.radians(16.37), 156.0)
    assert m.pressure == pytest.approx(1002.56, abs=0.01) and m.temperature == pytest.approx(22.12, abs=0.01)
    assert m.tm == pytest.approx(281.11, abs=0.01) and m.e == pytest.approx(16.72, abs=0.01)
    assert m.ah == pytest.approx(0.0012647, abs=1e-7) and m.aw == pytest.approx(0.0005726, abs=1e-7)
    assert m.la == pytest.approx(2.6964, abs=1e-4) and m.undulation == pytest.approx(44.06, abs=0.01)
