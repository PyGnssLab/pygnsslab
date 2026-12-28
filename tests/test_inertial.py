"""Inertial navigation and its combination with GNSS, with simulated IMU data on a known trajectory."""

from copy import copy, deepcopy
from dataclasses import replace

import numpy as np
import pytest

from pygnsslab.coords import enu_to_ecef, geodetic_to_ecef
from pygnsslab.inertial.coupled import InsConfig, gnss_ins
from pygnsslab.inertial.sensors import GRADES, ImuNoise, allan_deviation
from pygnsslab.inertial.simulation import simulate_imu
from pygnsslab.inertial.strapdown import (
    advance, euler_to_matrix, gravity, increments, matrix_to_euler, ned_rotation, rotation, skew,
)
from pygnsslab.io.imu import ImuData, axes_matrix, read_imu, write_imu
from pygnsslab.positioning.solution import PositionSolution

LAT, LON = np.radians(41.0), np.radians(29.0)
ORIGIN = geodetic_to_ecef(LAT, LON, 100.0)
T0 = np.datetime64("2026-04-08T10:00:00", "ns")
LEVER = np.array([0.4, -0.6, -1.2])


def _drive(seconds=300.0, rate=50):
    """A car: stands for 40 s, starts, drives curves, stops for 20 s in between."""
    t = np.arange(0.0, seconds + 0.5 / rate, 1.0 / rate)
    ramp = lambda a, b: 0.5 - 0.5 * np.cos(np.pi * np.clip((t - a) / (b - a), 0.0, 1.0))  # noqa: E731
    speed = 12.0 * (ramp(40, 55) - ramp(150, 162) + ramp(182, 195))
    heading = np.radians(30.0) + np.radians(90.0) * ramp(70, 80) - np.radians(150.0) * ramp(110, 125) + np.radians(200.0) * ramp(220, 240)
    ve, vn = speed * np.sin(heading), speed * np.cos(heading)
    path = [np.concatenate([[0.0], np.cumsum(0.5 * (v[1:] + v[:-1]) / rate)]) for v in (ve, vn)]
    up = 2.0 * np.sin(2.0 * np.pi * np.concatenate([[0.0], np.cumsum(0.5 * (speed[1:] + speed[:-1]) / rate)]) / 400.0)
    slope = np.gradient(up, 1.0 / rate) / np.maximum(speed, 0.1)
    xyz = ORIGIN + enu_to_ecef(np.column_stack([*path, up]), LAT, LON)
    roll = 2.0 * np.sin(2.0 * np.pi * t / 35.0) * (speed / 12.0)
    epochs = T0 + np.rint(t * 1e9).astype(np.int64).astype("timedelta64[ns]")
    return epochs, xyz, roll, np.degrees(np.arctan(slope)), np.degrees(heading), speed


def _gnss(truth, seed=1, sigma=0.02, rate=50):
    """Positions and velocities of the antenna, one per second."""
    epochs, xyz, roll, pitch, heading, _ = truth
    rng = np.random.default_rng(seed)
    c = np.array([ned_rotation(x).T for x in xyz[::rate]])
    c = np.einsum("nij,njk->nik", c, euler_to_matrix(*(np.radians(u) for u in (roll, pitch, heading))).transpose(2, 0, 1)[::rate])
    antenna = xyz[::rate] + c @ LEVER
    # velocity from the positions of the antenna at the full rate
    full = np.array([ned_rotation(x).T for x in xyz[::rate]])[np.minimum(np.arange(len(xyz)) // rate, len(c) - 1)]
    full = np.einsum("nij,njk->nik", full, euler_to_matrix(*(np.radians(u) for u in (roll, pitch, heading))).transpose(2, 0, 1))
    velocity = np.gradient(xyz + full @ LEVER, 1.0 / rate, axis=0)[::rate]
    sol = PositionSolution(epochs[::rate], "test")
    n = sol.epochs.size
    sol.xyz = antenna + rng.normal(size=(n, 3)) * sigma
    sol.cov = np.tile(np.eye(3) * sigma ** 2, (n, 1, 1))
    sol.sigma = np.full((n, 3), sigma)
    sol.n_sat[:] = 12
    sol.extra["velocity"] = velocity + rng.normal(size=(n, 3)) * 0.03
    sol.extra["velocity_sigma"] = np.full((n, 3), 0.03)
    return sol, antenna


@pytest.fixture(scope="module")
def drive():
    truth = _drive()
    return truth, simulate_imu(*truth[:5], noise="industrial", seed=3), *_gnss(truth)


def _angle(a, b):
    return (np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------------------
# strapdown equations
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("lat, normal", [(0.0, 9.7803253359), (90.0, 9.8321849378)])
def test_normal_gravity(lat, normal):
    r = geodetic_to_ecef(np.radians(lat), 0.3, 0.0)
    g = gravity(r)
    assert np.linalg.norm(g) == pytest.approx(normal, abs=1e-6)              # WGS84, equator and pole
    up = geodetic_to_ecef(np.radians(lat), 0.3, 1.0) - r
    assert np.linalg.norm(g + up * normal) < 2e-6


def test_increments_of_a_constant_rotation():
    """Constant rate and specific force in body axes: the sums have closed formulas."""
    t = np.arange(0.0, 1.0001, 0.01)
    w, f = np.array([0.2, -0.1, 0.5]), np.array([1.0, -2.0, -9.8])
    phi, dv = increments(t, np.tile(f, (t.size, 1)), np.tile(w, (t.size, 1)), np.linspace(0.0, 1.0, 21))
    c, v = np.eye(3), np.zeros(3)
    for a, b in zip(phi, dv):
        v, c = v + c @ b, c @ rotation(a)
    s = np.linalg.norm(w)
    k = skew(w / s)
    np.testing.assert_allclose(c, rotation(w), atol=1e-12)
    np.testing.assert_allclose(v, (np.eye(3) + (1 - np.cos(s)) / s * k + (1 - np.sin(s) / s) * k @ k) @ f, atol=1e-5)


def test_coning_correction():
    """An axis that moves on a cone turns the body although no gyroscope shows a mean rate about it."""
    half, omega = np.radians(2.0), 2.0 * np.pi * 2.0
    att = lambda s: rotation(half * np.array([np.cos(omega * s), np.sin(omega * s), 0.0]))  # noqa: E731
    t, h = np.arange(0.0, 10.001, 0.005), 1e-5
    rates = []
    for s in t:
        m = att(s).T @ (att(s + h) - att(s - h)) / (2.0 * h)
        rates.append([m[2, 1], m[0, 2], m[1, 0]])
    phi, _ = increments(t, np.zeros((t.size, 3)), np.array(rates), np.arange(0.0, 10.001, 0.1))
    c = att(0.0)
    for a in phi:
        c = c @ rotation(a)
    d = att(10.0).T @ c
    assert np.degrees(np.linalg.norm([d[2, 1], d[0, 2], d[1, 0]])) < 0.01       # without the correction: 1.1 degrees


def test_rest_on_the_rotating_earth():
    r = geodetic_to_ecef(0.6, -1.0, 100.0)
    c = ned_rotation(r).T @ euler_to_matrix(0.1, 0.2, 1.0)
    w, f = c.T @ np.array([0.0, 0.0, 7.2921151467e-5]), -c.T @ gravity(r)
    x, v, a = r.copy(), np.zeros(3), c.copy()
    for _ in range(6000):
        x, v, a, _ = advance(x, v, a, w * 0.1, f * 0.1 + 0.005 * np.cross(w, f), 0.1)
    assert np.linalg.norm(x - r) < 1e-3 and np.linalg.norm(v) < 1e-5
    np.testing.assert_allclose(np.degrees(matrix_to_euler(ned_rotation(x) @ a)), np.degrees([0.1, 0.2, 1.0]), atol=1e-6)


def test_perfect_sensors_reproduce_the_trajectory():
    epochs, xyz, roll, pitch, heading, _ = _drive(120.0)
    imu = simulate_imu(epochs, xyz, roll, pitch, heading)
    t = (epochs - T0).astype(np.int64) / 1e9
    phi, dv = increments(t, imu.accel, imu.gyro, np.linspace(0.0, 120.0, 1201))
    r, v = xyz[0], np.zeros(3)
    c = ned_rotation(r).T @ euler_to_matrix(*np.radians([roll[0], pitch[0], heading[0]]))
    for a, b in zip(phi, dv):
        r, v, c, _ = advance(r, v, c, a, b, 0.1)
    assert np.linalg.norm(r - xyz[-1]) < 0.10
    angles = np.degrees(matrix_to_euler(ned_rotation(r) @ c))
    assert np.abs(_angle(angles, [roll[-1], pitch[-1], heading[-1]])).max() < 0.01


# ---------------------------------------------------------------------------
# loose coupling
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("smoothing", [False, True])
def test_loose_coupling(drive, smoothing):
    truth, imu, gnss, antenna = drive
    sol = gnss_ins(imu, gnss, InsConfig(lever_arm=LEVER, smoothing=smoothing))
    assert sol.epochs.size == gnss.epochs.size and sol.valid.all()
    late = np.arange(sol.epochs.size) >= 60
    e = np.linalg.norm(sol.xyz - antenna, axis=1)[late]
    assert np.sqrt(np.mean(e ** 2)) < (0.015 if smoothing else 0.03)        # the GNSS positions have 0.035 m
    att = np.column_stack([_angle(sol.extra[k], u[::50]) for k, u in zip(("roll", "pitch", "heading"), truth[2:5])])[late]
    assert np.sqrt(np.mean(att[:, :2] ** 2)) < 0.1 and np.sqrt(np.mean(att[:, 2] ** 2)) < (0.3 if smoothing else 0.6)
    # the standard deviations are realistic
    d = sol.xyz - antenna
    chi2 = np.einsum("ni,nij,nj->n", d, np.linalg.inv(sol.cov), d)[late]
    assert 0.5 < np.mean(chi2) / 3.0 < 2.0
    bias = np.degrees(imu.true_gyro_bias[-1]) * 3600.0
    assert np.abs(sol.info["gyro_bias"] - bias).max() < 60.0


def test_outage(drive):
    """Twenty seconds without GNSS in a curve."""
    truth, imu, gnss, antenna = drive
    gap = deepcopy(gnss)
    out = np.arange(gap.epochs.size)
    out = (out >= 218) & (out < 238)
    gap.xyz[out], gap.cov[out], gap.extra["velocity"][out] = np.nan, np.nan, np.nan
    forward, smooth = (gnss_ins(imu, gap, InsConfig(lever_arm=LEVER, smoothing=s)) for s in (False, True))
    ef, es = (np.linalg.norm(s.xyz - antenna, axis=1)[out].max() for s in (forward, smooth))
    assert ef < 4.0 and es < 0.4 and es < ef
    d = (forward.xyz - antenna)[237]
    assert d @ np.linalg.solve(forward.cov[237], d) < 16.0                  # as large as the filter says
    assert np.sqrt(np.trace(forward.cov[237])) > 5.0 * np.sqrt(np.trace(forward.cov[217]))
    assert (forward.extra["gnss_used"][out] == 0).all()
    car = gnss_ins(imu, gap, InsConfig(lever_arm=LEVER, smoothing=False, vehicle=True))
    assert np.linalg.norm(car.xyz - antenna, axis=1)[out].max() < ef


def test_standing_is_recognised(drive):
    truth, imu, gnss, _ = drive
    sol = gnss_ins(imu, gnss, InsConfig(lever_arm=LEVER))
    still, speed = sol.extra["standing"], truth[5][::50]
    inner = np.array([speed[max(0, k - 2):k + 3].max() == 0.0 for k in range(speed.size)])
    assert still[inner][3:-3].mean() > 0.9 and not still[speed > 0.3].any()


def test_outliers_do_little_harm(drive):
    truth, imu, gnss, antenna = drive
    bad = deepcopy(gnss)
    bad.xyz[100:110] += [30.0, -20.0, 10.0]
    sol = gnss_ins(imu, bad, InsConfig(lever_arm=LEVER))
    assert np.linalg.norm(sol.xyz - antenna, axis=1)[100:110].max() < 0.5
    assert (sol.extra["gnss_used"][100:110] < 0.01).all()


def test_heading_needs_motion(drive):
    truth, imu, gnss, _ = drive
    early = np.datetime64("2026-04-08T10:00:35")
    short = PositionSolution(gnss.epochs[:36], "test")
    for name in ("xyz", "cov", "sigma", "n_sat"):
        setattr(short, name, getattr(gnss, name)[:36])
    short.extra = {k: v[:36] for k, v in gnss.extra.items()}
    with pytest.raises(ValueError, match="heading"):
        gnss_ins(imu.select(end=early), short, InsConfig(lever_arm=LEVER))
    sol = gnss_ins(imu.select(end=early), short, InsConfig(lever_arm=LEVER, heading=30.0, heading_sigma=1.0))
    assert abs(_angle(sol.extra["heading"][-1], 30.0)) < 1.5


# ---------------------------------------------------------------------------
# files and sensors
# ---------------------------------------------------------------------------

def test_axes():
    np.testing.assert_allclose(axes_matrix("y x -z") @ [1.0, 2.0, 3.0], [2.0, 1.0, -3.0])
    for wrong in ("x y -z", "x x z", "a b c", "x y"):
        with pytest.raises(ValueError):
            axes_matrix(wrong)


def test_read_and_write(tmp_path, drive):
    imu = drive[1].select(end="2026-04-08T10:00:02")
    write_imu(imu, tmp_path / "imu.csv")
    back = read_imu(tmp_path / "imu.csv")
    assert (back.epochs == imu.epochs).all()
    np.testing.assert_allclose(back.accel, imu.accel, atol=1e-6)
    np.testing.assert_allclose(back.gyro, imu.gyro, atol=1e-9)


def test_tables_of_other_programs(tmp_path):
    p = tmp_path / "a.txt"
    p.write_text("# week, wholesec, fracsec, acc1, acc2, acc3, gyro1, gyro2, gyro3\n2052, 410498, 0.166, 0.1, 0.2, -9.8, 0.01, 0.02, 0.03\n"
                 "2052, 410498, 0.176, 0.1, 0.2, -9.7, 0.01, 0.02, 0.03\n")
    d = read_imu(p, axes="y -x z")
    assert d.epochs[0] == np.datetime64("2019-05-09T18:01:38.166") and d.rate == pytest.approx(100.0)
    np.testing.assert_allclose(d.accel[0], [0.2, -0.1, -9.8])
    p.write_text("2019/05/09 18:01:20.166 1 2 3 0 0 1\n2019/05/09 18:01:20.176 1 2 3 0 0 1\n")
    d = read_imu(p, columns="date time gx gy gz ax ay az", accel_unit="g", gyro_unit="deg/s", time_system="UTC")
    assert d.epochs[0] == np.datetime64("2019-05-09T18:01:38.166")
    np.testing.assert_allclose(d.gyro[0], np.radians([1.0, 2.0, 3.0]))
    np.testing.assert_allclose(d.accel[0], [0.0, 0.0, 9.80665])
    with pytest.raises(ValueError, match="columns"):
        read_imu(p, columns="date time gx gy gz ax ay")
    with pytest.raises(ValueError, match="header"):
        read_imu(p)


def test_allan_deviation():
    noise = ImuNoise(0.6, 0.12, 0.0, 0.0, 0.0, 0.0)
    n = 60000
    epochs = T0 + (np.arange(n) * 10_000_000).astype("timedelta64[ns]")
    imu = simulate_imu(epochs, np.tile(ORIGIN, (n, 1)), *np.zeros((3, n)), noise=noise, seed=5)
    times, gyro, accel = allan_deviation(imu, [1.0])
    assert times[0] == pytest.approx(1.0)
    np.testing.assert_allclose(np.degrees(gyro[0]) * 60.0, 0.6, rtol=0.15)
    np.testing.assert_allclose(accel[0] * 60.0, 0.12, rtol=0.15)
    assert isinstance(imu, ImuData) and set(GRADES) == {"consumer", "industrial", "tactical", "navigation"}


# ---------------------------------------------------------------------------
# tight coupling: real observations of a station at rest, simulated IMU
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def baseline(data):
    from pygnsslab import io, pipeline

    rover = io.read_rinex_obs(data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz").select(end="2024-04-09T01:00:00")
    base = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T01:00:00")
    eph = pipeline.load_products(data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz").ephemeris
    return rover, base, eph


def _motion(baseline, truth, zimm_ref, atx, **options):
    from pygnsslab.inertial.tight import InertialMotion
    from pygnsslab.positioning.relative import RelativeConfig, relative

    rover, base, eph = baseline
    first = relative(rover, base, eph, zimm_ref, atx, RelativeConfig(mode="kinematic"))
    n = 36000
    epochs = np.datetime64("2024-04-09T00:00:00", "ns") + (np.arange(n + 1) * 100_000_000).astype("timedelta64[ns]")
    lever = np.array([0.5, 0.2, -1.0])
    c = ned_rotation(truth).T @ euler_to_matrix(0.0, 0.0, np.radians(70.0))
    imu = simulate_imu(epochs, np.tile(truth - c @ lever, (n + 1, 1)), np.zeros(n + 1), np.zeros(n + 1), np.full(n + 1, 70.0), "tactical", seed=2)
    return first, InertialMotion(imu, first, InsConfig(noise="tactical", lever_arm=lever, heading=70.0, zero_velocity=False, **options))


@pytest.mark.parametrize("smoothing", [False, True])
def test_tight_coupling_through_an_interruption(baseline, zimm_ref, zim2_ref, smoothing):
    """Two minutes with two satellites: without an IMU there is no position."""
    from pygnsslab.positioning.relative import RelativeConfig, relative

    rover, base, eph = baseline
    first, motion = _motion(baseline, zim2_ref, zimm_ref, None)
    s = rover.systems["G"]
    t = (rover.epochs - rover.epochs[0]) / np.timedelta64(60, "s")
    blocked = (t > 30.0) & (t < 32.0)
    two = np.asarray(first.info["satellites"])[np.argsort(-np.isfinite(first.residuals["elevation"]).sum(axis=0))[:2]]
    keep = ~blocked[s.epoch_idx] | np.isin(np.asarray(s.sats)[s.sat_idx], two)
    parts = {name: getattr(s, name)[keep] for name in ("epoch_idx", "sat_idx", "values", "lli", "ssi")}
    few = copy(rover)
    few.systems = {"G": replace(s, **parts)}
    cfg = RelativeConfig(mode="kinematic", smoothing=smoothing)
    alone = relative(few, base, eph, zimm_ref, None, cfg)
    sol = relative(few, base, eph, zimm_ref, None, cfg, motion=motion)
    inside = (sol.epochs - sol.epochs[0]) / np.timedelta64(60, "s")
    gap = (inside > 30.0) & (inside < 32.0)
    assert not alone.valid[gap].any() and sol.valid.all()
    e = np.linalg.norm(sol.xyz - zim2_ref, axis=1)
    d = (sol.xyz - zim2_ref)[gap]
    assert e[gap].max() < (2.0 if smoothing else 15.0)
    assert np.einsum("ni,nij,nj->n", d, np.linalg.inv(sol.cov[gap]), d).max() < 20.0      # as large as the filter says
    after = np.where(inside >= 32.0)[0]
    fixed = np.asarray(sol.extra["fixed"], dtype=bool)
    assert fixed[after].mean() > 0.95 and e[after].max() < 0.03              # with the first epoch after it
    assert abs(_angle(sol.extra["heading"][-1], 70.0)) < 5.0 and np.isfinite(sol.extra["velocity"]).all()


def test_motion_needs_a_kinematic_rover(baseline, zimm_ref, zim2_ref):
    from pygnsslab.positioning.relative import RelativeConfig, relative

    rover, base, eph = baseline
    _, motion = _motion(baseline, zim2_ref, zimm_ref, None)
    with pytest.raises(ValueError, match="motion"):
        relative(rover, base, eph, zimm_ref, None, RelativeConfig(mode="static"), motion=motion)


def _resting_imu(truth, lever, heading, grade="tactical", hours=1.0, start="2024-04-09T00:00:00"):
    n = int(36000 * hours)
    epochs = np.datetime64(start, "ns") + (np.arange(n + 1) * 100_000_000).astype("timedelta64[ns]")
    c = ned_rotation(truth).T @ euler_to_matrix(0.0, 0.0, np.radians(heading))
    return simulate_imu(epochs, np.tile(truth - c @ lever, (n + 1, 1)), np.zeros(n + 1), np.zeros(n + 1), np.full(n + 1, heading), grade, seed=2)


@pytest.mark.parametrize("coupling", ["loose", "tight"])
def test_files_with_a_base_station(data, zimm_ref, zim2_ref, coupling):
    from pygnsslab import io, pipeline

    lever = np.array([0.5, 0.2, -1.0])
    end = "2024-04-09T00:30:00"
    rover = io.read_rinex_obs(data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz").select(end=end)
    options = dict(noise="tactical", lever_arm=lever, heading=70.0, zero_velocity=False)
    # the receiver writes nothing for two minutes
    n = rover.n_epochs
    first, second = (rover.select(start=a, end=b) for a, b in (("2024-04-09T00:00:00", "2024-04-09T00:20:00"), ("2024-04-09T00:22:00", end)))
    rover = io.merge_obs([first, second])
    assert rover.n_epochs == n - 3
    sol = pipeline.ins_files(
        rover, _resting_imu(zim2_ref, lever, 70.0, hours=0.5), data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz",
        sp3=data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", clk=data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
        base_position=zimm_ref, ins=InsConfig(**options), coupling=coupling)
    assert sol.kind == "gnss-ins" and sol.info["coupling"] == coupling and sol.valid.all() and sol.epochs.size >= n - 1
    assert (sol.n_sat[41:44] == 0).all()
    e = np.linalg.norm(sol.xyz - zim2_ref, axis=1)
    assert np.median(e) < 0.02 and np.nanmedian(sol.extra["heading_sigma"]) < 5.0
    assert "IMU simulated" in sol.summary(zim2_ref)
    with pytest.raises(ValueError, match="coupling"):
        pipeline.ins_files(rover, None, coupling="deep")


def test_files_without_a_base_station(data, zimm_ref):
    """PPP: with two satellites for two minutes."""
    from pygnsslab import io, pipeline
    from pygnsslab.positioning.ppp import PPPConfig
    from pygnsslab.positioning.relative import RelativeConfig

    lever = np.array([0.5, 0.2, -1.0])
    rover = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T01:00:00")
    s = rover.systems["G"]
    t = (rover.epochs - rover.epochs[0]) / np.timedelta64(60, "s")
    seen = np.bincount(s.sat_idx, minlength=len(s.sats))
    keep = ~((t > 40.0) & (t < 42.0))[s.epoch_idx] | np.isin(s.sat_idx, np.argsort(-seen)[:2])
    rover.systems = {"G": replace(s, **{name: getattr(s, name)[keep] for name in ("epoch_idx", "sat_idx", "values", "lli", "ssi")})}
    products = dict(
        sp3=data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", clk=data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
        antex=data / "igs20_sample.atx.gz", bias=data / "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
        erp=data / "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz")
    imu = _resting_imu(zimm_ref, lever, 70.0)
    options = InsConfig(noise="tactical", lever_arm=lever, heading=70.0, zero_velocity=False)
    sol = pipeline.ins_files(rover, imu, ins=options, **products)                   # default: with ambiguity resolution
    assert sol.info["ambiguity_resolution"]["searches"] > 0
    sol = pipeline.ins_files(rover, imu, config=PPPConfig(systems="G"), ins=options, **products)
    alone = sol.info["gnss"]
    inside = (t > 40.0) & (t < 42.0)
    assert sol.valid.all() and not alone.valid[inside].any()
    e = np.linalg.norm(sol.xyz - zimm_ref, axis=1)
    assert np.median(e) < 0.15 and e[inside].max() < 2.0
    with pytest.raises(ValueError, match="PPPConfig"):
        pipeline.ins_files(rover, imu, config=RelativeConfig(), **products)
    with pytest.raises(ValueError, match="orbits"):
        pipeline.ins_files(rover, imu)


def test_command(data, zimm_ref, zim2_ref, tmp_path, capsys):
    from pygnsslab import cli, io

    lever = np.array([0.5, 0.2, -1.0])
    io.write_imu(_resting_imu(zim2_ref, lever, 70.0, hours=0.4), tmp_path / "imu.csv")
    products = ["--sp3", str(data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz"), "--clk", str(data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz"),
                "--antex", str(data / "igs20_sample.atx.gz"), "--troposphere", "niell"]
    options = ["--lever-arm", "0.5", "0.2", "-1.0", "--heading", "70", "--imu-class", "tactical", "--systems", "G", *products]
    rover = str(data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz")
    call = ["ins", rover, str(tmp_path / "imu.csv"), str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"),
            "--base-position", *(str(x) for x in zimm_ref), *options, "--set", "hold_time=0", "iono_sigma_ppm=1.0"]
    assert cli.main([*call, "--out", str(tmp_path / "track.csv")]) == 0
    text = capsys.readouterr().out
    assert "GNSS-INS solution" in text and "heading" in text
    header = (tmp_path / "track.csv").read_text().splitlines()
    assert any("heading" in line for line in header[:30])
    assert cli.main([*call, "--output-rate", "10"]) == 2                              # needs --loose
    # without a base station
    assert cli.main(["ins", rover, str(tmp_path / "imu.csv"), *options, "--forward"]) == 0
    assert "baseline from" not in capsys.readouterr().out
