"""Motion of a rover without other sensors, and going on with the integers."""

import numpy as np
import pytest

from pygnsslab import io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.motion import MotionConfig, SmoothMotion, singer
from pygnsslab.positioning.relative import RelativeConfig, relative
from pygnsslab.positioning.solution import PositionSolution

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
PLACE = np.array([4331300.0, 567537.0, 4633133.0])


@pytest.mark.parametrize("dt, tau", [(0.2, 3.0), (1.0, 3.0), (5.0, 2.0)])
def test_singer_is_the_integral(dt, tau):
    phi, q = singer(dt, tau)
    n, a = 20000, 1.0 / tau
    s = (np.arange(n) + 0.5) * dt / n
    g = np.stack([(a * s - 1.0 + np.exp(-a * s)) / a ** 2, (1.0 - np.exp(-a * s)) / a, np.exp(-a * s)])
    assert np.allclose(q, 2.0 * a * (g @ g.T) * dt / n, rtol=1e-6)
    half, q_half = singer(dt / 2.0, tau)                      # two steps are one
    assert np.allclose(half @ half, phi) and np.allclose(half @ q_half @ half.T + q_half, q, rtol=1e-9)


def _times(n, step=0.2):
    return np.datetime64("2024-04-09T00:00:00", "ns") + (np.arange(n) * step * 1e9).astype("timedelta64[ns]")


def test_prediction_of_a_turning_car():
    """The prediction is better than its standard deviation says, and the velocity is found from positions alone."""
    t = _times(300)
    s = np.arange(300) * 0.2
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(PLACE))
    enu = np.stack([80.0 * np.sin(s / 10.0), 80.0 * (1.0 - np.cos(s / 10.0)), 0.0 * s], axis=1)     # 8 m/s, 0.8 m/s^2
    from pygnsslab.coords import enu_rotation

    track = PLACE + enu @ enu_rotation(lat, lon)
    m, ride = SmoothMotion(t, PLACE), np.arange(9)
    x, p = np.concatenate([track[0], np.zeros(6)]), np.eye(9) * 1e-4
    m.board(t[0], x, p, p.copy(), ride)
    miss = []
    for k in range(1, 300):
        assert m.running and m.covers(t[k])
        m.advance(t[k], x, p, ride)
        miss.append((np.linalg.norm(x[:3] - track[k]), np.sqrt(np.trace(p[:3, :3]))))
        gain = p[:, :3] @ np.linalg.inv(p[:3, :3] + 1e-4 * np.eye(3))
        x = x + gain @ (track[k] - x[:3])
        p = p - gain @ p[:3, :]
        x, p, states = m.settle(t[k], x, p, ride)
        assert np.array_equal(states, x[3:])
    miss = np.array(miss)[50:]
    assert miss[:, 0].max() < 0.05 and (miss[:, 0] < 2.0 * miss[:, 1]).all()
    assert np.linalg.norm(x[3:6]) == pytest.approx(8.0, abs=0.3)


def test_gap_and_velocity():
    t = _times(100, 1.0)
    sol = PositionSolution(t, "x")
    sol.extra["velocity"], sol.extra["velocity_sigma"] = np.tile([1.0, 2.0, 3.0], (100, 1)), np.full((100, 3), 0.01)
    sol.extra["velocity"][5:] = np.nan
    m, ride = SmoothMotion(t, PLACE, MotionConfig(max_gap=5.0), sol), np.arange(9)
    x, p = np.concatenate([PLACE, np.zeros(6)]), np.eye(9)
    m.board(t[0], x, p, p.copy(), ride)
    assert np.allclose(x[3:6], [1.0, 2.0, 3.0]) and p[3, 3] == pytest.approx(0.01 ** 2 + 0.5 ** 2)
    m.advance(t[1], x, p, ride)
    assert np.allclose(x[:3] - PLACE, [1.0, 2.0, 3.0])
    assert m.covers(t[6]) and not m.covers(t[7]) and not m.running
    without = SmoothMotion(t, PLACE, MotionConfig(use_velocity=False), sol)
    without.board(t[0], x, p, p.copy(), ride)
    assert np.allclose(x[3:6], 0.0) and p[3, 3] == 900.0


@pytest.fixture(scope="module")
def inputs(data):
    return (io.read_rinex_obs(data / ROVER), io.read_rinex_obs(data / BASE), BroadcastEphemeris(io.read_rinex_nav(data / "brdc1000.24n.gz")),
            io.read_antex(data / "igs20_sample.atx.gz"))


def _run(inputs, n=80, **kw):
    rover, base, eph, antex = inputs
    end = rover.epochs[n - 1]
    return relative(rover.select(end=end), base.select(end=end), eph, base.header.approx_position, antex, RelativeConfig(mode="kinematic", systems="G", **kw))


@pytest.mark.parametrize("smoothing", [False, True])
def test_baseline_with_motion_and_held_integers(inputs, smoothing):
    plain = _run(inputs, smoothing=smoothing)
    moved = _run(inputs, smoothing=smoothing, smooth_motion=True, motion=MotionConfig(max_gap=60.0), hold_time=120.0)
    assert moved.valid.all() and moved.extra["fixed"].mean() >= plain.extra["fixed"].mean()
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(plain.xyz[0]))
    d = ecef_to_enu(moved.xyz - plain.xyz, lat, lon)
    assert np.abs(d).max() < 0.02                             # both receivers are at rest: the same positions
    assert np.nanmax(np.abs(moved.extra["velocity"])) < 0.01
    assert moved.info["motion_updates"]["held"] > 60
    held = _run(inputs, smoothing=smoothing, hold_time=120.0)
    assert held.info["held_epochs"] > 60 and np.abs(held.xyz - plain.xyz).max() < 0.02


def test_epochs_with_too_few_satellites_have_no_position(inputs):
    rover = inputs[0].select(end=inputs[0].epochs[59])
    s = rover.systems["G"]
    gone = (s.epoch_idx >= 20) & (s.epoch_idx < 24)
    few = gone & (s.sat_idx > np.sort(np.unique(s.sat_idx[s.epoch_idx == 20]))[1])         # two satellites are left
    s.values[few] = np.nan
    sol = _run((rover, *inputs[1:]), n=60, smooth_motion=True, motion=MotionConfig(max_gap=300.0), hold_time=120.0)
    assert not sol.valid[20:24].any() and sol.valid[24:].all() and sol.valid[:20].all()
    assert sol.extra["fixed"][24:].mean() > 0.9


def test_not_with_epochs_far_apart(inputs):
    """Thirty seconds after the last epoch a car can be anywhere."""
    sol = _run(inputs, n=30, smooth_motion=True, hold_time=60.0)
    assert "velocity" not in sol.extra and sol.info["held_epochs"] > 10 and sol.valid.all()


def test_only_for_a_moving_rover(inputs):
    with pytest.raises(ValueError, match="kinematic"):
        relative(*inputs[:3], inputs[1].header.approx_position, inputs[3], RelativeConfig(mode="static", systems="G", smooth_motion=True))
