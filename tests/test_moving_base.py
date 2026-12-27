"""Baselines whose base moves too: vector, heading and pitch between two antennas."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from pygnsslab import cli, io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.attitude import direction, way_between
from pygnsslab.positioning.relative import RelativeConfig, relative
from pygnsslab.positioning.solution import PositionSolution

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"


def _drive():
    """The simulated drive of the study."""
    path = Path(__file__).parents[1] / "studies" / "moving_base" / "drive.py"
    spec = importlib.util.spec_from_file_location("moving_base_drive", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["moving_base_drive"] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def inputs(data):
    window = dict(end="2024-04-09T00:59:59", systems="G")
    return dict(rover=io.read(data / ROVER).select(**window), base=io.read(data / BASE).select(**window),
                eph=BroadcastEphemeris(io.read(data / "brdc1000.24n.gz")), antex=io.read(data / "igs20_sample.atx.gz"))


def _run(inputs, rover=None, base=None, position=None, **kw):
    kw = {"systems": "G", "mode": "kinematic", "moving_base": True, **kw}
    return relative(rover or inputs["rover"], base or inputs["base"], inputs["eph"], position, inputs["antex"], RelativeConfig(**kw))


def _with_doppler(obs, eph, x):
    """The test files have no Doppler: add that of a receiver at rest, with 2 cm/s of noise."""
    from pygnsslab.positioning.velocity import _range_rates

    y = obs.systems["G"]
    sats = [str(s) for s in y.sats]
    rate = np.array([_range_rates(eph, sats, t, x, np.full(len(sats), 0.075))[0] for t in obs.epochs])[y.epoch_idx, y.sat_idx]
    rate += np.random.default_rng(2).normal(0.0, 0.02, rate.size)
    values = {c: y.values[:, j] for j, c in enumerate(y.codes)}
    h = obs.header
    return io.rinex_obs.ObsData.from_records(
        obs.epochs[y.epoch_idx], y.sats[y.sat_idx], {**values, "D1C": -rate * 1575.42e6 / 299792458.0},
        lli={c: y.lli[:, j] for j, c in enumerate(y.codes)}, marker_name=h.marker_name, antenna_type=h.antenna_type,
        antenna_delta=h.antenna_delta, approx_position=h.approx_position, receiver_type=h.receiver_type)


def _turn(a, b):
    return (np.asarray(a) - b + 180.0) % 360.0 - 180.0


def test_direction():
    x = np.array([[4331296.8, 567556.2, 4633134.2]])
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(x[0]))
    from pygnsslab.coords import enu_to_ecef

    def angles(enu, cov=np.zeros((3, 3))):
        return direction(enu_to_ecef(np.asarray(enu, dtype=float), lat, lon)[None], cov[None], x)

    for enu, heading, pitch in (((0, 2, 0), 0, 0), ((2, 0, 0), 90, 0), ((0, -1, 1), 180, 45), ((-1, 0, -1), 270, -45)):
        d = angles(enu)
        assert _turn(d["heading"][0], heading) == pytest.approx(0, abs=1e-6) and d["pitch"][0] == pytest.approx(pitch, abs=1e-6)
    # uncertainties: against the scatter of random vectors
    rng = np.random.default_rng(1)
    c = np.array([[4.0, 1.0, 0.5], [1.0, 3.0, -1.0], [0.5, -1.0, 9.0]]) * 1e-6
    enu = np.array([0.7, 0.9, 0.3])
    r = np.array([enu_to_ecef(v, lat, lon) for v in np.eye(3)]).T
    d = angles(enu, r @ c @ r.T)
    many = [angles(enu + v) for v in rng.multivariate_normal(np.zeros(3), c, size=2000)]
    assert d["heading_sigma"][0] == pytest.approx(np.std([m["heading"][0] for m in many]), rel=0.05)
    assert d["pitch_sigma"][0] == pytest.approx(np.std([m["pitch"][0] for m in many]), rel=0.05)
    assert d["baseline_length"][0] == pytest.approx(np.linalg.norm(enu))


def test_two_stations_as_if_moving(inputs, zimm_ref, zim2_ref, tmp_path):
    sol = _run(inputs)
    want = direction((zim2_ref - zimm_ref)[None], np.zeros((1, 3, 3)), zimm_ref[None])
    x = sol.extra
    fixed = x["fixed"].astype(bool)
    assert sol.info["moving_base"] and "baseline" not in sol.info and fixed[1:].all()
    # 1 mm at a distance of 19 m is 0.003 degrees
    assert np.sqrt(np.mean(_turn(x["heading"], want["heading"][0])[fixed] ** 2)) < 0.010
    assert np.sqrt(np.mean((x["pitch"] - want["pitch"][0])[fixed] ** 2)) < 0.025
    assert np.abs(x["baseline_length"][fixed] - want["baseline_length"][0]).max() < 0.010
    # the position is as uncertain as that of the base: metres
    off = np.linalg.norm(sol.xyz - zim2_ref, axis=1)
    assert 0.3 < np.median(off) < 5.0
    # the same vector as with the base held at its known place
    held = relative(inputs["rover"], inputs["base"], inputs["eph"], zimm_ref, inputs["antex"], RelativeConfig(systems="G", mode="kinematic"))
    both = fixed & held.extra["fixed"].astype(bool)
    assert np.abs(x["baseline"] - (held.xyz - zimm_ref))[both].max() < 0.0005
    text = sol.summary()
    assert "between the moving antennas: length 18.7" in text and "sigma of the heading" in text
    sol.write_csv(tmp_path / "h.csv")
    head = (tmp_path / "h.csv").read_text().splitlines()[0].split(",")
    assert {"heading", "pitch", "heading_sigma", "baseline_length", "time_offset"} <= set(head)


def test_given_positions_of_the_base(inputs, zimm_ref, zim2_ref):
    known = PositionSolution(inputs["base"].epochs, "known")
    known.xyz[:] = zimm_ref
    known.xyz[5] = np.nan
    sol = _run(inputs, position=known)
    fixed = sol.extra["fixed"].astype(bool)
    assert not sol.valid[5] and np.linalg.norm(sol.xyz - zim2_ref, axis=1)[fixed].max() < 0.02
    with pytest.raises(ValueError, match="PositionSolution"):
        _run(inputs, position=zimm_ref)
    with pytest.raises(ValueError, match="kinematic"):
        _run(inputs, mode="static")


def test_known_distance(inputs, zimm_ref, zim2_ref):
    """With one frequency, GPS alone and a high mask the integers are found earlier and more often."""
    size = float(np.linalg.norm(zim2_ref - zimm_ref))
    weak = dict(frequencies=1, elevation_mask=25.0)
    plain, aided = _run(inputs, **weak), _run(inputs, baseline_length=size, **weak)
    a, b = (s.extra["fixed"].astype(bool) for s in (plain, aided))
    assert b.sum() > a.sum() + 5 and b[:3].any() and not a[:3].any()
    error = np.linalg.norm(aided.extra["baseline"] - (zim2_ref - zimm_ref), axis=1)
    assert error[b].max() < 0.05
    # a wrong distance: nothing is accepted, and a message tells the right one
    with pytest.warns(UserWarning, match="which give 18.7"):
        wrong = _run(inputs, baseline_length=size + 0.5)
    assert wrong.extra["fixed"].mean() < 0.02


def test_drive_with_bends(inputs, zimm_ref, zim2_ref):
    """Real observations moved onto two antennas 1 m apart on a simulated vehicle at 15 m/s."""
    drive = _drive()
    still = _with_doppler(inputs["base"], inputs["eph"], zimm_ref)
    for across, late, frequencies in ((False, 0.0, 2), (True, 0.004, 2), (True, 0.004, 1)):
        rover, base, heading, pitch = drive.vehicle(inputs["rover"], still, inputs["eph"], zim2_ref, zimm_ref, 1.0, across, late)
        sol = _run(inputs, rover, base, frequencies=frequencies)
        x = sol.extra
        fixed = x["fixed"].astype(bool)
        assert np.ptp(np.unwrap(heading, period=360.0)) > 90 and fixed[15:].all()
        assert np.sqrt(np.mean(_turn(x["heading"], heading)[fixed] ** 2)) < 0.20
        assert np.sqrt(np.mean((x["pitch"] - pitch)[fixed] ** 2)) < 0.40
        assert np.median(np.abs(x["time_offset"] - late)) < 1e-3
    # Doppler at the rover only
    moving = _with_doppler(inputs["rover"], inputs["eph"], zim2_ref)
    rover2, base2, heading2, _ = drive.vehicle(moving, inputs["base"], inputs["eph"], zim2_ref, zimm_ref, 1.0, True, 0.004)
    y = _run(inputs, rover2, base2).extra
    fixed2 = y["fixed"].astype(bool)
    assert fixed2[5:].all() and np.sqrt(np.mean(_turn(y["heading"], heading2)[fixed2] ** 2)) < 0.20
    # 4 ms at 15 m/s are 6 cm, across the vector 3.4 degrees: without the correction
    way, known = way_between(sol.epochs, sol.xyz - x["baseline"], x["time_offset"], base, inputs["eph"])
    raw = direction(x["baseline"] + way, sol.cov, sol.xyz)["heading"]
    assert known.all() and np.sqrt(np.mean(_turn(raw, heading)[fixed] ** 2)) > 2.0


def test_velocity_unknown(inputs):
    """Neither Doppler nor a short interval: the way between the measurements is not known, a message tells it."""
    late = inputs["rover"].select()
    y = late.systems["G"]
    y.values = y.values.copy()
    # a clock that is 0.5 ms behind: only the message is tested
    for j, c in enumerate(y.codes):
        if c[0] == "C":
            y.values[:, j] -= 299792.458 / 2
        elif c[0] == "L":
            y.values[:, j] -= {"1": 1575.42e3, "2": 1227.60e3, "5": 1176.45e3}[c[1]] / 2
    with pytest.warns(UserWarning, match="velocity of the base"):
        _run(inputs, late)


@pytest.mark.parametrize("frequencies", [1, 2])
def test_start_position_does_not_matter(inputs, zimm_ref, zim2_ref, frequencies):
    """Kinematic rover, base at rest: an a priori position kilometres away, as after 30 s of flight, gave
    heights that were wrong by 15 cm per kilometre in the first epoch."""
    def run(start):
        return relative(inputs["rover"], inputs["base"], inputs["eph"], zimm_ref, inputs["antex"],
                        RelativeConfig(systems="G", mode="kinematic", frequencies=frequencies, estimate_ionosphere=False,
                                       estimate_troposphere=False), initial_position=start)

    near, far = run(zim2_ref), run(zim2_ref + np.array([-1500.0, 2000.0, 800.0]))
    assert np.nanmax(np.abs(near.info["float_xyz"] - far.info["float_xyz"])) < 0.002
    assert np.nanmax(np.abs(near.xyz - far.xyz)) < 0.002


def test_fast_rover_and_base_at_rest(inputs, zimm_ref, zim2_ref):
    """450 m from epoch to epoch: the height must not suffer."""
    drive = _drive()
    rover, _, _, _ = drive.vehicle(inputs["rover"], inputs["base"], inputs["eph"], zim2_ref, zimm_ref, 1.0)
    sol = relative(rover, inputs["base"], inputs["eph"], zimm_ref, inputs["antex"], RelativeConfig(systems="G", mode="kinematic"))
    _, t = drive.move(inputs["rover"], inputs["eph"], zim2_ref, lambda s: np.repeat(zim2_ref[None], np.size(s), axis=0))
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(zimm_ref))
    east, north, _ = drive.way(t)
    want = np.stack([east, north, np.zeros_like(east)], axis=1) + drive.antenna(t, 1.0)[0]
    got = np.array([ecef_to_enu(x - zimm_ref, lat, lon) for x in sol.xyz])
    fixed = sol.extra["fixed"].astype(bool)
    error = (got - want)[fixed]
    assert fixed.mean() > 0.5 and np.all(np.sqrt(np.mean(error ** 2, axis=0)) < [0.010, 0.012, 0.030])


def test_command(data, tmp_path, capsys):
    out = tmp_path / "heading.csv"
    args = ["relative", str(data / ROVER), str(data / BASE), "--nav", str(data / "brdc1000.24n.gz"), "--antex",
            str(data / "igs20_sample.atx.gz"), "--interval", "300", "--troposphere", "niell", "--moving-base"]
    assert cli.main(args + ["--length", "18.768", "--out", str(out)]) == 0
    assert "vector between the moving antennas" in capsys.readouterr().out
    assert ",heading,pitch," in out.read_text().splitlines()[0]
    assert cli.main(args + ["--base-position", "1", "2", "3"]) == 2
    assert cli.main([a for a in args if a != "--moving-base"] + ["--length", "18.768"]) == 2
