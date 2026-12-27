"""Velocity from Doppler observations."""

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.constants import C
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic, enu_to_ecef
from pygnsslab.gnss import frequency
from pygnsslab.io.rinex_obs import SystemObs
from pygnsslab.models.satellite import sagnac_rotate
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.solution import PositionSolution
from pygnsslab.positioning.velocity import VelocityConfig, doppler_velocity

NAV = "brdc1000.24n.gz"
OBS = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"


@pytest.fixture(scope="module")
def moving(data, zimm_ref):
    """Observations of a receiver that moves with a known velocity: Doppler
    from differences of the simulated pseudorange over a tenth of a second."""
    eph = BroadcastEphemeris(io.read_rinex_nav(data / NAV))
    obs = io.read_rinex_obs(data / OBS).select(systems="G", end="2024-04-09T00:15:00")
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(zimm_ref))
    velocity, drift = enu_to_ecef(np.array([12.0, -20.0, 0.5]), lat, lon), 35.0          # m/s
    s = obs.systems["G"]
    sats = [str(v) for v in s.sats]

    def pseudorange(t, seconds):
        r, tau = zimm_ref + velocity * seconds, np.full(len(sats), 0.075)
        for _ in range(4):
            pos, clk = eph.state(sats, t, seconds - tau)
            rho = np.linalg.norm(sagnac_rotate(pos, tau) - r, axis=1)
            tau = rho / C
        return rho - C * clk + drift * seconds

    rate = np.array([(pseudorange(t, 0.05) - pseudorange(t, -0.05)) / 0.1 for t in obs.epochs])
    doppler = -rate[s.epoch_idx, s.sat_idx]
    values = np.column_stack([s.values, doppler * frequency("G", "1") / C, doppler * frequency("G", "2") / C])
    more = np.zeros((s.epoch_idx.size, 2), dtype=s.lli.dtype)
    obs.systems["G"] = SystemObs("G", list(s.codes) + ["D1C", "D2W"], s.sats, s.epoch_idx, s.sat_idx, values,
                                 np.hstack([s.lli, more]), np.hstack([s.ssi, more]))
    return obs, eph, velocity, drift


def _position(obs, xyz):
    sol = PositionSolution(obs.epochs, "spp")
    sol.xyz[:] = xyz
    return sol


def test_velocity_and_clock_drift(moving, zimm_ref):
    obs, eph, velocity, drift = moving
    sol = doppler_velocity(obs, eph, _position(obs, zimm_ref), VelocityConfig(systems="G"))
    x = sol.extra
    assert np.isfinite(x["speed"]).all() and np.abs(x["velocity"] - velocity).max() < 1e-3
    assert np.abs(x["clock_drift"] - drift).max() < 1e-3
    assert x["speed"][0] == pytest.approx(np.hypot(12.0, 20.0), abs=1e-3)
    assert x["course"][0] == pytest.approx(np.degrees(np.arctan2(12.0, -20.0)) % 360.0, abs=0.01)
    assert x["velocity_up"][0] == pytest.approx(0.5, abs=2e-3)
    # an error of the position of 10 m is of no importance
    off = doppler_velocity(obs, eph, _position(obs, zimm_ref + np.array([6.0, 6.0, 5.0])), VelocityConfig(systems="G"))
    assert np.abs(off.extra["velocity"] - velocity).max() < 0.005
    assert "horizontal speed from Doppler: median 23.3" in off.summary()


def test_wrong_observations_are_left_out(moving, zimm_ref):
    obs, eph, velocity, _ = moving
    bad = obs.select()
    s = bad.systems["G"]
    s.values = s.values.copy()
    row = np.where(s.epoch_idx == 5)[0][2]
    s.values[row, s.codes.index("D1C")] += 60.0                     # 11 m/s
    s.values[s.epoch_idx == 7, s.codes.index("D2W")] = np.nan       # one band only
    s.values[s.epoch_idx == 9, s.codes.index("D1C")] = 0.0          # zero: missing
    sol = doppler_velocity(bad, eph, _position(bad, zimm_ref), VelocityConfig(systems="G"))
    assert np.abs(sol.extra["velocity"] - velocity).max() < 1e-3


def test_epochs_without_velocity(moving, zimm_ref):
    obs, eph, _, _ = moving
    sol = _position(obs, zimm_ref)
    sol.xyz[3] = np.nan
    doppler_velocity(obs, eph, sol, VelocityConfig(systems="G", min_sats=5))
    assert list(np.where(~np.isfinite(sol.extra["speed"]))[0]) == [3]
    doppler_velocity(obs, eph, sol, VelocityConfig(systems="G", min_sats=40))
    assert not np.isfinite(sol.extra["speed"]).any() and "Doppler" not in sol.summary()
    plain = obs.select()
    s = plain.systems["G"]
    plain.systems["G"] = SystemObs("G", list(s.codes[:-2]), s.sats, s.epoch_idx, s.sat_idx, s.values[:, :-2], s.lli[:, :-2], s.ssi[:, :-2])
    with pytest.raises(ValueError, match="no Doppler"):
        doppler_velocity(plain, eph, sol)


def test_pipeline_cli_and_file(moving, data, tmp_path, capsys, zimm_ref):
    obs, _, velocity, _ = moving
    sol = pipeline.spp_files(obs, data / NAV, pipeline.SPPConfig(systems="G"), velocity=True)
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(zimm_ref))
    enu = np.array([ecef_to_enu(v, lat, lon) for v in sol.extra["velocity"][sol.valid]])
    assert np.abs(enu - [12.0, -20.0, 0.5]).max() < 0.02            # positions good to some metres
    io.write_rinex_obs(obs, tmp_path / "car.rnx")
    out = tmp_path / "car.csv"
    assert cli.main(["spp", str(tmp_path / "car.rnx"), "--nav", str(data / NAV), "--systems", "G", "--velocity", "--out", str(out)]) == 0
    assert "horizontal speed from Doppler" in capsys.readouterr().out
    head = out.read_text().splitlines()[0].split(",")
    assert {"velocity_east", "velocity_north", "velocity_up", "speed", "course"} <= set(head)
