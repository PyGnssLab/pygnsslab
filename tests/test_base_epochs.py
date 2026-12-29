"""Baselines with a rover that measures more often than the base station."""

import numpy as np
import pytest

from pygnsslab import io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning import base_epochs
from pygnsslab.positioning.observables import select_signals
from pygnsslab.positioning.ppp import _thin
from pygnsslab.positioning.relative import RelativeConfig, _Station, _troposphere, relative
from pygnsslab.preprocess.cycle_slip import detect_cycle_slips

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


@pytest.fixture(scope="module")
def inputs(data):
    base = io.read_rinex_obs(data / BASE)
    return dict(rover=io.read_rinex_obs(data / ROVER), base=base, thin=base.select(interval=60.0),
                eph=BroadcastEphemeris(io.read_rinex_nav(data / "brdc1000.24n.gz")), antex=io.read_antex(data / "igs20_sample.atx.gz"))


def _run(inputs, base, position, **kw):
    return relative(inputs["rover"], base, inputs["eph"], position, inputs["antex"], RelativeConfig(mode="kinematic", **kw))


def test_covered():
    t = np.datetime64("2024-04-09T00:00:00", "ns")
    s = lambda *x: t + (np.array(x) * 1e9).astype("timedelta64[ns]")  # noqa: E731
    rover, base = s(-0.2, 0, 0.2, 0.8, 1.0, 1.4, 3.4, 4.0, 4.2), s(0, 1, 2, 4)
    assert base_epochs.covered(rover, base, "interpolate", 1.5).tolist() == [False, True, True, True, True, True, False, True, False]
    assert base_epochs.covered(rover, base, "last", 1.5).tolist() == [False] + [True] * 8
    assert base_epochs.covered(rover, base, "last", 0.5).tolist() == [False, True, True, False, True, True, False, True, True]
    assert not base_epochs.covered(rover, base[:0], "last", 1.0).any()
    noise = base_epochs.carry_noise(s(0, 0.5, 1.0), s(0, 1, 2), "last", 1e-3)
    assert np.allclose(noise, [0, 0.5e-3, 0])
    assert np.allclose(base_epochs.carry_noise(s(0, 1, 1.5, 2), s(0, 1, 2), "interpolate", 1e-3), [0, 0, 0.2e-3, 0])


def _carried(inputs, position, base, epochs, method, max_age=90.0):
    sig = select_signals(base, "G", ("1", "2"), require_phase=True)
    station = _Station(base, None, RelativeConfig())

    def delay(spos, t):
        rho, _, az, el, llh = station.geometry(position, spos, np.zeros(3))
        return rho + _troposphere(None, t, llh, el, az)[0]

    found = detect_cycle_slips(base.epochs, sig.code, sig.phase, sig.lli, sig.freq)
    return base_epochs.carry(base.epochs, [sig], [found], epochs, inputs["eph"], delay, method, max_age)[0]


@pytest.mark.parametrize("method, limit", [("interpolate", 0.016), ("last", 0.03)])
def test_computed_observations_agree_with_the_real_ones(inputs, zimm_ref, method, limit):
    """30 s from the next epoch of the base station: mostly the clocks of the GPS satellites (14 and 26 mm)."""
    full, thin = inputs["base"], inputs["thin"]
    epochs = full.epochs[base_epochs.covered(full.epochs, thin.epochs, method, 90.0)]
    new, slip, usable = _carried(inputs, zimm_ref, thin, epochs, method)
    true = select_signals(full, "G", ("1", "2"), require_phase=True)
    j = [list(true.sats).index(s) for s in new.sats]
    at = np.searchsorted(full.epochs, epochs)
    between = ~np.isin(epochs, thin.epochs)
    assert between.sum() == 179 + (method == "last")
    # at the epochs of the base station nothing changes
    assert np.array_equal(new.phase[~between], true.phase[at][:, j][~between], equal_nan=True)
    d = np.where(usable[:, :, None], new.phase - true.phase[at][:, j], np.nan)[between][:, :, 0]
    d -= np.nanmedian(d, axis=1)[:, None]                             # the receiver clock is common to all satellites
    assert np.isfinite(d).sum() > 1200
    assert np.sqrt(np.nanmean(d ** 2)) < limit
    code = np.where(usable[:, :, None], new.code - true.code[at][:, j], np.nan)[between][:, :, 0]
    assert np.nanstd(code - np.nanmedian(code, axis=1)[:, None]) < 2.0


@pytest.mark.parametrize("method", ["interpolate", "last"])
def test_kinematic_baseline(inputs, zimm_ref, zim2_ref, method):
    common = _run(inputs, inputs["thin"], zimm_ref)
    assert common.epochs.size == 180 and "base_epochs" not in common.info
    sol = _run(inputs, inputs["thin"], zimm_ref, base_epochs=method)
    n = 359 if method == "interpolate" else 360
    assert sol.epochs.size == n and sol.info["base_epochs"]["computed"] == n - 180
    assert sol.info["base_epochs"]["method"] == method and sol.info["base_epochs"]["max_age"] == 90.0
    fixed = sol.extra["fixed"].astype(bool)
    assert fixed[2:].all()
    e = _enu(sol.xyz, zim2_ref)[fixed]
    limit = np.array([0.009, 0.014, 0.022]) if method == "interpolate" else np.array([0.014, 0.021, 0.034])
    assert np.all(np.sqrt(np.mean(e ** 2, axis=0)) < limit)
    # the epochs of the base station are as good as without the others
    same = np.isin(sol.epochs[fixed], inputs["thin"].epochs)
    assert np.all(np.sqrt(np.mean(e[same] ** 2, axis=0)) < [0.004, 0.004, 0.01])


def test_slip_of_the_base_station_is_not_interpolated(inputs, zimm_ref, zim2_ref):
    """One cycle on L1 between two epochs of the base station: nothing is computed in between, and the satellite starts a new arc."""
    base = inputs["base"].select(interval=60.0)
    g = base.systems["G"]
    g.values = g.values.copy()
    counts = np.bincount(g.sat_idx, minlength=len(g.sats))
    s, k = int(np.argmax(counts)), 90
    rows = (g.sat_idx == s) & (g.epoch_idx >= k)
    codes = [i for i, c in enumerate(g.codes) if c.startswith("L1")]
    g.values[np.ix_(np.where(rows)[0], codes)] += 1.0
    epochs = inputs["rover"].epochs[:-1]
    new, slip, usable = _carried(inputs, zimm_ref, base, epochs, "interpolate")
    j = list(new.sats).index(str(g.sats[s]))
    at = int(np.searchsorted(epochs, base.epochs[k]))
    assert not usable[at - 1, j] and usable[at, j] and slip[at, j] and usable[at - 2, j] and usable[at + 1, j]
    sol = _run(inputs, base, zimm_ref, base_epochs="interpolate")
    fixed = sol.extra["fixed"].astype(bool)
    e = _enu(sol.xyz, zim2_ref)[fixed]
    assert fixed[2:].all() and np.abs(e[:, :2]).max() < 0.06


def test_receivers_that_measure_at_different_moments(inputs, zimm_ref, zim2_ref):
    """No common epoch at all: every second epoch of the rover, and the other half of the base station."""
    rover = inputs["rover"].select(interval=60.0)
    base = inputs["base"]
    other = _thin(base, ~np.isin(base.epochs, rover.epochs))
    assert not np.isin(rover.epochs, other.epochs).any()
    sol = relative(rover, other, inputs["eph"], zimm_ref, inputs["antex"], RelativeConfig(mode="kinematic", base_epochs="interpolate"))
    fixed = sol.extra["fixed"].astype(bool)
    assert sol.epochs.size == 179 and fixed.mean() > 0.97          # every observation of the base station is computed
    assert np.all(np.sqrt(np.mean(_enu(sol.xyz, zim2_ref)[fixed] ** 2, axis=0)) < [0.014, 0.02, 0.035])


def test_wrong_settings(inputs, zimm_ref):
    with pytest.raises(ValueError, match="base_epochs"):
        _run(inputs, inputs["thin"], zimm_ref, base_epochs="nearest")
    with pytest.raises(ValueError, match="moving base"):
        _run(inputs, inputs["thin"], None, base_epochs="last", moving_base=True)
    with pytest.raises(ValueError, match="unknown method"):
        base_epochs.carry(inputs["base"].epochs, [], [], inputs["base"].epochs, inputs["eph"], None, "common")
