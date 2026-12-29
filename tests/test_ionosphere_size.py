"""Baselines: what is assumed about the size of the atmosphere."""

import copy
from dataclasses import replace

import numpy as np
import pytest

from pygnsslab import io
from pygnsslab.atmosphere import DelayGradient, delay_gradient
from pygnsslab.constants import C
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.relative import RelativeConfig, relative, zenith_delay_sigma

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"


@pytest.fixture(scope="module")
def inputs(data):
    return (io.read_rinex_obs(data / ROVER), io.read_rinex_obs(data / BASE), BroadcastEphemeris(io.read_rinex_nav(data / "brdc1000.24n.gz")),
            io.read_antex(data / "igs20_sample.atx.gz"))


@pytest.fixture(scope="module")
def gradient(inputs):
    return delay_gradient(inputs[1], inputs[2], systems="G")


def _seconds(epochs):
    return (epochs - epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9


def test_gradient_of_a_station(inputs, gradient):
    assert np.isfinite(gradient.ppm).sum() >= 5 and (gradient.pairs[np.isfinite(gradient.ppm)] >= 25).all()
    assert 0.2 < gradient.median < 3.0                      # mm/km, at night
    # both receivers in Zimmerwald see the same ionosphere
    other = delay_gradient(inputs[0], inputs[2], inputs[1].header.approx_position, systems="G")
    assert other.median == pytest.approx(gradient.median, rel=0.4)


def test_gradient_grows_with_the_ionosphere(inputs, gradient):
    """An additional delay that is different for every satellite."""
    obs = copy.copy(inputs[1])
    s = obs.systems["G"]
    delay = 0.03 * np.sin(2 * np.pi * _seconds(obs.epochs)[s.epoch_idx] / 1500.0 + 1.7 * s.sat_idx)
    values, first = s.values.copy(), 1575.42e6
    for c, code in enumerate(s.codes):
        if code[:2] in ("L1", "L2"):
            f = first if code[1] == "1" else 1227.60e6
            values[:, c] -= delay * (first / f) ** 2 * f / C       # the phase becomes shorter
    obs.systems = {"G": replace(s, values=values)}
    assert delay_gradient(obs, inputs[2], systems="G").median > 1.5 * gradient.median


def test_interpolation():
    t0 = np.datetime64("2024-04-09T00:00:00", "ns")
    at = lambda *m: t0 + np.array(m).astype("timedelta64[m]")  # noqa: E731
    g = DelayGradient(at(15, 30, 45), np.array([1.0, np.nan, 3.0]), np.array([40, 3, 40]))
    assert np.allclose(g.at(at(0, 15, 30, 60)), [1.0, 1.0, 2.0, 3.0]) and g.median == 2.0
    empty = DelayGradient(at(15), np.array([np.nan]), np.array([0]))
    assert np.allclose(empty.at(at(0, 5), 3.0), 3.0) and np.isnan(empty.median)


def test_short_data_give_no_gradient(inputs):
    short = inputs[1].select(end=inputs[1].epochs[8])
    assert not np.isfinite(delay_gradient(short, inputs[2], systems="G").ppm).any()


def test_zenith_delay_sigma():
    assert zenith_delay_sigma(0.0) == pytest.approx(0.003)
    assert zenith_delay_sigma(10e3) == pytest.approx(0.010)
    assert zenith_delay_sigma(10e3, -200.0) == pytest.approx(0.016)
    assert zenith_delay_sigma(1000e3) == 0.10


def _run(inputs, **kw):
    rover, base, eph, antex = inputs
    end = rover.epochs[119]
    return relative(rover.select(end=end), base.select(end=end), eph, base.header.approx_position, antex,
                    RelativeConfig(mode="kinematic", systems="G", estimate_ionosphere=True, **kw))


def test_measured_and_learned_size_in_a_baseline(inputs):
    sol = _run(inputs, iono_sigma_ppm="auto", iono_auto_factor=2.0, iono_adaptive=True, zwd_sigma=None)
    start, learned = sol.info["ionosphere_ppm_start"], sol.info["ionosphere_ppm"]
    expected = delay_gradient(inputs[1].select(end=inputs[0].epochs[119]), inputs[2], systems="G").at(sol.epochs)
    assert np.allclose(start, np.clip(2.0 * expected, 0.3, 9.0))
    ok = np.isfinite(learned)
    assert ok.any() and (learned[ok] <= start[ok] + 1e-9).all() and (learned[ok] >= 0.1 * start[ok] - 1e-9).all()
    assert sol.extra["fixed"].mean() > 0.5
    # nothing of this without the options
    assert not {"ionosphere_ppm", "ionosphere_ppm_start"} & set(_run(inputs).info)


def test_unknown_word(inputs):
    with pytest.raises(ValueError, match="iono_sigma_ppm"):
        _run(inputs, iono_sigma_ppm="automatic")
