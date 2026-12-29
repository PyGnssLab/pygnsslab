"""Realistic standard deviations of static positions."""

import numpy as np
import pytest

from pygnsslab.coords import ecef_to_geodetic, enu_rotation
from pygnsslab.positioning.realistic import ErrorModel, realistic_covariance

PLACE = np.array([4331300.0, 567537.0, 4633133.0])


def _enu(cov):
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(PLACE))
    r = enu_rotation(lat, lon)
    return r @ cov @ r.T


def test_two_parts():
    model = ErrorModel(correlation_time=120.0, slow=(0.001, 0.002, 0.004), slow_time=3600.0)
    slow = np.diag([1e-6, 4e-6, 16e-6])
    # no time has passed: the slow errors have their full size
    assert np.allclose(_enu(realistic_covariance(np.zeros((3, 3)), PLACE, 0.0, 30.0, model)), slow, atol=1e-15)
    # after the slow time half of the variance is left
    assert np.allclose(_enu(realistic_covariance(np.zeros((3, 3)), PLACE, 3600.0, 30.0, model)), slow / 2.0, atol=1e-15)
    formal = np.diag([1.0, 2.0, 3.0]) * 1e-8
    added = realistic_covariance(formal, PLACE, 3600.0, 30.0, model) - realistic_covariance(np.zeros((3, 3)), PLACE, 3600.0, 30.0, model)
    assert np.allclose(added, 4.0 * formal)                # four epochs share the information of one


def test_it_does_not_depend_on_the_sampling_interval():
    """Ten times as many epochs make the formal variance ten times smaller, the errors stay as they are."""
    formal = np.diag([1.0, 2.0, 3.0]) * 1e-6
    a, b = (realistic_covariance(formal * step / 30.0, PLACE, 7200.0, step) for step in (30.0, 3.0))
    assert np.allclose(a, b)


def test_sparse_data_and_long_sessions():
    formal = np.diag([1.0, 2.0, 3.0]) * 1e-6
    sparse = realistic_covariance(formal, PLACE, 7200.0, 900.0)
    assert (np.linalg.eigvalsh(sparse - formal) > 0).all()  # never smaller than the formal one
    assert np.allclose(realistic_covariance(formal, PLACE, 86400.0, 30.0), realistic_covariance(formal, PLACE, 10 * 86400.0, 30.0))
    assert np.sqrt(np.diag(_enu(realistic_covariance(formal * 0, PLACE, 86400.0, 30.0)))) == pytest.approx([1.2e-3, 1.9e-3, 3.6e-3], abs=1e-4)
