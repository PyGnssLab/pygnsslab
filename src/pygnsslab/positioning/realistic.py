"""Realistic standard deviation of a static position.

The covariance matrix of the filter is right if the errors of all epochs are independent.  They are not: a reflection stays for
minutes, errors of the troposphere, the orbits and the clocks for hours.  The formal standard deviation becomes smaller with the
square root of the number of epochs, the real error does not.  After a day the errors are four to nine times as large.

The realistic covariance has two parts:

* the formal one, multiplied by ``correlation_time / interval``: all epochs within the correlation time have the information of one;
* slow errors with a size of some millimetres in east, north and up, which lose weight only over hours:
  ``slow ** 2 / (1 + duration / slow_time)``.

The position itself does not change.  The five numbers were found with 39 station-days and checked with other stations and
days (``studies/static_sigma``).  They describe PPP with two frequencies and final products, at stations with a good
antenna; they are not made for simple receivers or a bad place.

References
----------
* Schön and Brunner (2008), doi:10.1007/s00190-008-0211-3

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Tuple

import numpy as np

from ..coords import ecef_to_geodetic, enu_rotation


@dataclass(frozen=True)
class ErrorModel:
    """Size and duration of the errors that the filter does not know."""

    #: time over which the errors of code and phase stay the same [s]
    correlation_time: float = 150.0
    #: slow errors in east, north and up of a short session [m], and the time in which they lose half of their variance [s]
    slow: Tuple[float, float, float] = (0.0021, 0.0034, 0.0064)
    slow_time: float = 11.0 * 3600.0
    #: the slow errors do not become smaller after this time [s]; longer sessions were not tested
    longest: float = 86400.0


def realistic_covariance(cov, position, duration: float, interval: float, model: ErrorModel = ErrorModel()) -> np.ndarray:
    """Covariance matrix (Earth-fixed) [m^2] of a static position with errors that last.

    Parameters
    ----------
    cov : formal covariance matrix, Earth-fixed [m^2]
    position : ECEF position [m]
    duration : length of the session [s]
    interval : sampling interval of the epochs in the filter [s]
    """
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(np.asarray(position, dtype=float)))
    to_enu = enu_rotation(lat, lon)
    epochs = max(1.0, model.correlation_time / interval) if interval > 0.0 else 1.0
    slow = np.asarray(model.slow, dtype=float) ** 2 / (1.0 + min(duration, model.longest) / model.slow_time)
    return epochs * np.asarray(cov, dtype=float) + to_enu.T @ np.diag(slow) @ to_enu
