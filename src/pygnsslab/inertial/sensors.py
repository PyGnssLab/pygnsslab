"""Error models of inertial sensors.

The noise of an IMU is described by the standard deviation that it causes in the integrated angle and
velocity after one hour (angle and velocity random walk), and by its biases: a
constant part that is different after every start, and a part that changes slowly.

References
----------
* El-Sheimy et al. (2008), doi:10.1109/TIM.2007.908635
* Groves (2013)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple, Union

import numpy as np

from ..io.imu import STANDARD_GRAVITY, ImuData

DEG = np.pi / 180.0


@dataclass
class ImuNoise:
    """Accuracy of an IMU in the units of the data sheets."""

    #: angle random walk [deg/sqrt(h)]; noise density in deg/s/sqrt(Hz) times 60
    angle_random_walk: float
    #: velocity random walk [m/s/sqrt(h)]; noise density in micro-g/sqrt(Hz) times 5.9e-4
    velocity_random_walk: float
    #: slow changes of the biases, standard deviation: gyroscopes [deg/h], accelerometers [mg]
    gyro_bias: float
    accel_bias: float
    #: constant biases after a start, standard deviation: gyroscopes [deg/h], accelerometers [mg]
    gyro_start: float
    accel_start: float
    #: time in which the slow part of the biases changes [s]
    correlation_time: float = 1000.0

    def si(self) -> Tuple[float, float, float, float, float, float]:
        """Noise densities [rad/sqrt(s), m/s/sqrt(s)] and biases [rad/s, m/s^2]."""
        h, mg = DEG / 3600.0, 1e-3 * STANDARD_GRAVITY
        return (self.angle_random_walk * DEG / 60.0, self.velocity_random_walk / 60.0,
                self.gyro_bias * h, self.accel_bias * mg, self.gyro_start * h, self.accel_start * mg)


#: typical values of a class of sensors in a vehicle.  Vibrations and scale factors act like noise, so these numbers are larger than those of data sheets.
GRADES: Dict[str, ImuNoise] = {
    "consumer": ImuNoise(1.5, 0.3, 60.0, 1.0, 3600.0, 50.0),
    "industrial": ImuNoise(0.6, 0.1, 20.0, 0.3, 500.0, 5.0),
    "tactical": ImuNoise(0.1, 0.05, 1.0, 0.1, 10.0, 3.0),
    "navigation": ImuNoise(0.005, 0.02, 0.01, 0.03, 0.05, 0.5),
}


def imu_noise(value: Union[str, ImuNoise]) -> ImuNoise:
    """An :class:`ImuNoise`, or the one of a class of sensors (:data:`GRADES`)."""
    if isinstance(value, str):
        if value not in GRADES:
            raise ValueError(f"unknown IMU class {value!r}; available: {', '.join(GRADES)}, or an ImuNoise")
        return GRADES[value]
    return value


def allan_deviation(imu: ImuData, times=None) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Allan deviation of measurements at rest.

    Returns the averaging times [s] and the overlapping Allan deviations (n, 3) of the
    angular rate [rad/s] and of the specific force [m/s^2].  Where the curve falls with
    the square root of the time, its value at 1 s is the noise density [rad/sqrt(s), m/s/sqrt(s)]; the
    lowest value shows the stability of the bias.
    """
    n, dt = imu.n_epochs, 1.0 / imu.rate
    if n < 100:
        raise ValueError("too few measurements for an Allan deviation")
    if times is None:
        times = np.geomspace(10.0 * dt, n * dt / 9.0, 30)
    m = np.unique(np.clip(np.rint(np.asarray(times) / dt).astype(int), 1, (n - 1) // 2))
    out = []
    for x in (imu.gyro, imu.accel):
        s = np.vstack([np.zeros(3), np.cumsum(x - x.mean(axis=0), axis=0)])
        out.append(np.array([np.sqrt(np.mean((s[2 * k:] - 2.0 * s[k:-k] + s[:-2 * k]) ** 2, axis=0) / 2.0) / k for k in m]))
    return m * dt, out[0], out[1]
