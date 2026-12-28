"""Inertial navigation and its combination with GNSS.

An inertial measurement unit (IMU) measures rotation and acceleration many times per second and needs no
satellites, but its errors grow quickly.  Together with GNSS it gives position, velocity
and attitude without interruptions:

* :func:`gnss_ins`: positions of any engine with an IMU (loose coupling)
* :class:`InertialMotion`: an IMU inside the filter that resolves the ambiguities (tight coupling);
  :func:`pygnsslab.pipeline.ins_files` does everything from the files
"""

from .alignment import AlignmentError
from .coupled import InsConfig, gnss_ins
from .sensors import GRADES, ImuNoise, allan_deviation
from .simulation import simulate_imu
from .tight import InertialMotion

__all__ = ["AlignmentError", "GRADES", "ImuNoise", "InertialMotion", "InsConfig", "allan_deviation", "gnss_ins", "simulate_imu"]
