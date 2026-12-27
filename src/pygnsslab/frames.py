"""Terrestrial reference frames: transformation between ITRF and ETRF
realisations, and coordinates at another epoch.

Positions computed with GNSS refer to the frame of the orbits (IGS20, that is
ITRF2020, since 27 November 2022) and to the epoch of the observations.  In
Europe coordinates are usually wanted in ETRS89, which moves with the stable
part of the Eurasian plate: a realisation ETRFyy differs from the ITRF by a
translation and by a rotation that grows by about 2.5 cm per year.

A transformation has seven parameters and their rates (position vector
convention)::

    x_2 = x_1 + T + D x_1 + R x_1,     P(t) = P(2015.0) + P' (t - 2015.0)
    v_2 = v_1 + T' + D' x_1 + R' x_1

The parameters are those of the EPSG Geodetic Parameter Dataset (codes in
:data:`PARAMETERS`), all from ITRF2020; other pairs are combined from two of
them.  The IGS realisations are aligned to the ITRF of the same number and are
treated as equal to it (:data:`ALIASES`).

Other frames, for example a national datum, are added as :class:`Similarity`, or as
any object with the same two methods, in :data:`pygnsslab.extensions.frames`;
velocity fields that are better than the motion of a rigid plate in
:data:`pygnsslab.extensions.velocity_fields`.

References
----------
* Altamimi et al. (2023a), doi:10.1007/s00190-023-01738-w
* Altamimi and Collilieux (2024), http://etrs89.ensg.ign.fr/pub/EUREF-TN-1-Mar-04-2024.pdf
* EPSG, https://epsg.org
* Altamimi et al. (2023b), doi:10.1029/2023GL106373

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np

from . import extensions, gtime

_REFERENCE_EPOCH = 2015.0
_MAS = np.pi / 180.0 / 3600.0 / 1000.0

#: frame -> (EPSG code of the transformation between it and ITRF2020, parameters from ITRF2020 at
#: 2015.0, rates per year); T [mm], D [1e-9], R [mas]
PARAMETERS: Dict[str, Tuple[Optional[int], Tuple[float, ...], Tuple[float, ...]]] = {
    "ITRF2020": (None, (0.0,) * 7, (0.0,) * 7),
    "ITRF2014": (9991, (-1.4, -0.9, 1.4, -0.42, 0.0, 0.0, 0.0), (0.0, -0.1, 0.2, 0.0, 0.0, 0.0, 0.0)),
    "ITRF2008": (9992, (0.2, 1.0, 3.3, -0.29, 0.0, 0.0, 0.0), (0.0, -0.1, 0.1, 0.03, 0.0, 0.0, 0.0)),
    "ITRF2005": (9993, (2.7, 0.1, -1.4, 0.65, 0.0, 0.0, 0.0), (0.3, -0.1, 0.1, 0.03, 0.0, 0.0, 0.0)),
    "ITRF2000": (9994, (-0.2, 0.8, -34.2, 2.25, 0.0, 0.0, 0.0), (0.1, 0.0, -1.7, 0.11, 0.0, 0.0, 0.0)),
    "ITRF97": (9995, (6.5, -3.9, -77.9, 3.98, 0.0, 0.0, 0.36), (0.1, -0.6, -3.1, 0.12, 0.0, 0.0, 0.02)),
    "ITRF96": (9996, (6.5, -3.9, -77.9, 3.98, 0.0, 0.0, 0.36), (0.1, -0.6, -3.1, 0.12, 0.0, 0.0, 0.02)),
    "ITRF94": (9997, (6.5, -3.9, -77.9, 3.98, 0.0, 0.0, 0.36), (0.1, -0.6, -3.1, 0.12, 0.0, 0.0, 0.02)),
    "ETRF2020": (10573, (0.0, 0.0, 0.0, 0.0, 2.236, 13.494, -19.578), (0.0, 0.0, 0.0, 0.0, 0.086, 0.519, -0.753)),
    "ETRF2014": (10587, (-1.4, -0.9, 1.4, -0.42, 2.21, 13.806, -20.02), (0.0, -0.1, 0.2, 0.0, 0.085, 0.531, -0.77)),
    "ETRF2000": (10586, (53.8, 51.8, -82.2, 2.25, 2.106, 12.74, -20.592), (0.1, 0.0, -1.7, 0.11, 0.081, 0.49, -0.792)),
}

#: names of equal frames
ALIASES: Dict[str, str] = {
    "IGS20": "ITRF2020", "IGB20": "ITRF2020", "IGC20": "ITRF2020",
    "IGS14": "ITRF2014", "IGB14": "ITRF2014",
    "IGS08": "ITRF2008", "IGB08": "ITRF2008",
    "IGS05": "ITRF2005",
}

#: rotation of the tectonic plates in ITRF2020 [mas/yr] about the X, Y and Z
#: axis (ITRF2020 plate motion model, https://doi.org/10.1029/2023GL106373)
PLATES: Dict[str, Tuple[float, float, float]] = {
    "AMUR": (-0.131, -0.551, 0.837),
    "ANTA": (-0.269, -0.312, 0.678),
    "ARAB": (1.129, -0.146, 1.438),
    "AUST": (1.487, 1.175, 1.223),
    "CARB": (0.207, -1.422, 0.726),
    "EURA": (-0.085, -0.519, 0.753),
    "INDI": (1.137, 0.013, 1.444),
    "NAZC": (-0.327, -1.561, 1.605),
    "NOAM": (0.045, -0.666, -0.098),
    "NUBI": (0.090, -0.585, 0.717),
    "PCFC": (-0.404, 1.021, -2.154),
    "SOAM": (-0.261, -0.282, -0.157),
    "SOMA": (-0.081, -0.719, 0.864),
}


def frame_name(name: str) -> str:
    """Name of the ITRF or ETRF realisation, e.g. ``"IGS20"`` -> ``"ITRF2020"``."""
    key = str(name).upper().replace(" ", "")
    key = ALIASES.get(key, key)
    if key in PARAMETERS:
        return key
    try:
        extensions.frames.get(name)
    except ValueError:
        known = ", ".join(list(PARAMETERS) + ["IGS20", "IGS14", "IGS08"] + extensions.frames.names())
        raise ValueError(f"unknown reference frame {name!r} (known: {known})") from None
    return str(name)


def decimal_year(epoch) -> float:
    """Decimal year of an epoch; numbers are taken as decimal years."""
    if isinstance(epoch, (int, float, np.integer, np.floating)):
        return float(epoch)
    if isinstance(epoch, str) and epoch.replace(".", "", 1).isdigit() and len(epoch.split(".")[0]) == 4:
        return float(epoch)
    t = np.datetime64(gtime.to_datetime64(epoch), "ns")
    year = t.astype("datetime64[Y]")
    start, end = (np.datetime64(y, "ns") for y in (year, year + np.timedelta64(1, "Y")))
    return 1970 + int(year.astype(int)) + float((t - start) / (end - start))


def _matrix(p) -> np.ndarray:
    """Matrix ``D + R`` of scale [1e-9] and rotations [mas]."""
    d, (rx, ry, rz) = p[3] * 1e-9, np.asarray(p[4:7]) * _MAS
    return np.array([[d, -rz, ry], [rz, d, -rx], [-ry, rx, d]])


def _from_itrf2020(frame: str, xyz: np.ndarray, year: float, velocity, inverse: bool):
    if frame not in PARAMETERS:
        own = extensions.frames.get(frame)
        return (own.to_itrf2020 if inverse else own.from_itrf2020)(xyz, year, velocity)
    _, value, rate = PARAMETERS[frame]
    return _similarity(value, rate, _REFERENCE_EPOCH, xyz, year, velocity, inverse)


def _similarity(value, rate, epoch: float, xyz: np.ndarray, year: float, velocity, inverse: bool):
    value, rate = np.asarray(value, dtype=float), np.asarray(rate, dtype=float)
    now = value + rate * (year - epoch)
    m, mr = _matrix(now), _matrix(rate)
    if inverse:
        out = np.linalg.solve(np.eye(3) + m, (xyz - now[:3] * 1e-3).T).T
        v = None if velocity is None else velocity - rate[:3] * 1e-3 - out @ mr.T
    else:
        out = xyz + now[:3] * 1e-3 + xyz @ m.T
        v = None if velocity is None else velocity + rate[:3] * 1e-3 + xyz @ mr.T
    return out, v


class Similarity:
    """A reference frame given by a Helmert transformation.

    Parameters
    ----------
    parameters : from ``base`` to this frame at ``epoch``: three translations
        [mm], scale [1e-9], three rotations [mas]
    rates : their change per year
    base : frame the parameters start from (any known frame)
    convention : of the rotations: ``"position_vector"`` (IERS) or
        ``"coordinate_frame"`` (opposite sign)
    """

    def __init__(self, parameters, rates=(0.0,) * 7, epoch: float = _REFERENCE_EPOCH, base: str = "ITRF2020",
                 convention: str = "position_vector"):
        if convention not in ("position_vector", "coordinate_frame"):
            raise ValueError("convention must be 'position_vector' or 'coordinate_frame'")
        sign = np.array([1.0] * 4 + [1.0 if convention == "position_vector" else -1.0] * 3)
        self.parameters, self.rates = (sign * np.asarray(v, dtype=float) for v in (parameters, rates))
        self.epoch, self.base = decimal_year(epoch), base

    def from_itrf2020(self, xyz, year: float, velocity=None):
        x, v = _from_itrf2020(frame_name(self.base), np.asarray(xyz, dtype=float), year, velocity, inverse=False)
        return _similarity(self.parameters, self.rates, self.epoch, x, year, v, inverse=False)

    def to_itrf2020(self, xyz, year: float, velocity=None):
        x, v = _similarity(self.parameters, self.rates, self.epoch, np.asarray(xyz, dtype=float), year, velocity, inverse=True)
        return _from_itrf2020(frame_name(self.base), x, year, v, inverse=True)


def plate_velocity(xyz, plate) -> np.ndarray:
    """Velocity [m/yr] in ITRF2020 of a point that moves with a tectonic
    plate (:data:`PLATES`, e.g. ``"EURA"``), or in an own velocity field: a
    function or a name of :data:`pygnsslab.extensions.velocity_fields`.

    Near plate boundaries (all of Turkey, Greece, Italy ...) and for the height
    the real motion is different.
    """
    key = str(plate).upper()
    if key not in PLATES:
        try:
            field = extensions.velocity_fields.resolve(plate)
        except ValueError:
            known = ", ".join(list(PLATES) + extensions.velocity_fields.names())
            raise ValueError(f"unknown plate {plate!r} (known: {known})") from None
        return np.asarray(field(np.asarray(xyz, dtype=float)), dtype=float)
    return np.cross(np.asarray(PLATES[key]) * _MAS, np.asarray(xyz, dtype=float))


def transform(xyz, source: str, target: str, epoch, velocity=None, plate=None, target_epoch=None):
    """Coordinates in another reference frame, and at another epoch.

    Parameters
    ----------
    xyz : Earth-fixed coordinates [m], (3,) or (n, 3)
    source, target : frames, e.g. ``"IGS20"`` and ``"ETRF2000"``
    epoch : epoch of the coordinates (date or decimal year)
    velocity : velocity in the source frame [m/yr], same shape as ``xyz``
    plate : use the velocity of this tectonic plate, or of an own velocity
        field, instead (:func:`plate_velocity`)
    target_epoch : epoch the result shall refer to; needs a velocity.
        Default: ``epoch``

    Returns the coordinates and the velocity in the target frame (``None`` if
    none was given).
    """
    a, b = frame_name(source), frame_name(target)
    x = np.asarray(xyz, dtype=float)
    year = decimal_year(epoch)
    if velocity is not None and plate is not None:
        raise ValueError("give either a velocity or a plate")
    v = None if velocity is None else np.broadcast_to(np.asarray(velocity, dtype=float), x.shape)
    x20, v20 = _from_itrf2020(a, x, year, v, inverse=True)
    if plate is not None:
        v20 = plate_velocity(x20, plate)
    if target_epoch is not None:
        end = decimal_year(target_epoch)
        if v20 is None:
            if end != year:
                raise ValueError("coordinates at another epoch need a velocity or a plate")
        else:
            x20 = x20 + v20 * (end - year)
        year = end
    return _from_itrf2020(b, x20, year, v20, inverse=False)
