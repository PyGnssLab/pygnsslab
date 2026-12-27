"""Magnetic field of the Earth: International Geomagnetic Reference Field
(IGRF-14, degree and order 13).

The potential is evaluated with the recursion of Cunningham in Cartesian
coordinates, which has no singularity at the poles (Montenbruck and Gill 2000,
section 3.2).

References
----------
* IAGA (2024), doi:10.5281/zenodo.14012302
* Beggan et al. (2026), doi:10.1186/s40623-025-02360-0
* Cunningham (1970), doi:10.1007/BF01229495
* Montenbruck and Gill (2000), doi:10.1007/978-3-642-58351-3

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from functools import lru_cache
from math import factorial

import numpy as np

from .. import gtime
from ._igrf14_coefficients import COEFFICIENTS, YEARS

_RADIUS = 6371.2e3          # reference radius of the model [m]
_DEGREE = 13


@lru_cache(maxsize=1)
def _table():
    rows = np.array([[float(v) for v in line.split()] for line in COEFFICIENTS.split("\n") if line.strip()])
    return rows[:, :2].astype(int), rows[:, 2:]


class MagneticField:
    """Main field at an epoch.

    The coefficients are interpolated linearly between the epochs of the
    model (1990 to 2030) and held constant outside.
    """

    def __init__(self, epoch):
        day = np.datetime64(gtime.to_datetime64(epoch), "D")
        start = day.astype("datetime64[Y]")
        year = 1970 + int(start.astype(int)) + float((day - start.astype("datetime64[D]")).astype(int)) / 365.25
        index, values = _table()
        size = _DEGREE + 2
        # gradient of the potential = sum over the harmonics V and W of degree
        # n + 1; the matrices hold their factors for x, y and z
        self._v = np.zeros((3, size, size))
        self._w = np.zeros((3, size, size))
        for (n, order), row in zip(index, values):
            m = abs(int(order))
            value = float(np.interp(year, YEARS, row)) * 1e-9
            # Schmidt semi-normalised to unnormalised functions
            value *= np.sqrt((2.0 if m else 1.0) * factorial(n - m) / factorial(n + m))
            c, s = (value, 0.0) if order >= 0 else (0.0, value)
            k = n + 1
            if m == 0:
                self._v[0, k, 1] -= c
                self._w[1, k, 1] -= c
            else:
                up = 0.5 * (n - m + 2) * (n - m + 1)
                self._v[0, k, m + 1] -= 0.5 * c
                self._w[0, k, m + 1] -= 0.5 * s
                self._v[0, k, m - 1] += up * c
                self._w[0, k, m - 1] += up * s
                self._w[1, k, m + 1] -= 0.5 * c
                self._v[1, k, m + 1] += 0.5 * s
                self._w[1, k, m - 1] -= up * c
                self._v[1, k, m - 1] += up * s
            self._v[2, k, m] -= (n - m + 1) * c
            self._w[2, k, m] -= (n - m + 1) * s

    def __call__(self, xyz) -> np.ndarray:
        """Magnetic flux density [T] in the Earth-fixed frame at Earth-fixed
        positions ``xyz`` [m], (3,) or (n, 3)."""
        r = np.atleast_2d(np.asarray(xyz, dtype=float))
        rr = np.sum(r ** 2, axis=1)
        x, y, z = (r * (_RADIUS / rr)[:, None]).T
        q = _RADIUS ** 2 / rr
        size = _DEGREE + 2
        v = np.zeros((size, size, r.shape[0]))
        w = np.zeros((size, size, r.shape[0]))
        v[0, 0] = np.sqrt(q)
        for n in range(1, size):
            m = np.arange(n)[:, None]
            before = n - 2 if n > 1 else 0
            last = (n + m - 1) * q if n > 1 else 0.0
            v[n, :n] = ((2 * n - 1) * z * v[n - 1, :n] - last * v[before, :n]) / (n - m)
            w[n, :n] = ((2 * n - 1) * z * w[n - 1, :n] - last * w[before, :n]) / (n - m)
            v[n, n] = (2 * n - 1) * (x * v[n - 1, n - 1] - y * w[n - 1, n - 1])
            w[n, n] = (2 * n - 1) * (x * w[n - 1, n - 1] + y * v[n - 1, n - 1])
        gradient = np.einsum("anm,nmi->ia", self._v, v) + np.einsum("anm,nmi->ia", self._w, w)
        return -gradient.reshape(np.shape(xyz))
