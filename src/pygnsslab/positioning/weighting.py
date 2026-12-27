"""Standard deviations of the code observations.

The convergence of a float PPP solution depends on how well the code
observations are weighted against each other.  Code errors (noise and
multipath) differ between the signals (those of the wide-band signals E5a,
E5b, L5, B2a and B3I are 10 to 40 % smaller than those of L1, E1 and B1I) and
between receivers and sites.  They can be observed: the *code-minus-carrier*
combination of band ``b``

    M_b = P_b - L_1 - (mu_b + 1) I,    I = (L_1 - L_2) / (mu_2 - 1),

with ``mu_b = (f_1 / f_b)^2``, contains no geometry, clock, troposphere or
first-order ionosphere, only the code error and a constant per ambiguity arc.

The models beyond ``"elevation"`` are options: in the tests of
``studies/ppp_ar_convergence`` they made the float solution of open-sky
stations slightly faster but not the first fix, and lowered the fix rate of a
car in a city.

References
----------
* Estey and Meertens (1999), doi:10.1007/PL00012778

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from functools import partial
from typing import Dict, Optional

import numpy as np

from .. import extensions

#: assumed size of the code error relative to Galileo E1, by constellation
#: and band: rounded, closer to good receivers than to the mean of the four
#: stations measured by ``studies/ppp_ar_convergence/observation_errors.py``
SIGNAL_FACTORS: Dict[str, float] = {
    "G1": 1.2, "G2": 1.4, "G5": 0.8,
    "E1": 1.0, "E5": 0.7, "E7": 0.7,
    "C2": 1.3, "C6": 0.7, "C5": 0.7, "C7": 0.9, "C1": 1.0,
    "J1": 1.0, "J2": 1.2, "J5": 0.8,
}

MODELS = ("elevation", "signal", "snr", "adaptive")


def elevation_scale(elevation) -> np.ndarray:
    """Increase of the errors towards the horizon, ``sqrt(1 + 1 / sin(el)^2)``."""
    return np.sqrt(1.0 + 1.0 / np.maximum(np.sin(elevation), 0.05) ** 2)


class CodeWeights:
    """Standard deviation of every code observation of one receiver.

    Parameters
    ----------
    n_sats, n_bands : size of the arrays (all constellations)
    model : ``"elevation"`` (one value for all signals), ``"signal"``
        (:data:`SIGNAL_FACTORS`), ``"snr"`` (signal factors and signal
        strength instead of the elevation) or ``"adaptive"`` (signal factors
        and the code errors observed so far in the code-minus-carrier
        combination of the satellite)
    window : number of epochs over which ``"adaptive"`` averages
    elevation : function of the elevation [rad], the factor towards the horizon
    """

    #: ``"adaptive"``: standard deviation of an E1 code error against the
    #: running mean at the zenith [m] (before :func:`elevation_scale`), and
    #: weight of this model in epochs
    REFERENCE = 0.055
    PRIOR = 10.0

    def __init__(self, n_sats: int, n_bands: int, model: str = "elevation", window: float = 40.0, elevation=elevation_scale):
        if model not in MODELS:
            raise ValueError(f"code_weighting must be one of {MODELS}")
        self.model, self.window, self.elevation = model, float(window), elevation
        self.factor = np.ones((n_sats, n_bands))
        self.count = np.zeros((n_sats, n_bands))
        self.mean = np.zeros((n_sats, n_bands))
        self.ratio2 = np.ones((n_sats, n_bands))       # observed over modelled variance

    def set_signals(self, rows, names) -> None:
        """Signal factors; ``names``: constellation and band per column, e.g. ``"E5"``."""
        if self.model != "elevation":
            for b, name in enumerate(names):
                self.factor[rows, b] = SIGNAL_FACTORS.get(name, 1.0)

    def restart(self, rows) -> None:
        """A new ambiguity arc: the constant of the combination has changed."""
        self.count[rows] = 0.0

    def scale(self, rows, elevation, snr: Optional[np.ndarray] = None, cmc: Optional[np.ndarray] = None) -> np.ndarray:
        """Factors to be applied to the standard deviation of a code
        observation, ``(len(rows), n_bands)``."""
        el = self.elevation(elevation)[:, None]
        out = self.factor[rows] * el
        if self.model == "snr" and snr is not None:
            # the error follows the signal strength; 50 dBHz corresponds to the zenith
            s = np.sqrt(1.0 + 10.0 ** (0.1 * (50.0 - np.clip(snr, 20.0, 60.0))))
            out = np.where(np.isfinite(snr) & (snr > 0.0), self.factor[rows] * s, out)
        elif self.model == "adaptive" and cmc is not None:
            ok = np.isfinite(cmc)
            n = np.where(ok, np.minimum(self.count[rows] + 1.0, self.window), self.count[rows])
            d = np.where(ok, cmc - self.mean[rows], 0.0)
            d = np.where(n <= 1.0, 0.0, d)
            m = np.where(ok & (n <= 1.0), cmc, self.mean[rows] + d / np.maximum(n, 1.0))
            u = d * d * (n - 1.0) / np.maximum(n, 1.0) / (self.REFERENCE * out) ** 2
            w = 1.0 / (self.PRIOR + n)
            r2 = np.where(ok & (n > 1.0), self.ratio2[rows] + w * (np.minimum(u, 25.0) - self.ratio2[rows]), self.ratio2[rows])
            self.count[rows], self.mean[rows], self.ratio2[rows] = n, m, r2
            out = out * np.sqrt(np.clip(r2, 0.25, 16.0))
        return out


def _builtin_weights(model: str):
    return partial(CodeWeights, model=model)


def make_code_weights(weighting, n_sats: int, n_bands: int, elevation=elevation_scale):
    """The object that weights the code observations: ``weighting`` is a name
    or a class of :data:`pygnsslab.extensions.code_weights`."""
    make = extensions.code_weights.resolve(weighting)
    return make(n_sats, n_bands, elevation=elevation) if isinstance(weighting, str) and weighting in MODELS else make(n_sats, n_bands)


def code_minus_carrier(code: np.ndarray, phase: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Code-minus-carrier combination of every band, ``(n, bands)`` [m]."""
    ion = (phase[:, :1] - phase[:, 1:2]) / (mu[:, 1:2] - 1.0)
    return code - phase[:, :1] - (mu + 1.0) * ion
