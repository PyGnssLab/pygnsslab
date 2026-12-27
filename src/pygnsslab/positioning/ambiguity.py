"""Integer ambiguity resolution for PPP (PPP-AR).

The float PPP filter estimates one ionosphere-free ambiguity per satellite
arc.  With satellite phase biases that are consistent with the clock
product (e.g. the CODE OSB files) the between-satellite single differences
of these ambiguities consist of integers:

1. the wide-lane ambiguity ``N1 - N2`` follows from the time average of the
   Melbourne-Wuebbena combination of each arc,
2. with the wide lane known, the ionosphere-free ambiguity
   ``B = lam_NL * N1 + beta * N_WL`` yields the float narrow-lane ambiguity
   ``N1`` (wavelength about 10.7 cm).  Narrow-lane ambiguities that are
   individually well determined (long sessions) are fixed one by one, each
   time conditioning the others on the result; the remaining, correlated
   ones are resolved by integer least squares (LAMBDA) with partial fixing
   and a ratio test,
3. the float solution is conditioned on the resolved integer combinations.

The fixed solution is derived from the float one at every epoch; nothing is
fed back into the filter, so a wrong decision cannot propagate.

References
----------
* Ge et al. (2008), doi:10.1007/s00190-007-0187-4
* Laurichesse et al. (2009), doi:10.1002/j.2161-4296.2009.tb01750.x
* Collins et al. (2010), doi:10.1002/j.2161-4296.2010.tb01772.x
* Schaer et al. (2021), doi:10.1007/s00190-021-01521-9
* Melbourne (1985)
* Wübbena (1985)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Tuple, Union

import numpy as np

from .. import extensions
from .lambda_ar import LambdaError, fixed_failure_ratio, partial_lambda

#: default of :attr:`ARConfig.max_misfit` in the PPP engines
PPP_MAX_MISFIT = 200.0


@dataclass
class ARConfig:
    """Options of the ambiguity resolution.

    :meth:`fast` returns the settings for an earlier first fix in PPP.
    """

    #: acceptance threshold of the ratio test (second best / best);
    #: ``"ffrt"``: threshold for a fixed failure rate of 0.001, which depends
    #: on the number of ambiguities and their success rate
    #: (:func:`.lambda_ar.fixed_failure_ratio`).  Also the name of an own
    #: threshold (:data:`pygnsslab.extensions.ratio_thresholds`) or a function
    #: (number of ambiguities, success rate) -> threshold
    ratio: Union[float, str, Callable] = 3.0
    #: integer search: ``"lambda"``, or an own one
    #: (:data:`pygnsslab.extensions.integer_search`)
    search: Union[str, Callable] = "lambda"
    #: ``ratio="ffrt"``: the simulated thresholds assume that there are no other
    #: errors than those described by the covariance matrix.  Real success
    #: rates are lower than the formal ones: the threshold is computed for at
    #: most ``ratio_success`` and is never smaller than ``ratio_floor``
    ratio_success: float = 0.9
    ratio_floor: float = 1.5
    #: factor applied to the formal standard deviations when success rates
    #: are computed
    sigma_scale: float = 1.0
    #: required bootstrapped success rate of the set of narrow-lane
    #: ambiguities that is fixed (partial ambiguity resolution)
    success_rate: float = 0.99
    #: smallest number of narrow-lane ambiguities that makes a fixed solution
    min_fixed: int = 4
    #: sequential rounding of well determined narrow-lane ambiguities:
    #: required probability of the nearest integer, largest distance from
    #: it [cycles] and factor applied to the formal standard deviations
    #: (those of long sessions are optimistic)
    round_probability: float = 0.9999
    round_max_fraction: float = 0.25
    round_sigma_scale: float = 3.0
    #: largest distance of a wide-lane ambiguity from an integer [cycles],
    #: and number of standard deviations it must stay away from the decision
    #: limit of 0.5 cycles
    wl_tolerance: float = 0.25
    wl_margin: float = 0.0
    #: largest standard deviation of the averaged Melbourne-Wuebbena
    #: combination of an arc [wide-lane cycles]
    wl_max_sigma: float = 0.10
    #: shortest arc whose ambiguity is considered [s]
    min_arc_time: float = 600.0
    #: a partially fixed solution is accepted if its formal position sigma
    #: does not exceed this factor times the sigma that fixing all candidate
    #: ambiguities would give; otherwise the float solution is kept.
    #: ``None``: 1.5 for a static position, 1.1 for epoch-wise positions
    #: (where a few integers leave the position essentially float), 1.25
    #: there with ``ratio="ffrt"``
    max_sigma_factor: Optional[float] = None
    #: consistency of the integers with the float solution: weighted square sum
    #: of the changes per integer (1 if the formal covariance were right).
    #: The ratio test compares the two best integer vectors only; a biased
    #: ambiguity that was rounded to a wrong integer before the search shows
    #: here.  Above this limit all ambiguities are searched together, and if
    #: that does not help the fix is rejected.  In the tests right fixes
    #: reached 87 (after hours of filtering, when the formal covariance is far
    #: too small) and such wrong ones 470 to 1310.  ``None``: 200 in the PPP
    #: engines (:data:`PPP_MAX_MISFIT`), no limit in relative positioning
    max_misfit: Optional[float] = None
    #: with ``ratio="ffrt"`` or an own threshold: where the geometry is so weak that the formal
    #: standard deviation (3D) of the fixed position exceeds ``weak_sigma``
    #: [m], the ratio must reach ``weak_ratio``.  In the tests nearly all
    #: wrong integers were accepted in this situation
    weak_sigma: float = 0.03
    weak_ratio: float = 3.0
    #: static mode: largest number of ambiguities of finished arcs kept in the
    #: filter, so that all arcs of the session are fixed together at its end
    max_finished_arcs: int = 400
    #: largest number of ambiguities passed to the integer search; of more
    #: candidates the best determined ones are taken
    max_candidates: int = 250
    #: once all candidates are fixed, keep the integers at the following
    #: epochs without a new search while the same ambiguities are involved
    #: and their float values stay within this distance [cycles] of the
    #: integers; a new search is made at least every ``reuse_limit``
    #: epochs.  0 switches this off.
    reuse_tolerance: float = 0.15
    reuse_limit: int = 30
    #: keep the integer combinations of the last accepted fix when the search
    #: of an epoch gives none that is accepted (ratio test failed for the
    #: larger sets, or the smaller set fails the precision check).  They are
    #: used as long as the arcs and the reference satellites are the same and
    #: the float solution agrees with every combination within
    #: ``hold_tolerance`` cycles; nothing is fed back into the filter, and
    #: the search is repeated at every epoch, so that a newly accepted set
    #: replaces them
    hold: bool = False
    hold_tolerance: float = 0.35
    #: if no set of integers is accepted, search again without the ambiguity
    #: that contradicts the others most, up to this many times.  A candidate
    #: is only left out if its test value (bias against the integers of the
    #: others over its standard deviation) exceeds ``exclusion_sigma``
    max_exclusions: int = 0
    exclusion_sigma: float = 3.0
    #: standard deviation of the Melbourne-Wuebbena mean of an arc: noise
    #: floor [cycles], multiplied by ``sqrt(1 + 1 / sin(el)^2)`` with
    #: ``mw_elevation_weighting`` (which also weights the values), and
    #: correlation time [s] of the values
    mw_noise_floor: float = 0.15
    mw_correlation_time: float = 30.0
    mw_elevation_weighting: bool = False

    @classmethod
    def fast(cls, **changes) -> "ARConfig":
        """Settings for an earlier first fix in PPP, not the default.

        The threshold of the ratio test depends on the number of ambiguities,
        accepted integers are held while they agree with the float solution, and
        wide lanes are accepted by the accuracy of the Melbourne-Wuebbena
        means (noise and correlation time measured at four stations) instead
        of after ten minutes.  ``changes`` are applied to these settings.

        In the tests of ``studies/ppp_ar_convergence`` the first fix came
        about twice as early.  With GPS, Galileo and BeiDou-3 there were not
        more wrong fixes than with the default; with GPS and Galileo only,
        the ionosphere-free engine had more (37 instead of 9 epochs in 384
        one-hour sessions).  The settings were chosen with little data (four
        stations on one day and one car drive).
        """
        settings = dict(
            ratio="ffrt", hold=True, min_arc_time=60.0, wl_margin=2.0, wl_max_sigma=0.25, mw_noise_floor=0.06,
            mw_correlation_time=300.0, mw_elevation_weighting=True,
        )
        return cls(**{**settings, **changes})


class WidelaneArcs:
    """Running statistics of the Melbourne-Wuebbena combination per ambiguity arc."""

    def __init__(self, n: int, cfg: ARConfig):
        self.cfg = cfg
        self.arc = np.zeros(n, dtype=np.int64)         # number of the current arc
        self.count = np.zeros(n, dtype=np.int64)
        self._ref = np.zeros(n)                        # first value (keeps the sums small)
        self._s1 = np.zeros(n)
        self._s2 = np.zeros(n)
        self._sw = np.zeros(n)                         # sum of the weights
        self._t0 = np.zeros(n, dtype=np.int64)
        self._t1 = np.zeros(n, dtype=np.int64)
        #: statistics (mean, sigma, duration) of the arcs, current ones
        #: included after :meth:`close`
        self.finished: Dict[Tuple[int, int], Tuple[float, float, float]] = {}
        #: first and last epoch [ns] of the arcs in :attr:`finished`
        self.times: Dict[Tuple[int, int], Tuple[int, int]] = {}

    def restart(self, i: int) -> None:
        """A new ambiguity was set up for slot ``i``."""
        if self.count[i] > 0:
            self.finished[(int(i), int(self.arc[i]))] = self._one(i)
            self.times[(int(i), int(self.arc[i]))] = (int(self._t0[i]), int(self._t1[i]))
        self.arc[i] += 1
        self.count[i] = 0
        self._s1[i] = self._s2[i] = self._sw[i] = 0.0

    def add(self, idx: np.ndarray, values: np.ndarray, t_ns: int, elevation: Optional[np.ndarray] = None) -> None:
        """Add the values [wide-lane cycles] of one epoch; the elevations
        [rad] are used with ``mw_elevation_weighting``."""
        weight = np.ones(len(idx))
        if elevation is not None and self.cfg.mw_elevation_weighting:
            weight = 1.0 / (1.0 + 1.0 / np.maximum(np.sin(elevation), 0.05) ** 2)
        for i, v, w in zip(idx, values, weight):
            if not np.isfinite(v):
                continue
            n = self.count[i]
            if n == 0:
                self._ref[i] = v
                self._t0[i] = t_ns
            elif n >= 5 and abs(v - self._ref[i] - self._s1[i] / self._sw[i]) > 2.0:
                continue                                  # gross outlier of the code
            dv = v - self._ref[i]
            self._s1[i] += w * dv
            self._s2[i] += w * dv * dv
            self._sw[i] += w
            self.count[i] = n + 1
            self._t1[i] = t_ns

    def _one(self, i: int) -> Tuple[float, float, float]:
        n = int(self.count[i])
        if n == 0:
            return np.nan, np.inf, 0.0
        mean = self._s1[i] / self._sw[i]
        std = np.sqrt(max(self._s2[i] / self._sw[i] - mean * mean, 0.0))
        # mean weight 1 without elevation weighting
        floor = self.cfg.mw_noise_floor / np.sqrt(self._sw[i] / n)
        span = (self._t1[i] - self._t0[i]) * 1e-9
        n_eff = min(float(n), span / self.cfg.mw_correlation_time + 1.0)
        sigma = max(std, floor) / np.sqrt(n_eff)
        return float(self._ref[i] + mean), float(sigma), float(span)

    def current(self, idx: np.ndarray):
        """Mean, sigma and duration of the current arcs of the given slots."""
        out = np.array([self._one(int(i)) for i in idx], dtype=float).reshape(-1, 3)
        return out[:, 0], out[:, 1], out[:, 2]

    def close(self) -> None:
        """Make the statistics of the current arcs available in ``finished``."""
        for i in np.where(self.count > 0)[0]:
            self.finished[(int(i), int(self.arc[i]))] = self._one(int(i))
            self.times[(int(i), int(self.arc[i]))] = (int(self._t0[i]), int(self._t1[i]))

    def lookup(self, idx: np.ndarray, arcs: np.ndarray):
        """Statistics of whole arcs (after :meth:`close`)."""
        nan = (np.nan, np.inf, 0.0)
        out = np.array([self.finished.get((int(i), int(a)), nan) for i, a in zip(idx, arcs)], dtype=float)
        out = out.reshape(-1, 3)
        return out[:, 0], out[:, 1], out[:, 2]


def _receiver_wl_bias(values: np.ndarray, sigma: np.ndarray, tol: float) -> float:
    """Common fractional part of the wide-lane arc means of one receiver.

    The offset with the largest number of values within ``tol`` of an
    integer is refined by a weighted circular mean of these values.
    """
    w = 1.0 / np.maximum(sigma, 0.02) ** 2
    frac = values - np.floor(values)
    best, best_score = 0.0, -1.0
    for b in np.arange(0.0, 1.0, 0.05):
        r = frac - b
        r -= np.round(r)
        score = float(np.sum(w[np.abs(r) <= tol * 0.8]))
        if score > best_score:
            best, best_score = b, score
    r = frac - best
    r -= np.round(r)
    m = np.abs(r) <= tol
    if not m.any():
        return best
    ang = 2.0 * np.pi * frac[m]
    return float(np.arctan2(np.sum(w[m] * np.sin(ang)), np.sum(w[m] * np.cos(ang))) / (2.0 * np.pi)) % 1.0


def _sequential_rounding(a: np.ndarray, q: np.ndarray, cfg: ARConfig):
    """Fix the ambiguities that are well determined on their own.

    The ambiguity whose nearest integer is most probable is fixed, the
    others are conditioned on it, and so on until no ambiguity reaches the
    required probability.  A biased ambiguity is simply left over, it does
    not prevent the others from being fixed.

    Returns the indices and integers of the fixed ambiguities, the float
    values and covariance of all ambiguities conditioned on them and the
    mask of those still free.
    """
    a = a.copy()
    q = q.copy()
    n = a.size
    free = np.ones(n, dtype=bool)
    idx, val = [], []
    need = np.log(cfg.round_probability / (1.0 - cfg.round_probability))
    while free.any():
        d = np.diag(q)
        sig = np.maximum(cfg.round_sigma_scale * np.sqrt(np.maximum(d, 0.0)), 0.03)
        frac = a - np.round(a)
        # odds of the nearest against the second nearest integer
        odds = (1.0 - 2.0 * np.abs(frac)) / (2.0 * sig * sig)
        ok = free & (np.abs(frac) <= cfg.round_max_fraction) & (odds >= need)
        if not ok.any():
            break
        i = int(np.argmax(np.where(ok, odds, -np.inf)))
        value = float(np.round(a[i]))
        if d[i] > 1e-14:
            gain = q[:, i] / d[i]
            a = a - gain * (a[i] - value)
            q = q - np.outer(gain, q[i, :])
        a[i] = value
        q[i, :] = 0.0
        q[:, i] = 0.0
        free[i] = False
        idx.append(i)
        val.append(value)
    return idx, val, a, q, free


@dataclass
class FixResult:
    """Fixed solution of one epoch."""

    x: np.ndarray                 # conditioned state vector
    cov_position: np.ndarray      # covariance of its first three elements
    n_fixed: int                  # number of resolved narrow-lane combinations
    n_candidates: int             # number of single-difference ambiguities tried
    ratio: float                  # of the integer least-squares part (10 if there was none)
    success_rate: float
    #: float covariance, gain and cross-covariance of the conditioning
    #: (for :meth:`cov`)
    _parts: Optional[tuple] = None
    #: mean squared distance of the float values from the integers, in units
    #: of their formal variances: about 1 or less if model and integers are
    #: right, larger with unmodelled errors or wrong integers
    misfit: float = np.nan

    def cov(self, idx: np.ndarray) -> np.ndarray:
        """Covariance of the elements ``idx`` of the conditioned state."""
        p, gain, pc = self._parts
        idx = np.asarray(idx)
        return p[np.ix_(idx, idx)] - gain[idx] @ pc[idx].T


class Resolver:
    """Derives the fixed solution of an epoch from the float filter state."""

    def __init__(self, cfg: ARConfig, static: bool = False, ppp: bool = False):
        self.cfg = cfg
        #: threshold as a function of the number of ambiguities, or None
        self.critical = extensions.ratio_thresholds.resolve(cfg.ratio) if isinstance(cfg.ratio, str) or callable(cfg.ratio) else None
        self.search = None if cfg.search == "lambda" else extensions.integer_search.resolve(cfg.search)
        self.max_misfit = cfg.max_misfit if cfg.max_misfit is not None else PPP_MAX_MISFIT if ppp else np.inf
        self.max_sigma_factor = (
            cfg.max_sigma_factor if cfg.max_sigma_factor is not None
            else 1.5 if static else 1.25 if self.critical is not None else 1.1
        )
        self._key = None          # identification of the last ambiguity set
        self._a = None            # its float narrow-lane values
        self._z = None            # its Z-transformation (warm start)
        self._constraints = None  # (zt, values, ratio, success) of the last set, or None
        self._reused = 0          # epochs since the last search
        self._complete = False    # the last result was accepted with all candidates fixed
        self._refs: Dict[int, Tuple[int, int]] = {}   # reference ambiguity (id, arc) of each group
        self._largest = None      # (rows, values) of the largest set of integers searched
        self._subset = None       # differences selected if there were too many
        self.excluded: List[int] = []   # ids left out of the last search
        self._accepted = None     # (single differences, zt, values, ratio, success) of the last accepted fix
        self.n_calls = 0
        self.n_searches = 0
        self.n_held = 0           # epochs fixed with held integers
        self.held = False         # the last result used held integers

    def _threshold(self, size: int, success: float) -> float:
        """Threshold of the ratio test if it depends on the ambiguities."""
        cfg = self.cfg
        if self.critical is fixed_failure_ratio:
            return max(fixed_failure_ratio(size, min(success, cfg.ratio_success)), cfg.ratio_floor)
        return float(self.critical(size, success))

    def reset(self) -> None:
        """Forget the integers of earlier epochs."""
        self._key = self._a = self._z = self._constraints = self._accepted = None
        self._reused = 0
        self._complete = self.held = False
        self._refs.clear()

    def fix(
        self,
        x: np.ndarray,
        p: np.ndarray,
        ia: np.ndarray,
        ids: np.ndarray,
        arcs: np.ndarray,
        group: np.ndarray,
        wl_mean: np.ndarray,
        wl_sigma: np.ndarray,
        duration: np.ndarray,
        lam_nl: np.ndarray,
        beta: np.ndarray,
        fdma: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None,
    ) -> Optional[FixResult]:
        """Resolve the ambiguities of one epoch.

        Parameters
        ----------
        x, p : float state and covariance; the position is ``x[:3]``
        ia : indices of the candidate ambiguity states in ``x`` [m]
        ids, arcs : satellite slot and arc number of each candidate
        group : candidates of the same group share the receiver biases
            (same constellation and signals)
        wl_mean, wl_sigma, duration : statistics of the Melbourne-Wuebbena
            combination of each arc [cycles, cycles, s]
        lam_nl, beta : narrow-lane wavelength and wide-lane factor of each
            candidate, ``B = lam_nl * N1 + beta * N_WL``
        fdma : GLONASS (PPP with :mod:`.glonass_bias`): per candidate the
            channel number (NaN for the CDMA systems), the wide-lane integer
            (resolved by the caller, with the receiver's channel-dependent
            wide-lane bias), the datum integer and the narrow-lane
            inter-frequency bias rate of its group [m per channel].  The
            difference of two GLONASS candidates, reduced by
            ``beta * N_WL`` and by :func:`.glonass.datum_offsets`, is an
            integer multiple of the narrow-lane wavelength of the first.
        """
        self.n_calls += 1

        def differences(use):
            return self._differences_wl(x, p, ia, ids, arcs, group, wl_mean, wl_sigma, duration, lam_nl, beta, fdma, use)

        return self._resolve(x, p, ia, ids, arcs, differences)

    def fix_direct(
        self,
        x: np.ndarray,
        p: np.ndarray,
        ia: np.ndarray,
        ids: np.ndarray,
        arcs: np.ndarray,
        group: np.ndarray,
        wavelength: np.ndarray,
        fdma: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
    ) -> Optional[FixResult]:
        """Resolve ambiguities that are integer multiples of a wavelength
        once differenced between satellites (relative positioning with the
        original frequencies: the states are between-receiver differences).

        Parameters are those of :meth:`fix`; ``wavelength`` [m] is given per
        candidate and ``group`` separates constellations, frequencies and
        signal types.

        ``fdma`` handles GLONASS (frequency division, :mod:`.glonass`): per
        candidate the channel number (NaN for the CDMA systems), the datum
        integer and the inter-frequency bias rate of its group [m per
        channel number].  The difference of two FDMA ambiguities is made an
        integer multiple of the wavelength of the first one by
        :func:`.glonass.datum_offsets`.
        """
        self.n_calls += 1

        def differences(use):
            return self._differences(x, p, ia, ids, arcs, group, wavelength, fdma, use)

        return self._resolve(x, p, ia, ids, arcs, differences)

    def _resolve(self, x, p, ia, ids, arcs, differences) -> Optional[FixResult]:
        """Search, without the ambiguities that contradict the others if
        necessary, and hold the last accepted integers if nothing is accepted.

        ``differences(use)`` forms the single differences of the candidates
        selected by the mask ``use``.
        """
        cfg = self.cfg
        self.held = False
        self.excluded = []
        use = np.ones(ia.size, dtype=bool)
        full = None
        for attempt in range(cfg.max_exclusions + 1):
            sd = differences(use)
            if sd is None:
                break
            full = full or sd
            res, worst = self._solve(x, p, ia, ids, arcs, *sd)
            if res is not None:
                self._accept(ids, arcs, sd)
                return res
            if worst is None:
                break
            use[worst] = False
            self.excluded.append(int(ids[worst]))
        self.excluded = []
        return self._carry(x, p, ia, ids, arcs, *full) if self.cfg.hold and full is not None else None

    def _differences_wl(self, x, p, ia, ids, arcs, group, wl_mean, wl_sigma, duration, lam_nl, beta, fdma, use):
        """Single differences of :meth:`fix`: indices of both ambiguities,
        wavelength, offset [m] and identification of the wide lanes."""
        cfg = self.cfg
        ok = use & np.isfinite(wl_mean) & (wl_sigma <= cfg.wl_max_sigma) & (duration >= cfg.min_arc_time)
        var = p[ia, ia]
        ok &= var > 0.0
        fd = np.zeros(ia.size, dtype=bool)
        if fdma is not None:
            channel, nwl_f, n0_f, rate_f = (np.asarray(v, dtype=float) for v in fdma)
            fd = np.isfinite(channel)
        rows_i, rows_r, dnwl = [], [], []
        for g in np.unique(group[ok & ~fd]):
            m = np.where(ok & (group == g))[0]
            if m.size < 2:
                continue
            bias = _receiver_wl_bias(wl_mean[m], wl_sigma[m], cfg.wl_tolerance)
            v = wl_mean[m] - bias
            nwl = np.round(v)
            keep = np.abs(v - nwl) <= np.minimum(cfg.wl_tolerance, 0.5 - cfg.wl_margin * wl_sigma[m])
            m, nwl = m[keep], nwl[keep]
            if m.size < 2:
                continue
            r = self._reference(int(g), ids[m], arcs[m], var[m])
            for j in range(m.size):
                if j != r:
                    rows_i.append(m[j])
                    rows_r.append(m[r])
                    dnwl.append(nwl[j] - nwl[r])
        n_cdma = len(rows_i)
        if fd.any():
            okf = ok & fd & np.isfinite(nwl_f)
            for g in np.unique(group[okf]):
                m = np.where(okf & (group == g))[0]
                if m.size < 2:
                    continue
                r = self._reference(int(g), ids[m], arcs[m], var[m])
                for j in range(m.size):
                    if j != r:
                        rows_i.append(m[j])
                        rows_r.append(m[r])
        if len(rows_i) < cfg.min_fixed:
            return None
        rows_i = np.array(rows_i, dtype=int)
        rows_r = np.array(rows_r, dtype=int)
        dnwl = np.array(dnwl, dtype=float)
        offset = np.zeros(rows_i.size)
        tag = np.zeros(rows_i.size)
        offset[:n_cdma] = beta[rows_i[:n_cdma]] * dnwl
        tag[:n_cdma] = dnwl
        if rows_i.size > n_cdma:
            from .glonass import datum_offsets

            fi, fr = rows_i[n_cdma:], rows_r[n_cdma:]
            offset[n_cdma:] = (beta[fi] * nwl_f[fi] - beta[fr] * nwl_f[fr]
                               + datum_offsets(x[ia], lam_nl, n0_f, channel, fi, fr, rate_f))
            # integers found with other wide lanes, datum or rate are not reused
            tag[n_cdma:] = np.round(1e3 * (nwl_f[fi] - nwl_f[fr]) + rate_f[fi] * 1e4 + n0_f[fr] * 1e-3, 3)
        return rows_i, rows_r, lam_nl[rows_i], offset, tag

    def _differences(self, x, p, ia, ids, arcs, group, wavelength, fdma, use):
        """Single differences of :meth:`fix_direct`, see :meth:`_differences_wl`."""
        var = p[ia, ia]
        ok = use & (var > 0.0)
        rows_i, rows_r = [], []
        for g in np.unique(group[ok]):
            m = np.where(ok & (group == g))[0]
            if m.size < 2:
                continue
            r = self._reference(int(g), ids[m], arcs[m], var[m])
            for j in range(m.size):
                if j != r:
                    rows_i.append(m[j])
                    rows_r.append(m[r])
        if len(rows_i) < self.cfg.min_fixed:
            return None
        rows_i = np.array(rows_i)
        rows_r = np.array(rows_r)
        offset = np.zeros(rows_i.size)
        tag = offset
        if fdma is not None:
            channel, n0, rate = (np.asarray(v, dtype=float) for v in fdma)
            fm = np.isfinite(channel[rows_i])
            if fm.any():
                from .glonass import datum_offsets
                offset[fm] = datum_offsets(x[ia], wavelength, n0, channel, rows_i[fm], rows_r[fm],
                                           np.nan_to_num(rate))
                # the datum and the rate are part of the identification of
                # the set: integers found with another rate are not reused
                tag = np.round(np.where(fm, rate[rows_i] * 1e4, 0.0) + np.where(fm, n0[rows_r], 0.0) * 1e-3, 3)
        return rows_i, rows_r, wavelength[rows_i], offset, tag

    def _reference(self, group: int, ids: np.ndarray, arcs: np.ndarray, var: np.ndarray) -> int:
        """Index of the reference ambiguity of a group: the best determined
        one, but the previous choice is kept while it is nearly as good (a
        stable set of differences can reuse the integers found before)."""
        best = int(np.argmin(var))
        prev = self._refs.get(group)
        if prev is not None:
            hit = np.where((ids == prev[0]) & (arcs == prev[1]))[0]
            if hit.size and var[hit[0]] <= 1.2 * var[best]:
                return int(hit[0])
        self._refs[group] = (int(ids[best]), int(arcs[best]))
        return best

    def _solve(self, x, p, ia, ids, arcs, rows_i, rows_r, lam, offset, tag):
        """Fix the single differences ``(x[i] - x[r] - offset) / lam`` and
        condition the state on the result.

        Returns the result (``None`` if nothing was accepted) and, in that
        case, the candidate to leave out in the next attempt, if any."""
        cfg = self.cfg
        self._subset = None
        if rows_i.size > cfg.max_candidates:
            var = (p[ia[rows_i], ia[rows_i]] + p[ia[rows_r], ia[rows_r]] - 2.0 * p[ia[rows_i], ia[rows_r]]) / lam ** 2
            best = np.sort(np.argsort(var, kind="stable")[: cfg.max_candidates])
            rows_i, rows_r, lam, offset, tag = rows_i[best], rows_r[best], lam[best], offset[best], np.asarray(tag)[best]
            self._subset = best
        n = rows_i.size
        dm = np.zeros((n, ia.size))
        ar = np.arange(n)
        dm[ar, rows_i] = 1.0 / lam
        dm[ar, rows_r] = -1.0 / lam
        off = offset / lam
        xa = x[ia]
        # single differences of the float values first: they are of the size
        # of the receiver-satellite distance
        a = (xa[rows_i] - xa[rows_r]) / lam - off

        key = (tuple(int(i) for i in ids[rows_i]), tuple(int(i) for i in ids[rows_r]),
               tuple(int(i) for i in arcs[rows_i]), tuple(int(i) for i in arcs[rows_r]),
               tuple(float(v) for v in tag))
        same_set = key == self._key
        unchanged = same_set and self._a is not None and np.max(np.abs(a - self._a)) < 1e-4
        if not unchanged and same_set and self._complete and self._reused < cfg.reuse_limit:
            # all candidates were fixed: the integers are kept while the
            # float solution agrees with them (a partial set is searched
            # again at every epoch, more may have become fixable)
            rows, cvec = self._constraints[:2]
            if np.max(np.abs(rows @ (a + off) - cvec)) <= cfg.reuse_tolerance:
                unchanged = True
                self._reused += 1
                self._a = a
        if not unchanged:
            self._reused = 0
            self._complete = False
            self._constraints = self._search(p, ia, dm, a, off, same_set, strict=False)
        res = None
        if self._constraints is not None:
            res = self._test(x, p, ia, dm, a, off)
            if res is not None and res.misfit > self.max_misfit:
                # integers that contradict the float solution: a biased
                # ambiguity was rounded to the wrong integer, which the ratio
                # test of the others cannot show; search all of them together
                self._constraints = self._search(p, ia, dm, a, off, False, strict=False, rounding=False)
                res = self._test(x, p, ia, dm, a, off, rounding=False) if self._constraints else None
                if res is not None and res.misfit > self.max_misfit:
                    res = self._constraints = None
        self._key, self._a = key, a
        self._complete = res is not None and res.n_fixed == n
        return res, None if res is not None else self._contradicting(p, ia, dm, a)

    def _test(self, x, p, ia, dm, a, off, rounding: bool = True) -> Optional[FixResult]:
        """Solution with the integers found if it is precise enough; for a
        weak geometry they are searched again with a constant threshold."""
        cfg = self.cfg
        res = self._condition(x, p, ia, dm, self._constraints, check=True)
        if (
            res is not None and self.critical is not None and res.ratio < cfg.weak_ratio
            and np.trace(res.cov_position) > cfg.weak_sigma ** 2
        ):
            # weak geometry: only integers with a clear ratio
            self._constraints = self._search(p, ia, dm, a, off, True, strict=True, rounding=rounding)
            res = self._condition(x, p, ia, dm, self._constraints, check=True) if self._constraints else None
        return res

    def _search(self, p, ia, dm, a, off, same_set: bool, strict: bool, rounding: bool = True) -> Optional[tuple]:
        """Search the integers of the single differences ``a`` [cycles].

        Returns the integer combinations ``(rows, values, ratio, success)``
        that pass the tests, or ``None``.  ``strict``: constant threshold
        ``weak_ratio`` instead of the variable one.  ``rounding``: fix
        ambiguities that are well determined on their own first.
        """
        cfg = self.cfg
        n = a.size
        q = dm @ p[np.ix_(ia, ia)] @ dm.T
        q = 0.5 * (q + q.T)
        self.n_searches += 1
        # 1. ambiguities that are well determined on their own
        if rounding:
            idx1, val1, a2, q2, free = _sequential_rounding(a, q, cfg)
        else:
            idx1, val1, a2, q2, free = [], [], a, q, np.ones(n, dtype=bool)
        rows = np.zeros((len(idx1), n))
        rows[np.arange(len(idx1)), idx1] = 1.0
        vals = np.array(val1, dtype=float)
        ratio, success = (10.0, 1.0) if idx1 else (0.0, 0.0)
        # 2. integer least squares for the others
        rest = np.where(free)[0]
        info: dict = {}
        variable = self.critical is not None and not strict
        self._largest = (rows, vals) if idx1 else None
        if rest.size:
            z0 = self._z if same_set and self._z is not None and self._z.shape[0] == rest.size else None
            try:
                res = partial_lambda(
                    a2[rest], q2[np.ix_(rest, rest)], cfg.success_rate,
                    cfg.weak_ratio if self.critical is not None else cfg.ratio,
                    max(cfg.min_fixed - len(idx1), 1), z0=z0, info=info,
                    critical=self._threshold if variable else None, sigma_scale=cfg.sigma_scale,
                    search=self.search,
                )
            except (LambdaError, np.linalg.LinAlgError):
                res = None
            if "largest" in info:
                more = np.zeros((info["largest"][0].shape[0], n))
                more[:, rest] = info["largest"][0]
                self._largest = (np.vstack([rows, more]), np.concatenate([vals, info["largest"][1]]))
            if res is not None:
                zt, zfix, ratio, success = res
                more = np.zeros((zt.shape[0], n))
                more[:, rest] = zt
                rows = np.vstack([rows, more])
                vals = np.concatenate([vals, zfix])
        self._z = info.get("z")
        return (rows, vals + rows @ off, ratio, success) if rows.shape[0] >= cfg.min_fixed else None

    def _contradicting(self, p, ia, dm, a) -> Optional[int]:
        """Candidate whose bias best explains why the integers do not fit.

        The largest set of integers that was searched is tested for a bias
        of one candidate at a time (w-test); ``None`` if no test value
        exceeds ``exclusion_sigma``.
        """
        if self.cfg.max_exclusions <= 0 or self._largest is None:
            return None
        rows, vals = self._largest
        cm = rows @ dm
        q = cm @ p[np.ix_(ia, ia)] @ cm.T
        try:
            sol = np.linalg.solve(0.5 * (q + q.T), np.column_stack([rows @ a - vals, cm]))
        except np.linalg.LinAlgError:
            return None
        num = cm.T @ sol[:, 0]
        den = np.einsum("ij,ij->j", cm, sol[:, 1:])
        w = np.abs(num) / np.sqrt(np.maximum(den, 1e-12))
        w[np.all(np.abs(cm) < 1e-12, axis=0)] = 0.0
        i = int(np.argmax(w))
        return i if w[i] > self.cfg.exclusion_sigma else None

    @staticmethod
    def _identify(ids, arcs, rows_i, rows_r, tag) -> list:
        """Hashable identification of each single difference."""
        tag = np.broadcast_to(np.asarray(tag, dtype=float), rows_i.shape)
        return [(int(ids[i]), int(arcs[i]), int(ids[r]), int(arcs[r]), float(g))
                for i, r, g in zip(rows_i, rows_r, tag)]

    def _accept(self, ids, arcs, sd) -> None:
        """Remember the integers of an accepted fix."""
        if self.cfg.hold:
            rows_i, rows_r, _, _, tag = self._limited(sd)
            self._accepted = (self._identify(ids, arcs, rows_i, rows_r, tag), *self._constraints)

    def _limited(self, sd):
        return sd if self._subset is None else tuple(np.asarray(v)[self._subset] if np.ndim(v) else v for v in sd)

    def _carry(self, x, p, ia, ids, arcs, rows_i, rows_r, lam, offset, tag) -> Optional[FixResult]:
        """Fixed solution with the integers of the last accepted fix.

        They are dropped for good if an arc or a reference satellite they
        need has changed, or if the float solution has moved away from them.
        """
        if self._accepted is None:
            return None
        old, zt, cvec, ratio, success = self._accepted
        self._accepted = None
        where = {d: j for j, d in enumerate(self._identify(ids, arcs, rows_i, rows_r, tag))}
        used = np.where(np.any(zt != 0.0, axis=0))[0]
        if any(old[j] not in where for j in used):
            return None
        new = np.array([where[old[j]] for j in used], dtype=int)
        zt = zt[:, used]
        dm = np.zeros((new.size, ia.size))
        ar = np.arange(new.size)
        dm[ar, rows_i[new]] = 1.0 / lam[new]
        dm[ar, rows_r[new]] = -1.0 / lam[new]
        xa = x[ia]
        a = (xa[rows_i[new]] - xa[rows_r[new]]) / lam[new]
        if np.max(np.abs(zt @ a - cvec)) > self.cfg.hold_tolerance:
            return None
        res = self._condition(x, p, ia, dm, (zt, cvec, ratio, success), check=False)
        if res is not None and not res.misfit > self.max_misfit:
            self._accepted = ([old[j] for j in used], zt, cvec, ratio, success)
            self.held = True
            self.n_held += 1
            return res
        return None

    def _condition(self, x, p, ia, dm, constraints, check: bool) -> Optional[FixResult]:
        """Condition the float solution on integer combinations of the single
        differences ``dm @ x[ia]``; with ``check`` the result is only
        returned if it is precise enough (``max_sigma_factor``)."""
        # integer combinations of the single differences -> of the candidates
        zt, cvec, ratio, success = constraints
        cm = zt @ dm
        n_fix, n_cand = zt.shape[0], dm.shape[0]
        pc = p[:, ia] @ cm.T
        s = cm @ pc[ia]
        try:
            gain = np.linalg.solve(s, pc.T).T
        except np.linalg.LinAlgError:
            return None
        # misclosure from single differences: the float values are of the
        # size of the receiver-satellite distance
        w = zt_dot(cm, x[ia]) - cvec
        x_fix = x - gain @ w
        cov = p[:3, :3] - gain[:3] @ pc[:3].T
        cov = 0.5 * (cov + cov.T)
        if not np.isfinite(x_fix).all() or np.any(np.diag(cov) < 0.0):
            return None
        if check and n_fix < n_cand:
            # too few integers leave the position essentially float: compare
            # with the precision all candidates together would give
            pd = p[:3][:, ia] @ dm.T
            try:
                ideal = p[:3, :3] - pd @ np.linalg.solve(dm @ p[np.ix_(ia, ia)] @ dm.T, pd.T)
            except np.linalg.LinAlgError:
                return None
            if np.trace(cov) > self.max_sigma_factor ** 2 * max(np.trace(ideal), 0.0):
                return None
        misfit = float(w @ np.linalg.solve(s, w)) / n_fix
        return FixResult(x_fix, cov, n_fix, n_cand, ratio, success, (p, gain, pc), misfit)


def zt_dot(cm: np.ndarray, xa: np.ndarray) -> np.ndarray:
    """``cm @ xa`` for rows that sum to zero, evaluated on values reduced by
    their mean so that the large common part cancels exactly."""
    return cm @ (xa - xa.mean())
