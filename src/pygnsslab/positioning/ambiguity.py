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
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np

from .lambda_ar import LambdaError, partial_lambda


@dataclass
class ARConfig:
    """Options of the ambiguity resolution."""

    #: acceptance threshold of the ratio test (second best / best)
    ratio: float = 3.0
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
    #: largest distance of a wide-lane ambiguity from an integer [cycles]
    wl_tolerance: float = 0.25
    #: largest standard deviation of the averaged Melbourne-Wuebbena
    #: combination of an arc [wide-lane cycles]
    wl_max_sigma: float = 0.10
    #: shortest arc whose ambiguity is considered [s]
    min_arc_time: float = 600.0
    #: a partially fixed solution is accepted if its formal position sigma
    #: does not exceed this factor times the sigma that fixing all candidate
    #: ambiguities would give; otherwise the float solution is kept.
    #: ``None``: 1.5 for a static position, 1.1 for epoch-wise positions
    #: (where a few integers leave the position essentially float)
    max_sigma_factor: Optional[float] = None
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
    #: noise floor of one Melbourne-Wuebbena value and correlation time used
    #: for the standard deviation of the arc mean [cycles], [s]
    mw_noise_floor: float = 0.15
    mw_correlation_time: float = 30.0


class WidelaneArcs:
    """Running statistics of the Melbourne-Wuebbena combination per ambiguity arc."""

    def __init__(self, n: int, cfg: ARConfig):
        self.cfg = cfg
        self.arc = np.zeros(n, dtype=np.int64)         # number of the current arc
        self.count = np.zeros(n, dtype=np.int64)
        self._ref = np.zeros(n)                        # first value (keeps the sums small)
        self._s1 = np.zeros(n)
        self._s2 = np.zeros(n)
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
        self._s1[i] = self._s2[i] = 0.0

    def add(self, idx: np.ndarray, values: np.ndarray, t_ns: int) -> None:
        """Add the values [wide-lane cycles] of one epoch."""
        for i, v in zip(idx, values):
            if not np.isfinite(v):
                continue
            n = self.count[i]
            if n == 0:
                self._ref[i] = v
                self._t0[i] = t_ns
            elif n >= 5 and abs(v - self._ref[i] - self._s1[i] / n) > 2.0:
                continue                                  # gross outlier of the code
            dv = v - self._ref[i]
            self._s1[i] += dv
            self._s2[i] += dv * dv
            self.count[i] = n + 1
            self._t1[i] = t_ns

    def _one(self, i: int) -> Tuple[float, float, float]:
        n = int(self.count[i])
        if n == 0:
            return np.nan, np.inf, 0.0
        mean = self._s1[i] / n
        std = np.sqrt(max(self._s2[i] / n - mean * mean, 0.0))
        span = (self._t1[i] - self._t0[i]) * 1e-9
        n_eff = min(float(n), span / self.cfg.mw_correlation_time + 1.0)
        sigma = max(std, self.cfg.mw_noise_floor) / np.sqrt(n_eff)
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

    def cov(self, idx: np.ndarray) -> np.ndarray:
        """Covariance of the elements ``idx`` of the conditioned state."""
        p, gain, pc = self._parts
        idx = np.asarray(idx)
        return p[np.ix_(idx, idx)] - gain[idx] @ pc[idx].T


class Resolver:
    """Derives the fixed solution of an epoch from the float filter state."""

    def __init__(self, cfg: ARConfig, static: bool = False):
        self.cfg = cfg
        self.max_sigma_factor = (
            cfg.max_sigma_factor if cfg.max_sigma_factor is not None else (1.5 if static else 1.1)
        )
        self._key = None          # identification of the last ambiguity set
        self._a = None            # its float narrow-lane values
        self._z = None            # its Z-transformation (warm start)
        self._constraints = None  # (zt, values, ratio, success) of the last set, or None
        self._reused = 0          # epochs since the last search
        self._complete = False    # the last result was accepted with all candidates fixed
        self._refs: Dict[int, Tuple[int, int]] = {}   # reference ambiguity (id, arc) of each group
        self.n_calls = 0
        self.n_searches = 0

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
        cfg = self.cfg
        self.n_calls += 1
        ok = np.isfinite(wl_mean) & (wl_sigma <= cfg.wl_max_sigma) & (duration >= cfg.min_arc_time)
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
            keep = np.abs(v - nwl) <= cfg.wl_tolerance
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
        return self._solve(x, p, ia, ids, arcs, rows_i, rows_r, lam_nl[rows_i], offset, tag)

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
        var = p[ia, ia]
        ok = var > 0.0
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
        return self._solve(x, p, ia, ids, arcs, rows_i, rows_r, wavelength[rows_i], offset, tag)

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

    def _solve(self, x, p, ia, ids, arcs, rows_i, rows_r, lam, offset, tag) -> Optional[FixResult]:
        """Fix the single differences ``(x[i] - x[r] - offset) / lam`` and
        condition the state on the result."""
        cfg = self.cfg
        if rows_i.size > cfg.max_candidates:
            var = (p[ia[rows_i], ia[rows_i]] + p[ia[rows_r], ia[rows_r]] - 2.0 * p[ia[rows_i], ia[rows_r]]) / lam ** 2
            best = np.sort(np.argsort(var, kind="stable")[: cfg.max_candidates])
            rows_i, rows_r, lam, offset, tag = rows_i[best], rows_r[best], lam[best], offset[best], np.asarray(tag)[best]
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
               tuple(int(i) for i in arcs[rows_i]), tuple(int(i) for i in arcs[rows_r]), tuple(tag))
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
            pa = p[np.ix_(ia, ia)]
            q = dm @ pa @ dm.T
            q = 0.5 * (q + q.T)
            self.n_searches += 1
            # 1. ambiguities that are well determined on their own
            idx1, val1, a2, q2, free = _sequential_rounding(a, q, cfg)
            rows = np.zeros((len(idx1), n))
            rows[np.arange(len(idx1)), idx1] = 1.0
            vals = np.array(val1, dtype=float)
            ratio, success = (10.0, 1.0) if idx1 else (0.0, 0.0)
            # 2. integer least squares for the others
            rest = np.where(free)[0]
            info: dict = {}
            if rest.size:
                z0 = self._z if same_set and self._z is not None and self._z.shape[0] == rest.size else None
                try:
                    res = partial_lambda(
                        a2[rest], q2[np.ix_(rest, rest)], cfg.success_rate, cfg.ratio,
                        max(cfg.min_fixed - len(idx1), 1), z0=z0, info=info,
                    )
                except (LambdaError, np.linalg.LinAlgError):
                    res = None
                if res is not None:
                    zt, zfix, ratio, success = res
                    more = np.zeros((zt.shape[0], n))
                    more[:, rest] = zt
                    rows = np.vstack([rows, more])
                    vals = np.concatenate([vals, zfix])
            self._key, self._a, self._z = key, a, info.get("z")
            if rows.shape[0] < cfg.min_fixed:
                self._constraints = None
            else:
                self._constraints = (rows, vals + rows @ off, ratio, success)
        if self._constraints is None:
            return None
        # integer combinations of the single differences -> of the candidates
        zt, cvec, ratio, success = self._constraints
        cm = zt @ dm
        n_fix, n_cand = zt.shape[0], n
        # condition the float solution on the integer combinations
        pc = p[:, ia] @ cm.T
        s = cm @ pc[ia]
        try:
            gain = np.linalg.solve(s, pc.T).T
        except np.linalg.LinAlgError:
            return None
        # misclosure from single differences (see above)
        w = zt_dot(cm, xa) - cvec
        x_fix = x - gain @ w
        cov = p[:3, :3] - gain[:3] @ pc[:3].T
        cov = 0.5 * (cov + cov.T)
        if not np.isfinite(x_fix).all() or np.any(np.diag(cov) < 0.0):
            return None
        self._complete = n_fix == n_cand
        if n_fix < n_cand:
            # too few integers leave the position essentially float: compare
            # with the precision all candidates together would give
            pd = p[:3][:, ia] @ dm.T
            try:
                ideal = p[:3, :3] - pd @ np.linalg.solve(dm @ p[np.ix_(ia, ia)] @ dm.T, pd.T)
            except np.linalg.LinAlgError:
                return None
            if np.trace(cov) > self.max_sigma_factor ** 2 * max(np.trace(ideal), 0.0):
                return None
        return FixResult(x_fix, cov, n_fix, n_cand, ratio, success, (p, gain, pc))


def zt_dot(cm: np.ndarray, xa: np.ndarray) -> np.ndarray:
    """``cm @ xa`` for rows that sum to zero, evaluated on values reduced by
    their mean so that the large common part cancels exactly."""
    return cm @ (xa - xa.mean())
