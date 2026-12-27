"""Integer least-squares ambiguity estimation (LAMBDA / MLAMBDA).

Given float ambiguities ``a`` with covariance ``Q`` the integer vector that
minimises ``(a - z)^T Q^-1 (a - z)`` is searched after a decorrelating
Z-transformation.

References
----------
* Teunissen (1995), doi:10.1007/BF00863419
* Chang et al. (2005), doi:10.1007/s00190-005-0004-x
* Teunissen (1999), doi:10.1007/s001900050269
* Teunissen (1998), doi:10.1007/s001900050199
* Verhagen and Teunissen (2013), doi:10.1007/s10291-012-0299-z

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Callable, Optional, Tuple

import numpy as np


class LambdaError(ValueError):
    """The covariance matrix is not positive definite."""


def _ltdl(q: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Factorisation Q = L^T D L with L unit lower triangular."""
    try:
        # Cholesky factor of the reversed matrix gives Q = U U^T, U upper triangular
        u = np.linalg.cholesky(q[::-1, ::-1])[::-1, ::-1]
    except np.linalg.LinAlgError as exc:
        raise LambdaError("covariance matrix is not positive definite") from exc
    diag = np.diag(u).copy()
    low = (u / diag[None, :]).T
    return np.ascontiguousarray(low), diag ** 2


def _reduce(low: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Decorrelate in place; returns the transformation Z (integer, unimodular)."""
    n = d.size
    z = np.eye(n)

    def gauss_column(j: int) -> None:
        """Integer Gauss transformations making |L[i, j]| <= 0.5 for i > j."""
        i = j + 1
        while i < n:
            mu = np.rint(low[i:, j])
            nz = np.flatnonzero(mu)
            if nz.size == 0:
                return
            i += int(nz[0])
            m = mu[nz[0]]
            low[i:, j] -= m * low[i:, i]
            z[:, j] -= m * z[:, i]
            i += 1

    j = n - 2
    k = n - 2
    while j >= 0:
        if j <= k:
            gauss_column(j)
        delta = d[j] + low[j + 1, j] ** 2 * d[j + 1]
        if delta + 1e-6 * d[j + 1] < d[j + 1]:
            # swap ambiguities j and j + 1
            eta = d[j] / delta
            lam = d[j + 1] * low[j + 1, j] / delta
            d[j] = eta * d[j + 1]
            d[j + 1] = delta
            a0 = low[j, :j].copy()
            a1 = low[j + 1, :j].copy()
            low[j, :j] = -low[j + 1, j] * a0 + a1
            low[j + 1, :j] = eta * a0 + lam * a1
            low[j + 1, j] = lam
            low[j + 2 :, [j, j + 1]] = low[j + 2 :, [j + 1, j]]
            z[:, [j, j + 1]] = z[:, [j + 1, j]]
            k = j
            # the pairs above j + 1 were checked on the way down and are not
            # affected by the swap: continue with the pair (j + 1, j + 2)
            j = min(j + 1, n - 2)
        else:
            j -= 1
    return z


def decorrelate(q: np.ndarray, z0: Optional[np.ndarray] = None):
    """Z-transformation of a covariance matrix.

    Returns ``(z, low, d)`` with ``z.T @ q @ z = low.T @ diag(d) @ low``.  A
    transformation found earlier for a similar matrix can be passed as
    ``z0`` to shorten the reduction.
    """
    q = 0.5 * (np.asarray(q, dtype=float) + np.asarray(q, dtype=float).T)
    if z0 is not None and z0.shape == q.shape:
        qz = z0.T @ q @ z0
        low, d = _ltdl(0.5 * (qz + qz.T))
        return z0 @ _reduce(low, d), low, d
    low, d = _ltdl(q)
    return _reduce(low, d), low, d


def _descend(low, d, zs, k, z, zb, s_row, dist):
    """Bootstrapped completion of a partial candidate below level ``k``.

    ``z[k:]`` holds the chosen integers and ``zb[k]`` the conditional float
    value of level ``k``; ``s_row`` is the row of accumulated corrections of
    level ``k`` and ``dist`` the squared distance of the levels above ``k``.
    Returns the full candidate and its squared distance.
    """
    z = z.copy()
    s_row = s_row.copy()
    y = zb - z[k]
    dist = dist + y * y / d[k]
    while k > 0:
        s_row[:k] += (z[k] - zb) * low[k, :k]
        k -= 1
        zb = zs[k] + s_row[k]
        z[k] = round(zb)
        y = zb - z[k]
        dist += y * y / d[k]
    return z, dist


def _bootstrap_pair(low: np.ndarray, d: np.ndarray, zs: np.ndarray, trials: int = 4) -> Tuple[float, float]:
    """Squared distances of the bootstrapped solution and of its best neighbour.

    The neighbours (one level moved to the second nearest integer, the
    levels below re-bootstrapped) bound the ellipsoid of a two-candidate
    search far better than the neighbour on the last level.
    """
    n = d.size
    z = np.zeros(n)
    zb = np.zeros(n)
    dist = np.zeros(n)            # distance of the levels above
    rows = np.zeros((n, n))
    acc = 0.0
    row = np.zeros(n)
    for k in range(n - 1, -1, -1):
        zb[k] = zs[k] + row[k]
        z[k] = round(zb[k])
        dist[k] = acc
        rows[k] = row
        y = zb[k] - z[k]
        acc += y * y / d[k]
        if k > 0:
            row = row.copy()
            row[:k] += (z[k] - zb[k]) * low[k, :k]
    frac = zb - z
    lower = dist + (1.0 - np.abs(frac)) ** 2 / d          # lower bounds of the neighbours
    second = np.inf
    for k in np.argsort(lower)[:trials]:
        if lower[k] >= second:
            break
        alt = z.copy()
        alt[k] += 1.0 if frac[k] >= 0 else -1.0
        _, score = _descend(low, d, zs, int(k), alt, zb[k], rows[k], dist[k])
        second = min(second, score)
    return float(acc), float(second)


def _search(
    low: np.ndarray,
    d: np.ndarray,
    zs: np.ndarray,
    m: int,
    max_loops: int = 200000,
    ratio_cap: Optional[float] = None,
):
    """Find the ``m`` best integer vectors for the decorrelated problem.

    With ``ratio_cap`` only candidates closer than ``ratio_cap`` times the
    squared distance of the bootstrapped solution are searched, which is
    sufficient for a ratio test and bounds the effort in high dimensions;
    fewer than ``m`` candidates may then be returned.

    Returns ``(candidates (n, count), distances (count,), complete)``;
    ``complete`` is False if the loop limit stopped the search.
    """
    n = d.size
    bound = np.inf
    if m == 2:
        first, second = _bootstrap_pair(low, d, zs)
        bound = max(first, second)
        if ratio_cap is not None:
            bound = min(bound, ratio_cap * first)
        bound = bound * (1.0 + 1e-9) + 1e-12
    sgn = lambda v: 1.0 if v > 0 else -1.0  # noqa: E731
    dist = np.zeros(n)
    zb = np.zeros(n)
    z = np.zeros(n)
    step = np.zeros(n)
    s_mat = np.zeros((n, n))
    cand = np.zeros((n, m))
    score = np.zeros(m)
    k = n - 1
    zb[k] = zs[k]
    z[k] = round(zb[k])
    y = zb[k] - z[k]
    step[k] = sgn(y)
    count = 0
    imax = 0
    maxdist = bound
    complete = False
    for _ in range(max_loops):
        newdist = dist[k] + y * y / d[k]
        if newdist < maxdist:
            if k != 0:
                k -= 1
                dist[k] = newdist
                s_mat[k, : k + 1] = s_mat[k + 1, : k + 1] + (z[k + 1] - zb[k + 1]) * low[k + 1, : k + 1]
                zb[k] = zs[k] + s_mat[k, k]
                z[k] = round(zb[k])
                y = zb[k] - z[k]
                step[k] = sgn(y)
            else:
                if count < m:
                    if count == 0 or newdist > score[imax]:
                        imax = count
                    cand[:, count] = z
                    score[count] = newdist
                    count += 1
                    if count == m:
                        maxdist = score[imax]
                else:
                    if newdist < score[imax]:
                        cand[:, imax] = z
                        score[imax] = newdist
                        imax = int(np.argmax(score))
                    maxdist = score[imax]
                z[0] += step[0]
                y = zb[0] - z[0]
                step[0] = -step[0] - sgn(step[0])
        else:
            if k == n - 1:
                complete = True
                break
            k += 1
            z[k] += step[k]
            y = zb[k] - z[k]
            step[k] = -step[k] - sgn(step[k])
    order = np.argsort(score[:count])
    return cand[:, order], score[order], complete


def lambda_search(a: np.ndarray, q: np.ndarray, n_candidates: int = 2):
    """Integer least-squares estimation.

    Parameters
    ----------
    a : float ambiguities (n,) in cycles
    q : their covariance matrix (n, n)
    n_candidates : number of best integer vectors to return

    Returns
    -------
    candidates : (n_candidates, n) integer vectors, best first
    residuals : (n_candidates,) squared norms ``(a - z)^T Q^-1 (a - z)``
    """
    a = np.asarray(a, dtype=float)
    q = np.asarray(q, dtype=float)
    n = a.size
    if q.shape != (n, n):
        raise ValueError("covariance matrix has the wrong shape")
    if n == 0:
        return np.zeros((n_candidates, 0)), np.zeros(n_candidates)
    z, low, d = decorrelate(q)
    # remove the integer part first to keep the search well scaled
    base = np.round(a)
    zs = z.T @ (a - base)
    cand, score, _ = _search(low, d, zs, n_candidates)
    fixed = np.linalg.solve(z.T, cand)
    out = np.rint(fixed).T + base[None, :]
    if out.shape[0] < n_candidates:
        pad = n_candidates - out.shape[0]
        out = np.vstack([out, np.repeat(out[-1:], pad, axis=0)])
        score = np.concatenate([score, np.full(pad, np.inf)])
    return out, score


#: critical values of :func:`fixed_failure_ratio` for a failure rate of 0.001,
#: by the number of ambiguities (rows) and the bootstrapped success rate
_FFRT_SIZE = (4, 6, 8, 11, 15, 20, 26, 33, 42)
_FFRT_SUCCESS = (0.9, 0.97, 0.99, 0.997, 0.999, 0.9997)
_FFRT_RATIO = (
    (7.21, 3.30, 2.01, 1.35, 1.02, 1.00),
    (3.90, 2.41, 1.65, 1.24, 1.02, 1.00),
    (3.13, 2.24, 1.65, 1.24, 1.02, 1.00),
    (2.59, 2.04, 1.60, 1.23, 1.01, 1.00),
    (1.99, 1.70, 1.43, 1.16, 1.00, 1.00),
    (1.70, 1.52, 1.33, 1.14, 1.00, 1.00),
    (1.51, 1.40, 1.25, 1.10, 1.00, 1.00),
    (1.38, 1.30, 1.19, 1.08, 1.00, 1.00),
    (1.29, 1.25, 1.17, 1.08, 1.00, 1.00),
)


def fixed_failure_ratio(size: int, success: float) -> float:
    """Threshold of the ratio test (second best / best) for a fixed failure rate.

    A constant threshold is too strict for strong models (many ambiguities,
    high success rate) and too loose for weak ones.  Here the threshold keeps
    the probability of accepting wrong integers at 0.001 (Verhagen and
    Teunissen 2013).  The values come from Monte-Carlo simulations with
    covariance matrices of real PPP epochs, see
    ``studies/ppp_ar_convergence``.  They hold for a correct covariance
    matrix, so the success rate should be computed with realistic, not with
    formal standard deviations.
    """
    if success >= 0.9997:
        return 1.0
    x = np.log(np.clip(size, _FFRT_SIZE[0], _FFRT_SIZE[-1]))
    y = np.log10(1.0 - max(success, _FFRT_SUCCESS[0]))
    ly = np.log10(1.0 - np.array(_FFRT_SUCCESS))[::-1]
    column = [np.interp(y, ly, row[::-1]) for row in np.array(_FFRT_RATIO)]
    return float(np.interp(x, np.log(_FFRT_SIZE), column))


def partial_lambda(
    a: np.ndarray,
    q: np.ndarray,
    min_success: float = 0.99,
    ratio: float = 3.0,
    min_size: int = 1,
    z0: Optional[np.ndarray] = None,
    info: Optional[dict] = None,
    critical: Optional[Callable[[int, float], float]] = None,
    sigma_scale: float = 1.0,
    search: Optional[Callable] = None,
) -> Optional[Tuple[np.ndarray, np.ndarray, float, float]]:
    """Partial ambiguity resolution in the decorrelated space.

    After the Z-transformation the ambiguities are ordered by their
    conditional precision.  The largest subset of the most precise ones whose
    bootstrapped success rate reaches ``min_success`` is searched; if the
    ratio test fails, the subset is shrunk one by one.

    ``critical(size, success)`` replaces the constant threshold ``ratio`` by
    one that depends on the subset (e.g. :func:`fixed_failure_ratio`).  If
    ``info`` is a dictionary it receives the Z-transformation (``"z"``) and
    the best solution of the largest subset, accepted or not (``"largest"``,
    a tuple ``(zt, z)`` as below).  ``sigma_scale`` multiplies the standard
    deviations for the computation of the success rates.  ``search`` replaces
    the integer search: a function like :func:`lambda_search`, called with
    the decorrelated ambiguities of the subset and their covariance.

    Returns
    -------
    ``None`` if no subset of at least ``min_size`` ambiguities passes, else

    zt : (k, n) integer matrix; the resolved combinations are ``zt @ a``
    z : (k,) their integer values
    ratio : value of the ratio test (limited to ``max(10, 3 * ratio)``,
        beyond which the search is not continued)
    success : bootstrapped success rate of the subset
    """
    from math import erf, sqrt

    a = np.asarray(a, dtype=float)
    q = np.asarray(q, dtype=float)
    n = a.size
    if n < max(min_size, 1):
        return None
    z, low, d = decorrelate(q, z0)
    if info is not None:
        info["z"] = z
    base = np.round(a)
    zs = z.T @ (a - base)
    # success rate of the trailing subsets s..n-1
    prob = np.array([erf(1.0 / (2.0 * sigma_scale * sqrt(2.0 * v))) for v in d])
    cum = np.cumprod(prob[::-1])[::-1]
    start = np.where(cum >= min_success)[0]
    if start.size == 0:
        return None
    cap = max(10.0, 3.0 * ratio)
    qz = None if search is None else z.T @ q @ z
    for s in range(int(start[0]), n - max(min_size, 1) + 1):
        if search is None:
            cand, score, complete = _search(low[s:, s:], d[s:], zs[s:], 2, max_loops=20000, ratio_cap=cap)
        else:
            rows, score = search(zs[s:], qz[s:, s:], 2)
            cand, score, complete = np.asarray(rows, dtype=float).T, np.asarray(score, dtype=float), True
        if not complete or score.size == 0:
            continue
        # no second candidate inside the capped ellipsoid: the ratio exceeds the cap
        value = float(score[1] / score[0]) if score.size > 1 and score[0] > 0 else cap
        if info is not None and "largest" not in info:
            zt = np.rint(z[:, s:].T)
            info["largest"] = (zt, cand[:, 0] + zt @ base)
        need = ratio if critical is None else critical(n - s, float(cum[s]))
        if min(value, cap) >= need:
            zt = np.rint(z[:, s:].T)
            return zt, cand[:, 0] + zt @ base, min(value, cap), float(cum[s])
    return None


def ratio_test(residuals: np.ndarray, threshold: float = 3.0) -> Tuple[bool, float]:
    """Compare the best and second-best candidates.

    Returns ``(accepted, ratio)`` with ``ratio = second / best``.
    """
    best, second = float(residuals[0]), float(residuals[1])
    if not np.isfinite(second):
        return False, 0.0
    ratio = second / best if best > 0 else np.inf
    return bool(ratio >= threshold), float(ratio)


def bootstrap_success_rate(q: np.ndarray) -> float:
    """Success rate of integer bootstrapping after decorrelation, a sharp
    lower bound for the success rate of integer least squares."""
    from math import erf, sqrt

    _, _, d = decorrelate(q)
    p = 1.0
    for v in d:
        p *= erf(1.0 / (2.0 * sqrt(2.0 * v)))
    return float(p)
