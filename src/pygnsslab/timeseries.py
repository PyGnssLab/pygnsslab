"""Coordinate time series: how a station moves over the years.

Daily static positions (:func:`pygnsslab.pipeline.coordinate_series`) are
described, for each of the components east, north and up, by

* an offset and a velocity,
* an annual and a semi-annual oscillation,
* steps at given dates (change of the antenna, earthquake),
* noise: white noise plus flicker noise, whose power grows towards long periods.

Daily positions are correlated in time.  If this is ignored, the uncertainty
of a velocity comes out several times too small; here the share of flicker
noise is estimated from the likelihood (fractionally integrated noise, Hosking
1981; Bos et al. 2008) and taken into account.  :func:`robust_velocity` gives a
second estimate that needs no model of the oscillations and the noise.

References
----------
* Blewitt and Lavallée (2002), doi:10.1029/2001JB000570
* Zhang et al. (1997), doi:10.1029/97JB01380
* Williams (2003), doi:10.1007/s00190-002-0283-4
* Hosking (1981), doi:10.1093/biomet/68.1.165
* Bos et al. (2008), doi:10.1007/s00190-007-0165-x
* Blewitt et al. (2016), doi:10.1002/2015JB012552

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Union

import numpy as np

from . import extensions, gtime
from .coords import ecef_to_enu, ecef_to_geodetic, enu_rotation

COMPONENTS = ("east", "north", "up")
_YEAR = 365.25


# ---------------------------------------------------------------------------
# series
# ---------------------------------------------------------------------------

@dataclass
class CoordinateSeries:
    """Positions of a station, one per session.

    Attributes
    ----------
    station : station id
    epochs : (n,) ``datetime64``, middle of the sessions
    xyz : (n, 3) ECEF coordinates [m]
    sigma : (n, 3) formal standard deviations of x, y, z [m]
    fixed : (n,) ambiguities resolved
    antenna, receiver : (n,) types from the observation files; a change is a
        likely date of a step
    reference : ECEF position east, north and up refer to (default: first one)
    """

    station: str
    epochs: np.ndarray
    xyz: np.ndarray
    sigma: np.ndarray
    fixed: np.ndarray
    antenna: np.ndarray
    receiver: np.ndarray
    reference: Optional[np.ndarray] = None
    failed: Dict[str, str] = field(default_factory=dict)

    def __post_init__(self):
        order = np.argsort(self.epochs, kind="stable")
        for name in ("epochs", "xyz", "sigma", "fixed", "antenna", "receiver"):
            setattr(self, name, np.asarray(getattr(self, name))[order])
        if self.reference is None and len(self.xyz):
            self.reference = self.xyz[0].copy()

    def __len__(self) -> int:
        return self.epochs.size

    @property
    def enu(self) -> np.ndarray:
        """East, north, up [m] against the reference position."""
        lat, lon, _ = ecef_to_geodetic(self.reference)
        return ecef_to_enu(self.xyz - self.reference, float(lat), float(lon))

    @property
    def enu_sigma(self) -> np.ndarray:
        lat, lon, _ = ecef_to_geodetic(self.reference)
        rot = enu_rotation(float(lat), float(lon))
        return np.sqrt((rot ** 2 @ self.sigma.T ** 2).T)

    def equipment_changes(self) -> List[tuple]:
        """``(epoch, kind, before, after)`` of every change of antenna or
        receiver; the epoch lies between the two sessions."""
        out = []
        for kind, v in (("antenna", self.antenna), ("receiver", self.receiver)):
            for i in np.where(v[1:] != v[:-1])[0]:
                middle = self.epochs[i] + (self.epochs[i + 1] - self.epochs[i]) // 2
                out.append((middle, kind, str(v[i]), str(v[i + 1])))
        return sorted(out)

    def write_csv(self, path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("station,epoch,x,y,z,sx,sy,sz,fixed,antenna,receiver\n")
            for i in range(len(self)):
                fh.write(self._row(i))

    def _row(self, i: int) -> str:
        x, s = self.xyz[i], self.sigma[i]
        clean = lambda v: str(v).replace(",", " ").strip()  # noqa: E731
        return (f"{self.station},{gtime.format_epoch(self.epochs[i], 0).replace(' ', 'T')},{x[0]:.5f},{x[1]:.5f},{x[2]:.5f},"
                f"{s[0]:.5f},{s[1]:.5f},{s[2]:.5f},{int(self.fixed[i])},{clean(self.antenna[i])},{clean(self.receiver[i])}\n")

    @classmethod
    def read_csv(cls, path) -> "CoordinateSeries":
        with open(path, encoding="utf-8") as fh:
            rows = [line.rstrip("\n").split(",") for line in fh][1:]
        rows = [r for r in rows if len(r) == 11]
        if not rows:
            raise ValueError(f"{path}: no positions")
        num = np.array([[float(v) for v in r[2:8]] for r in rows])
        return cls(rows[0][0], np.array([r[1] for r in rows], dtype="datetime64[ns]"), num[:, :3], num[:, 3:],
                   np.array([r[8] == "1" for r in rows]), np.array([r[9] for r in rows]), np.array([r[10] for r in rows]))

    def fit(self, steps: Optional[Sequence] = None, periods: Sequence[float] = (1.0, 0.5), **kwargs) -> "Motion":
        """Motion model of all three components.

        ``steps``: dates of steps; ``None``: every change of the antenna.
        Further arguments are those of :func:`fit_component`.
        """
        if steps is None:
            steps = [e for e, kind, *_ in self.equipment_changes() if kind == "antenna"]
        steps = np.array([gtime.to_datetime64(s) for s in steps], dtype="datetime64[ns]")
        t = decimal_years(self.epochs)
        at = decimal_years(steps)
        usable = np.isfinite(self.xyz).all(axis=1)
        y = np.where(usable[:, None], self.enu, np.nan)
        return Motion(self.station, self.epochs, {
            name: fit_component(t, y[:, i], at, periods, **kwargs) for i, name in enumerate(COMPONENTS)}, steps)


    def suggest_step(self, steps: Optional[Sequence] = None, periods: Sequence[float] = (1.0, 0.5), ratio: float = 1.5):
        """Date at which a further step describes the series much better.

        An earthquake or an unnoticed change at the station that is not
        modelled falsifies the velocity.  Every gap between two positions is
        tried; returns ``(epoch, factor)``, the middle of the best gap and the
        factor by which the scatter of the three components decreases
        (geometric mean), or ``None`` if it is below ``ratio``.  A slow
        change of the velocity can look like a step: check the date.
        """
        motion = self.fit(steps, periods)
        t = decimal_years(self.epochs)
        good = np.isfinite(self.xyz).all(axis=1) & ~np.any([c.outlier for c in motion.components.values()], axis=0)
        t, y, epochs = t[good], self.enu[good], self.epochs[good]
        known = list(decimal_years(motion.step_epochs))

        def scatter(at):
            a = _design(t, at, periods, t[0])
            r = y - a @ np.linalg.lstsq(a, y, rcond=None)[0]
            return np.sqrt((r ** 2).sum(axis=0) / max(t.size - np.linalg.matrix_rank(a), 1))

        before, best = scatter(known), None
        for i in range(3, t.size - 3):               # at least three positions on both sides
            factor = float(np.exp(np.mean(np.log(before / np.maximum(scatter(known + [t[i]]), 1e-9)))))
            if best is None or factor > best[1]:
                best = (epochs[i - 1] + (epochs[i] - epochs[i - 1]) // 2, factor)
        return best if best is not None and best[1] >= ratio else None


def decimal_years(epochs) -> np.ndarray:
    """Years since 2000-01-01 12:00 (365.25 days each)."""
    t = np.asarray(epochs, dtype="datetime64[ns]") - np.datetime64("2000-01-01T12:00:00", "ns")
    return t.astype(np.int64) / 1e9 / 86400.0 / _YEAR


# ---------------------------------------------------------------------------
# motion model
# ---------------------------------------------------------------------------

@dataclass
class ComponentFit:
    """Motion of one component; metres and years."""

    velocity: float
    velocity_sigma: float
    amplitudes: Dict[float, float]        # period [years] -> amplitude [m]
    amplitude_sigmas: Dict[float, float]
    phases: Dict[float, float]            # time of the maximum, fraction of the period since 1 January
    steps: np.ndarray                     # size of every step [m]
    step_sigmas: np.ndarray
    model: np.ndarray                     # values of the model at all epochs
    outlier: np.ndarray
    rms: float                            # of the residuals without the outliers
    flicker: float                        # share of flicker noise in the variance, 0 to 1
    robust: float                         # velocity of robust_velocity, steps removed
    robust_sigma: float
    parameters: np.ndarray                # of the model, see predict
    origin: float                         # epoch the offset refers to [years]
    step_times: np.ndarray                # [years]
    terms: np.ndarray = field(default_factory=lambda: np.zeros(0))        # factors of the own terms
    term_sigmas: np.ndarray = field(default_factory=lambda: np.zeros(0))
    term_functions: tuple = ()

    def predict(self, t) -> np.ndarray:
        """Coordinate [m] of the model at the epochs ``t`` [years], see
        :func:`decimal_years`."""
        return _design(np.asarray(t, dtype=float), self.step_times, list(self.amplitudes), self.origin,
                       self.term_functions) @ self.parameters


@dataclass
class Motion:
    """Motion model of a station, see :meth:`CoordinateSeries.fit`."""

    station: str
    epochs: np.ndarray
    components: Dict[str, ComponentFit]
    step_epochs: np.ndarray

    @property
    def velocity(self) -> np.ndarray:
        """East, north, up [m/year]."""
        return np.array([c.velocity for c in self.components.values()])

    @property
    def velocity_sigma(self) -> np.ndarray:
        return np.array([c.velocity_sigma for c in self.components.values()])

    def predict(self, epochs) -> np.ndarray:
        """East, north, up [m] of the model at any epochs, against the
        reference position of the series."""
        t = decimal_years(np.atleast_1d(epochs))
        return np.column_stack([c.predict(t) for c in self.components.values()])

    def summary(self) -> str:
        span = (self.epochs[-1] - self.epochs[0]) / np.timedelta64(1, "D") / _YEAR
        lines = [f"{self.station}: {self.epochs.size} positions in {span:.1f} years, "
                 f"{str(self.epochs[0])[:10]} to {str(self.epochs[-1])[:10]}",
                 "             velocity [mm/yr]   robust [mm/yr]   annual [mm]   semi-annual [mm]   scatter [mm]   outliers"]
        for name, c in self.components.items():
            amp = [f"{1e3 * c.amplitudes[p]:4.1f} +- {1e3 * c.amplitude_sigmas[p]:3.1f}" if p in c.amplitudes else "     -    "
                   for p in (1.0, 0.5)]
            lines.append(f"  {name:6s}  {1e3 * c.velocity:7.2f} +- {1e3 * c.velocity_sigma:4.2f}  {1e3 * c.robust:7.2f} +- "
                         f"{1e3 * c.robust_sigma:4.2f}   {amp[0]}    {amp[1]}       {1e3 * c.rms:5.1f}         {int(c.outlier.sum())}")
        for i, e in enumerate(self.step_epochs):
            size = ", ".join(f"{n} {1e3 * c.steps[i]:+.1f} +- {1e3 * c.step_sigmas[i]:.1f}" for n, c in self.components.items())
            lines.append(f"  step {str(e)[:10]} [mm]: {size}")
        for i, f in enumerate(next(iter(self.components.values())).term_functions):
            size = ", ".join(f"{n} {1e3 * c.terms[i]:+.1f} +- {1e3 * c.term_sigmas[i]:.1f}" for n, c in self.components.items())
            lines.append(f"  {getattr(f, '__name__', 'term')} [mm]: {size}")
        if span < 2.5:
            lines.append("  less than 2.5 years: velocity and oscillations cannot be separated reliably")
        return "\n".join(lines)


def _design(t, steps, periods, t0: float, terms=()) -> np.ndarray:
    cols = [np.ones_like(t), t - t0]
    for p in periods:
        cols += [np.cos(2 * np.pi * t / p), np.sin(2 * np.pi * t / p)]
    cols += [(t >= s).astype(float) for s in steps]
    cols += [np.broadcast_to(np.asarray(f(t), dtype=float), t.shape) for f in terms]
    return np.column_stack(cols)


def _flicker(t) -> np.ndarray:
    """Covariance of flicker noise at the epochs, apart from a constant; mean
    variance 1 about the mean value.

    The noise of a station did not begin with the first position.  With an
    infinite past its variance is infinite, but the variance of the difference
    of two positions ``k`` days apart is not::

        4 / pi * (1 + 1/3 + 1/5 + ... + 1/(2 k - 1))

    for innovations of variance 1 per day (integral of the spectrum
    ``1 / |2 sin(w/2)|`` of fractionally integrated noise with d = 1/2).  This
    is enough, because an offset is always estimated.  For the same reason any
    constant may be added; 1 keeps the matrix regular.
    """
    day = np.round((t - t[0]) * _YEAR).astype(int)
    lag = np.abs(day[:, None] - day[None, :])
    gamma = np.concatenate([[0.0], 4.0 / np.pi * np.cumsum(1.0 / (2.0 * np.arange(1, lag.max() + 1) - 1.0))])[lag]
    cov = -0.5 * (gamma - gamma.mean(axis=0) - gamma.mean(axis=1)[:, None] + gamma.mean())
    return cov / np.mean(np.diag(cov)) + 1.0


def _solve(a, y, var):
    """Weighted least squares with independent values of variance ``var``:
    parameters, cofactors, restricted log-likelihood with the variance factor
    estimated, variance factor."""
    aw, yw = a / np.sqrt(var)[:, None], y / np.sqrt(var)
    n = aw.T @ aw
    x = np.linalg.solve(n, aw.T @ yw)
    v = yw - aw @ x
    dof = max(y.size - a.shape[1], 1)
    s2 = float(v @ v) / dof
    logl = -0.5 * (dof * np.log(max(s2, 1e-30)) + np.log(var).sum() + np.linalg.slogdet(n)[1])
    return x, np.linalg.inv(n), logl, s2


def fit_component(
    t,
    y,
    steps: Sequence[float] = (),
    periods: Sequence[float] = (1.0, 0.5),
    outlier_sigma: float = 5.0,
    flicker: Optional[float] = None,
    noise: Union[str, Callable] = "flicker",
    terms: Sequence[Callable] = (),
) -> ComponentFit:
    """Motion model of one component.

    Parameters
    ----------
    t : epochs [years] (:func:`decimal_years`)
    y : coordinates [m]; NaN: not used
    steps : epochs of steps [years]
    periods : of the oscillations [years]
    outlier_sigma : values farther from the model than this many robust
        standard deviations are left out
    flicker : share of flicker noise in the variance; ``None``: estimated
    noise : correlated noise besides white noise: ``"flicker"`` or an own model
        (:data:`pygnsslab.extensions.noise_models`), whose share ``flicker`` then is
    terms : own parts of the motion: functions (decimal years) -> values, of
        which a multiple is estimated, for example the decaying motion after
        an earthquake, ``lambda t: np.log1p(np.maximum(t - t0, 0) / 0.1)``
    """
    t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    # a step outside the data, or two without data in between, cannot be determined
    good = np.isfinite(y)
    steps = np.asarray(steps, dtype=float)
    origin = 0.5 * (t[0] + t[-1])
    terms = tuple(terms)
    a_all = _design(t, steps, periods, origin, terms)
    if good.sum() < 3:
        raise ValueError("at least three positions are needed")
    use = good.copy()
    for _ in range(10):
        a = a_all[use]
        keep = _determined(a)
        x = np.linalg.lstsq(a[:, keep], y[use], rcond=None)[0]
        r = y - a_all[:, keep] @ x
        s = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
        new = good & (np.abs(r) <= outlier_sigma * max(s, 1e-5))
        if np.array_equal(new, use) or new.sum() < keep.sum() + 2:
            break
        use = new
    a = a_all[use]
    keep = _determined(a)
    if use.sum() < keep.sum() + 2:
        raise ValueError(f"{use.sum()} positions are not enough for {keep.sum()} parameters")
    # the eigenvectors of the flicker covariance make the values independent
    # for every share of flicker noise
    lam, vec = np.linalg.eigh(extensions.noise_models.resolve(noise)(t[use]))
    shares = [float(flicker)] if flicker is not None else list(np.linspace(0.0, 0.95, 20))
    ar, yr = vec.T @ a[:, keep], vec.T @ y[use]
    fits = [_solve(ar, yr, (1.0 - f) + f * np.maximum(lam, 0.0)) for f in shares]
    # short series do not determine the share well: instead of the most
    # likely one, the mean over all of them, weighted with their likelihood
    logl = np.array([f[2] for f in fits])
    weight = np.exp(logl - logl.max())
    weight /= weight.sum()
    x_ = sum(w * f[0] for w, f in zip(weight, fits))
    q_ = sum(w * (f[3] * f[1] + np.outer(f[0] - x_, f[0] - x_)) for w, f in zip(weight, fits))
    x = np.zeros(a.shape[1])
    q = np.full((a.shape[1],) * 2, np.nan)
    x[keep] = x_
    q[np.ix_(keep, keep)] = q_
    sig = np.sqrt(np.diag(q))
    model = a_all @ x
    amp, amp_s, pha = {}, {}, {}
    for i, p in enumerate(periods):
        c, s = x[2 + 2 * i], x[3 + 2 * i]
        amp[p] = float(np.hypot(c, s))
        g = np.array([c, s]) / max(amp[p], 1e-12)
        amp_s[p] = float(np.sqrt(g @ q[2 + 2 * i: 4 + 2 * i, 2 + 2 * i: 4 + 2 * i] @ g))
        pha[p] = float(np.arctan2(s, c) / (2 * np.pi) % 1.0)
    first = 2 + 2 * len(periods)
    last = first + steps.size
    v, vs = robust_velocity(t[good], y[good] - a_all[good][:, first:] @ x[first:])
    return ComponentFit(float(x[1]), float(sig[1]), amp, amp_s, pha, np.where(keep[first:last], x[first:last], np.nan), sig[first:last], model,
                        good & ~use, float(np.sqrt(np.mean((y[use] - model[use]) ** 2))), float(weight @ shares), v, vs,
                        x, origin, steps, np.where(keep[last:], x[last:], np.nan), sig[last:], terms)


def _determined(a) -> np.ndarray:
    """Columns that can be estimated: leaves out steps without data on one side."""
    keep = np.ones(a.shape[1], dtype=bool)
    for j in range(a.shape[1]):
        cols = np.where(keep[: j + 1])[0]
        if np.linalg.matrix_rank(a[:, cols], tol=1e-8 * max(a.shape)) < cols.size:
            keep[j] = False
    return keep


def robust_velocity(t, y, tolerance: float = 0.05):
    """Velocity and its standard deviation from pairs of positions one year
    apart (MIDAS, Blewitt et al. 2016).

    The median of the slopes is insensitive to outliers and to oscillations
    with a period of a year or its fractions.  Steps must be removed before,
    unless they are few compared with the number of years.  ``tolerance``:
    largest deviation from a full year [years].  NaN if there are less than
    ten such pairs.
    """
    t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    order = np.argsort(t)
    t, y = t[order], y[order]
    slopes = []
    for direction in (1, -1):                          # in both directions of time, as pairs may differ
        a, b = (t, y) if direction == 1 else (-t[::-1], -y[::-1])
        for i in range(a.size):
            j = i + 1 + int(np.argmin(np.abs(a[i + 1:] - a[i] - 1.0))) if i + 1 < a.size else -1
            if j > 0 and abs(a[j] - a[i] - 1.0) <= tolerance:
                slopes.append((b[j] - b[i]) / (a[j] - a[i]))
    slopes = np.array(slopes)
    if slopes.size < 20:
        return float("nan"), float("nan")
    for _ in range(2):
        v = np.median(slopes)
        s = 1.4826 * np.median(np.abs(slopes - v))
        slopes = slopes[np.abs(slopes - v) <= 2.0 * s] if s > 0 else slopes
    v = np.median(slopes)
    s = 1.4826 * np.median(np.abs(slopes - v))
    # number of independent slopes (each position is used in about four), and
    # the factor 3 for the correlation of the positions, as in the publication
    return float(v), float(3.0 * 1.2533 * s / np.sqrt(max(slopes.size / 4.0, 1.0)))
