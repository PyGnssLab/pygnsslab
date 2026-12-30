"""Least-squares adjustment of a network of baselines.

Every baseline is an observed coordinate difference of two stations with its
covariance matrix::

    dX_ij + v = X_j - X_i,        v ~ N(0, s0^2 Q_ij)

One or more stations with known coordinates give the datum; without any the
network is adjusted freely, that is the centre of the approximate coordinates
is kept (inner constraints).  Redundant baselines control each other: the
standardised residual of every baseline is tested, and the worst one can be
left out until all pass.

The covariances of baselines come from their float or fixed solutions, which
know nothing of errors that last for hours (multipath, troposphere) and are
too small.  The variance factor ``s0^2`` of the adjustment tells by how much;
the uncertainties of the result are scaled with it.  They are not made smaller
than the baselines state: a factor below 1 happens by chance in a small network.  Baselines computed from the
same observations are not independent: with ``n`` stations observing together
only ``n - 1`` of them are, further ones do not add information but improve
``s0^2`` and the uncertainties only seemingly.

References
----------
* Koch (1999), doi:10.1007/978-3-662-03976-2
* Ghilani (2017), doi:10.1002/9781119390664
* Baarda (1968), doi:10.54419/t8w4sg
* Pope (1976), https://geodesy.noaa.gov/library/pdfs/NOAA_TR_NOS_0065_NGS_0001.pdf
* Wilson and Hilferty (1931), doi:10.1073/pnas.17.12.684
* Wallace (1959), doi:10.1214/aoms/1177706095
* Brophy (1987), doi:10.3758/BF03205616

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from .._renamed import old_order
from ..coords import ecef_to_geodetic, enu_rotation

__all__ = ["Baseline", "BaselineResult", "NetworkAdjustment", "adjust_network", "loop_misclosures", "read_baselines", "write_baselines"]


@dataclass
class Baseline:
    """Observed vector from station ``start`` to station ``end`` [m]."""

    start: str
    end: str
    vector: np.ndarray
    cov: np.ndarray
    #: free text, e.g. the session
    label: str = ""

    def __post_init__(self):
        self.vector = np.asarray(self.vector, dtype=float).reshape(3)
        self.cov = np.asarray(self.cov, dtype=float).reshape(3, 3)
        if self.start == self.end:
            raise ValueError(f"baseline from {self.start} to itself")

    @property
    def length(self) -> float:
        return float(np.linalg.norm(self.vector))

    @classmethod
    def from_solution(cls, solution, start: Optional[str] = None, end: Optional[str] = None, label: str = "") -> "Baseline":
        """Baseline of a static solution of :func:`.relative.relative`."""
        if solution.final_xyz is None or solution.final_cov is None:
            raise ValueError("a static baseline solution is needed")
        return cls(start or str(solution.info["base_station"]), end or str(solution.info["station"]),
                   solution.info["baseline"], solution.final_cov, label)


_COLUMNS = ("start", "end", "label", "dx", "dy", "dz", "cxx", "cyy", "czz", "cxy", "cxz", "cyz")


def write_baselines(baselines: Sequence[Baseline], path: Union[str, Path], append: bool = True) -> Path:
    """Write baselines to a CSV file (metres and square metres), by default at
    the end of an existing one."""
    if isinstance(baselines, (str, Path)):
        old_order("write_baselines()", "baselines, path")
        baselines, path = path, baselines
    path = Path(path)
    new = not (append and path.exists() and path.stat().st_size > 0)
    with open(path, "w" if new else "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(_COLUMNS)
        for b in baselines:
            c = b.cov
            w.writerow([b.start, b.end, b.label] + [f"{v:.5f}" for v in b.vector]
                       + [f"{v:.6e}" for v in (c[0, 0], c[1, 1], c[2, 2], c[0, 1], c[0, 2], c[1, 2])])
    return path


def read_baselines(path: Union[str, Path]) -> List[Baseline]:
    """Read baselines written by :func:`write_baselines`."""
    out = []
    with open(path, newline="", encoding="utf-8") as f:
        rows = csv.DictReader(f)
        if rows.fieldnames is None or any(c not in rows.fieldnames for c in _COLUMNS if c != "label"):
            raise ValueError(f"{path}: not a file of baselines (columns {', '.join(_COLUMNS)})")
        for r in rows:
            c = {k: float(r[k]) for k in _COLUMNS[6:]}
            out.append(Baseline(r["start"], r["end"], [float(r[k]) for k in ("dx", "dy", "dz")],
                                [[c["cxx"], c["cxy"], c["cxz"]], [c["cxy"], c["cyy"], c["cyz"]], [c["cxz"], c["cyz"], c["czz"]]],
                                r.get("label") or ""))
    return out


@dataclass
class BaselineResult:
    """How a baseline fits to the network."""

    baseline: Baseline
    #: adjusted minus observed vector, east, north, up [m]
    residual: np.ndarray
    #: largest standardised residual of the three components
    test: float
    #: share of the baseline that is controlled by the others, 0 (not at
    #: all: an error stays unnoticed) to 1
    redundancy: float
    used: bool = True


@dataclass
class NetworkAdjustment:
    """Result of :func:`adjust_network`."""

    stations: List[str]
    xyz: np.ndarray                       # (n, 3) adjusted coordinates [m]
    cov: np.ndarray                       # (3 n, 3 n), scaled with the variance factor if it is larger than 1
    fixed: List[str]
    baselines: List[BaselineResult]
    variance_factor: float
    dof: int
    #: limits of the variance factor if the covariances of the baselines were
    #: right (95 %)
    limits: Tuple[float, float]
    info: Dict[str, object] = field(default_factory=dict)

    def coordinates(self, station: str) -> np.ndarray:
        return self.xyz[self.stations.index(station)]

    def _enu_cov(self, station: str) -> np.ndarray:
        i = self.stations.index(station)
        lat, lon, _ = (float(v) for v in ecef_to_geodetic(self.xyz[i]))
        rot = enu_rotation(lat, lon)
        return rot @ self.cov[3 * i: 3 * i + 3, 3 * i: 3 * i + 3] @ rot.T

    def sigma(self, station: str) -> np.ndarray:
        """Standard deviations east, north, up [m]."""
        return np.sqrt(np.maximum(np.diag(self._enu_cov(station)), 0.0))

    def ellipse(self, station: str, confidence: float = 0.95) -> Tuple[float, float, float]:
        """Horizontal error ellipse: semi-major and semi-minor axis [m] and
        azimuth of the major axis [deg]; ``confidence`` 0.394 is the standard
        ellipse of a network with many redundant observations.  With few of
        them the variance factor is uncertain and the ellipse larger (it
        follows from the F-distribution with 2 and ``dof`` degrees of freedom)."""
        c = self._enu_cov(station)[:2, :2]
        w, v = np.linalg.eigh(c)
        miss = 1.0 - confidence
        k = np.sqrt(self.dof * (miss ** (-2.0 / self.dof) - 1.0) if self.dof > 0 else -2.0 * np.log(miss))
        a, b = np.sqrt(np.maximum(w[::-1], 0.0)) * k
        return float(a), float(b), float(np.degrees(np.arctan2(v[0, 1], v[1, 1])) % 180.0)

    def write_csv(self, path: Union[str, Path], projection=None, geoid=None) -> Path:
        """Coordinates and standard deviations [m] of the stations; with
        easting, northing and the height above the geoid if a ``projection``
        and a ``geoid`` are given (:func:`pygnsslab.projection.map_positions`)."""
        from ..projection import map_positions

        path = Path(path)
        maps = map_positions(self.xyz, projection, geoid).columns()
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["station", "x", "y", "z", "sigma_east", "sigma_north", "sigma_up", "fixed", *maps])
            for i, (s, x) in enumerate(zip(self.stations, self.xyz)):
                w.writerow([s] + [f"{v:.4f}" for v in x] + [f"{v:.5f}" for v in self.sigma(s)] + [int(s in self.fixed)]
                           + [f"{v[i]:.4f}" for v in maps.values()])
        return path

    def summary(self) -> str:
        used = [b for b in self.baselines if b.used]
        lines = [f"network of {len(self.stations)} stations, {len(used)} baselines, {self.dof} redundant observations",
                 f"  datum: {'held fixed: ' + ', '.join(self.fixed) if self.fixed else 'free network'}"]
        if self.dof > 0:
            low, high = self.limits
            verdict = "agrees with" if low <= self.variance_factor <= high else "is not within"
            lines.append(f"  variance factor {self.variance_factor:.2f}, which {verdict} {low:.2f} to {high:.2f}; standard deviations of the "
                         f"baselines times {np.sqrt(max(self.variance_factor, 1.0)):.1f}")
        else:
            lines.append("  no redundancy: errors cannot be detected")
        lines.append(f"  {'station':9s} {'X':>15s} {'Y':>15s} {'Z':>15s}   {'sigma E   N   U [mm]':>20s}   ellipse 95 % [mm]")
        for s, x in zip(self.stations, self.xyz):
            e, (a, b, az) = 1e3 * self.sigma(s), self.ellipse(s)
            text = "held fixed" if s in self.fixed else f"{e[0]:6.1f} {e[1]:6.1f} {e[2]:6.1f}   {1e3 * a:5.1f} x {1e3 * b:4.1f}, azimuth {az:3.0f} deg"
            lines.append(f"  {s:9s} {x[0]:15.4f} {x[1]:15.4f} {x[2]:15.4f}   {text}")
        lines.append(f"  {'baseline':19s} {'length':>11s}   {'residual E   N   U [mm]':>23s}   test  redundancy")
        for b in self.baselines:
            r = 1e3 * b.residual
            lines.append(f"  {b.baseline.start:8s} - {b.baseline.end:8s} {b.baseline.length / 1e3:8.3f} km   {r[0]:7.1f} {r[1]:7.1f} {r[2]:7.1f}   "
                         f"{b.test:4.1f}  {b.redundancy:4.2f}{'' if b.used else '   left out'}")
        return "\n".join(lines)


def _chi2_quantile(p_normal: float, dof: int) -> float:
    """Quantile of the chi-square distribution for a quantile of the normal
    distribution (Wilson-Hilferty approximation)."""
    c = 2.0 / (9.0 * dof)
    return dof * max(1.0 - c + p_normal * np.sqrt(c), 0.0) ** 3


def _as_normal(t: float, dof: int) -> float:
    """Value of a normal distribution that is as improbable as ``t`` of
    Student's distribution (an approximation, good to about 1 %)."""
    return (8.0 * dof + 1.0) / (8.0 * dof + 3.0) * float(np.sqrt(dof * np.log1p(t * t / dof)))


def _approximate(baselines: Sequence[Baseline], known: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Coordinates of all stations by adding baselines."""
    out = {k: np.asarray(v, dtype=float) for k, v in known.items()}
    left = list(baselines)
    while left:
        rest = []
        for b in left:
            if b.start in out and b.end not in out:
                out[b.end] = out[b.start] + b.vector
            elif b.end in out and b.start not in out:
                out[b.start] = out[b.end] - b.vector
            elif b.start not in out:
                rest.append(b)
        if len(rest) == len(left):
            names = sorted({s for b in rest for s in (b.start, b.end)})
            raise ValueError(f"not connected with a known station: {', '.join(names)}")
        left = rest
    return out


def adjust_network(
    baselines: Sequence[Baseline],
    fixed: Optional[Dict[str, np.ndarray]] = None,
    approximate: Optional[Dict[str, np.ndarray]] = None,
    remove_outliers: bool = False,
    limit: float = 3.29,
    relative_error: float = 0.0,
    constant_error: float = 0.0,
) -> NetworkAdjustment:
    """Adjust a network of baselines.

    Parameters
    ----------
    baselines : observed vectors with covariances
    fixed : coordinates of the stations that are held fixed; without any the
        network is adjusted freely about ``approximate``
    approximate : coordinates of at least one station of a free network
    remove_outliers : leave out the baseline with the largest standardised
        residual and repeat, as long as it exceeds ``limit`` and the network
        stays connected
    limit : of the standardised residuals; 3.29 is exceeded by chance once in a
        thousand normally distributed values.  How well a small network knows its
        variance factor is taken into account
    relative_error, constant_error : added to the variance of every component
        of a baseline: errors proportional to its length (e.g. ``1e-7``) and
        constant ones [m]; use them if long and short baselines are adjusted
        together
    """
    obs = list(baselines)
    if not obs:
        raise ValueError("no baselines")
    fixed = {k: np.asarray(v, dtype=float) for k, v in (fixed or {}).items()}
    names = sorted({s for b in obs for s in (b.start, b.end)})
    unknown = [s for s in fixed if s not in names]
    if unknown:
        raise ValueError(f"fixed stations without a baseline: {', '.join(unknown)}")
    start = fixed or {k: v for k, v in (approximate or {}).items() if k in names}
    if not start:
        raise ValueError("a network needs the coordinates of at least one station (fixed or approximate)")
    x0 = _approximate(obs, start)
    index = {s: i for i, s in enumerate(names)}
    n = len(names)
    free = np.array([i for s, i in index.items() if s not in fixed], dtype=int)
    if free.size == 0:
        raise ValueError("all stations are held fixed")
    cols = (3 * np.repeat(free, 3) + np.tile(np.arange(3), free.size))
    cov = [b.cov + np.eye(3) * ((relative_error * b.length) ** 2 + constant_error ** 2) for b in obs]
    used = np.ones(len(obs), dtype=bool)
    x_all = np.array([x0[s] for s in names])

    while True:
        normal, right = np.zeros((3 * n, 3 * n)), np.zeros(3 * n)
        for b, q, u in zip(obs, cov, used):
            if not u:
                continue
            i, j, w = 3 * index[b.start], 3 * index[b.end], np.linalg.inv(q)
            l = b.vector - (x_all[index[b.end]] - x_all[index[b.start]])
            for p, sp in ((i, -1.0), (j, 1.0)):
                right[p: p + 3] += sp * w @ l
                for r, sr in ((i, -1.0), (j, 1.0)):
                    normal[p: p + 3, r: r + 3] += sp * sr * w
        nn = normal[np.ix_(cols, cols)]
        if fixed:
            inv = np.linalg.inv(nn)
        else:                                               # the mean of the corrections is zero
            g = np.tile(np.eye(3), n) / np.sqrt(n)
            scale = np.trace(nn) / nn.shape[0]
            inv = np.linalg.inv(nn + scale * g.T @ g) - g.T @ g / scale
        dx = np.zeros(3 * n)
        dx[cols] = inv @ right[cols]
        x = x_all + dx.reshape(-1, 3)
        q_all = np.zeros((3 * n, 3 * n))
        q_all[np.ix_(cols, cols)] = inv
        vtpv, rows = 0.0, []
        for b, q, u in zip(obs, cov, used):
            i, j = 3 * index[b.start], 3 * index[b.end]
            v = (x[index[b.end]] - x[index[b.start]]) - b.vector
            ql = (q_all[i: i + 3, i: i + 3] + q_all[j: j + 3, j: j + 3] - q_all[i: i + 3, j: j + 3] - q_all[j: j + 3, i: i + 3])
            lat, lon, _ = (float(c) for c in ecef_to_geodetic(x[index[b.start]]))
            rot = enu_rotation(lat, lon)
            qv = q - ql if u else q + ql                    # a baseline left out is independent of the result
            if u:
                vtpv += float(v @ np.linalg.solve(q, v))
            var = np.diag(rot @ qv @ rot.T)
            e = rot @ v
            controlled = var > 1e-6 * np.diag(rot @ q @ rot.T)
            t = np.where(controlled, np.abs(e) / np.sqrt(np.where(controlled, var, 1.0)), 0.0)
            red = float(np.trace(qv @ np.linalg.inv(q))) / 3.0 if u else 1.0
            rows.append((b, e, float(t.max()), min(max(red, 0.0), 1.0), bool(u)))
        dof = 3 * int(used.sum()) - (cols.size if fixed else cols.size - 3)
        s2 = vtpv / dof if dof > 0 else 1.0
        s0 = np.sqrt(max(s2, 1e-12))
        rows = [BaselineResult(b, e, t / s0, r, u) for b, e, t, r, u in rows]
        if not remove_outliers or dof <= 3:
            break
        # with an outlier the variance factor is too large as well: the test
        # uses the factor that the other baselines would give
        worst, score = None, limit
        for k, r in enumerate(rows):
            if r.used and r.redundancy > 0.05 and dof > 3:
                rest = max((vtpv - (r.test * s0) ** 2) / (dof - 1), 1e-12)
                t = _as_normal(r.test * s0 / np.sqrt(rest), dof - 1)
                if t > score and _connected([o for m, o in enumerate(obs) if used[m] and m != k], names, set(fixed)):
                    worst, score = k, t
        if worst is None:
            break
        used[worst] = False

    limits = (_chi2_quantile(-1.96, dof) / dof, _chi2_quantile(1.96, dof) / dof) if dof > 0 else (np.nan, np.nan)
    return NetworkAdjustment(names, x, q_all * max(s2, 1.0), sorted(fixed), rows, float(s2), int(dof), limits,
                             {"left_out": [f"{b.start} - {b.end}" for b, u in zip(obs, used) if not u]})


def _connected(baselines: Sequence[Baseline], names: Sequence[str], fixed: set) -> bool:
    """Whether all stations are connected with each other or a fixed station."""
    group = {s: s for s in names}

    def root(s):
        while group[s] != s:
            s = group[s]
        return s

    for b in baselines:
        group[root(b.start)] = root(b.end)
    anchor = sorted(fixed)
    for s in anchor[1:]:
        group[root(s)] = root(anchor[0])
    return len({root(s) for s in names}) == 1


def loop_misclosures(baselines: Sequence[Baseline]) -> List[Tuple[Tuple[str, str, str], np.ndarray]]:
    """Misclosure [m] of every triangle of baselines: the sum of the three
    vectors around it, which is zero without errors."""
    vector = {}
    for b in baselines:
        vector[b.start, b.end], vector[b.end, b.start] = b.vector, -b.vector
    names = sorted({s for b in baselines for s in (b.start, b.end)})
    out = []
    for i, a in enumerate(names):
        for j in range(i + 1, len(names)):
            for k in range(j + 1, len(names)):
                b, c = names[j], names[k]
                if (a, b) in vector and (b, c) in vector and (c, a) in vector:
                    out.append(((a, b, c), vector[a, b] + vector[b, c] + vector[c, a]))
    return out
