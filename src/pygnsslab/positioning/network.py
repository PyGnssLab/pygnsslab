"""Network RTK: corrections of a reference station network.

A rover far from the nearest reference station (the *master*) suffers
from the distance-dependent errors of relative positioning: the
ionospheric delay (dispersive), the troposphere and the orbit errors
(non-dispersive).  A network of reference stations with known coordinates
observes these errors.  Once the double-difference ambiguities between the
master and each auxiliary station are fixed, the remaining phase
differences of a satellite

``r_a = (phi_a - phi_m) - (computed geometry) - lambda * N``

are the errors of the baseline master - auxiliary (plus a receiver clock
term that is common to all satellites and cancels in the double
differences of the rover).  Interpolated to the rover position they
correct the observations of the master, which can then be used as the
base of an ordinary baseline solution (:func:`.relative.relative`).

The three established ways of providing them are implemented:

* **VRS** (virtual reference station): the network computes observations
  of a virtual station a few metres from the rover (from the master
  observations, the geometric difference and the interpolated errors);
  the rover processes a very short baseline.  The interpolation uses the
  linear combination model of Han & Rizos (1996): weights of minimum norm
  that sum to one and reproduce the rover's horizontal position.
* **FKP** (Flächenkorrekturparameter, area correction parameters): the
  master broadcasts north and east gradients of the errors of each
  satellite (a plane fitted to all auxiliary stations); the rover applies
  them to the master observations according to its offset from the master.
* **MAC** (master-auxiliary concept, RTCM 3 network messages): the
  corrections of the auxiliary stations themselves are sent and the rover
  interpolates; here with the linear interpolation model in the smallest
  triangle of the master and two auxiliary stations that contains the rover.

The difference between the methods is where and how the corrections are
interpolated; in post-processing, with the same network solution, they
differ only by the interpolation model and the geometry of the base.

References
----------
* Han and Rizos (1996), https://www.ion.org/publications/abstract.cfm?articleID=2720
* Landau et al. (2002), doi:10.5081/jgps.1.2.137
* Wübbena et al. (2001), https://www.geopp.de/pdf/gpsjin01_p.pdf
* Euler et al. (2001), https://www.ion.org/publications/abstract.cfm?articleID=1727

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from itertools import combinations
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import extensions, gtime
from .._renamed import renamed_arguments
from ..constants import C
from ..coords import ecef_to_enu, ecef_to_geodetic
from ..io.rinex_obs import ObsData, ObsHeader, SystemObs
from ..models import tides
from ..orbits.sunmoon import sun_moon_ecef
from .ambiguity import ARConfig
from .relative import RelativeConfig, _Station, _troposphere, relative

METHODS = ("vrs", "fkp", "mac")


@dataclass
class NetworkConfig:
    """Options of the network processing."""

    #: constellations (letters)
    systems: str = "GE"
    #: band pair per constellation; the same pair is used at all stations
    bands: Dict[str, Sequence[str]] = field(default_factory=lambda: {"G": ("1", "2"), "E": ("1", "5")})
    elevation_mask: float = 10.0
    interval: Optional[float] = None
    #: options of the baseline solutions master - auxiliary station (static,
    #: both coordinates known); ``None`` = defaults set by
    #: :func:`network_corrections`
    baseline: Optional[RelativeConfig] = None


def restrict_signals(obs: ObsData, codes: Dict[str, Sequence[str]], strength: bool = False) -> ObsData:
    """Copy of the observations with only the given observation codes.

    ``codes`` maps a constellation to a list of codes such as
    ``["C1C", "L1C", "C2W", "L2W"]``; constellations not listed are dropped.
    A single tracking mode per band keeps the ambiguities of all satellites
    in one group (the same receiver biases), which the network corrections
    need.  With ``strength`` the signal strengths (``S1C`` ...) of the listed
    signals are kept too.
    """
    out = {}
    for key, s in obs.systems.items():
        if key not in codes:
            continue
        want = set(codes[key])
        if strength:
            want |= {"S" + c[1:] for c in want}
        cols = [j for j, c in enumerate(s.codes) if c in want]
        if not cols:
            continue
        out[key] = SystemObs(key, [s.codes[j] for j in cols], s.sats, s.epoch_idx, s.sat_idx,
                             s.values[:, cols].copy(), s.lli[:, cols].copy(), s.ssi[:, cols].copy())
    return ObsData(obs.header, obs.epochs, obs.epoch_flags, obs.clock_offsets, out, [], obs.path)


def _band_counts(obs: ObsData, system: str, band: str) -> Dict[str, int]:
    """Number of epochs with code *and* phase per attribute of one band."""
    s = obs.systems.get(system)
    have: Dict[str, int] = {}
    if s is None:
        return have
    col = {c: j for j, c in enumerate(s.codes)}
    for c in s.codes:
        if len(c) != 3 or c[0] != "C" or c[1] != str(band) or "L" + c[1:] not in col:
            continue
        n = int((np.isfinite(s.values[:, col[c]]) & np.isfinite(s.values[:, col["L" + c[1:]]])).sum())
        if n:
            have[c[2]] = n
    return have


def common_signals(
    observations: Sequence[ObsData],
    bands: Dict[str, Sequence[str]],
) -> List[Dict[str, List[str]]]:
    """One tracking mode per band and receiver, the same at all receivers
    where possible; for :func:`restrict_signals`.

    Ambiguities can be fixed only between satellites that share the
    receiver biases, that is between satellites tracked with the same code
    and phase signals.  Receivers often track a band with several modes
    (GPS L2 with ``W`` for all and ``S`` / ``L`` for the modernised
    satellites, Galileo E1 with ``C`` or ``X``); left to choose per
    satellite, the satellites fall into several small groups.

    For every constellation and band of ``bands``:

    * the attribute whose code *and* phase observations are present at
      every receiver is taken (the one with the most observations at the
      receiver that has the fewest);
    * if there is none (receivers of different makers: Leica tracks Galileo
      E1 as ``C``, Topcon as ``X``), each receiver keeps its own best
      attribute.  The phases of the tracking modes of one band are aligned
      in RINEX 3 (quarter-cycle shifts are corrected by the receiver or
      the converter), so double differences between them stay integer.

    A constellation is dropped at a receiver where one of its first two
    bands has no data; a further (third) band is just left out there.

    Returns one dictionary per receiver, in the order of ``observations``,
    e.g. ``{"G": ["C1C", "L1C", "C2W", "L2W"], "E": [...]}``.
    """
    obs = list(observations)
    out: List[Dict[str, List[str]]] = [{} for _ in obs]
    for system, sys_bands in bands.items():
        chosen: List[List[str]] = [[] for _ in obs]
        dropped = [False] * len(obs)
        for ib, band in enumerate(sys_bands):
            counts = [_band_counts(o, system, str(band)) for o in obs]
            common = set.intersection(*(set(c) for c in counts)) if counts else set()
            if common:
                a = max(sorted(common), key=lambda k: min(c[k] for c in counts))
                picks = [a] * len(obs)
            else:
                picks = [max(sorted(c), key=lambda k: c[k]) if c else None for c in counts]
            for i, a in enumerate(picks):
                if a is None:
                    if ib < 2:
                        dropped[i] = True
                    continue
                chosen[i] += [f"C{band}{a}", f"L{band}{a}"]
        for i in range(len(obs)):
            if chosen[i] and not dropped[i]:
                out[i][system] = chosen[i]
    return out


def rover_config(
    systems: str = "GE",
    mode: str = "kinematic",
    elevation_mask: float = 10.0,
    bands: Optional[Dict[str, Sequence[str]]] = None,
    iono_sigma: float = 0.02,
    **kwargs,
) -> RelativeConfig:
    """Baseline options of a rover that uses network corrections.

    The corrected base (virtual station, or master corrected by FKP / MAC)
    already contains the troposphere and the ionosphere of the rover's
    surroundings.  What is left is the interpolation error of the network,
    a few centimetres of ionospheric delay that do not depend on the
    distance to the base.  So no relative zenith delay is estimated, and the
    between-receiver ionospheric delays are estimated with a constant
    standard deviation ``iono_sigma`` [m] instead of one proportional to
    the baseline length (``iono_sigma_ppm=0``, ``iono_sigma_floor``).
    Further keywords are passed to :class:`.relative.RelativeConfig`.
    """
    kw = dict(
        systems=systems, mode=mode, elevation_mask=elevation_mask,
        bands=dict(bands) if bands else {"G": ("1", "2"), "E": ("1", "5")},
        estimate_troposphere=False, estimate_ionosphere=True, iono_sigma_ppm=0.0, iono_sigma_floor=iono_sigma,
    )
    kw.update(kwargs)
    return RelativeConfig(**kw)


class NetworkCorrections:
    """Phase errors of the baselines master - auxiliary station.

    ``values[i]`` holds, for auxiliary station ``i``, epoch, satellite and
    band, the remaining phase difference auxiliary minus master [m] (NaN if
    the ambiguity was not fixed).  ``enu[i]`` is the offset of the station
    from the master (east, north, up) [m].
    """

    def __init__(self, master: str, master_xyz, stations, xyz, epochs, sats, bands, freq, values):
        self.master = master
        self.master_xyz = np.asarray(master_xyz, dtype=float)
        self.stations = list(stations)
        self.xyz = np.asarray(xyz, dtype=float).reshape(-1, 3)
        self.epochs = epochs
        self.sats = np.asarray(sats)
        self.bands = bands                       # system -> (band, band)
        self.freq = np.asarray(freq, dtype=float)  # (n_sats, 2)
        self.values = values                     # (n_stations, n_epochs, n_sats, 2)
        lat, lon, _ = ecef_to_geodetic(self.master_xyz)
        self._lat, self._lon = float(lat), float(lon)
        self.enu = np.array([ecef_to_enu(x - self.master_xyz, self._lat, self._lon) for x in self.xyz]).reshape(-1, 3)
        self.info: Dict[str, object] = {}

    def offset(self, xyz) -> np.ndarray:
        """East, north, up of a position relative to the master [m]."""
        return ecef_to_enu(np.asarray(xyz, dtype=float) - self.master_xyz, self._lat, self._lon)

    # ---- interpolation ----------------------------------------------------
    def at(self, xyz, method: str = "vrs") -> np.ndarray:
        """Phase corrections (rover minus master) at a position.

        ``method``: ``"vrs"`` (linear combination model, all stations),
        ``"fkp"`` (gradients of a plane through the master fitted to all
        auxiliary stations) or ``"mac"`` (linear interpolation in the
        enclosing triangle master - auxiliary - auxiliary), or an own one: a
        name or a function (:data:`pygnsslab.extensions.network_methods`).
        Returns an array (n_epochs, n_sats, 2); NaN where the stations needed
        have no correction.
        """
        return extensions.network_methods.resolve(method)(self, xyz)

    def _interpolate(self, xyz, method: str) -> np.ndarray:
        u = self.offset(xyz)[:2]
        v = self.values
        n_st = v.shape[0]
        out = np.full(v.shape[1:], np.nan)
        avail = np.isfinite(v)                               # (n_st, n_ep, n_sat, 2)
        if method == "mac":
            tri = self.triangle(xyz)
            if tri is None:
                return out
            a, b = tri
            pts = self.enu[[a, b], :2]
            try:
                w = np.linalg.solve(pts.T, u)               # plane through the master (value 0)
            except np.linalg.LinAlgError:
                return out
            self.info["mac_triangle"] = (self.master, self.stations[a], self.stations[b])
            return w[0] * v[a] + w[1] * v[b]
        # one set of weights per pattern of available stations
        code = np.zeros(avail.shape[1:], dtype=np.int64)
        for i in range(n_st):
            code |= avail[i].astype(np.int64) << i
        for pat in np.unique(code):
            if pat == 0:
                continue
            members = [i for i in range(n_st) if pat >> i & 1]
            w = self._weights(members, u, method)
            if w is None:
                continue
            m = code == pat
            acc = np.zeros(int(m.sum()))
            for wi, i in zip(w, members):
                acc += wi * v[i][m]
            out[m] = acc
        return out

    def _weights(self, members: List[int], u: np.ndarray, method: str) -> Optional[np.ndarray]:
        e = self.enu[members, :2]
        if not _inside(np.vstack([np.zeros((1, 2)), e]), u):
            return None                 # no extrapolation outside the stations used
        if method == "vrs":
            # Han & Rizos: sum(a) = 1 over master and stations, sum(a * x) = x_user,
            # minimum sum(a^2); the master carries value zero
            if len(members) < 2:
                return None
            pts = np.vstack([np.zeros((1, 2)), e])
            a = np.vstack([np.ones(pts.shape[0]), pts.T])        # 3 x n
            b = np.array([1.0, u[0], u[1]])
            try:
                alpha = a.T @ np.linalg.solve(a @ a.T, b)
            except np.linalg.LinAlgError:
                return None
            return alpha[1:]
        # fkp: least-squares plane through the master, gradients (east, north)
        if len(members) < 2:
            return None
        try:
            g = np.linalg.solve(e.T @ e, e.T)                   # 2 x n: gradients = g @ values
        except np.linalg.LinAlgError:
            return None
        if np.linalg.cond(e.T @ e) > 1e6:
            return None
        return u @ g

    def gradients(self) -> np.ndarray:
        """FKP coefficients: east and north gradients [m/m] of the plane
        through the master fitted to the auxiliary stations, per epoch,
        satellite and band; shape (n_epochs, n_sats, 2, 2)."""
        out = np.full(self.values.shape[1:] + (2,), np.nan)
        out[..., 0] = self.at(self.xyz_from_offset(np.array([1000.0, 0.0])), "fkp") / 1000.0
        out[..., 1] = self.at(self.xyz_from_offset(np.array([0.0, 1000.0])), "fkp") / 1000.0
        return out

    def xyz_from_offset(self, en: np.ndarray) -> np.ndarray:
        from ..coords import enu_to_ecef

        return self.master_xyz + enu_to_ecef(np.array([en[0], en[1], 0.0]), self._lat, self._lon)

    def triangle(self, xyz) -> Optional[tuple]:
        """Indices of the two auxiliary stations that, with the master, form
        the smallest triangle containing the position (MAC cell)."""
        u = self.offset(xyz)[:2]
        best, best_size = None, np.inf
        for a, b in combinations(range(len(self.stations)), 2):
            pa, pb = self.enu[a, :2], self.enu[b, :2]
            m = np.column_stack([pa, pb])
            if abs(np.linalg.det(m)) < 1e3:
                continue
            w = np.linalg.solve(m, u)
            if w.min() < -1e-9 or w.sum() > 1.0 + 1e-9:
                continue                                     # outside the triangle
            size = max(np.linalg.norm(pa), np.linalg.norm(pb), np.linalg.norm(pa - pb))
            if size < best_size:
                best, best_size = (a, b), size
        return best

    # ---- dispersive / non-dispersive parts ----------------------------------
    def split(self, corr: np.ndarray):
        """Dispersive (ionospheric delay on the first frequency, code sign)
        and non-dispersive parts of phase corrections (n_ep, n_sat, 2)."""
        mu2 = (self.freq[:, 0] / self.freq[:, 1]) ** 2
        ion = (corr[..., 0] - corr[..., 1]) / (mu2 - 1.0)
        nd = corr[..., 0] + ion
        return nd, ion

    def code_corrections(self, corr: np.ndarray) -> np.ndarray:
        """Code corrections that belong to phase corrections: the same
        non-dispersive part, the ionospheric part with the opposite sign."""
        nd, ion = self.split(corr)
        mu2 = (self.freq[:, 0] / self.freq[:, 1]) ** 2
        return np.stack([nd + ion, nd + mu2 * ion], axis=-1)


def _method_vrs(net: NetworkCorrections, xyz) -> np.ndarray:
    return net._interpolate(xyz, "vrs")


def _method_fkp(net: NetworkCorrections, xyz) -> np.ndarray:
    return net._interpolate(xyz, "fkp")


def _method_mac(net: NetworkCorrections, xyz) -> np.ndarray:
    return net._interpolate(xyz, "mac")


def _inside(pts: np.ndarray, u: np.ndarray) -> bool:
    """Whether ``u`` lies in the convex hull of the points (2-D)."""
    for a, b, c in combinations(range(pts.shape[0]), 3):
        m = np.column_stack([pts[b] - pts[a], pts[c] - pts[a]])
        if abs(np.linalg.det(m)) < 1e3:
            continue
        w = np.linalg.solve(m, u - pts[a])
        if w.min() >= -1e-9 and w.sum() <= 1.0 + 1e-9:
            return True
    return False


def _baseline_config(cfg: NetworkConfig) -> RelativeConfig:
    if cfg.baseline is not None:
        return cfg.baseline
    return RelativeConfig(
        systems=cfg.systems, mode="static", elevation_mask=cfg.elevation_mask, bands=dict(cfg.bands),
        position_sigma=1e-4, estimate_troposphere=True, estimate_ionosphere=True,
        ar=ARConfig(max_finished_arcs=0, min_fixed=4), record_ambiguities=True,
    )


@renamed_arguments(gpt="troposphere")
def network_corrections(
    master: ObsData,
    auxiliaries: Dict[str, ObsData],
    coordinates: Dict[str, np.ndarray],
    ephemeris,
    antex=None,
    troposphere=None,
    config: Optional[NetworkConfig] = None,
) -> NetworkCorrections:
    """Fix the ambiguities between the master and each auxiliary station
    and derive the phase errors of the baselines.

    Parameters
    ----------
    master, auxiliaries : observations (the auxiliaries by station name)
    coordinates : known ECEF coordinates by station name (four characters
        are enough), including the master
    ephemeris : broadcast or precise ephemeris
    """
    cfg = config or NetworkConfig()
    if cfg.interval:
        master = master.select(interval=cfg.interval)
    bcfg = _baseline_config(cfg)
    bcfg.record_ambiguities = True
    mname = master.header.station[:4].upper()
    xm = np.asarray(coordinates[mname], dtype=float)
    epochs = master.epochs
    names, xyz, per_station = [], [], []
    sat_index: Dict[str, int] = {}
    freqs: Dict[str, np.ndarray] = {}
    stats = {}
    for name, obs in auxiliaries.items():
        key = name[:4].upper()
        xa = np.asarray(coordinates[key], dtype=float)
        if cfg.interval:
            obs = obs.select(interval=cfg.interval)
        sol = relative(obs, master, ephemeris, base_position=xm, antex=antex, config=bcfg, troposphere=troposphere, initial_position=xa)
        if "ambiguities" not in sol.extra:
            continue
        sats = [str(s) for s in sol.info["satellites"]]
        for j, s in enumerate(sats):
            if s not in sat_index:
                sat_index[s] = len(sat_index)
                freqs[s] = sol.extra["frequencies"][j]
        r = _hold_integers(sol.extra["phase_omc"], sol.extra["ambiguities"], sol.extra["arcs"],
                           C / sol.extra["frequencies"], [str(x)[0] for x in sats])
        names.append(key)
        xyz.append(xa)
        per_station.append((sol.epochs, sats, r))
        fixed = np.isfinite(r).all(axis=2)
        seen = np.isfinite(sol.extra["phase_omc"]).any(axis=2)
        stats[key] = {
            "length_km": float(np.linalg.norm(xa - xm) / 1e3),
            "fixed_fraction": float(fixed.sum() / max(seen.sum(), 1)),
            "position_error_m": float(np.linalg.norm(sol.final_xyz - xa)) if sol.final_xyz is not None else np.nan,
        }
    sats_all = np.array(sorted(sat_index, key=lambda s: (s[0], int(s[1:]))))
    col = {s: j for j, s in enumerate(sats_all)}
    values = np.full((len(names), epochs.size, sats_all.size, 2), np.nan)
    for i, (ep, sats, r) in enumerate(per_station):
        k = np.searchsorted(epochs, ep)
        ok = (k < epochs.size) & (epochs[np.minimum(k, epochs.size - 1)] == ep)
        cols = np.array([col[s] for s in sats])
        values[i][np.ix_(k[ok], cols)] = r[ok]
    _to_pivot(values, sats_all)
    freq = np.array([freqs[s] for s in sats_all]) if sats_all.size else np.zeros((0, 2))
    nc = NetworkCorrections(mname, xm, names, xyz, epochs, sats_all,
                            {s: tuple(cfg.bands.get(s, ())) for s in cfg.systems}, freq, values)
    nc.info["baselines"] = stats
    return nc


class _Links:
    """Union-find of ambiguity arcs with known integer differences [m]."""

    def __init__(self):
        self.parent: Dict[tuple, tuple] = {}
        self.off: Dict[tuple, float] = {}        # value(node) - value(parent)
        self.conflicts = 0

    def find(self, a):
        if a not in self.parent:
            self.parent[a] = a
            self.off[a] = 0.0
            return a, 0.0
        path, o = [], 0.0
        r = a
        while self.parent[r] != r:
            path.append(r)
            r = self.parent[r]
        # path compression
        acc = 0.0
        for node in reversed(path):
            acc += self.off[node]
            self.off[node] = acc
            self.parent[node] = r
        return r, self.off[a] if a != r else 0.0

    def union(self, a, b, d: float, lam: float) -> None:
        """value(a) - value(b) = d."""
        ra, oa = self.find(a)
        rb, ob = self.find(b)
        if ra == rb:
            if abs((oa - ob) - d) > 0.5 * lam:
                self.conflicts += 1
            return
        # value(ra) - value(rb) = d - oa + ob
        self.parent[ra] = rb
        self.off[ra] = d - oa + ob


def _hold_integers(omc, amb, arcs, lam, systems, confirm: int = 10) -> np.ndarray:
    """Phase errors of a baseline with the integers held over each arc.

    The epoch-wise fixed solution gives the ambiguities of some satellites
    at some epochs.  Their differences are integer multiples of the
    wavelength and constant while the arcs continue, so once known (at the
    epochs both arcs were fixed together) they remain known: a forward
    pass links the arcs with known differences, and at every epoch the
    satellites of the largest linked set get an error value
    ``omc - (ambiguity relative to that set)`` (the common part of the set
    cancels in double differences).  Only the past is used, as a network
    processor working in real time would.  A difference is accepted once
    the epoch-wise solution gave the same integer at ``confirm`` epochs and
    never another one (a wrong integer of a single frequency would put
    centimetres into the interpolated corrections).
    """
    votes: Dict[tuple, Dict[int, int]] = {}
    n_ep, n_sat, nb = omc.shape
    out = np.full(omc.shape, np.nan)
    sysv = np.asarray(systems)
    links = _Links()
    for k in range(n_ep):
        for b in range(nb):
            for sy in np.unique(sysv):
                cols = np.where(sysv == sy)[0]
                fx = cols[np.isfinite(amb[k, cols, b])]
                for j in range(1, fx.size):
                    s, q = fx[j], fx[0]
                    lm = lam[s, b]
                    n_int = int(np.round((amb[k, s, b] - amb[k, q, b]) / lm))
                    a_node, b_node = (s, b, arcs[k, s, b]), (q, b, arcs[k, q, b])
                    key = (a_node, b_node) if a_node < b_node else (b_node, a_node)
                    if key != (a_node, b_node):
                        n_int = -n_int
                    v = votes.setdefault(key, {})
                    v[n_int] = v.get(n_int, 0) + 1
                    if len(v) == 1 and v[n_int] == confirm:
                        links.union(key[0], key[1], n_int * lm, lm)
                tr = cols[np.isfinite(omc[k, cols, b]) & (arcs[k, cols, b] >= 0)]
                if tr.size < 2:
                    continue
                roots = {}
                for s in tr:
                    node = (s, b, arcs[k, s, b])
                    if node not in links.parent:
                        continue
                    r, o = links.find(node)
                    roots.setdefault(r, []).append((s, o))
                if not roots:
                    continue
                best = max(roots.values(), key=len)
                if len(best) < 2:
                    continue
                for s, o in best:
                    out[k, s, b] = omc[k, s, b] - o
    return out


def _to_pivot(values: np.ndarray, sats: np.ndarray) -> None:
    """Refer the corrections of each epoch and constellation to a pivot
    satellite (in place).

    The values of one station contain a receiver term (clock, float part of
    the reference ambiguity) that is common to its satellites.  Interpolated
    with weights that depend on which stations have a value, these terms
    would no longer be common to all satellites; differenced against a
    satellite that every station used has, they vanish exactly.  The pivot
    is the satellite with values at the most stations; a station without a
    value for it is not used at that epoch.
    """
    sys_of = np.array([str(x)[0] for x in sats])
    have = np.isfinite(values).all(axis=3)                  # (n_st, n_ep, n_sat)
    for sy in np.unique(sys_of):
        cols = np.where(sys_of == sy)[0]
        count = have[:, :, cols].sum(axis=0)                # (n_ep, n_sat_sys)
        prev = -1
        for k in range(values.shape[1]):
            c = count[k]
            if c.max() == 0:
                values[:, k, cols] = np.nan
                continue
            best = int(np.argmax(c))
            if prev >= 0 and c[prev] == c[best]:
                best = prev
            prev = best
            piv = values[:, k, cols[best]].copy()           # (n_st, 2)
            values[:, k, cols] -= piv[:, None, :]


# ---------------------------------------------------------------------------
# corrected observations
# ---------------------------------------------------------------------------

def _copy_obs(obs: ObsData, header: Optional[ObsHeader] = None) -> ObsData:
    systems = {
        k: SystemObs(k, list(s.codes), s.sats, s.epoch_idx, s.sat_idx, s.values.copy(), s.lli.copy(), s.ssi.copy())
        for k, s in obs.systems.items()
    }
    return ObsData(header or obs.header, obs.epochs, obs.epoch_flags, obs.clock_offsets, systems, [], obs.path)


def _add(obs: ObsData, net: NetworkCorrections, phase_m: np.ndarray, code_m: np.ndarray) -> ObsData:
    """Add corrections [m] per epoch, satellite and band of the network to
    the observations; satellites without a correction at an epoch are
    removed from it."""
    k_of = np.searchsorted(net.epochs, obs.epochs)
    k_ok = (k_of < net.epochs.size) & (net.epochs[np.minimum(k_of, net.epochs.size - 1)] == obs.epochs)
    col = {str(s): j for j, s in enumerate(net.sats)}
    for key, s in obs.systems.items():
        bands = net.bands.get(key)
        if not bands:
            s.values[:] = np.nan
            continue
        rows_k = k_of[s.epoch_idx]
        rows_ok = k_ok[s.epoch_idx]
        sat_col = np.array([col.get(str(x), -1) for x in s.sats])[s.sat_idx]
        valid_row = rows_ok & (sat_col >= 0)
        kk = np.where(valid_row, rows_k, 0)
        cc = np.maximum(sat_col, 0)
        lam = C / net.freq[cc]                               # (n_rows, 2)
        ph = np.where(valid_row[:, None], phase_m[kk, cc], np.nan)
        cd = np.where(valid_row[:, None], code_m[kk, cc], np.nan)
        for j, code in enumerate(s.codes):
            if len(code) != 3 or code[1] not in bands:
                continue
            b = bands.index(code[1])
            if code[0] == "L":
                s.values[:, j] = s.values[:, j] + ph[:, b] / lam[:, b]
            elif code[0] == "C":
                s.values[:, j] = s.values[:, j] + cd[:, b]
    return obs


def corrected_master(master: ObsData, net: NetworkCorrections, rover_xyz, method: str) -> ObsData:
    """Master observations corrected for the rover position (FKP and MAC:
    the rover applies the corrections; the base position is the master)."""
    ph = net.at(rover_xyz, method)
    return _add(_copy_obs(master), net, ph, net.code_corrections(ph))


@renamed_arguments(gpt="troposphere")
def virtual_station(
    master: ObsData,
    net: NetworkCorrections,
    virtual_xyz,
    ephemeris,
    antex=None,
    troposphere=None,
    method: str = "vrs",
    name: str = "VRS0",
) -> ObsData:
    """Observations of a virtual reference station at ``virtual_xyz``.

    The master observations are moved to the virtual position (difference
    of the computed geometry: ranges at the respective emission times,
    satellite clocks, troposphere model, solid Earth tides; the antenna of
    the master is kept) and corrected by the interpolated network errors.
    """
    xv = np.asarray(virtual_xyz, dtype=float)
    hdr = dataclasses.replace(master.header, approx_position=xv.copy(), marker_name=name)
    out = _copy_obs(master, hdr)
    ph = net.at(xv, method)
    shift = _geometric_shift(master, net, xv, ephemeris, antex, troposphere)
    code = net.code_corrections(ph) + shift
    return _add(out, net, ph + shift, code)


def _geometric_shift(master: ObsData, net: NetworkCorrections, xv, ephemeris, antex, troposphere) -> np.ndarray:
    """Computed observation at the virtual position minus that at the master
    per network epoch, satellite and band [m]."""
    cfg = RelativeConfig()
    st = _Station(master, antex, cfg)
    xm = net.master_xyz
    out = np.full(net.values.shape[1:], np.nan)
    sats = [str(s) for s in net.sats]
    # one code value per satellite and epoch for the emission times
    code = np.full((net.epochs.size, len(sats)), np.nan)
    for key, s in master.systems.items():
        cc = [j for j, c in enumerate(s.codes) if c.startswith("C1") or c.startswith("C2")]
        if not cc:
            continue
        vals = s.values[:, cc]
        first = np.where(np.isfinite(vals).any(axis=1), vals[np.arange(vals.shape[0]), np.argmax(np.isfinite(vals), axis=1)], np.nan)
        ep_ns = master.epochs[s.epoch_idx].astype("datetime64[ns]").astype(np.int64)
        kk = np.searchsorted(net.epochs.astype("datetime64[ns]").astype(np.int64), ep_ns)
        ok = kk < net.epochs.size
        cols = {str(x): i for i, x in enumerate(sats)}
        sc = np.array([cols.get(str(x), -1) for x in s.sats])[s.sat_idx]
        m = ok & (sc >= 0)
        code[kk[m], sc[m]] = first[m]
    pco = {}
    if st.antenna is not None:
        for j, s in enumerate(sats):
            for b in (0, 1):
                fc = f"{s[0]}{int(net.bands[s[0]][b]):02d}"
                if fc not in pco:
                    neu = st.antenna.pco(fc)
                    pco[fc] = np.array([neu[1], neu[0], neu[2]])
    wanted = np.isin(net.epochs, master.epochs)
    for k, t in enumerate(net.epochs):
        if not wanted[k]:
            continue
        ok = np.isfinite(code[k])
        if not ok.any():
            continue
        idx = np.where(ok)[0]
        sk = [sats[i] for i in idx]
        sun, moon = sun_moon_ecef(t, 0.0)
        gmst = float(gtime.gmst(t, 0.0))
        models = []
        tau_extra = np.zeros(idx.size)
        for which, x in (("m", xm), ("v", xv)):
            disp = tides.solid_earth_tide(x, sun, moon, gmst, t=t)
            c = code[k, idx] + tau_extra
            _, c0 = ephemeris.state(sk, t, -c / C)
            spos, sclk = ephemeris.state(sk, t, -c / C - np.nan_to_num(c0))
            rho, e, az, el, llh = st.geometry(x, spos, disp)
            tr, _ = _troposphere(troposphere, t, llh, el, az)
            model = np.repeat((rho - C * sclk + tr)[:, None], 2, axis=1)
            if st.antenna is not None:
                e_enu = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
                for ii, s in enumerate(sk):
                    for b in (0, 1):
                        fc = f"{s[0]}{int(net.bands[s[0]][b]):02d}"
                        model[ii, b] += -e_enu[ii] @ pco[fc] + float(st.antenna.pcv(fc, np.pi / 2.0 - el[ii], az[ii]))
            models.append(model)
            if which == "m":
                # emission time of the virtual station: the range differs
                rho_v = np.linalg.norm(spos - x, axis=1)
                tau_extra = np.linalg.norm(spos - (xv + disp), axis=1) - rho_v
        out[k, idx] = models[1] - models[0]
    return out
