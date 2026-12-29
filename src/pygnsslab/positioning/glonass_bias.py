"""GLONASS satellite phase biases for PPP ambiguity resolution.

PPP fixes integer ambiguities only with satellite phase biases that are
consistent with the satellite clocks.  The analysis centres publish them
for GPS, Galileo and BeiDou, but not for GLONASS (checked for the CODE,
Wuhan, GFZ, CNES/CLS, JPL, JAXA, NRCan and IGS products on CDDIS in
2025 and 2026).  This module estimates them from a network of stations,
on top of an existing product line (by default the Wuhan all-frequency
rapid products, ``WUM0MGXRAP``), and writes them as SINEX-BIAS phase
OSBs that :func:`pygnsslab.positioning.ppp.ppp` reads together with the
biases of the product.

Method
------
Every network station is processed with static PPP over the day, GPS and
Galileo fixed (:attr:`.PPPConfig.record_arcs`).  For every GLONASS
ambiguity arc this gives the mean Melbourne-Wuebbena value ``MW`` [wide-lane
cycles] and the ionosphere-free float ambiguity ``B`` [m], conditioned on
the fixed GPS/Galileo integers (a few millimetres).  With ``k`` the
frequency channel number of the satellite::

    MW            = N_w + w_s + a_r + c_r * k                 (1)
    (B - beta N_w) / lam_nl = N_1 + d_s(t) + o_r + e_r * k / lam_nl   (2)

* ``w_s``: wide-lane bias of satellite ``s`` [cycles], constant over the day;
* ``d_s(t)``: narrow-lane bias [narrow-lane cycles].  Unlike for the CDMA
  systems it is *not* constant: the GLONASS clocks of the products are
  estimated with float ambiguities, so their offset from an "integer"
  clock drifts by a few hundredths of a cycle per hour (independent
  stations that track a satellite at the same time see the same
  fractional values, stations that track it hours apart do not).  It is
  modelled as piecewise linear with knots every ``step`` seconds; an arc
  measures the mean of ``d_s`` over its duration;
* ``a_r, o_r``: receiver biases, constant;
* ``c_r`` [wide-lane cycles per channel], ``e_r`` [m per channel]: the
  inter-frequency bias rates of the receiver (:mod:`.glonass`), which
  depend on the receiver make (and, for the wide lane, on the code biases
  of the product).

(1) is solved first, by alternating circular means (each receiver: grid
search of the rate, then its offset; each satellite: its bias).  The
wide-lane integers then give (2), which is solved by least squares for
the knots, offsets and rates, alternating with the choice of the nearest
integers.  Arcs that stay more than ``outlier`` cycles from an integer are
dropped.  The equations leave free a common offset (absorbed by the
receiver clocks and inter-system biases of a user), a common rate
(absorbed by the user's own rate) and an integer per satellite; they are
fixed by the mean rate of the ``reference`` receivers (Septentrio by
default, whose GLONASS phase biases are nearly zero) and a zero mean of
the narrow-lane knots.

The user side is :func:`pygnsslab.positioning.ppp.ppp` with the merged
bias file: it fixes the GLONASS ambiguities like the relative engine
does (datum integer per arc, inter-frequency bias rate estimated on the
fly, joint fix accepted only if it agrees with the GPS/Galileo one).

See ``docs/glonass.md`` (section "PPP") for the validation.

References
----------
* Ge M, Gendt G, Rothacher M, Shi C, Liu J (2008) Resolution of GPS
  carrier-phase ambiguities in Precise Point Positioning (PPP) with daily
  observations. J Geod 82:389-399, doi:10.1007/s00190-007-0187-4
* Geng J, Bock Y (2016) GLONASS fractional-cycle bias estimation across
  inhomogeneous receivers for PPP ambiguity resolution. J Geod
  90:379-396, doi:10.1007/s00190-015-0879-0
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Union

import numpy as np

from .. import gtime
from ..constants import C
from .glonass import channel_numbers

#: phase signals the biases are written for (RINEX 3 aligns the C and P
#: phases of GLONASS by a quarter cycle, so one value serves both)
DEFAULT_SIGNALS = ("L1C", "L1P", "L2C", "L2P")

_NS = 1e-9 * C


@dataclass
class StationArcs:
    """GLONASS ambiguity arcs of one station (input of the estimation)."""

    station: str
    receiver: str
    satellite: np.ndarray        # (n,) "Rnn"
    channel: np.ndarray          # (n,) frequency channel number
    f1: np.ndarray               # (n,) carrier frequencies [Hz]
    f2: np.ndarray
    mw: np.ndarray               # (n,) mean Melbourne-Wuebbena value [wide-lane cycles]
    mw_sigma: np.ndarray         # (n,) its standard deviation [wide-lane cycles]
    t0: np.ndarray               # (n,) first epoch of the arc [ns since 1970, int64]
    t1: np.ndarray               # (n,) last epoch
    ambiguity: np.ndarray        # (n,) ionosphere-free ambiguity, GPS/Galileo fixed [m]
    signals: List[tuple] = field(default_factory=list)

    @property
    def n(self) -> int:
        return int(self.satellite.size)


def station_arcs(sol, station: Optional[str] = None, receiver: Optional[str] = None,
                 min_span: float = 1800.0, max_wl_sigma: float = 0.05) -> Optional[StationArcs]:
    """GLONASS arcs of a static PPP solution made with
    ``PPPConfig(record_arcs=True, ambiguity_resolution=True)``.

    Arcs shorter than ``min_span`` [s] or with a wide-lane mean less
    precise than ``max_wl_sigma`` [cycles] are left out.  Returns None if
    the solution has no GLONASS arcs or its final GPS/Galileo fix failed.
    """
    arcs = sol.extra.get("arcs") if hasattr(sol, "extra") else None
    if not arcs or not arcs.get("ar_fixed") or not len(arcs["glonass_index"]):
        return None
    j = np.asarray(arcs["glonass_index"])
    mw, sig, span = arcs["mw_mean"][j], arcs["mw_sigma"][j], arcs["mw_span"][j]
    keep = np.isfinite(mw) & (sig <= max_wl_sigma) & (span >= min_span) & np.isfinite(arcs["fixed"][j])
    j = j[keep]
    if j.size == 0:
        return None
    f1, f2 = arcs["freq"][j, 0], arcs["freq"][j, 1]
    return StationArcs(
        station=station or str(sol.info.get("station", "")),
        receiver=receiver or "",
        satellite=np.asarray(arcs["satellite"])[j].astype(str),
        channel=channel_numbers(f1, "1"),
        f1=f1, f2=f2,
        mw=arcs["mw_mean"][j], mw_sigma=arcs["mw_sigma"][j],
        t0=arcs["time"][j, 0].astype(np.int64), t1=arcs["time"][j, 1].astype(np.int64),
        ambiguity=arcs["fixed"][j],
        signals=[arcs["signals"][i] for i in j],
    )


@dataclass
class GlonassBiases:
    """Satellite wide-lane and narrow-lane biases of GLONASS (one day)."""

    satellites: List[str]
    channel: np.ndarray            # (nsat,)
    f1: np.ndarray                 # (nsat,) [Hz]
    f2: np.ndarray
    #: (nsat,) w_s [wide-lane cycles]; not reduced to (-0.5, 0.5]: an
    #: integer added to it would shift the narrow-lane bias by f2 / (f1 - f2)
    #: = 3.5 cycles, so it is kept as fitted together with ``narrow_lane``
    wide_lane: np.ndarray
    knots: np.ndarray              # (nk,) datetime64[ns]
    narrow_lane: np.ndarray        # (nsat, nk) d_s at the knots [narrow-lane cycles]
    products: str = ""             # product line the biases belong to
    #: per network station: receiver, offsets, rates, arcs used, residual RMS
    stations: Dict[str, dict] = field(default_factory=dict)
    #: summary of the fit
    info: Dict[str, object] = field(default_factory=dict)
    #: the input arcs (to estimate again with other options)
    arcs: List[StationArcs] = field(default_factory=list, repr=False)

    # ---- evaluation ---------------------------------------------------------
    def index(self, sat: str) -> Optional[int]:
        try:
            return self.satellites.index(sat)
        except ValueError:
            return None

    def narrow_lane_at(self, sat: str, t) -> float:
        """``d_s(t)`` [narrow-lane cycles], linear between the knots; NaN
        outside the day or for an unknown satellite."""
        i = self.index(sat)
        if i is None:
            return float("nan")
        tt = np.asarray(gtime.to_datetime64(t)).astype("datetime64[ns]").astype(np.int64)
        kn = self.knots.astype("datetime64[ns]").astype(np.int64)
        v = np.interp(tt, kn, self.narrow_lane[i], left=np.nan, right=np.nan)
        return float(v)

    def phase_biases(self, sat: str, t) -> tuple:
        """Phase OSBs of G1 and G2 [m] at epoch ``t`` (subtracted from the
        observed phases).

        With ``c1 = d_s - beta w_s / lam_nl`` and ``c2 = c1 - w_s`` [cycles]
        the corrected Melbourne-Wuebbena combination loses ``w_s`` and the
        ionosphere-free ambiguity ``lam_nl d_s`` (the phase part of ``w_s``
        cancels there: ``lam_nl c1 + beta w_s = lam_nl d_s``), i.e. (1) and
        (2) of the module description lose their satellite terms.
        """
        i = self.index(sat)
        if i is None:
            return float("nan"), float("nan")
        f1, f2 = self.f1[i], self.f2[i]
        lam_nl = C / (f1 + f2)
        beta = C * f2 / (f1 * f1 - f2 * f2)
        w = self.wide_lane[i]
        c1 = self.narrow_lane_at(sat, t) - beta * w / lam_nl
        c2 = c1 - w
        return c1 * C / f1, c2 * C / f2

    # ---- output ---------------------------------------------------------------
    def sinex_lines(self, window: float = 300.0, signals: Sequence[str] = DEFAULT_SIGNALS,
                    agency: str = "PGL") -> List[str]:
        """The biases as a SINEX-BIAS 1.00 file: phase OSBs [ns] per
        satellite, constant over windows of ``window`` seconds (the value at
        the middle of the window), for the phase ``signals``."""
        t_start = self.knots[0].astype("datetime64[s]")
        t_end = self.knots[-1].astype("datetime64[s]")
        n_win = int(np.ceil((t_end - t_start).astype(np.int64) / window))

        def snx(t) -> str:
            y, doy = (int(v) for v in gtime.year_doy(t))
            sod = float(gtime.seconds_of_day(t))
            return f"{y:04d}:{doy:03d}:{int(round(sod)):05d}"

        now = np.datetime64("now", "s")
        lines = [
            f"%=BIA 1.00 {agency:3s} {snx(now)} {agency:3s} {snx(t_start)} {snx(t_end)} P {0:08d}",
            "+FILE/REFERENCE",
            " DESCRIPTION       GLONASS satellite phase biases for PPP ambiguity resolution",
            " OUTPUT            pygnsslab.positioning.glonass_bias (network estimate)",
            f" INPUT             clocks/orbits/code biases: {self.products or 'unknown'}",
            "-FILE/REFERENCE",
            "+BIAS/DESCRIPTION",
            " OBSERVATION_SAMPLING                    30",
            f" PARAMETER_SPACING                    {int(window):5d}",
            " DETERMINATION_METHOD                    COMBINED_ANALYSIS",
            " BIAS_MODE                               ABSOLUTE",
            " TIME_SYSTEM                             G",
            "-BIAS/DESCRIPTION",
            "* Valid only together with the satellite clocks and code biases of the",
            f"* product line named above ({self.products or 'unknown'}); the wide-lane and narrow-lane",
            "* biases of the other constellations come from that product.",
            "+BIAS/SOLUTION",
            "*BIAS SVN_ PRN STATION__ OBS1 OBS2 BIAS_START____ BIAS_END______ UNIT __ESTIMATED_VALUE____ _STD_DEV___",
        ]
        for i, sat in enumerate(self.satellites):
            for w in range(n_win):
                a = t_start + np.timedelta64(int(w * window), "s")
                b = min(a + np.timedelta64(int(window), "s"), t_end)
                mid = a + (b - a) // 2
                b1, b2 = self.phase_biases(sat, mid)
                if not (np.isfinite(b1) and np.isfinite(b2)):
                    continue
                for s in signals:
                    v = (b1 if s[1] == "1" else b2) / _NS
                    lines.append(
                        f" OSB  {'R' + '   ':4s} {sat:3s} {'':9s} {s:4s} {'':4s} {snx(a)} {snx(b)} ns   "
                        f"{v:21.13E} {0.001:11.4E}"
                    )
        lines += ["-BIAS/SOLUTION", "%=ENDBIA"]
        return lines

    def write_sinex_bias(self, path: Union[str, Path], window: float = 300.0,
                         signals: Sequence[str] = DEFAULT_SIGNALS) -> Path:
        """Write :meth:`sinex_lines` to ``path`` (gzip-compressed if it ends
        in ``.gz``)."""
        path = Path(path)
        text = "\n".join(self.sinex_lines(window, signals)) + "\n"
        if path.suffix == ".gz":
            import gzip

            with gzip.open(path, "wt", encoding="utf-8") as f:
                f.write(text)
        else:
            path.write_text(text, encoding="utf-8")
        return path

    def summary(self) -> str:
        """Human-readable summary of the fit."""
        inf = self.info
        out = [
            f"GLONASS satellite biases: {len(self.satellites)} satellites, {len(self.stations)} stations, "
            f"{inf.get('arcs_used', 0)} of {inf.get('arcs', 0)} arcs",
            f"  wide lane   residual RMS {inf.get('wl_rms', np.nan):.3f} cycles",
            f"  narrow lane residual RMS {inf.get('nl_rms', np.nan):.3f} cycles "
            f"(knots every {inf.get('step', 0):.0f} s)",
        ]
        for st, d in sorted(self.stations.items()):
            out.append(
                f"  {st:9s} {d['receiver'][:20]:20s} WL rate {d['wl_rate']:+.3f} cyc/ch  "
                f"NL rate {1000 * d['nl_rate']:+6.1f} mm/ch  arcs {d['arcs']:3d}  NL rms {d['nl_rms']:.3f}"
            )
        return "\n".join(out)


# ---- estimation -----------------------------------------------------------------


def _cmean(x: np.ndarray, w: np.ndarray) -> float:
    """Weighted circular mean of fractional values [cycles]."""
    a = 2.0 * np.pi * x
    return float(np.arctan2(np.sum(w * np.sin(a)), np.sum(w * np.cos(a))) / (2.0 * np.pi))


def _wrap(x):
    return x - np.round(x)


def _circular_fit(R, S, K, Y, W, scale, grid, ref, nst, nsat, iters=30):
    """``frac(Y - d_s - a_r - c_r * K / scale) ~ 0`` by alternating circular
    means; ``c_r`` from a grid search.  Returns ``d, a, c`` and the residuals."""
    d = np.zeros(nsat)
    a = np.zeros(nst)
    c = np.zeros(nst)
    ks = np.zeros(nsat)
    sc_s = np.ones(nsat)
    for s in range(nsat):
        m = S == s
        if m.any():
            ks[s] = K[m][0]
            sc_s[s] = np.median(scale[m])
    for _ in range(iters):
        for r in range(nst):
            m = R == r
            if not m.any():
                continue
            x = Y[m] - d[S[m]]
            ang = 2.0 * np.pi * (x[None, :] - grid[:, None] * (K[m] / scale[m])[None, :])
            score = np.hypot((W[m] * np.cos(ang)).sum(1), (W[m] * np.sin(ang)).sum(1))
            c[r] = grid[int(np.argmax(score))]
            a[r] = _cmean(x - c[r] * K[m] / scale[m], W[m])
        for s in range(nsat):
            m = S == s
            if m.any():
                d[s] = _cmean(Y[m] - a[R[m]] - c[R[m]] * K[m] / scale[m], W[m])
        # datum: mean rate of the reference receivers zero, first satellite zero
        g = float(np.mean(c[ref])) if len(ref) else float(np.mean(c))
        c -= g
        d += g * ks / sc_s
        a += d[0]
        d -= d[0]
    res = _wrap(Y - d[S] - a[R] - c[R] * K / scale)
    return d, a, c, res


def _window_weights(t0, t1, knots_s, n_sub: int = 40) -> np.ndarray:
    """Weights of the knots of a piecewise linear function in its mean
    over ``[t0, t1]`` (one row per arc)."""
    nk = knots_s.size
    step = knots_s[1] - knots_s[0] if nk > 1 else 1.0
    out = np.zeros((t0.size, nk))
    for i, (a, b) in enumerate(zip(t0, t1)):
        ts = np.linspace(a, b, n_sub)
        x = (ts - knots_s[0]) / step
        j = np.clip(np.floor(x).astype(int), 0, max(nk - 2, 0))
        f = np.clip(x - j, 0.0, 1.0)
        np.add.at(out[i], j, 1.0 - f)
        if nk > 1:
            np.add.at(out[i], j + 1, f)
    return out / n_sub


def estimate_glonass_biases(
    arcs: Sequence[StationArcs],
    step: float = 3600.0,
    reference: str = "SEPT",
    products: str = "",
    outlier: float = 0.25,
    wl_outlier: float = 0.2,
    smoothing: float = 0.3,
    min_stations: int = 3,
    iterations: int = 8,
    min_reference_arcs: int = 10,
) -> GlonassBiases:
    """Estimate GLONASS satellite wide-lane and narrow-lane biases.

    Parameters
    ----------
    arcs : arcs of the network stations (:func:`station_arcs`)
    step : spacing of the narrow-lane knots [s]
    reference : receiver type prefix of the stations whose mean rates are
        zero (the datum of the rates); all stations if none matches
    products : name of the product line (written to the bias file)
    outlier : narrow-lane arcs further than this from an integer [cycles]
        are dropped
    wl_outlier : the same for the wide lane
    smoothing : weight of the second differences of the knots (per
        satellite, in cycles); keeps knots without data well-behaved
    min_stations : satellites seen by fewer stations are left out
    iterations : rounds of integer choice and least squares
    min_reference_arcs : reference receivers with fewer arcs do not take
        part in the datum of the rates
    """
    arcs = [a for a in arcs if a is not None and a.n > 0]
    if len(arcs) < 2:
        raise ValueError("at least two stations with GLONASS arcs are needed")
    st_names = [a.station for a in arcs]
    sat_all = np.concatenate([a.satellite for a in arcs])
    st_idx = np.concatenate([np.full(a.n, i) for i, a in enumerate(arcs)])
    # satellites seen by enough stations
    sats = sorted(s for s in set(sat_all.tolist()) if len(set(st_idx[sat_all == s].tolist())) >= min_stations)
    if len(sats) < 4:
        raise ValueError("fewer than four GLONASS satellites are seen by enough stations")
    keep = np.isin(sat_all, sats)
    cat = lambda name: np.concatenate([getattr(a, name) for a in arcs])[keep]  # noqa: E731
    R = st_idx[keep]
    S = np.searchsorted(np.array(sats), sat_all[keep])
    K = cat("channel").astype(float)
    f1, f2 = cat("f1"), cat("f2")
    mw, mws = cat("mw"), cat("mw_sigma")
    B = cat("ambiguity")
    t0 = cat("t0").astype(np.int64)
    t1 = cat("t1").astype(np.int64)
    nst, nsat = len(arcs), len(sats)
    n_arcs = int(R.size)
    # reference receivers for the datum of the rates: only those with
    # enough arcs (a rate from a handful of arcs can sit on another branch,
    # one narrow-lane wavelength per channel away)
    n_per_station = np.bincount(R, minlength=len(arcs))
    ref = [i for i, a in enumerate(arcs)
           if reference and a.receiver.upper().startswith(reference.upper()) and n_per_station[i] >= min_reference_arcs]
    lam_nl = C / (f1 + f2)
    beta = C * f2 / (f1 * f1 - f2 * f2)

    # ---- 1. wide lane ------------------------------------------------------------
    w_wl = 1.0 / np.maximum(mws, 0.02) ** 2
    dw, aw, cw, rw = _circular_fit(R, S, K, mw, w_wl, np.ones(n_arcs), np.arange(-0.5, 0.5001, 0.002),
                                   ref, nst, nsat)
    nwl = np.round(mw - dw[S] - aw[R] - cw[R] * K)
    ok = np.abs(rw) <= wl_outlier

    # ---- 2. narrow lane: constant biases (start values of the integers) ----------
    Y = (B - beta * nwl) / lam_nl
    m = ok
    dn, an, en, _ = _circular_fit(R[m], S[m], K[m], Y[m], np.ones(int(m.sum())), lam_nl[m],
                                  np.arange(-0.06, 0.06001, 0.0002), ref, nst, nsat)
    model = dn[S] + an[R] + en[R] * K / lam_nl

    # ---- 3. narrow lane: piecewise linear biases by least squares ------------------
    t_lo = (t0.min() // int(step * 1e9)) * int(step * 1e9)
    t_hi = -((-t1.max()) // int(step * 1e9)) * int(step * 1e9)
    knots_ns = np.arange(t_lo, t_hi + 1, int(step * 1e9), dtype=np.int64)
    if knots_ns.size < 2:
        knots_ns = np.array([t_lo, t_lo + int(step * 1e9)], dtype=np.int64)
    nk = knots_ns.size
    Wk = _window_weights(t0 * 1e-9, t1 * 1e-9, knots_ns * 1e-9)
    nd = nsat * nk
    ncol = nd + 2 * nst
    # constraint rows: datum of the rates, zero mean of all knots,
    # smoothness of each satellite, a weak ridge
    cons = []
    row = np.zeros(ncol)
    row[nd + nst + np.array(ref if ref else range(nst))] = 1.0
    cons.append(1e3 * row)
    row = np.zeros(ncol)
    row[:nd] = 1.0 / nd
    cons.append(1e3 * row)
    for s in range(nsat):
        for k in range(1, nk - 1):
            row = np.zeros(ncol)
            row[s * nk + k - 1:s * nk + k + 2] = (1.0, -2.0, 1.0)
            cons.append(smoothing * row)
    cons = np.array(cons)
    ridge = 1e-3 * np.eye(ncol)
    use = ok.copy()
    d = np.zeros((nsat, nk))
    o = np.zeros(nst)
    e = np.zeros(nst)
    for rnd in range(2):
        for _ in range(iterations):
            N = np.round(Y - model)
            idx = np.where(use)[0]
            A = np.zeros((idx.size, ncol))
            rows = np.arange(idx.size)
            for k in range(nk):
                A[rows, S[idx] * nk + k] = Wk[idx, k]
            A[rows, nd + R[idx]] = 1.0
            A[rows, nd + nst + R[idx]] = K[idx] / lam_nl[idx]
            M = np.vstack([A, cons, ridge])
            rhs = np.concatenate([Y[idx] - N[idx], np.zeros(cons.shape[0] + ncol)])
            x = np.linalg.lstsq(M, rhs, rcond=None)[0]
            d = x[:nd].reshape(nsat, nk)
            o, e = x[nd:nd + nst], x[nd + nst:]
            new = (Wk * d[S]).sum(1) + o[R] + e[R] * K / lam_nl
            converged = np.array_equal(np.round(Y - new), np.round(Y - model))
            model = new
            if converged:
                break
        res = _wrap(Y - model)
        bad = use & (np.abs(res) > outlier)
        if rnd == 0 and bad.any():
            use &= ~bad
        else:
            break
    # datum of the rates: the median of the reference receivers (robust
    # against a receiver on another branch), a shift along the null space
    if len(ref):
        sat_ks = np.array([K[S == s][0] for s in range(nsat)])
        sat_lam = np.array([lam_nl[S == s][0] for s in range(nsat)])
        g = float(np.median(e[ref]))
        e = e - g
        d = d + (g * sat_ks / sat_lam)[:, None]
        model = (Wk * d[S]).sum(1) + o[R] + e[R] * K / lam_nl
    res = _wrap(Y - model)

    # ---- result ----------------------------------------------------------------------
    sat_k = np.zeros(nsat, dtype=int)
    sat_f1 = np.zeros(nsat)
    sat_f2 = np.zeros(nsat)
    for s in range(nsat):
        j = np.where(S == s)[0][0]
        sat_k[s], sat_f1[s], sat_f2[s] = int(K[j]), f1[j], f2[j]
    stations = {}
    for r, a in enumerate(arcs):
        mm = use & (R == r)
        stations[a.station] = {
            "receiver": a.receiver, "wl_offset": float(aw[r]), "wl_rate": float(cw[r]),
            "nl_offset": float(o[r]), "nl_rate": float(e[r]), "arcs": int(mm.sum()),
            "nl_rms": float(np.sqrt(np.mean(res[mm] ** 2))) if mm.any() else float("nan"),
            "wl_rms": float(np.sqrt(np.mean(rw[R == r] ** 2))) if (R == r).any() else float("nan"),
        }
    info = {
        "arcs": n_arcs, "arcs_used": int(use.sum()), "step": float(step), "reference": reference,
        "reference_stations": [st_names[i] for i in ref],
        "wl_rms": float(np.sqrt(np.mean(rw ** 2))),
        "wl_within_0.15": float(np.mean(np.abs(rw) <= 0.15)),
        "nl_rms": float(np.sqrt(np.mean(res[use] ** 2))),
        "nl_within_0.15": float(np.mean(np.abs(res[use]) <= 0.15)),
        "wl_rejected": int((~ok).sum()), "nl_rejected": int((ok & ~use).sum()),
    }
    return GlonassBiases(
        satellites=list(sats), channel=sat_k, f1=sat_f1, f2=sat_f2,
        wide_lane=dw.copy(), knots=knots_ns.astype("datetime64[ns]"), narrow_lane=d,
        products=products, stations=stations, info=info, arcs=list(arcs),
    )
