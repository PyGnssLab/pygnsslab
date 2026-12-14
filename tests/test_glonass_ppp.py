"""GLONASS in PPP ambiguity resolution: network satellite biases and the
user-side wide-lane / narrow-lane handling."""

import glob
import os

import numpy as np
import pytest

from pygnsslab.constants import C
from pygnsslab.gnss import frequency
from pygnsslab.io.bias import read_bias
from pygnsslab.positioning import glonass as glo
from pygnsslab.positioning.ambiguity import ARConfig, Resolver
from pygnsslab.positioning.glonass_bias import (
    GlonassBiases,
    StationArcs,
    estimate_glonass_biases,
)

DAY0 = np.datetime64("2026-10-12T00:00:00", "ns").astype(np.int64)
HOUR = 3600 * 10 ** 9


def _wrap(x):
    return x - np.round(x)


def _network(rng, n_st=24, n_sat=16, noise_wl=0.05, noise_nl=0.03):
    """Synthetic arcs following equations (1) and (2) of glonass_bias.

    Satellite narrow-lane biases drift linearly over the day; receivers of
    three makes have their own offsets and rates (make 0, the reference,
    has rate zero)."""
    sats = [f"R{i + 1:02d}" for i in range(n_sat)]
    k_sat = np.array([(i % 14) - 7 for i in range(n_sat)])
    f1 = np.array([frequency("R", "1", int(k)) for k in k_sat])
    f2 = np.array([frequency("R", "2", int(k)) for k in k_sat])
    lam_nl = C / (f1 + f2)
    beta = C * f2 / (f1 * f1 - f2 * f2)
    w = rng.uniform(-0.5, 0.5, n_sat)
    d0 = rng.uniform(-0.5, 0.5, n_sat)
    drift = rng.uniform(-0.03, 0.03, n_sat)          # cycles per hour
    makes = {0: ("SEPT POLARX5", 0.0, 0.0), 1: ("LEICA GR50", -0.17, 0.0225), 2: ("JAVAD TRE_3", -0.08, -0.001)}
    arcs = []
    for r in range(n_st):
        name, c_r, e_r = makes[r % 3]
        a_r, o_r = rng.uniform(-0.5, 0.5, 2)
        rows = []
        for s in range(n_sat):
            for start in rng.choice(np.arange(0, 20), size=2, replace=False):
                t0, t1 = start * HOUR + DAY0, (start + rng.uniform(1.0, 4.0)) * HOUR + DAY0
                rows.append((s, int(t0), int(min(t1, DAY0 + 24 * HOUR))))
        s_i = np.array([x[0] for x in rows])
        t0 = np.array([x[1] for x in rows], dtype=np.int64)
        t1 = np.array([x[2] for x in rows], dtype=np.int64)
        k = k_sat[s_i]
        n_wl = rng.integers(-20, 20, s_i.size)
        n_1 = rng.integers(-50, 50, s_i.size)
        mw = n_wl + w[s_i] + a_r + c_r * k + rng.normal(0, noise_wl, s_i.size)
        tm = 0.5 * (t0 + t1 - 2 * DAY0) / HOUR
        d = d0[s_i] + drift[s_i] * tm
        y = n_1 + d + o_r + e_r * k / lam_nl[s_i] + rng.normal(0, noise_nl, s_i.size)
        b = y * lam_nl[s_i] + beta[s_i] * n_wl
        arcs.append(StationArcs(
            station=f"S{r:03d}", receiver=name, satellite=np.array(sats)[s_i], channel=k,
            f1=f1[s_i], f2=f2[s_i], mw=mw, mw_sigma=np.full(s_i.size, 0.01), t0=t0, t1=t1, ambiguity=b,
        ))
    truth = dict(sats=sats, k=k_sat, w=w, d0=d0, drift=drift, makes=makes)
    return arcs, truth


def test_network_biases_recover_the_satellite_differences():
    rng = np.random.default_rng(1)
    arcs, truth = _network(rng)
    gb = estimate_glonass_biases(arcs, step=3600.0, products="TEST")
    assert gb.satellites == truth["sats"]
    assert gb.info["wl_rms"] < 0.08 and gb.info["nl_rms"] < 0.06
    assert gb.info["arcs_used"] > 0.95 * gb.info["arcs"]
    # receiver rates by make, relative to the reference make
    for st, d in gb.stations.items():
        _, c_r, e_r = truth["makes"][int(st[1:]) % 3]
        assert _wrap(d["wl_rate"] - c_r) == pytest.approx(0.0, abs=0.01)
        assert d["nl_rate"] == pytest.approx(e_r, abs=0.0015)
    # satellite wide-lane biases: equal up to a common constant (mod 1)
    dw = _wrap(gb.wide_lane - truth["w"])
    assert np.max(np.abs(_wrap(dw - dw[0]))) < 0.02
    # narrow lane: the change over the day is recovered (the datum is free)
    t_a, t_b = DAY0 + 3 * HOUR, DAY0 + 18 * HOUR
    est = np.array([gb.narrow_lane_at(s, np.int64(t_b).astype("datetime64[ns]"))
                    - gb.narrow_lane_at(s, np.int64(t_a).astype("datetime64[ns]")) for s in gb.satellites])
    true = truth["drift"] * 15.0
    assert np.max(np.abs(est - true - np.mean(est - true))) < 0.08
    assert np.sqrt(np.mean((est - true - np.mean(est - true)) ** 2)) < 0.04


def test_bias_file_round_trip(tmp_path):
    rng = np.random.default_rng(2)
    arcs, _ = _network(rng, n_st=12, n_sat=10)
    gb = estimate_glonass_biases(arcs, products="WUM0MGXRAP")
    path = gb.write_sinex_bias(tmp_path / "GLO.BIA.gz", window=900.0)
    bias = read_bias(path)
    assert bias.agency == "PGL"
    t = np.datetime64("2026-10-12T10:07:30")
    b1, b2 = gb.phase_biases("R03", t)
    # the file holds the value at the middle of each 15-min window
    mid = np.datetime64("2026-10-12T10:07:30")
    for sig, ref in (("L1C", b1), ("L1P", b1), ("L2C", b2), ("L2P", b2)):
        v, used = bias.find_phase_osb("R03", sig, mid)
        assert used == sig and v == pytest.approx(ref, abs=1e-6)
    # per-epoch series follows the windows
    epochs = np.arange(np.datetime64("2026-10-12T10:00:00"), np.datetime64("2026-10-12T11:00:00"),
                       np.timedelta64(30, "s"))
    series = bias.phase_osb_series("R03", "L1C", epochs)
    assert series is not None and series.shape == epochs.shape
    assert np.unique(series).size == 4
    direct = np.array([gb.phase_biases("R03", e)[0] for e in epochs])
    assert np.max(np.abs(series - direct)) < 0.002          # metres
    # a bias with one window has no series
    assert read_bias(path).phase_osb_series("R99", "L1C", epochs) is None


def test_phase_biases_remove_the_satellite_terms():
    """The OSBs of G1/G2 change the Melbourne-Wuebbena combination by
    ``-w_s`` and the ionosphere-free ambiguity by ``-lam_nl d_s`` (the wide-lane
    integers are taken from the corrected Melbourne-Wuebbena values)."""
    k = 3
    f1, f2 = frequency("R", "1", k), frequency("R", "2", k)
    t = np.datetime64("2026-10-12T00:00:00", "ns")
    gb = GlonassBiases(["R07"], np.array([k]), np.array([f1]), np.array([f2]), np.array([0.37]),
                       np.array([t, t + np.timedelta64(1, "D")]), np.array([[0.21, 0.21]]))
    b1, b2 = gb.phase_biases("R07", t + np.timedelta64(5, "h"))
    lam1, lam2 = C / f1, C / f2
    mw_shift = -(b1 / lam1 - b2 / lam2)                      # wide-lane cycles
    assert mw_shift == pytest.approx(-0.37)
    g = f1 * f1 - f2 * f2
    if_shift = -(f1 * f1 * b1 - f2 * f2 * b2) / g
    lam_nl = C / (f1 + f2)
    assert if_shift == pytest.approx(-lam_nl * 0.21)
    assert np.isnan(gb.narrow_lane_at("R07", t - np.timedelta64(1, "h")))
    assert np.isnan(gb.phase_biases("R08", t)[0])


@pytest.mark.parametrize("rate", [0.0, -0.17, -0.27, 0.21])
def test_widelane_rate(rate):
    rng = np.random.default_rng(5)
    k = np.array([-7, -5, -4, -2, -1, 0, 1, 2, 3, 4, 5, 6])
    mean = rng.integers(-30, 30, k.size) + 0.31 + rate * k + rng.normal(0, 0.04, k.size)
    est = glo.widelane_rate(mean, np.full(k.size, 0.02), k)
    assert est.accepted and est.channels == k.size
    assert _wrap(est.rate - rate) == pytest.approx(0.0, abs=0.01)
    n = est.integers(mean, k, 0.25)
    assert np.all(np.isfinite(n))
    # the integers differ from the true ones by one common integer
    true = mean - 0.31 - rate * k
    assert np.unique(np.round(true - n - rate * 0)).size <= 2
    # a given rate: only the offset is computed
    fixed = glo.widelane_rate(mean, np.full(k.size, 0.02), k, rate=rate)
    assert fixed.accepted and fixed.rate == rate and _wrap(fixed.offset - 0.31) == pytest.approx(0, abs=0.03)


def test_widelane_rate_needs_enough_arcs():
    rng = np.random.default_rng(6)
    k = np.array([-4, 0, 3, 5, 6])
    mean = rng.integers(-30, 30, k.size) + 0.1 - 0.2 * k
    est = glo.widelane_rate(mean, np.full(k.size, 0.02), k)
    assert est is not None and not est.accepted          # 5 arcs: too few to tell rates apart
    assert glo.widelane_rate(np.array([]), np.array([]), np.array([])) is None


def test_resolver_fixes_ppp_glonass_with_cdma():
    """PPP-like state: 6 GPS and 6 GLONASS ionosphere-free ambiguities with
    known wide lanes; GLONASS needs datum, wide-lane term and rate."""
    rng = np.random.default_rng(7)
    lam_g, beta_g = C / (1575.42e6 + 1227.6e6), C * 1227.6e6 / (1575.42e6 ** 2 - 1227.6e6 ** 2)
    k = np.array([-7, -4, -1, 2, 4, 6])
    f1 = np.array([frequency("R", "1", int(v)) for v in k])
    f2 = np.array([frequency("R", "2", int(v)) for v in k])
    lam_r = C / (f1 + f2)
    beta_r = C * f2 / (f1 * f1 - f2 * f2)
    rate = 0.0223
    receiver = 3.7                                 # common receiver part [m] (any value)
    n1_g, nwl_g = rng.integers(-40, 40, 6), rng.integers(-20, 20, 6)
    n1_r, nwl_r = rng.integers(-40, 40, 6), rng.integers(-20, 20, 6)
    b_g = lam_g * n1_g + beta_g * nwl_g + 1.1
    b_r = lam_r * n1_r + beta_r * nwl_r + receiver + rate * k
    x_true = np.concatenate([b_g, b_r])
    n = x_true.size
    cov = np.diag(np.full(n, 0.003 ** 2)) + 0.3 ** 2
    x = np.concatenate([np.zeros(3), x_true + rng.multivariate_normal(np.zeros(n), cov)])
    p = np.zeros((3 + n, 3 + n))
    p[:3, :3] = np.eye(3) * 0.01
    p[3:, 3:] = cov
    ia = 3 + np.arange(n)
    group = np.array([0] * 6 + [1] * 6)
    # wide lanes: GPS from the MW means (receiver bias 0.25), GLONASS given
    wl_mean = np.concatenate([nwl_g + 0.25, np.zeros(6)])
    channel = np.concatenate([np.full(6, np.nan), k.astype(float)])
    nwl = np.concatenate([np.full(6, np.nan), nwl_r + 5.0])           # common offset is allowed
    v = x[ia] - np.concatenate([np.zeros(6), beta_r]) * np.nan_to_num(nwl)
    n0 = np.where(np.isfinite(channel), np.round(v / np.concatenate([np.full(6, lam_g), lam_r])), np.nan)
    lam = np.concatenate([np.full(6, lam_g), lam_r])
    beta = np.concatenate([np.full(6, beta_g), beta_r])
    res = Resolver(ARConfig(min_fixed=4)).fix(
        x, p, ia, np.arange(n), np.zeros(n, int), group, wl_mean, np.full(n, 0.02), np.full(n, 3600.0),
        lam, beta, fdma=(channel, nwl, n0, np.where(np.isfinite(channel), rate, np.nan)),
    )
    assert res is not None and res.n_fixed == n - 2
    # differences of the fixed values are those of the true ones, up to the
    # datum error of the GLONASS reference (linear in the channel, < 1 mm here)
    xf = res.x[ia]
    assert np.max(np.abs(np.diff(xf[:6]) - np.diff(x_true[:6]))) < 1e-6
    err = np.diff(xf[6:]) - np.diff(x_true[6:])
    # (lam_i - lam_r) M for a datum error of M cycles: proportional to the
    # wavelength differences, i.e. absorbed by the rate
    m = err / np.diff(lam_r)
    assert np.ptp(m) < 0.01
    # with a wrong rate (2 cm per channel off) the GLONASS set does not fit
    bad = Resolver(ARConfig(min_fixed=4)).fix(
        x, p, ia, np.arange(n), np.zeros(n, int), group, wl_mean, np.full(n, 0.02), np.full(n, 3600.0),
        lam, beta, fdma=(channel, nwl, n0, np.where(np.isfinite(channel), rate + 0.02, np.nan)),
    )
    assert bad is None or bad.n_fixed < n - 2 or np.max(np.abs(np.diff(bad.x[ia][6:]) - np.diff(x_true[6:]))) > 0.01


def test_consistency_check():
    class R:
        def __init__(self, x, cov=None):
            self.x = np.asarray(x, float)
            self.cov_position = cov

    cov = np.eye(3) * 0.01 ** 2
    assert glo.consistent(R([0.01, 0, 0]), R([0, 0, 0], cov), 4.0)
    assert not glo.consistent(R([0.05, 0, 0]), R([0, 0, 0], cov), 4.0)


def test_cli_options():
    from pygnsslab.cli import build_parser

    p = build_parser()
    a = p.parse_args(["ppp", "WTZR", "--date", "2026-10-12", "--ar", "--systems", "GER",
                      "--glonass-biases", "GLO.BIA", "--glonass-ifb-rate", "0.0223"])
    assert a.glonass_biases == ["GLO.BIA"] and a.glonass_ifb_rate == 0.0223 and not a.no_glonass_ar
    a = p.parse_args(["glonass-biases", "2026-10-12", "WTZR", "VIS0", "-o", "out.BIA", "--jobs", "4"])
    assert a.stations == ["WTZR", "VIS0"] and a.jobs == 4 and a.ac == "WUM" and a.step == 3600.0


# ---- real data (only with the products of 2026-10-12 in the local cache) ------------------

_CACHE = os.path.expanduser(os.environ.get("PYGNSSLAB_DATA", "~/.pygnsslab"))
_WUM = glob.glob(os.path.join(_CACHE, "products", "2440", "WUM0MGXRAP_20262850000_01D_*"))
_OBS = glob.glob(os.path.join(_CACHE, "obs", "2026", "285", "VIS000SWE_*"))


@pytest.mark.skipif(len(_WUM) < 4 or not _OBS or not os.environ.get("PYGNSSLAB_SLOW_TESTS"),
                    reason="slow (about 5 min): needs PYGNSSLAB_SLOW_TESTS=1 and the WUM products and EPN data "
                           "of 2026-10-12 in the local cache")
def test_ppp_fixes_glonass_with_network_biases(tmp_path):
    """Static 24 h PPP of VIS0 (Septentrio, not in the network) with biases
    from four Septentrio/Leica stations of the cache."""
    from pygnsslab import pipeline
    from pygnsslab.download import Downloader
    from pygnsslab.positioning.ppp import PPPConfig

    stations = ["WTZR", "WTZS", "ONSA", "GOP6", "KIRU", "SPT0"]
    dl = Downloader(offline=True)
    try:
        gb = pipeline.glonass_biases("2026-10-12", stations, downloader=dl, output=tmp_path / "GLO.BIA",
                                     troposphere="gpt3")
    except Exception as exc:  # pragma: no cover - incomplete cache
        pytest.skip(f"network data not cached: {exc}")
    assert len(gb.stations) >= 4
    cfg = PPPConfig(systems="GER", mode="static", ambiguity_resolution=True)
    sol = pipeline.ppp_auto("VIS0", "2026-10-12", config=cfg, downloader=dl, ac="WUM", campaign="MGX",
                            solution="RAP", glonass_biases=tmp_path / "GLO.BIA", troposphere="gpt3")
    g = next(iter(sol.info["glonass"].values()))
    assert g["wl_accepted"] and abs(g["rate"]) < 0.003          # Septentrio: rate close to zero
    assert sol.extra["glonass_fixed"][sol.valid].mean() > 0.8
    assert sol.info["final_fixed"]
