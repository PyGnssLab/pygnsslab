"""Fast and reliable ambiguity resolution: ratio threshold, exclusion of
contradicting ambiguities, holding of integers, wide lanes, code weights."""

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.constants import C
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning import lambda_ar
from pygnsslab.positioning.ambiguity import ARConfig, Resolver, WidelaneArcs
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, _block_iif, ppp_uc
from pygnsslab.positioning.weighting import SIGNAL_FACTORS, CodeWeights, code_minus_carrier, elevation_scale

LAM = 0.19


def _noise(rng, cov):
    """Normal errors with a covariance matrix, the same with every NumPy version.

    The default method of ``multivariate_normal`` (SVD) depends on the
    linear algebra library where eigenvalues are equal.
    """
    return rng.multivariate_normal(np.zeros(len(cov)), cov, method="cholesky")


def _state(rng, n=12, quality=0.05):
    """Float state (position, clock, ambiguities) with integer ambiguities."""
    g = rng.normal(size=(4 + n, 5))
    g[:4] *= 0.3
    p = g @ g.T * quality ** 2 + np.eye(4 + n) * 0.002 ** 2
    truth = np.zeros(4 + n)
    truth[:3] = (4.0e6, 5.0e5, 4.5e6)
    truth[4:] = LAM * rng.integers(-1000, 1000, n) + 7.7      # common receiver part
    args = dict(ia=np.arange(4, 4 + n), ids=np.arange(n), arcs=np.ones(n, dtype=int),
                group=np.zeros(n, dtype=int), wavelength=np.full(n, LAM))
    return truth, p, args


def test_the_fast_rules_are_not_the_default():
    a, u, i = ARConfig(), UCPPPConfig(), PPPConfig()
    assert i.ar == a and u.ar == ARConfig(min_arc_time=120.0)
    assert (a.ratio, a.min_arc_time, a.wl_max_sigma, a.wl_margin) == (3.0, 600.0, 0.10, 0.0)
    assert (a.mw_noise_floor, a.mw_correlation_time, a.mw_elevation_weighting) == (0.15, 30.0, False)
    assert not a.hold and a.max_exclusions == 0
    # integers that contradict the float solution are rejected in PPP only
    assert Resolver(a, ppp=True).max_misfit == 200.0 and Resolver(a).max_misfit == np.inf
    assert Resolver(ARConfig(max_misfit=50.0), ppp=True).max_misfit == 50.0
    assert Resolver(a, static=True).max_sigma_factor == 1.5 and Resolver(a).max_sigma_factor == 1.1
    assert (u.systems, u.iono_noise, u.fix_final, u.ifcb) == ("GE", 2e-2, False, "ignore")
    assert i.code_weighting == u.code_weighting == "elevation"
    f = ARConfig.fast(min_arc_time=90.0)
    assert f.ratio == "ffrt" and f.hold and f.min_arc_time == 90.0 and Resolver(f).max_sigma_factor == 1.25
    assert UCPPPConfig.fast(systems="G").systems == "G" and UCPPPConfig.fast().fix_final


# ---------------------------------------------------------------------------
# ratio test
# ---------------------------------------------------------------------------

def test_fixed_failure_ratio_is_monotone():
    f = lambda_ar.fixed_failure_ratio
    for n in (3, 5, 10, 25, 60):
        c = [f(n, p) for p in (0.5, 0.9, 0.95, 0.99, 0.999, 0.99999)]
        assert all(a >= b for a, b in zip(c, c[1:])) and c[-1] == 1.0
    for p in (0.9, 0.97, 0.99):
        c = [f(n, p) for n in (4, 8, 16, 32, 64)]
        assert all(a >= b for a, b in zip(c, c[1:]))
    assert f(5, 0.99) > 1.5 and f(42, 0.99) < 1.3


def test_fixed_failure_ratio_keeps_the_failure_rate():
    # a weak model: most of the wrong integers must be rejected
    rng = np.random.default_rng(8)
    q = np.diag(rng.uniform(0.16, 0.20, 8) ** 2)
    success = lambda_ar.bootstrap_success_rate(q)
    assert 0.9 < success < 0.99
    need = lambda_ar.fixed_failure_ratio(8, success)
    wrong = accepted_wrong = accepted = 0
    m = 6000
    for a in rng.normal(size=(m, 8)) * np.sqrt(np.diag(q)):
        # independent ambiguities: the two best candidates are known
        near = np.round(a)
        d = (a - near) ** 2 / np.diag(q)
        alt = d.sum() + np.min((1.0 - 2.0 * np.abs(a - near)) / np.diag(q))
        ok = alt / d.sum() >= need
        bad = bool(np.any(near != 0))
        wrong += bad
        accepted += ok
        accepted_wrong += ok and bad
    assert wrong / m > 0.01
    assert accepted_wrong / m < 0.003 and accepted / m > 0.4


def test_partial_lambda_with_variable_threshold():
    rng = np.random.default_rng(9)
    g = rng.normal(size=(20, 4))
    q = g @ g.T * 0.3 ** 2 + np.eye(20) * 0.03 ** 2
    a = rng.integers(-20, 20, 20) + _noise(rng, q)
    info = {}
    seen = []

    def critical(size, success):
        seen.append((size, success))
        return 1e9

    assert lambda_ar.partial_lambda(a, q, info=info, critical=critical) is None
    sizes = [s for s, _ in seen]
    assert sizes == sorted(sizes, reverse=True) and info["largest"][0].shape == (sizes[0], 20)
    assert lambda_ar.partial_lambda(a, q, critical=lambda n, p: 1.0)[0].shape[0] == sizes[0]
    # larger standard deviations: fewer ambiguities reach the success rate
    lambda_ar.partial_lambda(a, q, critical=critical, sigma_scale=4.0, info=(info2 := {}))
    assert "largest" not in info2 or info2["largest"][0].shape[0] < sizes[0]


# ---------------------------------------------------------------------------
# resolver
# ---------------------------------------------------------------------------

def test_contradicting_ambiguity_is_left_out():
    rng = np.random.default_rng(21)
    plain, better, named = 0, 0, 0
    for _ in range(100):
        truth, p, args = _state(rng)
        x = truth + _noise(rng, p)
        x[4 + 5] += 0.1 * LAM                        # e.g. a phase bias that is not in the products
        plain += Resolver(ARConfig(max_exclusions=0, ratio=3.0)).fix_direct(x, p, **args) is not None
        r = Resolver(ARConfig(max_exclusions=3, ratio=3.0))
        res = r.fix_direct(x, p, **args)
        if res is not None:
            better += np.linalg.norm(res.x[:3] - truth[:3]) < 0.01
            named += r.excluded == [5]
    # on average 29, 94 and 66 (12 seeds)
    assert plain <= 50 and better >= 80 and named >= 50
    # nothing is left out if the integers fit
    truth, p, args = _state(rng)
    r = Resolver(ARConfig(max_exclusions=3))
    assert r.fix_direct(truth, p, **args).n_fixed == 11 and r.excluded == []


@pytest.mark.parametrize("rules", [ARConfig, ARConfig.fast], ids=["default", "fast"])
def test_integers_that_contradict_the_float_solution(rules):
    # a converged filter with too small a covariance: one common error of 16
    # sigma moves the ambiguities by 0.7 to 1 cycles against the reference, so
    # the one that is closest to an integer is rounded to the wrong one
    n = 12
    g = np.r_[0.4, -0.3, 0.8, 0.0, 0.0, 1.2, 0.9, 1.1, 1.0, 1.15, 0.95, 1.05, 0.88, 1.12, 0.98, 1.08]
    g[4:] *= 0.05 * LAM
    g[:3] *= 0.004
    p = np.outer(g, g) + np.diag(np.r_[np.full(4, 1e-3), np.full(n, 0.002 * LAM)]) ** 2
    truth = np.zeros(4 + n)
    truth[:3] = (4.0e6, 5.0e5, 4.5e6)
    truth[4:] = LAM * np.arange(-600, 600, 100) + 7.7
    args = dict(ia=np.arange(4, 4 + n), ids=np.arange(n), arcs=np.ones(n, dtype=int),
                group=np.zeros(n, dtype=int), wavelength=np.full(n, LAM))
    x = truth + 16.0 * g
    good = Resolver(rules(), ppp=True).fix_direct(x, p, **args)
    assert good.n_fixed == 11 and good.misfit < 100
    assert np.linalg.norm(good.x[:3] - truth[:3]) < 0.002
    # without the limit the wrong integer is accepted
    bad = Resolver(rules(max_misfit=np.inf), ppp=True).fix_direct(x, p, **args)
    assert bad.misfit > 200 and np.linalg.norm(bad.x[:3] - truth[:3]) > 0.01
    # and if no integers fit, nothing is fixed
    y = truth.copy()
    y[4:] += LAM * np.tile([0.0, 0.15, -0.12], 4)
    assert Resolver(rules(max_misfit=np.inf), ppp=True).fix_direct(y, p, **args) is not None
    assert Resolver(rules(), ppp=True).fix_direct(y, p, **args) is None
    # relative positioning has no limit
    assert Resolver(ARConfig()).fix_direct(y, p, **args) is not None


def test_integers_are_held_while_they_agree():
    rng = np.random.default_rng(22)
    truth, p, args = _state(rng)
    weak = p * 1e4                                     # nothing can be fixed with this precision
    start = truth.copy()                               # (float values not repeated exactly)
    start[4:] += 1e-3 * LAM * rng.normal(size=12)
    for hold in (False, True):
        r = Resolver(ARConfig(hold=hold, reuse_limit=0))
        first = r.fix_direct(start, p, **args)
        assert first is not None and not r.held
        res = r.fix_direct(truth, weak, **args)
        assert (res is not None) == hold and r.held == hold and r.n_held == int(hold)
        if hold:
            assert np.allclose(res.x[4:], first.x[4:], atol=1e-6)
    # also when a satellite rises, but not after a slip of one that is needed
    x2, p2 = np.append(truth, 3.3), np.pad(weak, (0, 1))
    p2[-1, -1] = 1e6
    more = {k: np.append(v, {"ia": 16, "ids": 12, "arcs": 1, "group": 0, "wavelength": LAM}[k]) for k, v in args.items()}
    assert r.fix_direct(x2, p2, **more) is not None and r.held
    slip = dict(args, arcs=np.where(np.arange(12) == 3, 2, 1))
    assert r.fix_direct(truth, weak, **slip) is None
    # the float solution moves away from the integers
    r = Resolver(ARConfig(hold=True, hold_tolerance=0.35, reuse_limit=0))
    r.fix_direct(start, p, **args)
    moved = truth.copy()
    moved[4 + 7] += 0.02 * LAM
    assert r.fix_direct(moved, weak, **args) is not None
    moved[4 + 7] += 0.6 * LAM
    assert r.fix_direct(moved, weak, **args) is None
    assert r.fix_direct(truth, weak, **args) is None   # they are not used again
    r.fix_direct(start, p, **args)
    r.reset()
    assert r.fix_direct(truth, weak, **args) is None


def test_misfit_shows_unmodelled_errors():
    rng = np.random.default_rng(23)
    good, bad = [], []
    for _ in range(20):
        truth, p, args = _state(rng)
        noise = _noise(rng, p)
        good.append(Resolver(ARConfig(ratio=1.0)).fix_direct(truth + noise, p, **args).misfit)
        x = truth + noise
        x[4:] += rng.normal(0, 0.012, 12)
        bad.append(Resolver(ARConfig(ratio=1.0)).fix_direct(x, p, **args).misfit)
    assert 0.6 < np.mean(good) < 1.4 and np.mean(bad) > 5.0


# ---------------------------------------------------------------------------
# wide lanes
# ---------------------------------------------------------------------------

def test_widelane_mean_weighted_with_the_elevation():
    cfg = ARConfig(mw_elevation_weighting=True, mw_noise_floor=0.06, mw_correlation_time=300.0)
    arcs = WidelaneArcs(2, cfg)
    for k in range(21):
        low = k < 10                                   # the satellite rises: the first values are biased
        arcs.add(np.array([0, 1]), np.array([7.0 + 0.5 * low, 7.0]), int(k * 30e9),
                 np.radians([8.0 if low else 50.0, 80.0]))
    mean, sigma, span = arcs.current(np.arange(2))
    assert abs(mean[0] - 7.0) < 0.05 and span[0] == 600.0
    assert sigma[1] == pytest.approx(0.06 * np.sqrt(1 + 1 / np.sin(np.radians(80.0)) ** 2) / np.sqrt(3.0), rel=1e-6)
    assert sigma[0] > 1.5 * sigma[1]
    # without weighting the elevation has no effect
    a, b = WidelaneArcs(1, ARConfig()), WidelaneArcs(1, ARConfig())
    for k in range(30):
        v = np.array([np.sin(k)])
        a.add(np.array([0]), v, int(k * 30e9), np.radians([20.0]))
        b.add(np.array([0]), v, int(k * 30e9))
    assert np.allclose(a.current(np.array([0])), b.current(np.array([0])))


# ---------------------------------------------------------------------------
# code weights
# ---------------------------------------------------------------------------

def test_code_minus_carrier_contains_only_the_code_error():
    rng = np.random.default_rng(31)
    f = np.array([[1575.42e6, 1176.45e6, 1207.14e6]] * 6)
    mu = (f[:, :1] / f) ** 2
    rho, ion = rng.uniform(2e7, 2.6e7, (6, 1)), rng.uniform(0, 10, (6, 1))
    amb = rng.integers(-50, 50, (6, 3)) * C / f
    err = rng.normal(0, 0.3, (6, 3))
    m0 = code_minus_carrier(rho + mu * ion + err, rho - mu * ion + amb, mu)
    m1 = code_minus_carrier(rho + 99.0 + 1.7 * mu * ion, rho + 99.0 - 1.7 * mu * ion + amb, mu)
    assert np.allclose(m0 - m1, err, atol=1e-6)


def test_code_weights():
    el = np.radians([90.0, 30.0, 10.0])
    rows = np.arange(3)
    w = CodeWeights(3, 3, "elevation")
    w.set_signals(slice(0, 3), ["E1", "E5", "E7"])
    assert np.allclose(w.scale(rows, el), elevation_scale(el)[:, None])
    w = CodeWeights(3, 3, "signal")
    w.set_signals(slice(0, 3), ["E1", "E5", "E7"])
    s = w.scale(rows, el)
    assert np.allclose(s[:, 1] / s[:, 0], SIGNAL_FACTORS["E5"] / SIGNAL_FACTORS["E1"])
    # signal strength replaces the elevation where it is known
    w = CodeWeights(3, 3, "snr")
    snr = np.array([[50.0, 40.0, np.nan]] * 3)
    s = w.scale(rows, el, snr)
    assert s[0, 0] == pytest.approx(np.sqrt(2.0)) and s[0, 1] > 2.0 * s[0, 0]
    assert np.allclose(s[:, 2], elevation_scale(el))
    # a satellite with large observed code errors loses weight, the others keep it
    rng = np.random.default_rng(32)
    w = CodeWeights(3, 3, "adaptive")
    for _ in range(80):
        noise = rng.normal(size=(3, 3)) * CodeWeights.REFERENCE * elevation_scale(el)[:, None]
        noise[1] *= 4.0
        s = w.scale(rows, el, cmc=noise + 123.0)
    ratio = s / elevation_scale(el)[:, None]
    assert np.all(ratio[1] > 2.5) and np.all((ratio[[0, 2]] > 0.7) & (ratio[[0, 2]] < 1.3))
    w.restart(np.array([1]))
    assert np.all(w.count[1] == 0) and np.all(w.count[0] > 0)
    with pytest.raises(ValueError):
        CodeWeights(3, 3, "magic")


# ---------------------------------------------------------------------------
# engines (CODE products, one GPS station, three hours)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def products(data):
    names = ("COD0OPSFIN_20241000000_ORB_sample.SP3.gz", "COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
             "igs20_sample.atx.gz", "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
             "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz", "COD0OPSFIN_20241000000_ATT_sample.OBX.gz",
             "igs20_2309_satellites_sample.atx.gz")
    f = [data / n for n in names]
    return pipeline.load_products([f[0]], *f[1:])


@pytest.fixture(scope="module")
def zimm(data):
    return io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


def test_static_uncombined_result_is_the_fixed_one(products, zimm, zimm_ref):
    P = products
    sol = ppp_uc(zimm, P.ephemeris, P.antex, P.bias, P.erp, attitude=P.attitude,
                 config=UCPPPConfig.fast(systems="G", mode="static", frequencies=2))
    assert sol.info["final_fixed"] and sol.info["final_ambiguities"]["fixed"] > 20
    fixed, floating = _enu(sol.final_xyz, zimm_ref), _enu(sol.info["float_final_xyz"], zimm_ref)
    assert np.hypot(*fixed[:2]) < 0.01 and np.hypot(*fixed[:2]) < np.hypot(*floating[:2]) + 0.002
    assert np.trace(sol.final_cov) < 1e-3
    assert "final position fixed" in sol.summary()


def test_block_iif_options(products, zimm):
    P = products
    sats = ["G01", "G08", "G04", "E11"]
    iif = _block_iif(sats, P.antex, zimm.epochs[0])
    assert iif.dtype == bool and iif[1] and not iif[2] and not iif[3]
    assert not _block_iif(sats, None, zimm.epochs[0]).any()
    with pytest.raises(ValueError):
        ppp_uc(zimm, P.ephemeris, config=UCPPPConfig(systems="G", ifcb="guess"))


@pytest.mark.parametrize("engine", ["if", "uc"])
def test_first_fix_is_fast_and_right(products, zimm, zimm_ref, engine):
    """With the option the first hour is fixed early and without wrong integers."""
    P = products
    obs = zimm.select(end=zimm.epochs[0] + np.timedelta64(3599, "s"))
    if engine == "if":
        cfg = PPPConfig(systems="G", mode="kinematic", ambiguity_resolution=True, smoothing=False,
                        ar=ARConfig.fast())
        sol = ppp(obs, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude)
    else:
        cfg = UCPPPConfig.fast(systems="G", mode="kinematic", frequencies=2)
        sol = ppp_uc(obs, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude)
    fixed = sol.extra["fixed"]
    first = int(np.argmax(fixed))
    assert fixed.any() and first <= 60
    e = _enu(sol.xyz, zimm_ref)
    assert np.all(np.hypot(e[fixed, 0], e[fixed, 1]) < 0.05)
    assert {"held", "misfit", "ratio"} <= set(sol.extra)
