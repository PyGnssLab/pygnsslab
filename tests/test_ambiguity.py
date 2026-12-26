"""Integer ambiguity resolution: LAMBDA, wide-lane statistics, PPP-AR."""

import itertools

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.download import Downloader
from pygnsslab.io.orbex import Orbex, quaternion_to_matrix
from pygnsslab.models.satellite import nominal_attitude
from pygnsslab.orbits.precise import PreciseEphemeris
from pygnsslab.orbits.sunmoon import sun_moon_ecef
from pygnsslab.positioning import lambda_ar
from pygnsslab.positioning.ambiguity import ARConfig, Resolver, WidelaneArcs, _receiver_wl_bias, _sequential_rounding
from pygnsslab.positioning.ppp import PPPConfig, _append_copy

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
#: CODE final products: clocks and phase biases that keep the ambiguities integer
CODE = dict(
    sp3="COD0OPSFIN_20241000000_ORB_sample.SP3.gz",
    clk="COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
    antex="igs20_sample.atx.gz",
    bias="COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
    erp="COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    attitude="COD0OPSFIN_20241000000_ATT_sample.OBX.gz",
    satellite_antex="igs20_2309_satellites_sample.atx.gz",
)


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


def _rms(x):
    return np.sqrt(np.nanmean(np.asarray(x) ** 2, axis=0))


def _gnss_like(rng, n, geometry=0.5, noise=0.02):
    """Covariance of ambiguities that share a few poorly known parameters."""
    g = rng.normal(size=(n, 4))
    return g @ g.T * geometry ** 2 + np.eye(n) * noise ** 2


# ---------------------------------------------------------------------------
# integer least squares
# ---------------------------------------------------------------------------

def test_ltdl_factorisation():
    rng = np.random.default_rng(3)
    for n in (1, 2, 6, 15):
        m = rng.normal(size=(n, n))
        q = m @ m.T + 0.1 * np.eye(n)
        low, d = lambda_ar._ltdl(q)
        assert np.allclose(low.T @ np.diag(d) @ low, q)
        assert np.allclose(np.triu(low, 1), 0.0) and np.allclose(np.diag(low), 1.0)
    with pytest.raises(lambda_ar.LambdaError):
        lambda_ar._ltdl(np.array([[1.0, 2.0], [2.0, 1.0]]))


def test_decorrelation_is_unimodular():
    rng = np.random.default_rng(5)
    q = _gnss_like(rng, 12)
    z, low, d = lambda_ar.decorrelate(q)
    assert np.allclose(z, np.rint(z)) and abs(abs(np.linalg.det(z)) - 1.0) < 1e-6
    assert np.allclose(z.T @ q @ z, low.T @ np.diag(d) @ low, atol=1e-9)
    # the transformed ambiguities are far less correlated and of similar precision
    assert d.max() / d.min() < (np.linalg.eigvalsh(q).max() / np.linalg.eigvalsh(q).min()) / 100.0
    # a transformation found earlier shortens the reduction but gives the same quality
    z2, _, d2 = lambda_ar.decorrelate(q * 1.01, z0=z)
    assert np.allclose(np.sort(d2), np.sort(d) * 1.01, rtol=1e-6)
    assert abs(abs(np.linalg.det(z2)) - 1.0) < 1e-6


def test_lambda_equals_exhaustive_search():
    rng = np.random.default_rng(1)
    for _ in range(60):
        n = int(rng.integers(2, 5))
        m = rng.normal(size=(n, n))
        q = m @ m.T * 0.3 + 0.01 * np.eye(n)
        a = rng.normal(size=n) * 3.0
        cand, res = lambda_ar.lambda_search(a, q, 2)
        qi = np.linalg.inv(q)
        scores = []
        for zc in itertools.product(*[range(int(np.floor(v)) - 4, int(np.floor(v)) + 6) for v in a]):
            dz = a - np.array(zc)
            scores.append((dz @ qi @ dz, zc))
        scores.sort()
        assert tuple(cand[0].astype(int)) == scores[0][1]
        assert res[0] == pytest.approx(scores[0][0], abs=1e-9)
        assert res[1] == pytest.approx(scores[1][0], abs=1e-9)


def test_lambda_recovers_correlated_ambiguities():
    rng = np.random.default_rng(2)
    rounding_ok = 0
    for _ in range(40):
        n = 12
        q = _gnss_like(rng, n)
        truth = rng.integers(-50, 50, n).astype(float)
        a = truth + rng.multivariate_normal(np.zeros(n), q)
        cand, res = lambda_ar.lambda_search(a, q)
        assert np.array_equal(cand[0], truth)
        ok, ratio = lambda_ar.ratio_test(res, 3.0)
        assert ok and ratio > 3.0
        rounding_ok += np.array_equal(np.round(a), truth)
    assert rounding_ok < 20                       # plain rounding fails for such data
    assert lambda_ar.bootstrap_success_rate(_gnss_like(rng, 12)) > 0.999


def test_lambda_edge_cases():
    cand, res = lambda_ar.lambda_search(np.array([2.2]), np.array([[0.01]]))
    assert cand[0, 0] == 2.0 and cand[1, 0] == 3.0 and res[0] < res[1]
    cand, res = lambda_ar.lambda_search(np.zeros(0), np.zeros((0, 0)))
    assert cand.shape == (2, 0)
    with pytest.raises(ValueError):
        lambda_ar.lambda_search(np.zeros(2), np.eye(3))
    assert lambda_ar.ratio_test(np.array([1.0, np.inf]))[0] is False
    # success rate of independent ambiguities: product of the single ones
    from math import erf, sqrt
    s = 0.2
    assert lambda_ar.bootstrap_success_rate(np.eye(3) * s ** 2) == pytest.approx(erf(1 / (2 * sqrt(2) * s)) ** 3)


def test_partial_lambda():
    rng = np.random.default_rng(7)
    n = 10
    accepted = 0
    for _ in range(30):
        q = _gnss_like(rng, n, noise=0.015)
        # two ambiguities of an arc that has just started: nearly undetermined
        q[0, 0] += 4.0
        q[1, 1] += 9.0
        truth = rng.integers(-30, 30, n).astype(float)
        a = truth + rng.multivariate_normal(np.zeros(n), q)
        info = {}
        res = lambda_ar.partial_lambda(a, q, 0.99, 3.0, 3, info=info)
        assert info["z"].shape == (n, n)
        if res is None:                                 # ratio test not passed: allowed, but rare
            continue
        accepted += 1
        zt, zfix, ratio, success = res
        assert 3 <= zt.shape[0] < n and zt.shape[1] == n
        assert np.allclose(zt @ truth, zfix)           # the resolved combinations are right
        assert ratio >= 3.0 and success >= 0.99
    assert accepted >= 25
    # nothing can be fixed if all ambiguities are poorly known
    assert lambda_ar.partial_lambda(a, np.eye(n) * 4.0, 0.99, 3.0, 3) is None
    assert lambda_ar.partial_lambda(a[:2], q[:2, :2], 0.99, 3.0, 3) is None


# ---------------------------------------------------------------------------
# wide lane
# ---------------------------------------------------------------------------

def test_widelane_arcs():
    cfg = ARConfig()
    arcs = WidelaneArcs(3, cfg)
    rng = np.random.default_rng(0)
    t = 0
    for k in range(60):
        t = int(k * 30e9)
        v = np.array([1234567.3 + rng.normal(0, 0.2), -5.8 + rng.normal(0, 0.2), np.nan])
        if k == 30:
            v[0] += 50.0                                # gross code outlier: ignored
        arcs.add(np.array([0, 1, 2]), v, t)
    mean, sigma, span = arcs.current(np.array([0, 1, 2]))
    assert mean[0] == pytest.approx(1234567.3, abs=0.1) and mean[1] == pytest.approx(-5.8, abs=0.1)
    n_eff = 59 * 30.0 / cfg.mw_correlation_time + 1.0         # the code errors are correlated in time
    assert sigma[0] == pytest.approx(0.2 / np.sqrt(n_eff), rel=0.4) and span[0] == pytest.approx(59 * 30.0)
    assert np.isnan(mean[2]) and np.isinf(sigma[2])
    assert arcs.count[0] == 59 and arcs.count[1] == 60
    # a new ambiguity starts a new arc; the old statistics stay available
    arcs.restart(0)
    arcs.add(np.array([0]), np.array([7.0]), t + int(30e9))
    arcs.close()
    m_old, s_old, _ = arcs.lookup(np.array([0]), np.array([0]))
    m_new, s_new, d_new = arcs.lookup(np.array([0]), np.array([1]))
    assert m_old[0] == pytest.approx(1234567.3, abs=0.1) and m_new[0] == 7.0 and d_new[0] == 0.0
    assert s_new[0] == pytest.approx(cfg.mw_noise_floor)        # one value: the noise floor
    assert np.isnan(arcs.lookup(np.array([2]), np.array([5]))[0][0])
    # densely sampled data are correlated: the sigma is limited by the time span
    dense = WidelaneArcs(1, cfg)
    for k in range(600):
        dense.add(np.array([0]), np.array([0.3]), int(k * 1e9))
    assert dense.current(np.array([0]))[1][0] == pytest.approx(cfg.mw_noise_floor / np.sqrt(599 / cfg.mw_correlation_time + 1))


def test_receiver_wl_bias():
    rng = np.random.default_rng(4)
    for bias in (0.02, 0.37, 0.5, 0.96):
        ints = rng.integers(-40, 40, 9).astype(float)
        v = ints + bias + rng.normal(0, 0.04, 9)
        v[3] += 0.45                                    # one arc with a wrong mean
        est = _receiver_wl_bias(v, np.full(9, 0.03), 0.25)
        diff = (est - bias + 0.5) % 1.0 - 0.5
        assert abs(diff) < 0.05
        ok = np.abs(v - est - np.round(v - est)) <= 0.25
        assert ok.sum() == 8 and not ok[3]


def test_sequential_rounding():
    rng = np.random.default_rng(21)
    cfg = ARConfig()
    n = 8
    truth = rng.integers(-20, 20, n).astype(float)
    # ambiguities with a common error (a poorly known parameter) and small individual ones
    common = np.ones((n, 1))
    q = common @ common.T * 0.02 ** 2 + np.eye(n) * 0.01 ** 2
    a = truth + rng.multivariate_normal(np.zeros(n), q)
    a[5] += 0.4                                         # a biased one
    q[6, 6] += 1.0                                      # one of a short arc
    idx, val, a2, q2, free = _sequential_rounding(a, q, cfg)
    assert set(idx) == {0, 1, 2, 3, 4, 7} and free.sum() == 2 and free[5] and free[6]
    assert np.array_equal(np.array(val), truth[idx])
    assert np.array_equal(a2[idx], truth[idx]) and np.allclose(q2[idx], 0.0)
    # the others are conditioned on the fixed ones: more precise, still not integer
    assert q2[5, 5] < q[5, 5] and abs(a2[5] - truth[5] - 0.4) < 0.05
    # imprecise ambiguities are left to the integer least-squares search
    idx, val, _, _, free = _sequential_rounding(a, q * 100.0, cfg)
    assert idx == [] and free.all()
    # the formal precision is not trusted blindly: scaled sigmas decide
    loose = ARConfig(round_sigma_scale=30.0)
    assert _sequential_rounding(a, q, loose)[0] == []


def test_append_copy_of_a_state():
    rng = np.random.default_rng(22)
    m = rng.normal(size=(4, 4))
    p = m @ m.T
    x = rng.normal(size=4)
    x2, p2 = _append_copy(x, p, 2)
    assert x2.shape == (5,) and p2.shape == (5, 5)
    assert np.array_equal(x2[:4], x) and x2[4] == x[2]
    assert np.array_equal(p2[:4, :4], p) and np.array_equal(p2[4, :4], p[2]) and p2[4, 4] == p[2, 2]
    assert np.allclose(p2, p2.T)


def _synthetic_state(rng, n_amb=12, wl_error=None):
    """Float state whose ambiguities are integers plus errors drawn from its
    covariance; position, clock and wet delay are tied to the ambiguities."""
    lam_nl, beta = 0.1070, 0.3780
    n_state = 5 + n_amb
    g = rng.normal(size=(n_state, 5))
    g[:5] *= 0.3
    p = g @ g.T * 0.05 ** 2 + np.eye(n_state) * 0.0005 ** 2
    n1 = rng.integers(-100, 100, n_amb).astype(float)
    nwl = rng.integers(-30, 30, n_amb).astype(float)
    truth = np.zeros(n_state)
    truth[:3] = (4.0e6, 5.0e5, 4.5e6)
    truth[5:] = lam_nl * n1 + beta * nwl + 12.345        # common receiver part
    x = truth + rng.multivariate_normal(np.zeros(n_state), p)
    wl = nwl + 0.31 + rng.normal(0, 0.03, n_amb)
    if wl_error is not None:
        wl[wl_error] += 0.4
    args = dict(
        ia=np.arange(5, n_state), ids=np.arange(n_amb), arcs=np.ones(n_amb, dtype=int),
        group=np.zeros(n_amb, dtype=int), wl_mean=wl, wl_sigma=np.full(n_amb, 0.03),
        duration=np.full(n_amb, 3600.0), lam_nl=np.full(n_amb, lam_nl), beta=np.full(n_amb, beta),
    )
    return truth, x, p, args


def test_resolver_conditions_the_float_solution():
    rng = np.random.default_rng(11)
    gains = []
    for _ in range(20):
        truth, x, p, args = _synthetic_state(rng)
        res = Resolver(ARConfig()).fix(x, p, **args)
        if res is None:                                 # ratio test not passed: allowed, but rare
            continue
        assert res.n_fixed >= 4 and res.ratio >= 3.0 and res.success_rate >= 0.99
        err_float = np.linalg.norm(x[:3] - truth[:3])
        err_fixed = np.linalg.norm(res.x[:3] - truth[:3])
        gains.append(err_float / max(err_fixed, 1e-6))
        assert err_fixed < 0.005
        assert np.trace(res.cov_position) < 0.2 * np.trace(p[:3, :3])
        # single differences of the fixed ambiguities are integer combinations
        sd = (res.x[6:] - res.x[5]) - (truth[6:] - truth[5])
        if res.n_fixed == res.n_candidates:
            assert np.allclose(sd, 0.0, atol=2e-3)
    assert len(gains) >= 17 and np.median(gains) > 5.0


def test_resolver_rejects_unusable_input():
    rng = np.random.default_rng(12)
    truth, x, p, args = _synthetic_state(rng)
    # arcs that are too short or whose wide lane is uncertain are not used
    short = dict(args, duration=np.full(12, 30.0))
    assert Resolver(ARConfig()).fix(x, p, **short) is None
    noisy = dict(args, wl_sigma=np.full(12, 0.5))
    assert Resolver(ARConfig()).fix(x, p, **noisy) is None
    # too few satellites
    few = {k: (v[:3] if isinstance(v, np.ndarray) else v) for k, v in args.items()}
    assert Resolver(ARConfig()).fix(x, p, **few) is None
    # a float solution without information cannot be fixed
    assert Resolver(ARConfig()).fix(x, p * 1e4, **args) is None
    # an arc with a wrong wide lane is left out, the others are still fixed
    truth, x, p, args = _synthetic_state(rng, wl_error=2)
    res = Resolver(ARConfig()).fix(x, p, **args)
    assert res is not None and res.n_candidates == 10
    assert np.linalg.norm(res.x[:3] - truth[:3]) < 0.01
    # the same input again is answered from the stored result
    r = Resolver(ARConfig())
    a = r.fix(x, p, **args)
    b = r.fix(x, p, **args)
    assert r.n_calls == 2 and r.n_searches == 1 and np.allclose(a.x, b.x)


# ---------------------------------------------------------------------------
# attitude and antenna files
# ---------------------------------------------------------------------------

def test_orbex_attitude(data):
    att = io.read_orbex(data / CODE["attitude"])
    assert io.detect_format(data / CODE["attitude"]) == "orbex"
    assert isinstance(io.read(data / CODE["attitude"]), Orbex)
    assert att.sats.size == 32 and att.epochs.size == 38 and att.has("G05") and not att.has("E01")
    assert att.header["FRAME_TYPE"] == "ECEF" and "Orbex 32 satellites" in repr(att)
    sp3 = io.read_sp3(data / CODE["sp3"])
    eph = PreciseEphemeris(sp3, None)
    t = np.datetime64("2024-04-09T01:02:30", "ns")       # between two epochs of the file
    sats = ["G05", "G12", "G25", "G99"]
    pos, _ = eph.state(sats, t, np.zeros(len(sats)))
    ex, ey, ez = att.axes(sats, t)
    assert np.isnan(ex[3]).all()
    for a in (ex, ey, ez):
        assert np.allclose(np.linalg.norm(a[:3], axis=1), 1.0)
    assert np.allclose(np.cross(ex[:3], ey[:3]), ez[:3], atol=1e-9)
    # satellites outside the eclipse season follow the nominal yaw steering
    sun, _ = sun_moon_ecef(t, 0.0)
    nx, ny, nz = nominal_attitude(pos[:3], sun)
    assert np.all(np.sum(ez[:3] * nz, axis=1) > 0.99999)
    assert np.all(np.sum(ex[:3] * nx, axis=1) > np.cos(np.radians(1.0)))
    # outside the time span there is no attitude
    assert np.isnan(att.axes(["G05"], np.datetime64("2024-04-09T06:00:00"))[0]).all()
    # conventions of the quaternion
    assert np.allclose(quaternion_to_matrix(np.array([1.0, 0, 0, 0]))[0], np.eye(3))
    q = np.array([np.cos(0.3), 0.0, 0.0, np.sin(0.3)])
    assert np.allclose(quaternion_to_matrix(q)[0], quaternion_to_matrix(-q)[0])


def test_orbex_interpolation_and_errors(tmp_path):
    f = tmp_path / "a.obx"
    f.write_text(
        "%=ORBEX  0.09\n+FILE/DESCRIPTION\n TIME_SYSTEM         GPS\n FRAME_TYPE          ECEF\n-FILE/DESCRIPTION\n"
        "+EPHEMERIS/DATA\n## 2024 04 09 00 00 00.000000000000  2\n"
        " ATT G01              4  1.0 0.0 0.0 0.0\n ATT G02              4  1.0 0.0 0.0 0.0\n"
        "## 2024 04 09 00 05 00.000000000000  1\n"
        " ATT G01              4  -0.9238795325112867 0.0 0.0 -0.3826834323650898\n-EPHEMERIS/DATA\n%END_ORBEX\n"
    )
    att = io.read_orbex(f)
    q = att.quaternions(["G01", "G02"], np.datetime64("2024-04-09T00:02:30"))
    # half way of a 45 degree rotation about z (the sign of the second quaternion is flipped)
    assert q[0] == pytest.approx([np.cos(np.radians(11.25)), 0, 0, np.sin(np.radians(11.25))], abs=1e-3)
    assert np.isnan(q[1]).all()                          # second value missing, too far from the first
    assert att.quaternions(["G02"], np.datetime64("2024-04-09T00:00:20"))[0] == pytest.approx([1, 0, 0, 0])
    bad = tmp_path / "b.obx"
    bad.write_text("not orbex\n")
    with pytest.raises(io.FormatError):
        io.read_orbex(bad)
    inertial = tmp_path / "c.obx"
    inertial.write_text(f.read_text().replace("ECEF", "ECI "))
    with pytest.raises(io.FormatError):
        io.read_orbex(inertial)


def test_combined_antex(data):
    new = io.read_antex(data / "igs20_sample.atx.gz")
    old = io.read_antex(data / CODE["satellite_antex"])
    both = io.CombinedAntex(new, old)
    t = np.datetime64("2024-04-09")
    # the offset of the GPS III satellite G28 was revised after April 2024
    assert new.satellite("G28", t).pco("G01")[2] == pytest.approx(1.20175)
    assert both.satellite("G28", t).pco("G01")[2] == pytest.approx(1.18575)
    assert both.satellite("G05", t).pco("G01")[2] == new.satellite("G05", t).pco("G01")[2]
    assert both.receiver("TRM29659.00     NONE").type == new.receiver("TRM29659.00     NONE").type
    assert old.receiver("TRM29659.00     NONE") is None
    assert len(both.satellites) == 32 and "TRM29659.00     NONE" in both.receiver_types


def test_archived_antex_offline(tmp_path):
    d = tmp_path / "antex"
    d.mkdir()
    for name in ("igs20.atx.gz", "igs20_2247.atx", "igs20_2309.atx", "igs20_2317.atx", "igs14_2196.atx"):
        (d / name).write_text("x")
    dl = Downloader(tmp_path, offline=True)
    assert dl.antex("2024-04-09", archived=True).name == "igs20_2309.atx"
    assert dl.antex("2024-06-09", archived=True).name == "igs20_2317.atx"
    assert dl.antex("2024-04-09").name == "igs20.atx.gz"
    # before the first archived version of the frame: the current file
    assert dl.antex("2022-12-10", archived=True).name == "igs20.atx.gz"


def test_sp3_repeated_epochs(data):
    """The orbit sample contains the day boundary twice (as the files of two
    consecutive days do)."""
    lines = io.read_lines(data / CODE["sp3"])
    stamps = [line for line in lines if line.startswith("* ")]
    assert len(stamps) == len(set(stamps)) + 1
    sp3 = io.read_sp3(data / CODE["sp3"])
    assert sp3.epochs.size == len(set(stamps))
    assert np.all(np.diff(sp3.epochs.astype("int64")) > 0)
    eph = PreciseEphemeris(sp3, None)
    pos, _ = eph.state(["G05"], np.datetime64("2024-04-09T00:00:10", "ns"), np.zeros(1))
    assert np.isfinite(pos).all()


# ---------------------------------------------------------------------------
# PPP with ambiguity resolution
# ---------------------------------------------------------------------------

def _run(data, **kw):
    files = {k: data / v for k, v in CODE.items()}
    return pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True, **kw), **files)


def test_ppp_ar_static(data, zimm_ref):
    sol = _run(data)
    ar = sol.info["ambiguity_resolution"]
    fixed = sol.extra["fixed"].astype(bool)
    assert sol.info["attitude"] == "product quaternions"
    assert ar["groups"] == ["G:C1C/C2W/L1C/L2W"] and ar["fixed_epochs"] == fixed.sum()
    assert 0.7 < ar["fix_rate"] < 1.0 and not fixed[:20].any()      # no fix in the first minutes
    # (the PPP engines accept integers with a threshold that depends on their number, at least 1.5)
    assert np.all(sol.extra["n_fixed"][fixed] >= 4) and np.all(sol.extra["ratio"][fixed] >= 1.5)
    e_fix = _enu(sol.xyz, zimm_ref)
    e_flt = _enu(sol.info["float_xyz"], zimm_ref)
    assert np.array_equal(e_fix[~fixed], e_flt[~fixed], equal_nan=True)
    # the east component gains most: centimetres float, millimetres fixed
    assert _rms(e_flt[fixed])[0] > 0.008
    assert _rms(e_fix[fixed])[0] < 0.004 and _rms(e_fix[fixed])[1] < 0.004
    assert np.abs(e_fix[fixed][:, :2]).max() < 0.02
    assert np.all(sol.sigma[fixed] <= sol.info["float_sigma"][fixed] + 1e-12)
    # final coordinates
    assert sol.info["final_fixed"]
    d = _enu(sol.final_xyz, zimm_ref)
    assert abs(d[0]) < 0.006 and abs(d[1]) < 0.004 and abs(d[2]) < 0.02
    assert np.linalg.norm(sol.final_xyz - sol.info["float_final_xyz"]) < 0.02
    # the final position comes from all arcs of the session, finished ones included
    final = sol.info["final_ambiguities"]
    assert final["candidates"] > sol.n_sat[sol.valid][-1] and final["fixed"] >= 0.7 * final["candidates"]
    assert "ambiguity resolution:" in sol.summary() and "final position fixed" in sol.summary()


def test_ppp_ar_kinematic(data, zimm_ref):
    for smoothing in (True, False):
        sol = _run(data, mode="kinematic", smoothing=smoothing)
        fixed = sol.extra["fixed"].astype(bool)
        e_fix = _enu(sol.xyz, zimm_ref)
        e_flt = _enu(sol.info["float_xyz"], zimm_ref)
        if smoothing:
            assert fixed.all()
            assert np.all(_rms(e_fix)[:2] < 0.007) and _rms(e_fix)[2] < 0.02
            assert np.all(_rms(e_fix)[:2] < _rms(e_flt)[:2])
        else:
            # forward filter: fixed after a convergence period, then centimetre accuracy at once
            assert 0.6 < fixed.mean() < 0.95 and not fixed[:20].any()
            assert np.all(_rms(e_fix[fixed])[:2] < 0.008)
            assert np.all(_rms(e_flt[fixed])[:2] > 2.0 * _rms(e_fix[fixed])[:2])
            assert np.abs(e_fix[fixed][:, :2]).max() < 0.03


def test_ppp_ar_options(data, zimm_ref):
    # impossible requirements: everything stays float
    sol = _run(data, ar=ARConfig(min_arc_time=1e6))
    assert sol.info["ambiguity_resolution"]["fixed_epochs"] == 0 and not sol.info["final_fixed"]
    assert np.array_equal(sol.xyz, sol.info["float_xyz"], equal_nan=True)
    # the float solution is the one obtained without ambiguity resolution
    files = {k: data / v for k, v in CODE.items()}
    plain = pipeline.ppp_files(data / OBS, config=PPPConfig(), **files)
    assert np.allclose(plain.xyz, sol.xyz, equal_nan=True) and "ambiguity_resolution" not in plain.info
    assert "fixed" not in plain.extra
    # without the attitude file and the old antenna model the result barely changes here
    files.pop("attitude")
    files.pop("satellite_antex")
    sol2 = pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True), **files)
    assert sol2.info["attitude"] == "nominal yaw steering" and sol2.info["final_fixed"]
    assert np.linalg.norm(sol2.final_xyz - _run(data).final_xyz) < 0.003


def test_ppp_ar_needs_phase_biases(data):
    """IGS combined clocks and differential code biases: nothing to fix."""
    sol = pipeline.ppp_files(
        data / OBS, data / "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz", data / "IGS0OPSFIN_20241000000_CLK_sample.CLK.gz",
        data / "igs20_sample.atx.gz", data / "CAS0OPSRAP_20241000000_01D_01D_DCB_sat.BIA.gz",
        data / "IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz", config=PPPConfig(ambiguity_resolution=True),
    )
    ar = sol.info["ambiguity_resolution"]
    assert ar["fixed_epochs"] == 0 and "phase biases" in ar["note"]
    assert sol.valid.all() and "float_xyz" not in sol.info
    assert "no satellite phase biases" in sol.summary()


def test_cli_ppp_ar(data, capsys, tmp_path, zimm_ref):
    csv = tmp_path / "ar.csv"
    rc = cli.main([
        "ppp", str(data / OBS), "--sp3", str(data / CODE["sp3"]), "--clk", str(data / CODE["clk"]),
        "--antex", str(data / CODE["antex"]), "--bias", str(data / CODE["bias"]), "--erp", str(data / CODE["erp"]),
        "--attitude", str(data / CODE["attitude"]), "--sat-antex", str(data / CODE["satellite_antex"]),
        "--ar", "--troposphere", "niell", "--out", str(csv), "--ref", *[f"{v:.4f}" for v in zimm_ref],
    ])
    out = capsys.readouterr().out
    assert rc == 0 and "satellite attitude: product quaternions" in out
    assert "ambiguity resolution:" in out and "final position fixed" in out
    rows = csv.read_text().splitlines()
    head = rows[0].split(",")
    assert {"fixed", "n_fixed", "ratio", "ztd"} <= set(head)
    last = dict(zip(head, rows[-1].split(",")))
    assert last["fixed"] == "1" and int(last["n_fixed"]) >= 4


def test_plot_fixed_and_float(data, zimm_ref, tmp_path):
    pytest.importorskip("matplotlib")
    from pygnsslab import plot

    sol = _run(data, mode="kinematic", smoothing=False)
    fig = plot.position_series(sol, zimm_ref, tmp_path / "ar.png")
    assert (tmp_path / "ar.png").stat().st_size > 5000
    for ax in fig.axes[:3]:
        assert [line.get_label() for line in ax.lines[-2:]] == ["float", "ambiguities fixed"]
        assert len(ax.lines[-1].get_ydata()) == sol.epochs.size
    assert fig.axes[0].get_legend() is not None and fig.axes[1].get_legend() is None
    plot.report(sol, zimm_ref, tmp_path / "report.png")
    assert (tmp_path / "report.png").stat().st_size > 5000
