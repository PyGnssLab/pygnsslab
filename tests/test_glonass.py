"""GLONASS ambiguity resolution: FDMA wavelengths and inter-frequency biases."""

import numpy as np
import pytest

from pygnsslab.constants import C
from pygnsslab.gnss import frequency
from pygnsslab.positioning import glonass as glo
from pygnsslab.positioning.ambiguity import ARConfig, Resolver

CHANNELS = np.array([-7, -4, -2, 0, 1, 3, 5, 6])


def test_channel_numbers_round_trip():
    for band in ("1", "2"):
        f = np.array([frequency("R", band, int(k)) for k in CHANNELS])
        assert np.array_equal(glo.channel_numbers(f, band), CHANNELS)
    with pytest.raises(ValueError):
        glo.channel_numbers(np.array([1202.025e6]), "3")
    assert glo.is_fdma("R", "1") and glo.is_fdma("R", "2")
    assert not glo.is_fdma("R", "3") and not glo.is_fdma("G", "1")


def test_channel_step_is_the_same_on_both_bands():
    f1 = np.array([frequency("R", "1", k) for k in (0, 1)])
    f2 = np.array([frequency("R", "2", k) for k in (0, 1)])
    assert (f1[1] - f1[0]) / f1[0] == pytest.approx(glo.CHANNEL_STEP)
    assert (f2[1] - f2[0]) / f2[0] == pytest.approx(glo.CHANNEL_STEP)


def test_channel_table_merges_sources():
    class Header:
        glonass_slots = {"R01": 1, "R02": -4}

    class Nav:
        def glonass_channels(self):
            return {"R01": 5, "R03": 5, "R04": 6}

    class Eph:
        nav = Nav()

    t = glo.channel_table(Header(), Eph(), {"R05": 1})
    # earlier sources win, later ones fill in
    assert t == {"R01": 1, "R02": -4, "R03": 5, "R04": 6, "R05": 1}
    assert glo.channel_table(None) == {}


def test_header_rate():
    leica = {"C1C": -71.94, "C1P": -71.94, "C2C": -71.94, "C2P": -71.94}
    sept = {"C1C": 0.0, "C1P": 0.0, "C2C": 0.0, "C2P": 0.0}
    # validated sign: Septentrio rover, Leica base -> about -2.5 cm per channel
    r = glo.header_ifb_rate(sept, leica, "L1C", "L1P")
    assert r == pytest.approx(-71.94 * glo.CHANNEL_STEP)
    assert r == pytest.approx(-0.02526, abs=1e-4)
    assert glo.header_ifb_rate(leica, sept, "L2P", "L2P") == pytest.approx(-r)
    assert glo.header_ifb_rate(sept, sept, "L1C", "L1C") == 0.0
    # missing record: unknown, not zero
    assert glo.header_ifb_rate({}, sept, "L1C", "L1C") is None
    assert glo.header_ifb_rate(sept, leica, "", "L1C") is None


def _sd_ambiguities(rng, band="1", rate=0.021, d=3.7, noise=0.0):
    """Single-difference ambiguities [m]: lam_i N_i + d + rate k_i."""
    lam = np.array([C / frequency("R", band, int(k)) for k in CHANNELS])
    n = rng.integers(-10 ** 6, 10 ** 6, CHANNELS.size).astype(float)
    x = lam * n + d + rate * CHANNELS + noise * rng.standard_normal(CHANNELS.size)
    return x, lam, n


@pytest.mark.parametrize("band, rate", [("1", 0.021), ("1", -0.0253), ("2", 0.0), ("2", -0.07)])
def test_calibrator_recovers_rate(band, rate):
    rng = np.random.default_rng(1)
    lam0 = C / frequency("R", band, 0)
    cal = glo.IFBCalibrator(lam0)
    for e in range(40):
        x, lam, n = _sd_ambiguities(rng, band, rate, d=rng.uniform(-5, 5), noise=0.002)
        # datum integers: rounded float values with an error of a few cycles
        n0 = np.round(x / lam) + rng.integers(-3, 4, x.size)
        r = 0
        o = np.arange(x.size) != r
        a0 = ((x[o] - lam[o] * n0[o]) - (x[r] - lam[r] * n0[r])) / lam[o]
        assert cal.add(a0, CHANNELS[o] - CHANNELS[r], lam[o], e * 30 * 10 ** 9)
    est = cal.estimate()
    assert est.accepted
    # the datum error of a few cycles changes the rate by ~0.066 mm per cycle
    assert est.rate == pytest.approx(rate, abs=1e-3)
    assert est.rms < 0.05
    assert cal.accepted_rate == est.rate


def test_calibrator_needs_spread_and_time():
    cal = glo.IFBCalibrator(0.187)
    # all satellites on the same channel: no information on the rate
    assert not cal.add(np.array([0.1, 0.2, 0.3]), np.zeros(3), np.full(3, 0.187), 0)
    assert cal.estimate() is None
    rng = np.random.default_rng(2)
    for e in range(5):
        x, lam, n = _sd_ambiguities(rng)
        n0 = np.round(x / lam)
        a0 = ((x[1:] - lam[1:] * n0[1:]) - (x[0] - lam[0] * n0[0])) / lam[1:]
        cal.add(a0, CHANNELS[1:] - CHANNELS[0], lam[1:], e * 10 ** 9)
    est = cal.estimate()
    assert not est.accepted            # too few epochs, too short
    assert cal.accepted_rate is None


def test_resolver_fixes_fdma_ambiguities():
    """Float single differences of 8 GLONASS satellites with a known rate:
    the integers relative to the datum are found and the conditioned
    differences are exact."""
    rng = np.random.default_rng(3)
    rate = -0.0253
    x_true, lam, n = _sd_ambiguities(rng, "1", rate, d=2.4)
    nx = CHANNELS.size
    # state: 3 position-like states (untouched) + the ambiguities
    cov = np.diag(np.full(nx, 0.004 ** 2)) + 0.5 ** 2          # common part large, differences precise
    x = np.concatenate([np.zeros(3), x_true + rng.multivariate_normal(np.zeros(nx), cov)])
    p = np.zeros((3 + nx, 3 + nx))
    p[:3, :3] = np.eye(3)
    p[3:, 3:] = cov
    ia = 3 + np.arange(nx)
    n0 = np.round(x[ia] / lam)
    ids = np.arange(nx)
    res = Resolver(ARConfig(min_fixed=4)).fix_direct(
        x, p, ia, ids, np.zeros(nx, int), np.zeros(nx, int), lam,
        fdma=(CHANNELS.astype(float), n0, np.full(nx, rate)),
    )
    assert res is not None and res.n_fixed == nx - 1
    # every difference is now lam_i N_i - lam_r N_r + rate (k_i - k_r) with
    # integers N relative to the datum; the datum error M cycles remains as
    # (lam_r - lam_i) M, about 0.07 mm per cycle and channel (a few mm here)
    xf = res.x[ia]
    r = int(np.argmin(np.diag(cov)))
    for i in range(nx):
        a = (xf[i] - xf[r] - rate * (CHANNELS[i] - CHANNELS[r]) + lam[r] * n0[r]) / lam[i]
        assert abs(a - np.round(a)) < 1e-6
    m_datum = n0[r] - np.round((x_true[r] - 2.4 - rate * CHANNELS[r]) / lam[r])
    expected = np.diff(x_true) - np.diff(-lam) * m_datum
    assert np.max(np.abs(np.diff(xf) - expected)) < 1e-6


def test_resolver_rejects_wrong_rate():
    """With a rate 4 cm per channel off, the integers do not fit and the
    ratio test rejects the set (or nothing is fixed)."""
    rng = np.random.default_rng(4)
    x_true, lam, n = _sd_ambiguities(rng, "1", 0.0)
    nx = CHANNELS.size
    cov = np.diag(np.full(nx, 0.003 ** 2)) + 0.5 ** 2
    x = np.concatenate([np.zeros(3), x_true])
    p = np.zeros((3 + nx, 3 + nx))
    p[:3, :3] = np.eye(3)
    p[3:, 3:] = cov
    ia = 3 + np.arange(nx)
    n0 = np.round(x[ia] / lam)
    good = Resolver(ARConfig(min_fixed=4)).fix_direct(
        x, p, ia, np.arange(nx), np.zeros(nx, int), np.zeros(nx, int), lam,
        fdma=(CHANNELS.astype(float), n0, np.zeros(nx)))
    assert good is not None and good.n_fixed == nx - 1
    bad = Resolver(ARConfig(min_fixed=4)).fix_direct(
        x, p, ia, np.arange(nx), np.zeros(nx, int), np.zeros(nx, int), lam,
        fdma=(CHANNELS.astype(float), n0, np.full(nx, 0.04)))
    assert bad is None or bad.n_fixed < nx - 1


# ---- real data: Wettzell, Septentrio PolaRx5TR (WTZS) and Leica GR50 (WTZ2)
# on one antenna (zero baseline), 2026-10-12 06:00-07:00, 30 s ----------------

from pygnsslab import io  # noqa: E402
from pygnsslab.orbits.broadcast import BroadcastEphemeris  # noqa: E402
from pygnsslab.positioning.relative import RelativeConfig, relative  # noqa: E402

#: rate expected from the header records (Leica -71.94 m, Septentrio 0)
HEADER_RATE = -71.94 * glo.CHANNEL_STEP


@pytest.fixture(scope="module")
def wettzell(data):
    nav = io.read_rinex_nav(data / "BRDC00IGS_R_20262850400_04H_GR.rnx.gz")
    return dict(
        rover=io.read_rinex_obs(data / "WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz"),
        base=io.read_rinex_obs(data / "WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz"),
        eph=BroadcastEphemeris(nav),
    )


def _wtz(w, **kw):
    b = w["base"]
    return relative(w["rover"], b, w["eph"], b.header.approx_position, config=RelativeConfig(**kw))


def test_sample_headers(wettzell):
    r, b = wettzell["rover"], wettzell["base"]
    # the rover header lists 11 of the GLONASS channels, the navigation data all
    assert len(r.header.glonass_slots) == 11
    assert len(glo.channel_table(r.header, b.header, wettzell["eph"])) >= 24
    assert r.header.glonass_code_phase_bias["C1C"] == 0.0
    assert b.header.glonass_code_phase_bias["C1C"] == -71.94


def test_glonass_fixed_after_a_few_epochs_with_header_rate(wettzell):
    s = _wtz(wettzell, systems="GR", mode="kinematic")
    v = s.valid
    assert s.extra["fixed"][v].mean() > 0.98
    # the header rate is used once three epochs confirm it (90 s here),
    # an estimate of its own needs 10 minutes
    assert s.extra["glonass_fixed"][v].mean() > 0.95
    assert np.where(s.extra["glonass_fixed"])[0][0] <= 4
    for name, g in s.info["glonass"].items():
        assert g["a_priori"] == pytest.approx(HEADER_RATE) and g["confirmed"]
        # the estimate from the data confirms the header within 2 mm per channel
        assert g["accepted"]
        assert g["rate"] == pytest.approx(HEADER_RATE, abs=2e-3)
    assert s.info["glonass_rejected_epochs"] == 0


def test_glonass_rate_estimated_from_the_data(wettzell):
    s = _wtz(wettzell, systems="GR", mode="kinematic", glonass_ifb="estimate")
    v = s.valid
    gl = s.info["glonass"]
    assert set(gl) == {"R:L1P-L1C", "R:L2P"}
    for g in gl.values():
        assert g["a_priori"] is None and g["accepted"]
        assert g["rate"] == pytest.approx(HEADER_RATE, abs=2e-3)
        assert g["rms"] < 0.05 and g["contrast"] > 10
    # GLONASS from the moment the rate is accepted (after ~10 minutes)
    assert 0.7 < s.extra["glonass_fixed"][v].mean() < 0.95
    assert s.extra["fixed"][v].mean() > 0.98


def test_wrong_header_rate_is_not_used(wettzell):
    """A header record that is off by 6 mm per channel (as those of the
    Trimble receivers, see docs/glonass.md) is not confirmed by the data:
    GLONASS waits for the estimate instead of fixing wrong integers."""
    b = wettzell["base"]
    saved = dict(b.header.glonass_code_phase_bias)
    try:
        b.header.glonass_code_phase_bias.update({c: v + 17.0 for c, v in saved.items()})
        s = _wtz(wettzell, systems="GR", mode="kinematic")
    finally:
        b.header.glonass_code_phase_bias.clear()
        b.header.glonass_code_phase_bias.update(saved)
    first = np.where(s.extra["glonass_fixed"])[0][0]
    assert first >= 19                               # only with the estimate
    for g in s.info["glonass"].values():
        assert g["a_priori"] == pytest.approx(HEADER_RATE + 17.0 * glo.CHANNEL_STEP)
        assert g["rate"] == pytest.approx(HEADER_RATE, abs=2e-3)


def test_calibrator_confirms_only_a_fitting_rate():
    rng = np.random.default_rng(5)
    lam0 = C / frequency("R", "1", 0)
    cal = glo.IFBCalibrator(lam0)
    assert not cal.confirms(0.0)
    for e in range(3):
        x, lam, n = _sd_ambiguities(rng, "1", -0.0253, noise=0.002)
        n0 = np.round(x / lam)
        a0 = ((x[1:] - lam[1:] * n0[1:]) - (x[0] - lam[0] * n0[0])) / lam[1:]
        cal.add(a0, CHANNELS[1:] - CHANNELS[0], lam[1:], e * 30 * 10 ** 9)
    assert cal.confirms(-0.0253)
    assert not cal.confirms(-0.0253 + 0.006)
    assert not cal.confirms(0.0)
    assert not cal.confirms(None)


def test_wrong_rate_is_rejected(wettzell):
    """Assuming no inter-frequency bias between a Septentrio and a Leica
    receiver: the GLONASS integers do not agree with GPS and are rejected."""
    g = _wtz(wettzell, systems="G", mode="static")
    s = _wtz(wettzell, systems="GR", mode="static", glonass_ifb="zero")
    assert s.extra["glonass_fixed"].sum() == 0
    assert s.info["glonass_rejected_epochs"] > 50
    assert np.linalg.norm(s.final_xyz - g.final_xyz) < 0.005


def test_glonass_ar_can_be_switched_off(wettzell):
    s = _wtz(wettzell, systems="GR", mode="kinematic", glonass_ar=False)
    assert "glonass" not in s.info
    assert not s.extra["glonass_fixed"].any()
    assert all(not n.startswith("R") for n in s.info["ambiguity_resolution"]["groups"])
    with pytest.raises(ValueError):
        _wtz(wettzell, systems="GR", glonass_ifb="table")


def test_given_rate_per_band(wettzell):
    s = _wtz(wettzell, systems="GR", mode="kinematic", glonass_ifb_rate=(-0.0242, -0.0251))
    gl = s.info["glonass"]
    assert gl["R:L1P-L1C"]["rate"] == -0.0242 and gl["R:L2P"]["rate"] == -0.0251
    assert all(g["source"] == "given" for g in gl.values())
    assert s.extra["glonass_fixed"][s.valid].mean() > 0.95


def test_cli_relative_glonass(data, capsys):
    from pygnsslab import cli

    rc = cli.main([
        "relative", str(data / "WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz"),
        str(data / "WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz"),
        "--nav", str(data / "BRDC00IGS_R_20262850400_04H_GR.rnx.gz"), "--systems", "GR",
        "--mode", "kinematic", "--antex", str(data / "igs20_sample.atx.gz"), "--glonass-ifb", "estimate",
    ])
    out = capsys.readouterr().out
    assert rc == 0
    assert "GLONASS R:L1P-L1C: inter-frequency bias rate -2" in out
    assert "(estimate)" in out
