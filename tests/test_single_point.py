"""Position from the code: the two outlier tests, the antennas of the satellites with precise orbits, and the
broadcast model of the ionosphere without its coefficients (studies/single_point)."""

import copy
import warnings
from dataclasses import replace

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.models.satellite import nadir_angle
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.spp import NO_COEFFICIENTS, SPPConfig, _standardised, _undecided, spp, start_positions

OBS, NAV = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", "brdc1000.24n.gz"
PRODUCTS = {
    "sp3": "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", "clk": "COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
    "antex": "igs20_2309_satellites_sample.atx.gz", "bias": "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
}


@pytest.fixture(scope="module")
def hours(data):
    nav = io.read_rinex_nav(data / NAV)
    return io.read_rinex_obs(data / OBS).select(interval=600, systems="G"), nav, BroadcastEphemeris(nav)


@pytest.fixture(scope="module")
def precise(data):
    return pipeline.load_products(**{k: data / v for k, v in PRODUCTS.items()})


def _with(obs, keep=None, error=None):
    """Only the satellites ``keep[epoch]``; ``error[epoch] = (satellite, metres)`` is added to its codes."""
    g = obs.systems["G"]
    names = g.sats[g.sat_idx]
    rows = np.ones(len(g), bool) if keep is None else np.array([s in keep[k] for k, s in zip(g.epoch_idx, names)])
    values = g.values.copy()
    for k, (sat, size) in (error or {}).items():
        values[np.ix_((g.epoch_idx == k) & (names == sat), [c[0] == "C" for c in g.codes])] += size
    out = copy.copy(obs)
    out.systems = {"G": replace(g, **{f: a[rows] for f, a in (("epoch_idx", g.epoch_idx), ("sat_idx", g.sat_idx), ("values", values), ("lli", g.lli), ("ssi", g.ssi))})}
    return out


def _highest(obs, eph, position, n):
    """The ``n`` highest satellites with both codes at every epoch."""
    g, out = obs.systems["G"], []
    for k in range(obs.n_epochs):
        rows = (g.epoch_idx == k) & np.isfinite(g.values[:, [g.column("C1C"), g.column("C2W")]]).all(axis=1)
        sats = [str(s) for s in g.sats[g.sat_idx[rows]]]
        d = eph.state(sats, obs.epochs[k], -0.07)[0] - position
        up = d @ position / np.linalg.norm(d, axis=1)
        out.append([sats[i] for i in np.argsort(-np.nan_to_num(up, nan=-1e9))[:n]])
    return out


# ---- outlier tests --------------------------------------------------------------------------------------------

def test_standardised_residuals_are_those_of_leaving_one_out():
    rng = np.random.default_rng(1)
    n = 8
    h = np.column_stack([rng.normal(size=(n, 3)), np.ones(n), np.zeros(n)])
    h[-1, 3:] = 0.0, 1.0                                                      # the only satellite of its constellation
    sgm = rng.uniform(0.5, 3.0, n)
    y = rng.normal(size=n) * sgm
    w = 1.0 / sgm ** 2

    def solve(rows):
        a = h[rows][:, [i for i in range(5) if np.any(h[rows, i])]]
        x = np.linalg.solve(a.T @ (a * w[rows, None]), a.T @ (w[rows] * y[rows]))
        v = y[rows] - a @ x
        return v, float(np.sum(w[rows] * v * v)), x

    v, total, _ = solve(np.arange(n))
    norm, error = _standardised(v, sgm, h, np.linalg.inv(h.T @ (h * w[:, None])))
    for i in range(n - 1):
        rest = np.delete(np.arange(n), i)
        _, without, x = solve(rest)
        assert norm[i] ** 2 == pytest.approx(total - without, rel=1e-9)
        assert error[i] == pytest.approx(y[i] - h[i, :4] @ x[:4], rel=1e-9)       # misfit to the solution of the others
    assert norm[-1] == error[-1] == 0.0                                        # cannot be tested, and no division by zero


def test_undecided_only_if_the_position_depends_on_it():
    rng = np.random.default_rng(4)
    u = rng.normal(size=(9, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    sgm = np.full(9, 1.0)

    def decide(h, bad):
        w, v = 1.0 / sgm[: len(h)] ** 2, np.zeros(len(h))
        v[bad] = 50.0
        q = np.linalg.inv(h.T @ (h * w[:, None]))
        v = v - h @ (q @ (h.T @ (w * v)))
        norm, error = _standardised(v, sgm[: len(h)], h, q)
        return int(np.argmax(norm)), np.sort(norm)[::-1], _undecided(int(np.argmax(norm)), norm, error, w, h, q)

    # five satellites with one clock: all explain the misfit, every one with another position
    _, norm, open_ = decide(np.column_stack([u[:5], np.ones(5)]), 2)
    assert np.ptp(norm) < 1e-9 * norm[0] and open_
    # nine with one clock: the bad one is clear
    worst, norm, open_ = decide(np.column_stack([u, np.ones(9)]), 2)
    assert worst == 2 and norm[0] ** 2 - norm[1] ** 2 > 1.0 and not open_
    # two of a constellation with its own clock: nobody knows which one is bad, but the position does not depend on it
    clocks = np.zeros((9, 2))
    clocks[:7, 0], clocks[7:, 1] = 1.0, 1.0
    worst, norm, open_ = decide(np.column_stack([u, clocks]), 8)
    assert worst in (7, 8) and norm[0] - norm[1] < 1e-9 * norm[0] and not open_


def test_redundancy_finds_the_bad_satellite(hours, zimm_ref):
    obs, nav, eph = hours
    six = _highest(obs, eph, zimm_ref, 6)
    right, wrong, marked = ({k: 0 for k in ("residual", "redundancy")} for _ in range(3))
    for i in range(6):
        bad = _with(obs, six, {k: (s[i], 60.0) for k, s in enumerate(six)})
        without = spp(_with(obs, [[x for x in s if x != s[i]] for s in six]), eph, nav, SPPConfig(systems="G"))
        for test in right:
            sol = spp(bad, eph, nav, SPPConfig(systems="G", outlier_test=test))
            same = np.linalg.norm(sol.xyz - without.xyz, axis=1) < 1e-3
            right[test] += int(same.sum())
            wrong[test] += int(np.sum(~same & (sol.n_sat < 6)))
            marked[test] += int(np.sum(sol.extra.get("unresolved_outlier", 0)))
    assert right["redundancy"] > 1.5 * right["residual"] and wrong["redundancy"] < 0.1 * wrong["residual"], (right, wrong)
    assert marked["residual"] == 0 and 0 < marked["redundancy"] < 0.2 * 6 * obs.n_epochs


def test_five_satellites_do_not_tell_which_one_is_bad(hours, zimm_ref):
    obs, nav, eph = hours
    five = _highest(obs, eph, zimm_ref, 5)
    bad = _with(obs, five, {k: (s[2], 300.0) for k, s in enumerate(five)})
    old, new = (spp(bad, eph, nav, SPPConfig(systems="G", max_pdop=100.0, outlier_test=t)) for t in ("residual", "redundancy"))
    assert "unresolved_outlier" not in old.extra and (old.n_sat == 4).any()
    marked = new.extra["unresolved_outlier"]
    assert marked.any() and (new.n_sat[marked] == 5).all()
    error = np.linalg.norm(new.xyz - zimm_ref, axis=1)
    assert np.median(np.linalg.norm(new.sigma[marked], axis=1) / error[marked]) > 0.5      # the solution says that it is bad


def test_outlier_tests_agree_without_a_bad_satellite(hours):
    obs, nav, eph = hours
    a, b = (spp(obs, eph, nav, SPPConfig(systems="G", outlier_test=t)) for t in ("residual", "redundancy"))
    assert SPPConfig().outlier_test == "redundancy"
    assert np.array_equal(a.xyz, b.xyz) and not b.extra["unresolved_outlier"].any()
    with pytest.raises(ValueError, match="outlier test"):
        spp(obs, eph, nav, SPPConfig(outlier_test="raim"))


# ---- antennas of the satellites --------------------------------------------------------------------------------

def test_offsets_of_the_satellite_antennas(hours, precise, zimm_ref):
    obs, nav, eph = hours
    cfg = SPPConfig(systems="G")
    without, with_ = spp(obs, precise.ephemeris, nav, cfg, bias=precise.bias), spp(obs, precise.ephemeris, nav, cfg, bias=precise.bias, antex=precise.antex)
    assert "satellite_antennas" not in without.info and with_.info["satellite_antennas"] == "G"
    assert np.array_equal(without.n_sat, with_.n_sat)
    # the same as a correction of the code by hand: - z cos(nadir angle), ionosphere-free, without the small x and y
    a = 1575.42 ** 2 / (1575.42 ** 2 - 1227.60 ** 2)

    def by_hand(t, sats, az, el, freq, kind):
        pos = precise.ephemeris.state(list(sats), t, -0.07)[0]
        calibrations = [precise.antex.satellite(s, t) for s in sats]
        z = np.array([a * c.pco("G01")[2] + (1 - a) * c.pco("G02")[2] for c in calibrations])
        return -z * np.cos(nadir_angle(zimm_ref, pos))

    hand = spp(obs, precise.ephemeris, nav, SPPConfig(systems="G", corrections=(by_hand,)), bias=precise.bias)
    effect = np.linalg.norm(with_.xyz - without.xyz, axis=1)
    assert np.median(effect) > 0.2
    assert np.linalg.norm(with_.xyz - hand.xyz, axis=1).max() < 0.25 and np.median(np.linalg.norm(with_.xyz - hand.xyz, axis=1)) < 0.2 * np.median(effect)


def test_offsets_only_where_they_belong(hours, precise):
    obs, nav, eph = hours
    cfg = SPPConfig(systems="G")
    # broadcast orbits belong to the antenna
    a, b = spp(obs, eph, nav, cfg), spp(obs, eph, nav, cfg, antex=precise.antex)
    assert np.array_equal(a.xyz, b.xyz) and "satellite_antennas" not in b.info

    class Without:
        """Calibrations that do not know some satellites."""

        def __init__(self, unknown):
            self.unknown = unknown

        def satellite(self, sat, epoch):
            return None if self.unknown(sat) else precise.antex.satellite(sat, epoch)

    full = spp(obs, precise.ephemeris, nav, cfg, antex=precise.antex)
    sat = str(obs.systems["G"].sats[np.bincount(obs.systems["G"].sat_idx).argmax()])
    less = spp(obs, precise.ephemeris, nav, cfg, antex=Without(lambda s: s == sat))
    assert (less.n_sat <= full.n_sat).all() and (less.n_sat < full.n_sat).any()
    # a constellation without any calibration is used as before, and the solution says so
    none = spp(obs, precise.ephemeris, nav, cfg, antex=Without(lambda s: True))
    assert none.info["satellite_antennas"] == "" and np.array_equal(none.xyz, spp(obs, precise.ephemeris, nav, cfg).xyz)


# ---- ionosphere without coefficients --------------------------------------------------------------------------

def _caught(*args, **kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sol = spp(*args, **kwargs)
    return sol, [str(w.message) for w in caught if NO_COEFFICIENTS in str(w.message)], [w.filename for w in caught]


def test_missing_klobuchar_coefficients_are_reported(hours, data):
    obs, nav, eph = hours
    empty = copy.deepcopy(nav)
    empty.header.iono.clear()
    cfg = SPPConfig(systems="G", ionosphere="klobuchar")
    good, silent, _ = _caught(obs, eph, nav, cfg)
    nothing, quiet, _ = _caught(obs, eph, nav, SPPConfig(systems="G", ionosphere="none"))
    assert not silent and not quiet and good.info["signals"]["G"] == (("1",), "klobuchar")
    for given, why in ((None, "nav is not given"), (empty, "the navigation data have none")):
        sol, text, files = _caught(obs, eph, given, cfg)
        assert len(text) == 1 and why in text[0] and "G 1" in text[0] and files == [__file__]
        assert sol.info["signals"]["G"] == (("1",), "none") and np.array_equal(sol.xyz, nothing.xyz)
    # the automatic choice with one frequency
    single = _with(obs)
    g = single.systems["G"]
    keep = [j for j, c in enumerate(g.codes) if c[1] == "1"]
    single.systems = {"G": replace(g, codes=[g.codes[j] for j in keep], values=g.values[:, keep], lli=g.lli[:, keep], ssi=g.ssi[:, keep])}
    sol, text, _ = _caught(single, eph, empty, SPPConfig(systems="G"))
    assert len(text) == 1 and sol.info["signals"]["G"][1] == "none"
    assert not _caught(single, eph, nav, SPPConfig(systems="G"))[1]
    # with two frequencies no coefficients are needed
    assert not _caught(obs, eph, None, SPPConfig(systems="G"))[1]
    # coefficients that are all zero: the model gives its constant night value, as before, but it is reported
    zero = copy.deepcopy(nav)
    zero.header.iono.update(GPSA=[0.0] * 4, GPSB=[0.0] * 4)
    sol, text, _ = _caught(obs, eph, zero, cfg)
    assert len(text) == 1 and "all are zero" in text[0] and sol.info["signals"]["G"][1] == "klobuchar"


def test_start_positions_of_the_other_engines_do_not_warn(hours):
    obs, nav, eph = hours
    g = obs.systems["G"]
    keep = [j for j, c in enumerate(g.codes) if c[1] == "1"]
    single = copy.copy(obs)
    single.systems = {"G": replace(g, codes=[g.codes[j] for j in keep], values=g.values[:, keep], lli=g.lli[:, keep], ssi=g.ssi[:, keep])}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sol = start_positions(single, eph, "G")
    assert sol.valid.all()
