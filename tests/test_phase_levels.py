"""Cycle slips from the ionosphere-free phase with known orbits and clocks, in an artificial ionospheric storm."""

import numpy as np
import pytest

from pygnsslab import extensions, io, pipeline
from pygnsslab.constants import C
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips
from pygnsslab.preprocess.phase_levels import PhaseLevels, ionosphere_free

STORM = SlipConfig(detector="ionosphere-free")
#: satellite, epoch, cycles on L1 and L2; four and five cycles change the ionosphere-free phase by 5 cm only
SLIPS = (("G07", 60, 0, 1), ("G13", 120, 1, 0), ("G14", 150, 4, 5), ("G20", 200, -1, -1), ("G30", 240, 0, -1))


@pytest.fixture(scope="module")
def products(data):
    return pipeline.load_products(
        data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz", data / "igs20_sample.atx.gz",
        data / "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz", data / "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz")


@pytest.fixture(scope="module")
def storm(data):
    """Three hours of Zimmerwald; the delay of every satellite changes by about 20 cm in 30 seconds, in both directions."""
    obs = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(systems="G")
    so = obs.systems["G"]
    so.values = so.values.copy()
    rng = np.random.default_rng(7)
    freq = {"1": 1575.42e6, "2": 1227.60e6}
    for s in range(len(so.sats)):
        rate = np.convolve(rng.normal(0.0, 0.25, obs.n_epochs + 2), np.ones(3) / 3.0, mode="valid")
        delay = np.cumsum(rate) - np.cumsum(rate).mean()
        rows = so.sat_idx == s
        for j, name in enumerate(so.codes):
            if name[1] in freq and name[0] in "CL":
                d = delay[so.epoch_idx[rows]] * (freq["1"] / freq[name[1]]) ** 2
                so.values[rows, j] += d if name[0] == "C" else -d * freq[name[1]] / C
    return obs


def _with_slips(obs, slips):
    out = obs.select(systems="G")
    so = out.systems["G"]
    so.values = so.values.copy()
    for sat, k, n1, n2 in slips:
        rows = (so.sat_idx == list(so.sats).index(sat)) & (so.epoch_idx >= k)
        for j, name in enumerate(so.codes):
            if name[0] == "L" and name[1] in "12":
                so.values[rows, j] += n1 if name[1] == "1" else n2
    return out


def _detect(obs, products, xyz, cfg, moving=False):
    sig = select_signals(obs, "G", None, require_phase=True)
    known = {}
    if cfg is STORM:
        levels = PhaseLevels(obs.epochs, [sig], products.ephemeris, xyz, moving, cfg)
        known = {"level": levels.level(0), "piece": levels.piece}
    slip, usable = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq, cfg, **known)
    return sig, slip, usable, known


@pytest.mark.parametrize("moving", [False, True])
def test_small_slips_in_a_storm(storm, products, zimm_ref, moving):
    before = _detect(storm, products, zimm_ref + 3.0, STORM, moving)[1]
    sig, slip, _, _ = _detect(_with_slips(storm, SLIPS), products, zimm_ref + 3.0, STORM, moving)
    sats = [str(s) for s in sig.sats]
    new = {(sats[j], int(k)) for k, j in zip(*np.where(slip & ~before))}
    assert new == {(sat, k) for sat, k, _, _ in SLIPS} and not (before & ~slip).any()
    # the usual test takes the ionosphere for slips again and again
    usual = _detect(storm, products, zimm_ref, SlipConfig(detector="geometry-free"))[1]
    high = [sats.index(s) for s in ("G05", "G07", "G13", "G14", "G20", "G30")]          # no gaps, no slips
    assert usual[:, high].sum() > 30 and before[:, high].sum() <= 7


def test_levels_are_constant(storm, products, zimm_ref):
    sig, slip, _, known = _detect(storm, products, zimm_ref + 3.0, STORM, moving=True)
    step = np.diff(known["level"], axis=0)
    step = step[np.isfinite(step) & ~slip[1:]]
    assert known["piece"].max() == 0 and np.median(np.abs(step)) < 0.01 and np.percentile(np.abs(step), 99) < 0.06
    # against that the ionosphere-free phase itself changes by hundreds of metres
    assert np.nanmedian(np.abs(np.diff(ionosphere_free(sig.phase, sig.freq), axis=0))) > 100.0


def test_a_jump_out_and_back_is_no_slip(storm, products, zimm_ref):
    before = _detect(storm, products, zimm_ref, STORM)
    sig, slip, usable, _ = _detect(_with_slips(storm, (("G07", 60, 0, 1), ("G07", 62, 0, -1))), products, zimm_ref, STORM)
    j = [str(s) for s in sig.sats].index("G07")
    assert np.array_equal(slip, before[1])
    assert list(np.where(before[2][:, j] & ~usable[:, j])[0]) == [60, 61]


@pytest.mark.parametrize("n_sats", [6, 9])
def test_positions_in_a_storm(storm, products, zimm_ref, n_sats):
    # a slip of one cycle on L2 of every satellite, every 50 minutes.  With many satellites the filter finds the slips that
    # the detection misses; with few it cannot tell which satellite is wrong
    sats = ("G05", "G07", "G13", "G14", "G20", "G30", "G09", "G15", "G22")[:n_sats]
    slips = [(s, k, 0, 1) for i, s in enumerate(sats) for k in range(130 + 3 * i, 350, 100)]
    p, obs = products, _with_slips(storm.select(satellites=sats), slips)
    error = {}
    for name, cfg in (("usual", SlipConfig(detector="geometry-free")), ("new", SlipConfig())):
        sol = ppp(obs, p.ephemeris, p.antex, p.bias, p.erp, config=PPPConfig(mode="kinematic", slip=cfg))
        assert sol.valid[120:].all()
        error[name] = np.sqrt(np.mean(np.sum((sol.xyz[120:] - zimm_ref) ** 2, axis=1)))
    assert error["new"] < 0.06 and error["usual"] > 0.12


def test_the_uncombined_engine_and_thinned_data(storm, products, zimm_ref):
    p = products
    cfg = UCPPPConfig(systems="G", frequencies=2, mode="static", ambiguity_resolution=False, interval=60.0,
                      slip=SlipConfig(detector="ionosphere-free", full_rate=True))
    sol = ppp_uc(_with_slips(storm, SLIPS), p.ephemeris, p.antex, p.bias, p.erp, config=cfg)
    assert np.linalg.norm(sol.final_xyz - zimm_ref) < 0.15


def test_the_levels_are_passed_on_to_own_detectors(storm, products, zimm_ref):
    seen = []

    def mine(epochs, code, phase, lli, freq, cfg, level, piece):
        seen.append(level)
        valid = np.isfinite(code).all(axis=2) & np.isfinite(phase).all(axis=2)
        return np.zeros(valid.shape, dtype=bool), valid

    mine.needs_levels = True
    p = products
    ppp(storm.select(interval=300), p.ephemeris, config=PPPConfig(slip=SlipConfig(detector=mine)))
    assert len(seen) == 1 and np.isfinite(seen[0]).any()


def test_orbits_are_needed(storm):
    sig = select_signals(storm, "G", None, require_phase=True)
    with pytest.raises(ValueError, match="orbits and clocks"):
        detect_cycle_slips(storm.epochs, sig.code, sig.phase, sig.lli, sig.freq, STORM)
    assert "ionosphere-free" in extensions.slip_detectors


def test_the_default_detector(storm, products, zimm_ref, data):
    p, obs = products, storm.select(interval=300)
    assert ppp(obs, p.ephemeris).info["slip_detector"] == "ionosphere-free"
    assert ppp_uc(obs, p.ephemeris, config=UCPPPConfig(systems="G", frequencies=2)).info["slip_detector"] == "ionosphere-free"
    assert ppp(obs, p.ephemeris, config=PPPConfig(slip=SlipConfig(detector="geometry-free"))).info["slip_detector"] == "geometry-free"
    # orbits and clocks of the broadcast messages jump at every new message
    nav = BroadcastEphemeris(io.read_rinex_nav(data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz"))
    assert ppp(obs.select(end=np.datetime64("2024-04-09T01:59")), nav).info["slip_detector"] == "geometry-free"
    # without levels, as in baselines and in the quality check, the default is the geometry-free test
    sig = select_signals(storm, "G", None, require_phase=True)
    args = storm.epochs, sig.code, sig.phase, sig.lli, sig.freq
    assert all(np.array_equal(a, b) for a, b in zip(detect_cycle_slips(*args), detect_cycle_slips(*args, SlipConfig(detector="geometry-free"))))


def test_a_rough_position_is_no_problem(storm, products, zimm_ref):
    sig, good, _, _ = _detect(storm, products, zimm_ref, STORM)
    # the position of a file header, 2 km off
    slip = _detect(storm, products, zimm_ref + np.array([1500.0, -900.0, 1000.0]), STORM)[1]
    assert np.count_nonzero(slip != good) <= 2
