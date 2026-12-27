"""Group delays of the modernised signals, ionosphere maps outside their time span and cycle slips found
before the data are thinned."""

import warnings

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.io.ionex import Ionex
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import same_signals, select_signals
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.relative import RelativeConfig
from pygnsslab.positioning.spp import SPPConfig, spp
from pygnsslab.preprocess.cycle_slip import FullRate, SlipConfig, carry_slips, detect_cycle_slips

NAV3, NAV4 = "BRDC00IGS_R_20241000000_02H_MN.rnx.gz", "BRD400DLR_S_20241000000_02H_MN.rnx.gz"
OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz"
C = 299792458.0


@pytest.fixture(scope="module")
def nav4(data):
    return BroadcastEphemeris(io.read_rinex_nav(data / NAV4))


@pytest.fixture(scope="module")
def nav3(data):
    return BroadcastEphemeris(io.read_rinex_nav(data / NAV3))


# ---- group delays ---------------------------------------------------------------------------------------------

def _delay(eph, sat, code, frequency, t="2024-04-09T01:00"):
    return float(eph.group_delays([sat], np.datetime64(t), frequency * 1e6, [code])[0]) * 1e9


def test_beidou_delays_belong_to_the_signal(nav3, nav4):
    # the values of the records of C24 in the file: TGD1 3.7 ns, TGD_B1Cp, TGD_B2ap, ISC_B2ad, TGD_B2bI
    for code, f, value in (("C2I", 1561.098, 3.7), ("C6I", 1268.52, 0.0), ("C1P", 1575.42, 8.265487849712), ("C1X", 1575.42, 8.265487849712),
                           ("C1D", 1575.42, 8.265487849712), ("C5P", 1176.45, -18.56824383140), ("C5D", 1176.45, -18.56824383140 - 2.619344741106),
                           ("C7D", 1207.14, -17.98616722226)):
        assert _delay(nav4, "C24", code, f) == pytest.approx(value, abs=1e-6), code
    # the old message has no delays of the new signals: not a number, not zero
    assert np.isnan([_delay(nav3, "C24", c, 1575.42) for c in ("C1P", "C5P", "C7D")]).all()
    assert _delay(nav3, "C24", "C2I", 1561.098) == pytest.approx(3.7)
    # B2I of BeiDou-2 has TGD2
    assert _delay(nav3, "C08", "C7I", 1207.14) == pytest.approx(_delay(nav4, "C08", "C7I", 1207.14)) == pytest.approx(-0.3)


def test_gps_delays_with_inter_signal_corrections(nav3, nav4):
    t = "2024-04-09T01:30"
    tgd, isc = 4.190951585770, dict(C1C=0.3201421350241, C2L=-4.249159246683, C5I=1.396983861923, C5Q=1.833541318774)      # records of G06
    for code, f in (("C1C", 1575.42), ("C2L", 1227.6), ("C5I", 1176.45), ("C5Q", 1176.45)):
        assert _delay(nav4, "G06", code, f, t) == pytest.approx(tgd - isc[code], abs=1e-6), code
    for eph in (nav3, nav4):
        assert _delay(eph, "G06", "C2W", 1227.6, t) == pytest.approx((1575.42 / 1227.6) ** 2 * tgd, abs=1e-6)
    # without the corrections: L1 C/A like the P code, L5 unknown
    assert _delay(nav3, "G06", "C1C", 1575.42, t) == pytest.approx(tgd, abs=1e-6)
    assert np.isnan(_delay(nav3, "G06", "C5Q", 1176.45, t))


def test_position_with_l5(data, nav3, nav4, zimm_ref):
    obs = io.read_rinex_obs(data / OBS).select(interval=300)
    cfg = SPPConfig(systems="G", bands={"G": ("1", "5")})
    lat, lon, _ = ecef_to_geodetic(zimm_ref)

    def error(sol):
        return np.median(np.linalg.norm(ecef_to_enu(sol.xyz[sol.valid] - zimm_ref, float(lat), float(lon)), axis=1))

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        good = spp(obs, nav4, config=cfg)
    with pytest.warns(UserWarning, match="no group delays for G 1/5"):
        bad = spp(obs, nav3, config=cfg)
    assert good.valid.sum() >= 5
    assert error(good) < 0.6 * error(bad)


def test_a_constellation_without_delays_is_left_out(data, nav3):
    obs = io.read_rinex_obs(data / OBS).select(interval=900)
    beidou = obs.select()
    beidou.systems = {"G": obs.systems["G"], "C": _as_beidou(obs.systems["G"])}
    with pytest.warns(UserWarning, match="C 1/5 .*not used"):
        sol = spp(beidou, nav3, config=SPPConfig(systems="GC", bands={"C": ("1", "5")}))
    assert sol.info["systems"] == "G"
    assert np.array_equal(sol.xyz, spp(obs, nav3, config=SPPConfig(systems="G")).xyz, equal_nan=True)


def _as_beidou(gps):
    """GPS observations with the names of BeiDou satellites and signals; the numbers do not matter here."""
    from copy import copy

    s = copy(gps)
    s.system = "C"
    s.sats = np.array([f"C{int(x[1:]) + 18:02d}" for x in gps.sats])
    s.codes = [c[0] + {"1C": "1X", "5X": "5X"}.get(c[1:], "9" + c[2]) for c in gps.codes]
    return s


def test_navigation_file_is_chosen_by_the_signals():
    assert pipeline._nav_version(None) == pipeline._nav_version(SPPConfig(bands={"G": ("1", "2"), "E": ("1", "5"), "C": ("2", "6")})) == 3
    for bands in ({"G": ("1", "5")}, {"C": ("1", "5")}, {"C": ("2", "7")}):
        assert pipeline._nav_version(SPPConfig(bands=bands)) == 4


# ---- ionosphere maps -------------------------------------------------------------------------------------------

def test_maps_outside_their_time_span():
    lats, lons = np.arange(80.0, -81.0, -10.0), np.arange(-180.0, 181.0, 10.0)
    epochs = np.datetime64("2024-04-09") + np.arange(3) * np.timedelta64(3600, "s")
    sun = [20.0 + 10.0 * np.cos(np.radians(lons + 15.0 * h)) for h in range(3)]                   # moves with the Sun
    maps = Ionex(epochs, lats, lons, np.array([np.tile(s, (lats.size, 1)) for s in sun]))
    lat, lon = np.radians(45.0), np.radians(10.0)

    def truth(h):
        return 20.0 + 10.0 * np.cos(np.radians(10.0 + 15.0 * h))

    def value(h):
        return float(maps.vtec(epochs[0] + np.timedelta64(int(h * 3600), "s"), lat, lon))

    for h in (-1.0, -0.5, 0.0, 0.5, 1.7, 2.0, 2.5, 3.0):
        assert value(h) == pytest.approx(truth(h), abs=0.15), h                                    # the grid is linear between its points
    for h in (-1.5, 3.5, 48.0):
        with pytest.raises(ValueError, match="maps cover 2024-04-09"):
            value(h)


# ---- slips before thinning --------------------------------------------------------------------------------------

def test_carry_slips():
    epochs = np.datetime64("2024-01-01") + np.arange(10) * np.timedelta64(30, "s")
    slip, usable = np.zeros((10, 3), dtype=bool), np.ones((10, 3), dtype=bool)
    slip[0] = True
    slip[4, 0] = slip[5, 0] = True                    # two slips between the epochs 3 and 6: one arc begins at 6
    usable[:4, 1] = usable[6, 1] = False              # begins late, and is missing when the slip should be passed on
    slip[4, 1] = slip[5, 1] = True
    slip[6, 2] = True                                 # at an epoch that remains
    s, u = carry_slips(epochs, slip, usable, epochs[::3])
    assert s[:, 0].tolist() == [True, False, True, False]
    assert s[:, 1].tolist() == [False, False, False, True] and u[:, 1].tolist() == [False, False, False, True]
    assert s[:, 2].tolist() == [True, False, True, False]
    with pytest.raises(ValueError):
        carry_slips(epochs, slip, usable, epochs[::3] + np.timedelta64(1, "s"))


def _with_slip(obs, minute=61.0):
    """One cycle on both frequencies for the satellite with the longest arc: hardly visible in data every five minutes."""
    sig = select_signals(obs, "G", require_phase=True)
    s = obs.systems["G"]
    j = int(np.argmax(np.isfinite(sig.phase).all(axis=2).sum(axis=0)))
    k = int(np.searchsorted(obs.epochs, obs.epochs[0] + np.timedelta64(int(minute * 60), "s")))
    rows = (s.sats[s.sat_idx] == sig.sats[j]) & (s.epoch_idx >= k)
    s.values = s.values.copy()
    for c, code in enumerate(s.codes):
        if code[0] == "L" and code[1] in "12":
            s.values[rows, c] += np.where(s.values[rows, c] != 0.0, 1.0, 0.0)
    return obs, str(sig.sats[j]), k


def test_slips_are_found_before_thinning(data):
    obs, sat, k = _with_slip(io.read_rinex_obs(data / OBS))
    thin = obs.select(interval=300)
    sig = select_signals(thin, "G", require_phase=True)
    j = list(sig.sats).index(sat)
    code, phase, lli = same_signals(obs, sig)
    at = np.searchsorted(obs.epochs, thin.epochs)
    assert np.array_equal(code[at], sig.code, equal_nan=True) and np.array_equal(phase[at], sig.phase, equal_nan=True) and np.array_equal(lli[at], sig.lli)
    slip, usable = FullRate(obs, [sig], thin.epochs).detect(0, (0, 1), SlipConfig())
    q = np.searchsorted(thin.epochs, obs.epochs[k])
    assert slip[q, j] and not slip[q - 1, j] and not slip[q + 1, j]
    missed, _ = detect_cycle_slips(thin.epochs, sig.code, sig.phase, sig.lli, sig.freq)
    assert not missed[q, j]
    # the same satellites and epochs are used
    assert usable.sum() >= 0.97 * detect_cycle_slips(thin.epochs, sig.code, sig.phase, sig.lli, sig.freq)[1].sum()


FILES = dict(sp3="IGS0OPSFIN_20241000000_ORB_sample.SP3.gz", clk="IGS0OPSFIN_20241000000_CLK_sample.CLK.gz", antex="igs20_sample.atx.gz")


@pytest.mark.parametrize("engine", ["ppp", "ppp_uc", "relative"])
def test_engines_with_full_rate(data, zimm_ref, engine):
    from pygnsslab.positioning.ppp_uc import UCPPPConfig

    files = {k: data / v for k, v in FILES.items()}
    out = []
    for full in (False, True):
        slip = SlipConfig(full_rate=full)
        if engine == "ppp":
            sol = pipeline.ppp_files(data / OBS, config=PPPConfig(systems="G", interval=300.0, slip=slip), **files)
        elif engine == "ppp_uc":
            sol = pipeline.ppp_uc_files(data / OBS, config=UCPPPConfig(systems="G", mode="static", interval=300.0, slip=slip, frequencies=2), **files)
        else:
            sol = pipeline.relative_files(data / OBS, data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz", data / "brdc1000.24n.gz",
                                          config=RelativeConfig(systems="G", interval=300.0, slip=slip))
        out.append(sol)
    thin, full = out
    assert thin.epochs.size == full.epochs.size and full.valid.sum() == thin.valid.sum()
    if engine == "relative":
        assert np.linalg.norm(full.info["baseline"] - thin.info["baseline"]) < 0.005
    else:
        assert np.linalg.norm(full.final_xyz - zimm_ref) < np.linalg.norm(thin.final_xyz - zimm_ref) + 0.05


def test_setting_on_the_command_line(data, tmp_path, capsys):
    args = [str(data / OBS), "--systems", "G", "--interval", "300", "--set", "slip.full_rate=true", "--out", str(tmp_path / "s.csv")]
    for k, v in FILES.items():
        args += [f"--{k}", str(data / v)]
    assert cli.main(["ppp", *args]) == 0
