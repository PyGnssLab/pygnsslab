"""PPP with one frequency (``UCPPPConfig.single``)."""

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.network import restrict_signals
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.preprocess.cycle_slip import detect_arcs_single, time_difference_slips

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
GIM = "COD0OPSFIN_20241000000_GIM_sample.INX.gz"
FILES = dict(
    sp3="COD0OPSFIN_20241000000_ORB_sample.SP3.gz", clk="COD0OPSFIN_20241000000_CLK_sample.CLK.gz", antex="igs20_sample.atx.gz",
    bias="COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz", erp="COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    attitude="COD0OPSFIN_20241000000_ATT_sample.OBX.gz", satellite_antex="igs20_2309_satellites_sample.atx.gz",
)


@pytest.fixture(scope="module")
def session(data):
    obs = io.read_rinex_obs(data / OBS)
    # what a single-frequency receiver would have recorded
    return pipeline.load_products(**{k: data / v for k, v in FILES.items()}), restrict_signals(obs, {"G": ["C1C", "L1C"]}), \
        io.read_ionex(data / GIM), obs


def _run(session, obs=None, ionex=True, **changes):
    p, single, maps, _ = session
    cfg = UCPPPConfig.single(systems="G", **changes)
    return ppp_uc(obs or single, p.ephemeris, p.antex, p.bias, p.erp, config=cfg, attitude=p.attitude, ionex=maps if ionex else None)


def _enu(xyz, ref):
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(ref))
    return ecef_to_enu(xyz - ref, lat, lon)


def test_static_and_kinematic(session, zimm_ref):
    sol = _run(session, mode="static")
    assert sol.info["frequencies"] == {"G": ("1",)} and sol.info["ionosphere_map"] and sol.valid.all()
    assert "fixed" not in sol.extra
    # three hours of GPS: a few decimetres
    e = _enu(sol.final_xyz, zimm_ref)
    assert np.hypot(e[0], e[1]) < 0.25 and abs(e[2]) < 0.6
    kin = _run(session, mode="kinematic")
    late = kin.epochs > kin.epochs[0] + np.timedelta64(3600, "s")
    rms = np.sqrt(np.nanmean(_enu(kin.xyz[late], zimm_ref) ** 2, axis=0))
    assert np.hypot(rms[0], rms[1]) < 0.6 and rms[2] < 1.2
    # better than the code alone
    code = pipeline.spp(session[1], session[0].ephemeris, config=pipeline.SPPConfig(systems="G", ionosphere="ionex"), ionex=session[2],
                        bias=session[0].bias)
    c = _enu(code.xyz[late], zimm_ref)
    assert np.hypot(rms[0], rms[1]) < 0.7 * np.hypot(*np.sqrt(np.nanmean(c[:, :2] ** 2, axis=0)))


def test_code_biases_in_point_positioning(session, zimm_ref):
    """Precise clocks need the satellite code biases that belong to them."""
    p, single, maps, obs = session
    for data, ionosphere, better in ((single, "ionex", 0.5), (obs, "iono-free", 0.8)):
        cfg = pipeline.SPPConfig(systems="G", ionosphere=ionosphere)
        rms = []
        for bias in (None, p.bias):
            sol = pipeline.spp(data, p.ephemeris, config=cfg, ionex=maps, bias=bias)
            rms.append(np.sqrt(np.nanmean(np.sum(_enu(sol.xyz, zimm_ref) ** 2, axis=1))))
            assert sol.info.get("code_biases") == (None if bias is None else "G")
        assert rms[1] < better * rms[0]
    # a satellite without a bias is not used
    few = io.read_bias(p.bias.path)
    g = single.systems["G"]
    seen = str(g.sats[np.bincount(g.sat_idx).argmax()])
    for key in [k for k in few.osb if k[0] == seen]:
        del few.osb[key]
    a = pipeline.spp(single, p.ephemeris, config=pipeline.SPPConfig(systems="G", ionosphere="ionex"), ionex=maps, bias=few)
    b = pipeline.spp(single, p.ephemeris, config=pipeline.SPPConfig(systems="G", ionosphere="ionex"), ionex=maps, bias=p.bias)
    assert a.n_sat.sum() < b.n_sat.sum()


def test_the_second_frequency_is_not_used(session):
    obs = session[3]
    a, b = _run(session, mode="static"), _run(session, obs=restrict_signals(obs, {"G": ["C1C", "L1C", "C2W", "L2W"]}), mode="static")
    assert np.array_equal(a.xyz, b.xyz)


def test_without_a_map(session, zimm_ref):
    sol = _run(session, ionex=False, mode="static")
    e = _enu(sol.final_xyz, zimm_ref)
    assert not sol.info["ionosphere_map"] and np.hypot(e[0], e[1]) < 0.6 and abs(e[2]) < 1.5


def test_the_start_of_the_filter_is_not_a_slip(session):
    """The first updates move the position by metres; the phases did not jump."""
    single = session[1]
    t0 = single.epochs[0]
    for mode in ("static", "kinematic"):
        slips = [_run(session, obs=single.select(start=t0 + np.timedelta64(m, "m"), end=t0 + np.timedelta64(m * 60 + 1799, "s")),
                      mode=mode).info["cycle_slips"] for m in (0, 60, 120)]
        assert sum(slips) <= 1


def test_a_slip_of_one_cycle_is_found(session):
    single = session[1]
    base = _run(session, mode="static")
    obs = single.select()
    g = obs.systems["G"]
    g.values = g.values.copy()
    c = g.codes.index("L1C")
    # a satellite that is observed around the middle of the session
    k = obs.n_epochs // 2
    j = [int(s) for s in g.sat_idx[g.epoch_idx == k]
         if np.isfinite(g.values[(g.sat_idx == s) & (np.abs(g.epoch_idx - k) < 20), c]).sum() == 39][0]
    g.values[(g.sat_idx == j) & (g.epoch_idx >= k), c] += 1.0
    sol = _run(session, obs=obs, mode="static")
    assert sol.info["cycle_slips"] == base.info["cycle_slips"] + 1
    assert np.linalg.norm(sol.final_xyz - base.final_xyz) < 0.05


def test_time_difference_slips():
    rng = np.random.default_rng(2)
    up = rng.normal(size=(10, 3))
    up /= np.linalg.norm(up, axis=1)[:, None]
    # clock 300 m, position error 2 m, noise 1 cm: no slip
    change = 300.0 + up @ np.array([1.0, -1.5, 0.8]) + rng.normal(0.0, 0.01, 10)
    limit = np.full(10, 0.08)
    jumped, misfit = time_difference_slips(change, up, limit)
    assert not jumped.any() and np.abs(misfit).max() < 0.08
    change[3] += 0.19
    change[7] -= 0.38
    jumped, _ = time_difference_slips(change, up, limit)
    assert list(np.where(jumped)[0]) == [3, 7]
    # with five satellites one can see that something is wrong, but not where: all start anew
    assert time_difference_slips(change[:5], up[:5], limit[:5])[0].all()
    assert not time_difference_slips(change[4:7], up[4:7], limit[4:7])[0].any()     # nothing to compare


def test_slips_do_not_hide_each_other():
    """Few satellites, different thresholds: a wrong choice would leave a
    group that agrees by chance on a position metres away."""
    rng = np.random.default_rng(5)
    for moving, needed in ((True, 0.95), (False, 0.97)):
        right = wrong = 0
        for _ in range(200):
            el, az = np.arcsin(rng.uniform(0.2, 1.0, 9)), rng.uniform(0.0, 2.0 * np.pi, 9)
            up = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
            change = 20.0 + (up @ rng.normal(0.0, 3.0, 3) if moving else 0.0) + rng.normal(0.0, 0.01, 9)
            slipped = rng.choice(9, 2, replace=False)
            change[slipped] += 0.19 * rng.integers(3, 100, 2)
            limit = 0.08 * rng.uniform(1.0, 4.0, 9)
            jumped, _ = time_difference_slips(change, up, limit, moving)
            right += set(np.where(jumped)[0]) == set(slipped)
            wrong += not jumped[slipped].all()
        assert right > needed * 200 and wrong <= 3


def test_arcs_from_gaps_flags_and_jumps():
    n = 40
    epochs = np.datetime64("2024-01-01", "ns") + np.arange(n) * np.timedelta64(30, "s")
    phase = np.zeros((n, 4))
    code = np.zeros((n, 4))
    lli = np.zeros((n, 4), dtype=int)
    phase[10:20, 0] = np.nan                                  # five minutes without data
    lli[15, 1] = 1
    phase[25:, 2] += 50.0
    slip, usable = detect_arcs_single(epochs, code, phase, lli)
    assert [list(np.where(slip[:, s])[0]) for s in range(4)] == [[0, 20], [0, 15], [0, 25], [0]]
    assert usable.sum() == 4 * n - 10


def test_cli(data, capsys):
    args = ["ppp-uc", str(data / OBS), "--systems", "G", "--frequencies", "1", "--mode", "static", "--troposphere", "niell",
            "--ionex", str(data / GIM)]
    for k, option in (("sp3", "--sp3"), ("clk", "--clk"), ("antex", "--antex"), ("bias", "--bias"), ("erp", "--erp")):
        args += [option, str(data / FILES[k])]
    assert cli.main(args) == 0
    out = capsys.readouterr().out
    assert "bands: G:1 " in out and "ionosphere map: yes" in out and "360 of 360 epochs solved" in out
    assert cli.main(args + ["--fast-ar"]) == 2


def test_pipeline_uses_the_map_with_one_frequency_only(data, monkeypatch):
    asked = []
    files = {k: data / v for k, v in FILES.items()}
    monkeypatch.setattr(pipeline, "resolve_products", lambda *a, **k: (files, ("COD", "OPS", "FIN")))
    monkeypatch.setattr(pipeline, "_gpt_or_none", lambda *a, **k: None)
    monkeypatch.setattr(pipeline.Downloader, "ionex", lambda self, d, **k: asked.append(d) or data / GIM)
    obs = io.read_rinex_obs(data / OBS).select(end="2024-04-09T00:30:00")
    one = pipeline.ppp_uc_auto("ZIMM", "2024-04-09", systems="G", frequencies=1, obs=obs)
    assert asked == ["2024-04-09"] and one.info["frequencies"] == {"G": ("1",)}
    two = pipeline.ppp_uc_auto("ZIMM", "2024-04-09", systems="G", frequencies=2, obs=obs)
    assert len(asked) == 1 and not two.info["ionosphere_map"]


def test_satellite_without_orbit(session):
    """A satellite whose orbit is missing at some epochs (gap in the product) is left out there and does not stop the solution."""
    p, single, maps = session[0], session[1], session[2]
    sat = str(single.systems["G"].sats[0])
    gap = single.epochs[0] + np.timedelta64(20, "m")

    class Gap:
        def __getattr__(self, name):
            return getattr(p.ephemeris, name)

        def state(self, sats, t, *args, **kwargs):
            out = p.ephemeris.state(sats, t, *args, **kwargs)
            if np.min(np.asarray(t, dtype="datetime64[ns]")) < gap:
                for v in out[:1]:
                    v[np.array([str(s) == sat for s in sats])] = np.nan
            return out

    cfg = UCPPPConfig.single(systems="G", mode="static")
    whole, part = (ppp_uc(single, e, p.antex, p.bias, p.erp, config=cfg, attitude=p.attitude, ionex=maps) for e in (p.ephemeris, Gap()))
    assert part.valid.all()
    assert 0.0 < np.linalg.norm(part.final_xyz - whole.final_xyz) < 2.0


def test_constellation_that_cannot_be_used(session):
    p, single = session[0], session[1]
    with pytest.warns(UserWarning, match="GLONASS is not processed by the uncombined engine"):
        ppp_uc(single, p.ephemeris, p.antex, p.bias, p.erp, config=UCPPPConfig(systems="GR", mode="static"))
    with pytest.warns(UserWarning, match="solution is empty"):
        assert not pipeline.ppp(single, p.ephemeris, p.antex, p.bias, p.erp, None, pipeline.PPPConfig(systems="E")).valid.any()
