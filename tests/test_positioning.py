import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.spp import SPPConfig, spp
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips, melbourne_wubbena

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
PRODUCTS = dict(
    sp3="IGS0OPSFIN_20241000000_ORB_sample.SP3.gz",
    clk="IGS0OPSFIN_20241000000_CLK_sample.CLK.gz",
    antex="igs20_sample.atx.gz",
    bias="CAS0OPSRAP_20241000000_01D_01D_DCB_sat.BIA.gz",
    erp="IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz",
)


@pytest.fixture(scope="module")
def obs(data):
    return io.read_rinex_obs(data / OBS)


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


def test_select_signals(obs):
    sig = select_signals(obs, "G", require_phase=True)
    assert sig.bands == ("1", "2")
    assert set(sig.code_names[:, 0]) == {"C1C"} and set(sig.code_names[:, 1]) == {"C2W"}
    assert set(sig.phase_names[:, 1]) == {"L2W"}
    assert sig.code.shape == (obs.n_epochs, sig.n_sats, 2)
    # phases are converted to metres: close to the pseudoranges in magnitude
    ok = np.isfinite(sig.phase[..., 0]) & np.isfinite(sig.code[..., 0])
    assert np.abs(sig.phase[..., 0][ok]).max() < 3e8
    assert select_signals(obs, "E") is None
    single = select_signals(obs, "G", bands=("1",))
    assert single.bands == ("1",)


def test_cycle_slip_detection(obs):
    sig = select_signals(obs, "G", require_phase=True)
    slip, usable = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq, SlipConfig(use_lli=False))
    n_clean = int(slip.sum())
    # every satellite starts one arc; a clean receiver has only few more
    assert sig.n_sats <= n_clean < 4 * sig.n_sats
    # inject slips on the two satellites with the longest arcs: one cycle on
    # L1 only, and one cycle on both carriers
    phase = sig.phase.copy()
    lam = 299792458.0 / sig.freq
    cover = np.isfinite(sig.phase).all(axis=2).sum(axis=0)
    s1, s2 = np.argsort(-cover)[:2]
    rows1 = np.where(usable[:, s1])[0]
    rows2 = np.where(usable[:, s2])[0]
    k1, k2 = rows1[rows1.size // 2], rows2[rows2.size // 2]
    phase[k1:, s1, 0] += lam[s1, 0]
    phase[k2:, s2, 0] += lam[s2, 0]
    phase[k2:, s2, 1] += lam[s2, 1]
    slip2, _ = detect_cycle_slips(obs.epochs, sig.code, phase, sig.lli, sig.freq, SlipConfig(use_lli=False))
    assert slip2[k1, s1] and slip2[k2, s2]
    assert int(slip2.sum()) <= n_clean + 4
    # a wide-lane slip of two cycles with almost no geometry-free signature
    phase = sig.phase.copy()
    phase[k1:, s1, 0] += 9 * lam[s1, 0]
    phase[k1:, s1, 1] += 7 * lam[s1, 1]
    slip3, _ = detect_cycle_slips(obs.epochs, sig.code, phase, sig.lli, sig.freq, SlipConfig(use_lli=False))
    assert slip3[k1, s1]
    mw = melbourne_wubbena(sig.code, sig.phase, sig.freq)
    arc = mw[rows1, s1]
    assert np.nanstd(arc - np.nanmean(arc)) < 1.5  # wide-lane cycles


def test_spp_broadcast(data, obs, zimm_ref):
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    sol = spp(obs.select(interval=300), BroadcastEphemeris(nav), nav, SPPConfig(systems="G"))
    assert sol.valid.all()
    enu = _enu(sol.xyz, zimm_ref)
    assert np.abs(enu[:, :2]).max() < 6.0 and np.abs(enu[:, 2]).max() < 12.0
    assert np.linalg.norm(_enu(sol.mean_position(), zimm_ref)) < 2.5
    assert (sol.n_sat >= 6).all() and (sol.pdop < 6).all()
    # receiver clock is estimated and finite
    assert np.isfinite(sol.clock["G"]).all()
    klob = spp(obs.select(interval=900), BroadcastEphemeris(nav), nav, SPPConfig(systems="G", ionosphere="klobuchar"))
    assert np.linalg.norm(_enu(klob.mean_position(), zimm_ref)) < 5.0
    assert klob.info["signals"]["G"][1] == "klobuchar"


def test_spp_starts_from_scratch(data, obs, zimm_ref):
    """No a priori position at all: the iteration starts at the geocentre."""
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    sub = obs.select(interval=1800)
    sub.header.approx_position = np.zeros(3)
    sol = spp(sub, BroadcastEphemeris(nav), nav, SPPConfig(systems="G"))
    assert sol.valid.all()
    assert np.linalg.norm(sol.mean_position() - zimm_ref) < 5.0


def test_ppp_static(data, zimm_ref):
    sol = pipeline.ppp_files(data / OBS, **{k: data / v for k, v in PRODUCTS.items()})
    assert sol.valid.all() and sol.final_xyz is not None
    d = _enu(sol.final_xyz, zimm_ref)
    # three hours of GPS-only data: a few centimetres
    assert np.linalg.norm(d) < 0.05, d
    assert np.sqrt(np.diag(sol.final_cov)).max() < 0.02
    # the solution converges: later epochs are closer than early ones
    err = np.linalg.norm(_enu(sol.xyz, zimm_ref), axis=1)
    assert err[-60:].mean() < err[10:70].mean()
    ztd = sol.extra["ztd"]
    assert 1.9 < ztd[-1] < 2.4
    res = sol.residuals["phase"]
    assert np.sqrt(np.nanmean(res ** 2)) < 0.02
    assert sol.info["receiver_antenna"].startswith("TRM29659.00")
    assert "position" in sol.summary(zimm_ref)
    # realistic standard deviations: larger than the formal ones, and the errors are not much larger
    s = sol.realistic_sigma()
    assert (np.linalg.eigvalsh(sol.realistic_cov - sol.final_cov) > 0).all() and (s > 0.0015).all()
    assert (np.abs(d) < 3.0 * s).all()
    assert f"realistic sigma  east {s[0]:.4f}" in sol.summary()


def test_ppp_static_against_tropo_product(data, zimm_ref):
    """The estimated zenith delay agrees with the CODE troposphere product."""
    sol = pipeline.ppp_files(data / OBS, **{k: data / v for k, v in PRODUCTS.items()})
    tro = io.read_sinex_tro(data / "COD0OPSFIN_20241000000_TRO_sample.TRO.gz")
    t = sol.epochs[-1]
    assert sol.extra["ztd"][-1] == pytest.approx(tro.ztd("ZIMM", t), abs=0.03)


def test_ppp_kinematic(data, zimm_ref):
    cfg = PPPConfig(mode="kinematic")
    sol = pipeline.ppp_files(data / OBS, config=cfg, **{k: data / v for k, v in PRODUCTS.items()})
    assert sol.final_xyz is None and sol.valid.all()
    assert sol.realistic_sigma() is None and "realistic" not in sol.summary()
    st = sol.statistics(zimm_ref, skip=120)       # after one hour of convergence
    assert st["rms"][0] < 0.20 and st["rms"][1] < 0.10 and st["rms"][2] < 0.20


def test_ppp_decimated_and_csv(data, zimm_ref, tmp_path):
    cfg = PPPConfig(interval=120.0)
    sol = pipeline.ppp_files(data / OBS, config=cfg, **{k: data / v for k, v in PRODUCTS.items()})
    assert sol.epochs.size == 90
    assert np.linalg.norm(_enu(sol.final_xyz, zimm_ref)) < 0.10
    out = tmp_path / "sol.csv"
    sol.write_csv(out, zimm_ref)
    lines = out.read_text().splitlines()
    assert lines[0].startswith("epoch,x,y,z") and "east" in lines[0] and "ztd" in lines[0]
    assert len(lines) == 91


def test_ppp_requires_two_frequencies(data):
    obs = io.read_rinex_obs(data / OBS)
    s = obs.systems["G"]
    keep = [j for j, c in enumerate(s.codes) if c[1] == "1"]
    s.codes = [s.codes[j] for j in keep]
    s.values, s.lli, s.ssi = s.values[:, keep], s.lli[:, keep], s.ssi[:, keep]
    sol = pipeline.ppp_files(obs, **{k: data / v for k, v in PRODUCTS.items()})
    assert not sol.valid.any()


def test_ppp_recovers_from_undetected_slip(data, zimm_ref):
    """A (5, 4) cycle slip is invisible to the geometry-free and
    Melbourne-Wübbena tests; the filter must catch it by its residuals."""
    obs = io.read_rinex_obs(data / OBS)
    s = obs.systems["G"]
    counts = np.bincount(s.sat_idx, minlength=s.sats.size)
    sat = int(np.argmax(counts))
    rows = np.where(s.sat_idx == sat)[0]
    rows = rows[rows.size // 2 :]
    s.values[rows, s.column("L1C")] += 5.0
    s.values[rows, s.column("L2W")] += 4.0
    files = {k: data / v for k, v in PRODUCTS.items()}
    sol = pipeline.ppp_files(obs, config=PPPConfig(slip=SlipConfig(detector="geometry-free")), **files)
    assert sol.info["ambiguity_resets"] >= 1
    assert np.linalg.norm(_enu(sol.final_xyz, zimm_ref)) < 0.05
    # with known orbits and clocks the detector sees it, and the filter has nothing to do
    sol = pipeline.ppp_files(obs, **files)
    assert sol.info["slip_detector"] == "ionosphere-free" and sol.info["ambiguity_resets"] == 0
    assert np.linalg.norm(_enu(sol.final_xyz, zimm_ref)) < 0.05


def test_ppp_with_gpt_and_options(data, zimm_ref):
    """GPT2w/VMF1 troposphere and the gradient switch."""
    import sys
    sys.path.insert(0, str(data.parent))
    from test_orbits_models import _synthetic_gpt_grid

    files = {k: data / v for k, v in PRODUCTS.items()}
    sol = pipeline.ppp_files(data / OBS, troposphere=_synthetic_gpt_grid(), **files)
    assert sol.info["troposphere"].startswith("GPT2w") and sol.info["gradients"] is True
    assert np.linalg.norm(_enu(sol.final_xyz, zimm_ref)) < 0.05
    plain = pipeline.ppp_files(data / OBS, config=PPPConfig(estimate_gradients=False), **files)
    assert plain.info["gradients"] is False and plain.info["troposphere"].endswith("Niell")
    assert np.linalg.norm(_enu(plain.final_xyz, zimm_ref)) < 0.05
    assert pipeline.ppp_files(data / OBS, config=PPPConfig(mode="kinematic"), **files).info["gradients"] is False


def test_ppp_smoothing(data, zimm_ref):
    """The RTS smoother removes the convergence period of the forward filter."""
    files = {k: data / v for k, v in PRODUCTS.items()}
    fwd = pipeline.ppp_files(data / OBS, config=PPPConfig(mode="kinematic", smoothing=False), **files)
    smo = pipeline.ppp_files(data / OBS, config=PPPConfig(mode="kinematic"), **files)   # default: smoothed
    assert fwd.info["smoothed"] is False and smo.info["smoothed"] is True
    ef = np.linalg.norm(_enu(fwd.xyz, zimm_ref), axis=1)
    es = np.linalg.norm(_enu(smo.xyz, zimm_ref), axis=1)
    # first half hour: decimetres forward, centimetres smoothed
    assert ef[:60].mean() > 3 * es[:60].mean()
    assert es.max() < 0.15 and np.sqrt((es ** 2).mean()) < 0.05
    # the last epoch is the same (nothing after it to learn from)
    assert np.allclose(fwd.xyz[-1], smo.xyz[-1], atol=1e-9)
    # the forward solution is kept for reference; formal errors shrink
    assert np.allclose(smo.info["forward_xyz"], fwd.xyz, equal_nan=True)
    assert np.nanmean(smo.sigma[:60]) < np.nanmean(fwd.sigma[:60])
    # static mode with smoothing: every epoch carries the final position
    sta = pipeline.ppp_files(data / OBS, config=PPPConfig(smoothing=True), **files)
    assert np.allclose(sta.xyz[5], sta.final_xyz, atol=1e-6) and sta.info["smoothed"]
    assert abs(sta.extra["ztd"][5] - sta.extra["ztd"][-1]) < 0.05
    # too little memory allowed: falls back to the forward solution
    low = pipeline.ppp_files(data / OBS, config=PPPConfig(mode="kinematic", smoothing_memory_limit=1e4), **files)
    assert low.info["smoothed"] is False and "smoothing_skipped" in low.info
    assert np.allclose(low.xyz, fwd.xyz, equal_nan=True)


def test_clock_jump_repair(data, zimm_ref):
    """A millisecond jump that affects the phases but not the pseudoranges
    is found from all satellites together and removed."""
    from pygnsslab.preprocess.cycle_slip import detect_clock_jumps, repair_clock_jumps

    ms = 299792458.0 * 1e-3
    files = {k: data / v for k, v in PRODUCTS.items()}
    clean = pipeline.ppp_files(data / OBS, **files)
    assert clean.info["clock_jumps"] == 0

    obs = io.read_rinex_obs(data / OBS)
    s = obs.systems["G"]
    late = s.epoch_idx >= 200
    for code in s.codes:
        if code[0] == "L":
            # phases are stored in cycles
            band = code[1]
            freq = {"1": 1575.42e6, "2": 1227.60e6, "5": 1176.45e6}[band]
            s.values[late, s.column(code)] += ms / (299792458.0 / freq)
    sig = select_signals(obs, "G", require_phase=True)
    jumps = detect_clock_jumps(obs.epochs, sig.code[:, :, 0], sig.phase[:, :, 0])
    assert np.count_nonzero(jumps) == 1 and jumps[200] == -1
    fixed = repair_clock_jumps(sig.phase, jumps)
    diff = fixed[200:] - sig.phase[200:]
    assert np.allclose(diff[np.isfinite(diff)], -ms)
    assert np.array_equal(fixed[:200], sig.phase[:200], equal_nan=True)

    sol = pipeline.ppp_files(obs, **files)
    assert sol.info["clock_jumps"] == 1
    # the repaired data give the same solution as the clean file
    assert np.linalg.norm(sol.final_xyz - clean.final_xyz) < 1e-3
    assert sol.info["ambiguity_resets"] == clean.info["ambiguity_resets"]
    # without the repair the jump looks like a slip on every satellite
    off = pipeline.ppp_files(obs, config=PPPConfig(repair_clock_jumps=False), **files)
    assert off.info["clock_jumps"] == 0
    assert np.linalg.norm(off.final_xyz - clean.final_xyz) > np.linalg.norm(sol.final_xyz - clean.final_xyz)
    # a jump on a single satellite is a cycle slip, not a clock jump
    one = sig.phase[:, :, 0].copy()
    one[150:, 0] += 5 * ms
    assert np.count_nonzero(detect_clock_jumps(obs.epochs, sig.code[:, :, 0], one)) == 1


def test_quality_check(data):
    from pygnsslab.preprocess.quality import multipath_combinations, quality_check

    obs = io.read_rinex_obs(data / OBS)
    q = quality_check(obs)
    assert q.station == "ZIMM" and q.n_epochs == 360 and q.n_expected == 360 and q.completeness == 1.0
    g = q.systems["G"]
    assert g.bands == ("1", "2") and g.total_obs > 2500
    # code multipath of a geodetic receiver: a few decimetres
    assert 0.05 < g.mp1_rms < 0.8 and 0.05 < g.mp2_rms < 0.8
    assert 30.0 < np.nanmean(g.snr1) < 60.0
    assert g.total_slips < 60
    text = q.summary()
    assert "GPS" in text and "MP1" in text and "100.0 %" in text
    assert len(q.satellite_table().splitlines()) == 1 + g.sats.size
    assert q.to_dict()["systems"]["G"]["observations"] == g.total_obs
    # a gap in the file lowers the completeness
    gap = obs.select(end="2024-04-09T01:00:00")
    assert quality_check(gap).n_expected == 121
    # the combinations are free of geometry: constant along an arc up to multipath
    sig = select_signals(obs, "G", require_phase=True)
    mp1, _ = multipath_combinations(sig.code, sig.phase, sig.freq)
    col = np.argmax(np.isfinite(mp1).sum(axis=0))
    v = mp1[:, col][np.isfinite(mp1[:, col])]
    assert np.std(np.diff(v)) < 1.0


def test_spp_pdop_limit(data, obs):
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    sub = obs.select(interval=900)
    ok = spp(sub, BroadcastEphemeris(nav), nav, SPPConfig(systems="G"))
    none = spp(sub, BroadcastEphemeris(nav), nav, SPPConfig(systems="G", max_pdop=0.5))
    assert ok.valid.all() and not none.valid.any()


def test_plots(data, zimm_ref, tmp_path):
    pytest.importorskip("matplotlib")
    from pygnsslab import plot

    files = {k: data / v for k, v in PRODUCTS.items()}
    sol = pipeline.ppp_files(data / OBS, config=PPPConfig(mode="kinematic", interval=120.0), **files)
    for name, fn in (
        ("pos.png", lambda p: plot.position_series(sol, zimm_ref, p)),
        ("pos_own.png", lambda p: plot.position_series(sol, None, p, theme="dark")),
        ("res.png", lambda p: plot.residuals(sol, "phase", p)),
        ("code.png", lambda p: plot.residuals(sol, "code", p)),
        ("sky.png", lambda p: plot.skyplot(sol, p)),
        ("ztd.png", lambda p: plot.troposphere(sol, p)),
        ("report.png", lambda p: plot.report(sol, zimm_ref, p)),
        ("report.svg", lambda p: plot.report(sol, zimm_ref, p, theme="dark")),
    ):
        fig = fn(tmp_path / name)
        assert (tmp_path / name).stat().st_size > 5000, name
        assert len(fig.axes) >= 1
    # the three position panels carry the data of the solution
    fig = plot.position_series(sol, zimm_ref)
    line = fig.axes[2].lines[-1]
    assert len(line.get_ydata()) == sol.epochs.size
    # code-only solutions get a report too, but no residual plot
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    s = spp(io.read_rinex_obs(data / OBS).select(interval=300), BroadcastEphemeris(nav), nav, SPPConfig(systems="G"))
    plot.report(s, zimm_ref, tmp_path / "spp.png")
    assert (tmp_path / "spp.png").stat().st_size > 5000
    with pytest.raises(ValueError):
        plot.residuals(s)
    with pytest.raises(ValueError):
        plot.skyplot(s)


def test_spp_with_ionex(data, obs, zimm_ref):
    """Single-frequency SPP: a global ionosphere map removes the height bias."""
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    gim = io.read_ionex(data / "COD0OPSFIN_20241000000_GIM_sample.INX.gz")     # maps 00-02 UT
    sub = obs.select(end="2024-04-09T02:00:00", interval=300)
    brd = BroadcastEphemeris(nav)
    none = spp(sub, brd, nav, SPPConfig(systems="G", ionosphere="none", bands={"G": ("1",)}))
    with_map = spp(sub, brd, nav, SPPConfig(systems="G", ionosphere="ionex"), ionex=gim)
    up_none = _enu(none.mean_position(), zimm_ref)[2]
    up_map = _enu(with_map.mean_position(), zimm_ref)[2]
    assert with_map.info["signals"]["G"] == (("1",), "ionex")
    assert up_none > 1.5 and abs(up_map) < abs(up_none) / 2
    assert np.linalg.norm(_enu(with_map.mean_position(), zimm_ref)) < 2.5
    with pytest.raises(ValueError):
        spp(sub, brd, nav, SPPConfig(ionosphere="ionex"))
    with pytest.raises(ValueError):
        spp(sub, brd, nav, SPPConfig(ionosphere="nonsense"))
    # through the pipeline with a file path
    sol = pipeline.spp_files(sub, nav, SPPConfig(systems="G", ionosphere="ionex"),
                             ionex=data / "COD0OPSFIN_20241000000_GIM_sample.INX.gz")
    assert np.allclose(sol.xyz, with_map.xyz, equal_nan=True)


def test_slips_in_sparse_data_with_an_active_ionosphere():
    """The delay changes by decimetres between two epochs, and its rate as well:
    no new arc; a slip is still found."""
    lam = 299792458.0 / np.array([1575.42e6, 1227.60e6])
    freq = np.tile(299792458.0 / lam, (3, 1))
    rng = np.random.default_rng(3)
    for step, look_ahead, change in ((300, True, 9.0), (120, True, 18.0), (30, False, 18.0)):
        t = np.arange(0, 5 * 3600 + 1, step)
        epochs = np.datetime64("2024-10-15", "ns") + t * np.timedelta64(1, "s")
        x = (t[:, None] - 9000.0) / 9000.0 + np.array([-0.2, 0.0, 0.2])
        iono = 6.0 + change * x ** 2 + 0.8 * np.sin(t[:, None] / 700.0)                        # on L1 [m]
        gamma = np.array([1.0, (freq[0, 0] / freq[0, 1]) ** 2])
        phase = 2.2e7 - iono[..., None] * gamma + rng.normal(0, 0.002, (t.size, 3, 2))
        code = 2.2e7 + iono[..., None] * gamma + rng.normal(0, 0.2, (t.size, 3, 2))
        none = np.zeros(phase.shape, dtype=int)
        assert (SlipConfig().gf_look_ahead < step) == look_ahead
        slip, usable = detect_cycle_slips(epochs, code, phase, none, freq)
        assert slip.sum() == 3 and usable.all()
        old, lost = detect_cycle_slips(epochs, code, phase, none, freq, SlipConfig(gf_look_ahead=np.inf))
        if look_ahead:
            assert old.sum() > 10 and not lost.all()
        else:
            assert np.array_equal(slip, old) and np.array_equal(usable, lost)
        # a slip in the middle, at the second epoch and at the last one
        for k in (t.size // 2, 1, t.size - 1):
            jump = phase.copy()
            jump[k:, 1] += np.array([9, 5]) * lam
            got, _ = detect_cycle_slips(epochs, code, jump, none, freq)
            assert got[k, 1] and not got[1:, [0, 2]].any()


def test_sparse_data_keeps_arcs(data, zimm_ref, obs):
    """Five-minute data: the gap limit of the cycle slip detector follows
    the sampling interval instead of starting a new arc at every epoch."""
    from pygnsslab.preprocess.cycle_slip import effective_max_gap

    sparse = obs.select(interval=300.0)
    assert effective_max_gap(obs.epochs) == 180.0 and effective_max_gap(sparse.epochs) == 750.0
    sig = select_signals(sparse, "G", require_phase=True)
    slip, usable = detect_cycle_slips(sparse.epochs, sig.code, sig.phase, sig.lli, sig.freq)
    assert usable.sum() > 0.9 * np.isfinite(sig.phase).all(axis=2).sum()
    assert slip.sum() < 3 * sig.n_sats
    files = {k: data / v for k, v in PRODUCTS.items()}
    sol = pipeline.ppp_files(data / OBS, config=PPPConfig(interval=300.0), **files)
    assert sol.valid.sum() == 36
    assert np.linalg.norm(sol.final_xyz - zimm_ref) < 0.06


def test_decimation_of_unsteered_receiver_clock():
    """u-blox style epochs 10 ms before the full second."""
    from pygnsslab.io.rinex_obs import decimation_mask

    t = np.datetime64("2022-11-05T09:26:00.390", "ns") + np.arange(60) * np.timedelta64(200, "ms")
    m = decimation_mask(t, 1.0)
    kept = t[m]
    assert kept.size == 12
    assert np.all((kept.astype("datetime64[ms]").astype(np.int64) % 1000) == 990)
    assert decimation_mask(t, 5.0).sum() == 2
    # aligned data: exact multiples only, gaps are not filled with neighbours
    a = np.datetime64("2024-04-09T00:00:00", "ns") + np.arange(0, 600, 30) * np.timedelta64(1, "s")
    a = np.delete(a, 4)                         # 00:02:00 missing
    assert decimation_mask(a, 60).sum() == 9
    assert decimation_mask(a[:0], 60).size == 0


def test_interpolation_with_receiver_clock():
    from pygnsslab.positioning.solution import PositionSolution

    t = np.datetime64("2022-11-05T09:00:00.990", "ns") + np.arange(20) * np.timedelta64(1, "s")
    sol = PositionSolution(t, "ppp-kinematic")
    clock_s = -0.0091                           # receiver clock 9.1 ms behind GPS time
    true_t = (t - np.timedelta64(int(clock_s * 1e9), "ns")).astype(np.int64) / 1e9
    v = np.array([20.0, -5.0, 1.0])            # m/s
    sol.xyz = np.array([4.0e6, 3.0e6, 4.0e6]) + (true_t - true_t[0])[:, None] * v
    sol.clock = {"G": np.full(t.size, clock_s * 299792458.0)}
    sol.info["systems"] = "G"
    assert np.all(sol.reception_epochs() - t == np.timedelta64(9100000, "ns"))
    query = np.datetime64("2022-11-05T09:00:05.250", "ns")
    expect = sol.xyz[0] + ((query.astype(np.int64) / 1e9) - true_t[0]) * v
    got = sol.interpolate(query)[0]
    assert np.linalg.norm(got - expect) < 1e-4
    naive = sol.interpolate(query, correct_clock=False)[0]
    assert abs(np.linalg.norm(naive - expect) - 0.0091 * np.linalg.norm(v)) < 1e-4
    # outside the solution and in gaps: NaN
    sol.xyz[10:12] = np.nan
    far = np.array(["2022-11-05T08:00:00", "2022-11-05T09:00:11.5", "2022-11-05T09:00:03"], dtype="datetime64[ns]")
    out = sol.interpolate(far)
    assert np.isnan(out[0]).all() and np.isnan(out[1]).all() and np.isfinite(out[2]).all()
    assert np.isfinite(sol.interpolate(far[1], max_gap=5.0)).all()


def test_ppp_says_which_constellation_is_left_out(data):
    """The sample of the products contains GPS only."""
    from pygnsslab import io, pipeline
    from pygnsslab.positioning.ppp import PPPConfig, ppp

    obs = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T00:20:00")
    p = pipeline.load_products(data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz")
    gps = obs.systems["G"]
    other = type(gps)("E", gps.codes, np.char.replace(np.asarray(gps.sats).astype(str), "G", "E"), gps.epoch_idx, gps.sat_idx, gps.values, gps.lli, gps.ssi)
    obs.systems = {"G": gps, "E": other}
    with pytest.warns(UserWarning, match="not used: Galileo"):
        sol = ppp(obs, p.ephemeris, config=PPPConfig(systems="GE"))
    assert sol.info["systems"] == "G"
