"""Relative (baseline) positioning."""

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.ambiguity import ARConfig, Resolver
from pygnsslab.positioning.ppp import _rts_smooth
from pygnsslab.positioning.relative import RelativeConfig, relative

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
NAV = "brdc1000.24n.gz"
ANTEX = "igs20_sample.atx.gz"


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


def _rms(x):
    return np.sqrt(np.nanmean(np.asarray(x) ** 2, axis=0))


@pytest.fixture(scope="module")
def inputs(data):
    nav = io.read_rinex_nav(data / NAV)
    return dict(
        rover=io.read_rinex_obs(data / ROVER), base=io.read_rinex_obs(data / BASE),
        eph=BroadcastEphemeris(nav), antex=io.read_antex(data / ANTEX),
    )


def _run(inputs, base_position, **kw):
    return relative(inputs["rover"], inputs["base"], inputs["eph"], base_position, inputs["antex"], RelativeConfig(**kw))


def test_static_baseline(inputs, zimm_ref, zim2_ref):
    sol = _run(inputs, zimm_ref)
    assert sol.kind == "relative-static" and sol.valid.all() and sol.epochs.size == 360
    assert sol.info["station"] == "ZIM2" and sol.info["base_station"] == "ZIMM"
    assert sol.info["antennas"] == {"rover": "TRM59800.00     NONE", "base": "TRM29659.00     NONE"}
    assert not sol.info["estimate_ionosphere"] and not sol.info["estimate_troposphere"]
    ar = sol.info["ambiguity_resolution"]
    fixed = sol.extra["fixed"].astype(bool)
    # dual-frequency data on a short baseline: fixed from the first epoch on
    assert ar["groups"] == ["G:L1C", "G:L2W"] and fixed.all() and ar["fix_rate"] == 1.0
    assert np.all(sol.extra["n_fixed"] >= 4)
    e = _enu(sol.xyz, zim2_ref)
    assert np.all(_rms(e) < [0.0015, 0.0015, 0.003])
    assert np.abs(e[:, :2]).max() < 0.005 and np.abs(e[:, 2]).max() < 0.012
    # the float solution converges slowly, as in PPP
    assert _rms(_enu(sol.info["float_xyz"], zim2_ref))[0] > 0.01
    # final coordinates: all arcs fixed together
    assert sol.info["final_fixed"]
    d = _enu(sol.final_xyz, zim2_ref)
    assert np.all(np.abs(d) < [0.0015, 0.0015, 0.003])
    final = sol.info["final_ambiguities"]
    assert final["fixed"] == final["candidates"] > 2 * (sol.n_sat[-1] - 1)
    assert np.allclose(sol.info["baseline"], sol.final_xyz - zimm_ref)
    assert sol.info["baseline_length"] == pytest.approx(np.linalg.norm(zim2_ref - zimm_ref), abs=0.002)
    text = sol.summary(zim2_ref)
    assert "baseline from ZIMM" in text and "length 18.76" in text and "final position fixed" in text


def test_kinematic_baseline(inputs, zimm_ref, zim2_ref):
    sol = _run(inputs, zimm_ref, mode="kinematic")
    fixed = sol.extra["fixed"].astype(bool)
    # the code is weighted down in kinematic mode: fixed from the second epoch on
    assert sol.kind == "relative-kinematic" and fixed[1:].all() and sol.final_xyz is None
    e = _enu(sol.xyz, zim2_ref)[fixed]
    assert np.all(_rms(e) < [0.003, 0.003, 0.007])
    sol = _run(inputs, zimm_ref, mode="kinematic", code_sigma=0.3)
    fixed = sol.extra["fixed"].astype(bool)
    assert fixed.all()
    e = _enu(sol.xyz, zim2_ref)
    assert np.all(_rms(e) < [0.003, 0.003, 0.007])
    assert np.linalg.norm(e[:, :2], axis=1).max() < 0.012
    assert np.all(_rms(_enu(sol.info["float_xyz"], zim2_ref)) > 3 * _rms(e))
    assert np.linalg.norm(sol.info["baseline"]) == pytest.approx(18.768, abs=0.003)
    # random-walk position instead of independent epochs
    walk = _run(inputs, zimm_ref, mode="kinematic", kinematic_noise=0.001)
    wf = walk.extra["fixed"].astype(bool)
    assert wf.mean() > 0.98
    assert np.all(_rms(_enu(walk.xyz, zim2_ref)[wf]) < [0.003, 0.003, 0.007])


def test_baseline_options(inputs, zimm_ref, zim2_ref):
    ref = _run(inputs, zimm_ref).final_xyz
    # float only
    flt = _run(inputs, zimm_ref, ambiguity_resolution=False)
    assert "fixed" not in flt.extra and "ambiguity_resolution" not in flt.info
    assert np.linalg.norm(flt.final_xyz - zim2_ref) < 0.03
    # the atmospheric parameters hardly change a short baseline
    atm = _run(inputs, zimm_ref, estimate_ionosphere=True, estimate_troposphere=True)
    assert atm.info["estimate_ionosphere"] and atm.info["estimate_troposphere"] and atm.info["final_fixed"]
    assert np.linalg.norm(atm.final_xyz - ref) < 0.004
    assert atm.extra["fixed"].astype(bool).mean() > 0.95
    # decimated data, higher elevation mask
    dec = _run(inputs, zimm_ref, interval=300.0, elevation_mask=15.0)
    assert dec.epochs.size == 36 and np.linalg.norm(dec.final_xyz - ref) < 0.003
    # without antenna calibrations the type difference shows in the height
    noatx = relative(inputs["rover"], inputs["base"], inputs["eph"], zimm_ref, None, RelativeConfig())
    assert noatx.info["antennas"] == {"rover": None, "base": None}
    assert np.linalg.norm(noatx.final_xyz - ref) < 0.01
    # roles exchanged: the same baseline with the opposite sign
    back = relative(inputs["base"], inputs["rover"], inputs["eph"], zim2_ref, inputs["antex"], RelativeConfig())
    assert np.linalg.norm(back.final_xyz - zimm_ref) < 0.003
    assert np.allclose(back.info["baseline"], -(ref - zimm_ref), atol=0.003)
    with pytest.raises(ValueError):
        _run(inputs, zimm_ref, mode="rtk")


def test_baseline_base_position_from_header(inputs, zimm_ref, zim2_ref):
    """Without coordinates the approximate header position of the base is
    held fixed: the baseline vector is still right."""
    sol = relative(inputs["rover"], inputs["base"], inputs["eph"], None, inputs["antex"], RelativeConfig())
    header = inputs["base"].header.approx_position
    assert np.allclose(sol.info["base_position"], header)
    assert np.allclose(sol.info["baseline"], zim2_ref - zimm_ref, atol=0.003)


def test_baseline_with_cycle_slip_and_gap(inputs, zimm_ref, zim2_ref):
    rover = io.read_rinex_obs(inputs["rover"].path)
    g = rover.systems["G"]
    sat = int(np.bincount(g.sat_idx).argmax())                  # a satellite with many epochs
    col = g.codes.index("L1C")
    rows = np.where((g.sat_idx == sat) & (g.epoch_idx >= 150))[0]
    g.values[rows, col] += 3.0                                   # three cycles on L1
    # and no data of the rover at all for four epochs
    gap = (g.epoch_idx >= 200) & (g.epoch_idx < 204)
    g.values[gap] = np.nan
    sol = relative(rover, inputs["base"], inputs["eph"], zimm_ref, inputs["antex"], RelativeConfig(mode="kinematic"))
    fixed = sol.extra["fixed"].astype(bool)
    assert sol.valid.sum() == 356 and fixed[sol.valid].mean() > 0.97
    e = _enu(sol.xyz, zim2_ref)
    assert np.linalg.norm(e[fixed][:, :2], axis=1).max() < 0.015
    assert np.all(_rms(e[fixed]) < [0.003, 0.003, 0.008])


def test_baseline_precise_orbits(data, zimm_ref, zim2_ref):
    a = pipeline.relative_files(
        data / ROVER, data / BASE, nav=data / NAV, base_position=zimm_ref, antex=data / ANTEX,
    )
    b = pipeline.relative_files(
        data / ROVER, data / BASE, sp3=data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz",
        clk=data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz", base_position=zimm_ref, antex=data / ANTEX,
    )
    assert a.info["final_fixed"] and b.info["final_fixed"]
    assert np.linalg.norm(a.final_xyz - b.final_xyz) < 0.001
    assert np.linalg.norm(b.final_xyz - zim2_ref) < 0.003
    with pytest.raises(ValueError):
        pipeline.relative_files(data / ROVER, data / BASE)


def test_baseline_without_common_data(inputs, zimm_ref):
    t0 = inputs["rover"].epochs[0]
    early = inputs["rover"].select(end=t0 + np.timedelta64(600, "s"))
    late = inputs["base"].select(start=t0 + np.timedelta64(3600, "s"))
    with pytest.warns(UserWarning, match="do not overlap"):
        sol = relative(early, late, inputs["eph"], zimm_ref)
    assert sol.epochs.size == 0 and not sol.valid.any()
    # a constellation the receivers do not track
    sol = relative(inputs["rover"], inputs["base"], inputs["eph"], zimm_ref, config=RelativeConfig(systems="E"))
    assert not sol.valid.any() and sol.info["systems"] == ""


def test_resolver_direct_groups():
    """Double differences of two frequencies with their own wavelengths."""
    rng = np.random.default_rng(31)
    n_sat = 7
    lam = np.array([0.1903, 0.2442])
    n_state = 3 + 2 * n_sat
    g = rng.normal(size=(n_state, 3))
    g[:3] *= 0.5
    p = g @ g.T * 0.3 ** 2 + np.eye(n_state) * 0.002 ** 2          # position unknown to decimetres
    integers = rng.integers(-40, 40, (n_sat, 2)).astype(float)
    bias = np.array([0.0437, -0.0911])                               # receiver part per frequency
    truth = np.zeros(n_state)
    truth[:3] = (4.0e6, 5.0e5, 4.5e6)
    truth[3:] = (integers * lam + bias).reshape(-1)
    x = truth + rng.multivariate_normal(np.zeros(n_state), p)
    slots = np.arange(2 * n_sat)
    res = Resolver(ARConfig()).fix_direct(
        x, p, 3 + slots, slots, np.ones(slots.size, dtype=int), slots % 2, np.tile(lam, n_sat),
    )
    assert res is not None and res.n_candidates == 2 * (n_sat - 1) and res.n_fixed == res.n_candidates
    err_fixed, err_float = np.linalg.norm(res.x[:3] - truth[:3]), np.linalg.norm(x[:3] - truth[:3])
    # (the random draws depend on the LAPACK build, so the bounds leave room)
    assert err_fixed < 0.01 and err_fixed < 0.2 * err_float
    # too few satellites
    few = slots[:4]
    assert Resolver(ARConfig()).fix_direct(x, p, 3 + few, few, np.ones(4, dtype=int), few % 2, np.tile(lam, 2)) is None


def test_cli_relative(data, capsys, tmp_path, zimm_ref, zim2_ref):
    csv = tmp_path / "base.csv"
    rc = cli.main([
        "relative", str(data / ROVER), str(data / BASE), "--nav", str(data / NAV), "--antex", str(data / ANTEX),
        "--base-position", *[f"{v:.4f}" for v in zimm_ref], "--ref", *[f"{v:.4f}" for v in zim2_ref],
        "--troposphere", "niell", "--out", str(csv),
    ])
    out = capsys.readouterr().out
    assert rc == 0 and "rover ZIM2   base ZIMM" in out and "ionosphere neglected" in out
    assert "RELATIVE-STATIC solution: 360 of 360" in out and "baseline from ZIMM" in out
    assert "360 epochs fixed (100.0 %), final position fixed" in out
    head = csv.read_text().splitlines()[0].split(",")
    assert {"east", "north", "up", "fixed", "n_fixed", "ratio"} <= set(head)
    rc = cli.main([
        "relative", str(data / ROVER), str(data / BASE), "--nav", str(data / NAV), "--antex", str(data / ANTEX),
        "--base-position", *[f"{v:.4f}" for v in zimm_ref], "--mode", "kinematic", "--float", "--interval", "120",
    ])
    out = capsys.readouterr().out
    assert rc == 0 and "RELATIVE-KINEMATIC solution: 90 of 90" in out and "ambiguity resolution" not in out
    assert cli.main(["relative", "NOPE", "NADA"]) == 2


def test_ionosphere_follows_the_baseline_length(inputs, zimm_ref, zim2_ref):
    """A rover far from the base for a while: the ionospheric parameters are
    switched on, constrained by the current (short) baseline length, so the
    short baseline is still fixed at once."""
    far = zimm_ref + np.array([3000.0, 2000.0, -1500.0])
    sol = relative(
        inputs["rover"], inputs["base"], inputs["eph"], zimm_ref, inputs["antex"],
        # (the troposphere is not estimated: the a priori position is also
        # 1 km lower, which would switch on a relative zenith delay)
        RelativeConfig(mode="kinematic", estimate_ionosphere=True, estimate_troposphere=False),
        initial_position=far,
    )
    assert sol.info["estimate_ionosphere"]
    fixed = sol.extra["fixed"].astype(bool)
    assert fixed[10:].all()             # the first minutes still use the distant a priori position
    assert np.all(_rms(_enu(sol.xyz, zim2_ref)[fixed]) < [0.003, 0.003, 0.007])


def test_smoother_with_decaying_states_equals_batch():
    """Constant, first-order Gauss-Markov and white-noise state against the
    least-squares solution of all epochs together."""
    rng = np.random.default_rng(3)
    n, phi, q, r = 12, 0.7, 0.3, 0.05
    a = rng.normal(size=(n, 4, 3))
    z = rng.normal(size=(n, 4))
    first = 5                                              # the constant starts anew here (a cycle slip)
    x, p = np.zeros(3), np.diag([4.0, 1.0, 9.0])           # constant, decaying, new at every epoch
    store = []
    for k in range(n):
        xp, pp, carried = x.copy(), p.copy(), np.array([k != first and k > 0, k > 0, False])
        if k:
            f = np.diag([1.0, phi, 1.0])
            xp, pp = f @ x, f @ p @ f
            pp[1, 1] += q
        for i, v0 in ((0, 4.0), (2, 9.0)):
            if not carried[i]:
                xp[i], pp[i], pp[:, i] = 0.0, 0.0, 0.0
                pp[i, i] = v0
        gain = pp @ a[k].T @ np.linalg.inv(a[k] @ pp @ a[k].T + r * np.eye(4))
        x, p = xp + gain @ (z[k] - a[k] @ xp), pp - gain @ a[k] @ pp
        store.append((k, np.arange(3), x.copy(), p.copy(), xp, pp, carried, None, np.array([1.0, phi, 1.0])))
    smooth = {k: (xs, ps) for k, _, xs, ps, _ in _rts_smooth(store)}
    # unknowns: two constants, n decaying values, n white ones
    m = 2 + 2 * n
    normal, right = np.zeros((m, m)), np.zeros(m)

    def add(row, value, variance):
        normal[:] += np.outer(row, row) / variance
        right[:] += row * value / variance

    unit = np.eye(m)
    add(unit[0], 0.0, 4.0), add(unit[1], 0.0, 4.0), add(unit[2], 0.0, 1.0)
    for k in range(n):
        idx = [int(k >= first), 2 + k, 2 + n + k]
        add(unit[idx[2]], 0.0, 9.0)
        if k:
            add(unit[2 + k] - phi * unit[1 + k], 0.0, q)
        for i in range(4):
            add(a[k, i] @ unit[idx], z[k, i], r)
    cov = np.linalg.inv(normal)
    best = cov @ right
    for k in range(n):
        idx = [int(k >= first), 2 + k, 2 + n + k]
        assert np.allclose(smooth[k][0], best[idx], atol=1e-9)
        assert np.allclose(smooth[k][1], cov[np.ix_(idx, idx)], atol=1e-9)


def test_smoothed_kinematic_baseline(inputs, zimm_ref, zim2_ref):
    # an ionosphere as on a long baseline, so that the ambiguities take time
    kw = dict(mode="kinematic", estimate_ionosphere=True, iono_sigma_floor=0.05, elevation_mask=15.0)
    part = {k: v.select(end="2024-04-09T01:30:00") if k in ("rover", "base") else v for k, v in inputs.items()}
    forward = _run(part, zimm_ref, **kw)
    smooth = _run(part, zimm_ref, smoothing=True, **kw)
    f, s = forward.extra["fixed"].astype(bool), smooth.extra["fixed"].astype(bool)
    assert "smoothed" not in forward.info and smooth.info["smoothed"]
    # the forward solution is the same
    assert np.array_equal(smooth.info["forward_fixed"], f)
    assert np.allclose(smooth.info["forward_xyz"], forward.info["float_xyz"], atol=1e-9)
    # the beginning gains: later data determine its ambiguities
    assert f[:20].mean() < 0.5 and s[:20].mean() > 0.9 and s.mean() > f.mean()
    assert np.all(_rms(_enu(smooth.info["float_xyz"], zim2_ref)) < 0.8 * _rms(_enu(forward.info["float_xyz"], zim2_ref)))
    assert np.all(_rms(_enu(smooth.xyz, zim2_ref)[s]) < [0.01, 0.01, 0.03])
    # epochs whose position is not determined well enough do not count as fixed
    strict = _run(part, zimm_ref, smoothing=True, smoothing_fix_sigma=1e-5, **kw)
    assert not strict.extra["fixed"].any()
    # without enough memory the forward solution remains
    small = _run(part, zimm_ref, smoothing=True, smoothing_memory_limit=1e4, **kw)
    assert small.info["smoothing_skipped"] and "smoothed" not in small.info
    assert np.allclose(small.xyz, forward.xyz, atol=1e-12, equal_nan=True)
