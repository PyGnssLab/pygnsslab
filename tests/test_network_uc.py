"""Network RTK corrections (VRS, FKP, MAC) and the uncombined PPP engine."""

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic, enu_to_ecef
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.network import (
    NetworkConfig, NetworkCorrections, _hold_integers, _inside, _to_pivot, corrected_master,
    network_corrections, restrict_signals, virtual_station,
)
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.positioning.relative import RelativeConfig, relative

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
OBS2 = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
NAV = "brdc1000.24n.gz"
CODE = dict(
    sp3="COD0OPSFIN_20241000000_ORB_sample.SP3.gz",
    clk="COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
    antex="igs20_sample.atx.gz",
    bias="COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
    erp="COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    attitude="COD0OPSFIN_20241000000_ATT_sample.OBX.gz",
    satellite_antex="igs20_2309_satellites_sample.atx.gz",
)
GIM = "COD0OPSFIN_20241000000_GIM_sample.INX.gz"


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


# ---------------------------------------------------------------------------
# network corrections: interpolation
# ---------------------------------------------------------------------------

def _plane_network(n_ep=3, gradient=(2e-7, -1e-7)):
    """A synthetic network whose errors are a plane through the master."""
    master = np.array([4331296.8, 567556.2, 4633134.2])
    lat, lon, _ = ecef_to_geodetic(master)
    offsets = np.array([[40e3, 10e3], [-30e3, 35e3], [-20e3, -40e3], [35e3, -30e3]])
    xyz = np.array([master + enu_to_ecef(np.array([e, n, 0.0]), lat, lon) for e, n in offsets])
    sats = np.array(["G01", "G02", "E11"])
    freq = np.array([[1575.42e6, 1227.60e6]] * 2 + [[1575.42e6, 1176.45e6]])
    values = np.zeros((len(offsets), n_ep, sats.size, 2))
    for i, (e, n) in enumerate(offsets):
        for j in range(sats.size):
            values[i, :, j, :] = (j + 1) * (gradient[0] * e + gradient[1] * n)
    epochs = np.datetime64("2024-04-09T00:00:00") + np.arange(n_ep) * np.timedelta64(30, "s")
    nc = NetworkCorrections("MAST", master, ["A", "B", "C", "D"], xyz, epochs, sats,
                            {"G": ("1", "2"), "E": ("1", "5")}, freq, values)
    return nc, master, (lat, lon)


def test_interpolation_reproduces_a_plane():
    nc, master, (lat, lon) = _plane_network()
    user = master + enu_to_ecef(np.array([5e3, 3e3, 0.0]), lat, lon)
    want = np.array([1.0, 2.0, 3.0]) * (2e-7 * 5e3 - 1e-7 * 3e3)
    for method in ("vrs", "fkp", "mac"):
        c = nc.at(user, method)
        assert c.shape == (3, 3, 2)
        assert np.allclose(c[..., 0], want[None, :], atol=1e-9), method
    tri = nc.triangle(user)
    assert tri is not None and len(tri) == 2
    g = nc.gradients()
    assert np.allclose(g[0, 0, 0], [2e-7, -1e-7], atol=1e-12)
    with pytest.raises(ValueError):
        nc.at(user, "xyz")


def test_no_extrapolation_outside_the_network():
    nc, master, (lat, lon) = _plane_network()
    far = master + enu_to_ecef(np.array([200e3, 0.0, 0.0]), lat, lon)
    for method in ("vrs", "fkp", "mac"):
        assert np.isnan(nc.at(far, method)).all()
    # a station without values at an epoch: the others still span the user
    nc.values[0, 1] = np.nan
    user = master + enu_to_ecef(np.array([-5e3, 3e3, 0.0]), lat, lon)
    c = nc.at(user, "vrs")
    assert np.isfinite(c[1]).all()
    assert _inside(np.array([[0, 0], [10, 0], [0, 10.0]]) * 1e3, np.array([2e3, 2e3]))
    assert not _inside(np.array([[0, 0], [10, 0], [0, 10.0]]) * 1e3, np.array([9e3, 9e3]))


def test_dispersive_split():
    nc, _, _ = _plane_network()
    mu2 = (nc.freq[:, 0] / nc.freq[:, 1]) ** 2
    nd, ion = 0.03, 0.12
    phase = np.stack([np.full(3, nd - ion), nd - mu2 * ion], axis=-1)[None]
    got_nd, got_ion = nc.split(phase)
    assert np.allclose(got_nd, nd) and np.allclose(got_ion, ion)
    code = nc.code_corrections(phase)
    assert np.allclose(code[..., 0], nd + ion) and np.allclose(code[..., 1], nd + mu2 * ion)


def test_pivot_removes_station_terms():
    rng = np.random.default_rng(1)
    v = rng.normal(size=(3, 4, 5, 2)) * 0.02
    station_term = np.array([1.5, -2.0, 7.0])[:, None, None, None]
    sats = np.array(["G01", "G02", "G03", "E01", "E02"])
    a, b = v + station_term, v.copy()
    a[1, 2, 0] = np.nan
    b[1, 2, 0] = np.nan
    _to_pivot(a, sats)
    _to_pivot(b, sats)
    assert np.allclose(a, b, equal_nan=True)


def test_integers_held_after_confirmation():
    n_ep, lam = 40, 0.19
    omc = np.zeros((n_ep, 3, 1))
    omc[:, 1, 0] = 2 * lam + 0.01           # satellite 1: two cycles more than satellite 0
    omc[:, 2, 0] = -3 * lam
    arcs = np.zeros((n_ep, 3, 1), dtype=np.int64)
    amb = np.full((n_ep, 3, 1), np.nan)
    amb[5:20, :, 0] = np.array([0.0, 2 * lam, -3 * lam]) + 0.4   # common float part
    out = _hold_integers(omc, amb, arcs, np.full((3, 1), lam), ["G", "G", "G"], confirm=10)
    assert np.isnan(out[:14]).all()                  # not yet confirmed
    assert np.isfinite(out[14:]).all()               # then held, also after the fixes stop
    d = out[:, 1, 0] - out[:, 0, 0]
    assert np.allclose(d[14:], 0.01)
    # a contradicting integer prevents the link
    amb[12, 1, 0] += lam
    out = _hold_integers(omc, amb, arcs, np.full((3, 1), lam), ["G", "G", "G"], confirm=10)
    assert np.isnan(out[:, 1, 0]).all()


# ---------------------------------------------------------------------------
# network corrections from data: ZIMM and ZIM2 (19 m apart)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def short_network(data, zimm_ref, zim2_ref):
    sig = {"G": ["C1C", "L1C", "C2W", "L2W"]}
    master = restrict_signals(io.read_rinex_obs(data / OBS), sig)
    aux = restrict_signals(io.read_rinex_obs(data / OBS2), sig)
    eph = BroadcastEphemeris(io.read_rinex_nav(data / NAV))
    atx = io.read_antex(data / CODE["antex"])
    cfg = NetworkConfig(systems="G", bands={"G": ("1", "2")})
    nc = network_corrections(master, {"ZIM2": aux}, {"ZIMM": zimm_ref, "ZIM2": zim2_ref}, eph, atx, None, cfg)
    return nc, master, aux, eph, atx


def test_restrict_signals(short_network):
    _, master, aux, _, _ = short_network
    assert set(master.systems) == {"G"} and set(master.systems["G"].codes) <= {"C1C", "L1C", "C2W", "L2W"}


def test_restrict_signals_with_strength(zimm):
    codes = {"G": ["C1C", "L1C"]}
    assert set(restrict_signals(zimm, codes).systems["G"].codes) == {"C1C", "L1C"}
    kept = restrict_signals(zimm, codes, strength=True).systems["G"]
    assert set(kept.codes) == {"C1C", "L1C"} | ({"S1C"} & set(zimm.systems["G"].codes))


def test_network_corrections_short_baseline(short_network):
    nc, *_ = short_network
    assert nc.stations == ["ZIM2"] and nc.values.shape[0] == 1
    st = nc.info["baselines"]["ZIM2"]
    assert abs(st["length_km"] - 0.0188) < 1e-3 and st["fixed_fraction"] > 0.7
    v = nc.values[0]
    ok = np.isfinite(v)
    assert ok.any()
    # 19 m: no atmosphere left, only noise and multipath
    assert np.percentile(np.abs(v[ok]), 95) < 0.015


def test_virtual_and_corrected_master(short_network, zimm_ref, zim2_ref):
    nc, master, aux, eph, atx = short_network
    # a virtual station at ZIM2 needs the network to span it: with one
    # auxiliary station no interpolation is possible, so no satellite is left
    vrs = virtual_station(master, nc, zim2_ref, eph, atx)
    assert vrs.header.marker_name == "VRS0"
    assert np.allclose(vrs.header.approx_position, zim2_ref)
    assert not np.isfinite(vrs.systems["G"].values).any()
    fkp = corrected_master(master, nc, zim2_ref, "fkp")
    assert not np.isfinite(fkp.systems["G"].values).any()


def test_relative_records_ambiguities(data, zimm_ref):
    sig = {"G": ["C1C", "L1C", "C2W", "L2W"]}
    base = restrict_signals(io.read_rinex_obs(data / OBS), sig)
    rover = restrict_signals(io.read_rinex_obs(data / OBS2), sig)
    eph = BroadcastEphemeris(io.read_rinex_nav(data / NAV))
    sol = relative(rover, base, eph, zimm_ref, io.read_antex(data / CODE["antex"]),
                   RelativeConfig(mode="static", record_ambiguities=True))
    omc, amb, arcs = sol.extra["phase_omc"], sol.extra["ambiguities"], sol.extra["arcs"]
    assert omc.shape == amb.shape == arcs.shape == (sol.epochs.size, sol.info["satellites"].size, 2)
    fixed = np.isfinite(amb)
    assert fixed.sum() > 0.5 * np.isfinite(omc).sum() and np.all(np.isfinite(omc[fixed]))
    assert (arcs[np.isfinite(omc)] >= 1).all()


def test_iono_sigma_floor_switches_estimation_on(data, zimm_ref):
    eph = BroadcastEphemeris(io.read_rinex_nav(data / NAV))
    rover, base = io.read_rinex_obs(data / OBS2), io.read_rinex_obs(data / OBS)
    sol = relative(rover, base, eph, zimm_ref, io.read_antex(data / CODE["antex"]),
                   RelativeConfig(iono_sigma_ppm=0.0, iono_sigma_floor=0.02))
    assert sol.info["estimate_ionosphere"]


# ---------------------------------------------------------------------------
# uncombined PPP
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def products(data):
    f = {k: data / v for k, v in CODE.items()}
    return pipeline.load_products([f["sp3"]], f["clk"], f["antex"], f["bias"], f["erp"], f["attitude"], f["satellite_antex"])


@pytest.fixture(scope="module")
def zimm(data):
    return io.read_rinex_obs(data / OBS)


def test_uc_ppp_static(products, zimm, zimm_ref):
    P = products
    cfg = UCPPPConfig(systems="G", mode="static", frequencies=2)
    sol = ppp_uc(zimm, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude)
    assert sol.kind == "ppp-uc-static" and sol.info["frequencies"] == {"G": ("1", "2")}
    d = _enu(sol.final_xyz, zimm_ref)
    assert np.all(np.abs(d[:2]) < 0.02) and abs(d[2]) < 0.05
    ar = sol.info["ambiguity_resolution"]
    assert ar["groups"] == ["G:L1C", "G:L2W"] and ar["fix_rate"] > 0.5


def test_uc_ppp_kinematic_with_map(products, zimm, zimm_ref, data):
    P = products
    gim = io.read_ionex(data / GIM)
    out = {}
    for name, ionex in (("plain", None), ("map", gim)):
        cfg = UCPPPConfig(systems="G", mode="kinematic", frequencies=2)
        sol = ppp_uc(zimm, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude, ionex=ionex)
        fixed = sol.extra["fixed"]
        e = _enu(sol.xyz, zimm_ref)
        assert 0.5 < fixed.mean() < 1.0 and not fixed[:10].any()
        assert np.sqrt(np.mean(e[fixed][:, :2] ** 2)) < 0.01
        out[name] = sol
    assert out["map"].info["ionosphere_map"] and not out["plain"].info["ionosphere_map"]
    # the map changes the float solution of the first epochs
    a, b = out["plain"].info["float_xyz"][:5], out["map"].info["float_xyz"][:5]
    assert np.abs(a - b).max() > 1e-4


def test_uc_ppp_without_ambiguity_resolution(products, zimm, zimm_ref):
    P = products
    cfg = UCPPPConfig(systems="G", mode="static", frequencies=2, ambiguity_resolution=False)
    sol = ppp_uc(zimm, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude)
    assert "fixed" not in sol.extra
    assert np.linalg.norm(_enu(sol.final_xyz, zimm_ref)) < 0.1
    with pytest.raises(ValueError):
        ppp_uc(zimm, P.ephemeris, config=UCPPPConfig(mode="moving"))


# ---------------------------------------------------------------------------
# uncombined PPP: ocean loading and gradients
# ---------------------------------------------------------------------------

def _blq_record():
    """Large loading: M2 and K1, radial, west, south."""
    amp, pha = np.zeros((3, 11)), np.zeros((3, 11))
    amp[:, 0], amp[:, 4] = (0.040, 0.010, 0.012), (0.012, 0.002, 0.003)
    pha[:, 0], pha[:, 4] = (100.0, 40.0, -30.0), (-60.0, 10.0, 80.0)
    return {"amplitude": amp, "phase": pha}


def test_uc_ppp_ocean_loading_moves_the_position(products, zimm, zimm_ref):
    from pygnsslab.models import tides

    P, blq = products, _blq_record()
    out = {}
    for name, rec, use in (("plain", None, True), ("loading", blq, True), ("off", blq, False)):
        cfg = UCPPPConfig(systems="G", mode="kinematic", frequencies=2, ocean_loading=use)
        out[name] = ppp_uc(zimm, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, attitude=P.attitude, blq=rec)
        assert out[name].info["ocean_loading"] == (name == "loading")
    assert np.array_equal(out["off"].xyz, out["plain"].xyz, equal_nan=True)
    # what is not modelled goes into the position of the epoch
    fixed = out["plain"].extra["fixed"] & out["loading"].extra["fixed"]
    k = np.where(fixed)[0][::10]
    want = np.array([tides.ocean_loading(zimm_ref, zimm.epochs[i], blq["amplitude"], blq["phase"]) for i in k])
    got = out["plain"].xyz[k] - out["loading"].xyz[k]
    assert k.size > 10 and np.abs(want).max() > 0.02 and np.abs(got - want).max() < 0.002


def test_uc_ppp_estimates_gradients(products, zimm):
    """A gradient added to the observations is found again."""
    from pygnsslab.models.troposphere import gradient_mapping

    P = products
    cfg = UCPPPConfig(systems="G", mode="static", frequencies=2, estimate_gradients=True, gradient_sigma=0.01)
    run = lambda obs, c: ppp_uc(obs, P.ephemeris, P.antex, P.bias, P.erp, config=c, attitude=P.attitude)  # noqa: E731
    base = run(zimm, cfg)
    assert base.info["gradients"] and np.isfinite(base.extra["gradient_north"][base.valid]).all()
    north, east = 0.003, -0.002
    obs = zimm.select()
    s = obs.systems["G"]
    s.values = s.values.copy()
    rec = base.residuals
    col = {str(v): j for j, v in enumerate(rec["satellites"])}
    j = np.array([col.get(str(v), -1) for v in np.asarray(s.sats)[s.sat_idx]])
    el, az = rec["elevation"][s.epoch_idx, j], rec["azimuth"][s.epoch_idx, j]
    delay = np.nan_to_num(np.where(j >= 0, gradient_mapping(el) * (north * np.cos(az) + east * np.sin(az)), 0.0))
    for c, f in (("1", 1575.42e6), ("2", 1227.60e6)):
        for code in s.codes:
            if code[1] == c and code[0] in "CL":
                s.values[:, s.codes.index(code)] += delay / (299792458.0 / f if code[0] == "L" else 1.0)
    moved = run(obs, cfg)
    assert abs(moved.extra["gradient_north"][-1] - base.extra["gradient_north"][-1] - north) < 0.0004
    assert abs(moved.extra["gradient_east"][-1] - base.extra["gradient_east"][-1] - east) < 0.0004
    assert np.linalg.norm(moved.final_xyz - base.final_xyz) < 0.003
    # without the parameters the position takes up a part of it
    plain = UCPPPConfig(systems="G", mode="static", frequencies=2)
    a, b = run(zimm, plain), run(obs, plain)
    assert "gradient_north" not in a.extra and np.linalg.norm(b.final_xyz - a.final_xyz) > 0.004
