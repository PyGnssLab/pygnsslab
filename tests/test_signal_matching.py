"""Lenient matching of observed signals to satellite biases, bias-aware
signal selection and ORBEX files without a frame type (GFZ)."""

import gzip

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.io.bias import (
    CODE_EQUIVALENTS, MATCHING_MODES, BiasData, code_substitutes, parse_sinex_bias, phase_substitutes,
)
from pygnsslab.io.orbex import frame_type
from pygnsslab.positioning.ambiguity import ARConfig
from pygnsslab.positioning.observables import SubstitutionLog, bias_priority, select_signals
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

from test_ambiguity import CODE, OBS, _enu


def _bias(entries):
    """BiasData from ``{(sat, obs): value_ns}``."""
    b = BiasData()
    for (sat, obs), v in entries.items():
        b.osb[(sat, obs)] = [(None, None, v, "ns")]
    return b


NS = 0.299792458    # metres per nanosecond


# ---------------------------------------------------------------------------
# substitution tables
# ---------------------------------------------------------------------------

def test_code_substitutes_stay_within_one_signal():
    assert code_substitutes("E", "C1X") == ["C1C", "C1B"]
    assert code_substitutes("E", "C5X") == ["C5Q", "C5I"]
    assert code_substitutes("C", "C2X") == ["C2I", "C2Q"]
    assert code_substitutes("C", "C7Z") == ["C7P", "C7D"]      # B2b, not B2I
    assert code_substitutes("G", "C2L") == ["C2S", "C2X"]
    assert code_substitutes("G", "C1W") == ["C1P", "C1Y"]
    # C/A and P(Y) are different signals: never substituted
    assert code_substitutes("G", "C1C") == []
    assert "C1C" not in code_substitutes("G", "C1W")
    assert code_substitutes("E", "C1A") == []                  # PRS
    assert code_substitutes("R", "C1C") == [] and code_substitutes("R", "C1P") == []
    assert code_substitutes("G", "C9X") == [] and code_substitutes("Z", "C1C") == [] and code_substitutes("G", "") == []
    # every attribute appears in at most one group per band
    for system, bands in CODE_EQUIVALENTS.items():
        for band, groups in bands.items():
            joined = "".join(groups)
            assert len(joined) == len(set(joined)), (system, band)


def test_phase_substitutes_cover_the_band():
    s = phase_substitutes("G", "L1C")
    assert s[:3] == ["L1W", "L1P", "L1Y"] and "L1C" not in s and all(x[:2] == "L1" for x in s)
    # same-signal components first
    assert phase_substitutes("E", "L1X")[:2] == ["L1C", "L1B"]
    assert phase_substitutes("G", "L2W")[:3] == ["L2P", "L2Y", "L2C"]
    assert len(set(phase_substitutes("C", "L2I"))) == len(phase_substitutes("C", "L2I"))
    assert phase_substitutes("G", "L1") == []


# ---------------------------------------------------------------------------
# lookups
# ---------------------------------------------------------------------------

def test_lookup_strict_and_lenient():
    b = _bias({("G05", "C1W"): -4.0, ("G05", "L1W"): 0.8, ("E11", "C1C"): 2.0, ("E11", "L1C"): 0.1,
               ("G05", "C2W"): 1.0})
    # exact match: identical in both modes
    for m in MATCHING_MODES:
        assert b.find_code_osb("G05", "C1W", matching=m) == (pytest.approx(-4.0 * NS), "C1W")
    # phase: another tracking mode of the band
    assert b.phase_osb("G05", "L1C") is None
    assert b.find_phase_osb("G05", "L1C", matching="lenient") == (pytest.approx(0.8 * NS), "L1W")
    assert b.find_phase_osb("G05", "L2W", matching="lenient") == (None, None)       # other band
    # code: only the same signal
    assert b.code_osb("G05", "C1C", matching="lenient") is None                       # C/A vs P(Y)
    assert b.code_osb("G05", "C1Y", matching="lenient") == pytest.approx(-4.0 * NS)
    assert b.code_osb("E11", "C1X") is None
    assert b.find_code_osb("E11", "C1X", matching="lenient") == (pytest.approx(2.0 * NS), "C1C")
    assert b.code_osb("E12", "C1X", matching="lenient") is None                      # other satellite
    with pytest.raises(ValueError):
        b.code_osb("G05", "C1W", matching="loose")
    with pytest.raises(ValueError):
        b.find_phase_osb("G05", "L1W", matching="")
    # the exact value wins over a substitute
    b2 = _bias({("E11", "C1C"): 2.0, ("E11", "C1X"): 2.5})
    assert b2.code_osb("E11", "C1X", matching="lenient") == pytest.approx(2.5 * NS)


def test_phase_biases_in_cycles():
    b = _bias({("G05", "L1C"): 0.5, ("R01", "L1C"): 0.5, ("G05", "C1C"): 2.0})
    for key in (("G05", "L1C"), ("R01", "L1C")):
        b.osb[key] = [(*e[:3], "cyc") for e in b.osb[key]]
    assert b.phase_osb("G05", "L1C") == pytest.approx(0.5 * 299792458.0 / 1575.42e6)
    assert b.phase_osb("R01", "L1C") is None                                         # the wavelength is not known
    t = np.datetime64("2026-01-01", "ns")
    b.osb["G05", "L1C"] = [(t, t + np.timedelta64(1, "h"), 0.5, "cyc"), (t + np.timedelta64(1, "h"), t + np.timedelta64(2, "h"), 1.0, "cyc")]
    series = b.phase_osb_series("G05", "L1C", t + np.array([10, 70]) * np.timedelta64(1, "m"))
    assert np.allclose(series, np.array([0.5, 1.0]) * 0.190293673, atol=1e-9)


def test_lenient_lookup_on_a_real_file(data):
    b = io.read_bias(data / CODE["bias"])
    # CODE publishes identical phase OSBs for all tracking modes of a band
    for sat in ("G05", "G12", "G25"):
        v = {o: b.phase_osb(sat, o) for o in ("L1C", "L1W", "L1L", "L1X")}
        assert len({round(x, 9) for x in v.values()}) == 1
        assert b.phase_osb(sat, "L1P") is None
        assert b.find_phase_osb(sat, "L1P", matching="lenient") == (v["L1W"], "L1W")
        # but different code OSBs for C/A and P(Y)
        assert abs(b.code_osb(sat, "C1C") - b.code_osb(sat, "C1W")) > 0.01


def test_code_attributes_and_signal_priority():
    jax_like = _bias({("G01", "C1C"): 1.0, ("G01", "C5Q"): 1.0, ("G02", "C1C"): 1.0, ("E01", "C1C"): 1.0,
                      ("E01", "C5Q"): 1.0, ("G01", "L1C"): 0.1})
    assert jax_like.code_attributes("G", "1") == "C" and jax_like.code_attributes("G", "2") == ""
    # the C/A code goes first instead of the default P(Y)
    assert jax_like.signal_priority("G", ["1", "2", "5"]) == {"1": "C", "5": "QXI"}
    assert jax_like.signal_priority("G", ["1"], matching="strict") == {"1": "C"}
    assert jax_like.signal_priority("E", ["1", "5"]) == {"1": "CXB", "5": "QXI"}
    code_like = _bias({("G01", "C1C"): 1.0, ("G01", "C1W"): 1.0, ("G01", "C2W"): 1.0, ("G01", "C2L"): 1.0})
    # several modes with biases: the default order among them
    assert code_like.signal_priority("G", ["1", "2"]) == {"1": "WCPY", "2": "WPYLXS"}
    assert bias_priority(None, "G") is None
    assert bias_priority(jax_like, "G", "strict") is None
    assert bias_priority(jax_like, "G") == {"1": "C", "5": "QXI"}
    assert bias_priority(_bias({}), "G") is None


def test_bias_aware_signal_selection(data):
    obs = io.read_rinex_obs(data / OBS)
    # ZIMM tracks C2W and C2X: the default takes P(Y), a product with L2C
    # biases only makes it take L2C
    assert set(select_signals(obs, "G", ("1", "2")).code_names[:, 1]) == {"C2W"}
    only_l2c = _bias({("G05", "C2X"): 1.0})
    sig = select_signals(obs, "G", ("1", "2"), priority=bias_priority(only_l2c, "G"))
    names = dict(zip(map(str, sig.sats), map(str, sig.code_names[:, 1])))
    # satellites without L2C keep the P(Y) code
    assert "C2X" in names.values() and "C2W" in names.values()
    assert names["G05"] == "C2X"


def test_substitution_log():
    log = SubstitutionLog()
    log.add("G01", "L1C", "L1W")
    log.add("G02", "L1C", "L1W")
    log.add("G02", "L1C", "L1W")
    log.add("G03", "L2W", "L2W")          # exact: not recorded
    log.add("E01", "C1X", "C1C")
    log.add("E02", "C5X", None)
    assert log.summary() == {"E": [("C1X", "C1C", 1)], "G": [("L1C", "L1W", 2)]}
    assert SubstitutionLog().summary() == {}


# ---------------------------------------------------------------------------
# PPP-AR with an incomplete bias product
# ---------------------------------------------------------------------------

def _reduced(data, tmp_path_factory, drop):
    lines = gzip.open(data / CODE["bias"], "rt").read().splitlines()
    out = [ln for ln in lines if not (ln.startswith(" OSB") and ln[25:29].strip() in drop)]
    assert len(out) < len(lines)
    p = tmp_path_factory.mktemp("bias") / ("no_" + "_".join(sorted(drop)) + ".BIA")
    p.write_text("\n".join(out) + "\n")
    return p


@pytest.fixture(scope="module")
def w_phase_only(data, tmp_path_factory):
    """The CODE OSB file without the L1C/L1L/L1X phase biases: like the
    products that give GPS phase biases for L1W only."""
    return _reduced(data, tmp_path_factory, {"L1C", "L1L", "L1X"})


@pytest.fixture(scope="module")
def reduced_bias(data, tmp_path_factory):
    """In addition no C2W code biases: only the L2C signal can be corrected."""
    return _reduced(data, tmp_path_factory, {"L1C", "L1L", "L1X", "C2W"})


def _files(data, bias):
    f = {k: data / v for k, v in CODE.items()}
    f["bias"] = bias
    return f


@pytest.fixture(scope="module")
def full_solution(data):
    return pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True), **_files(data, data / CODE["bias"]))


def test_ppp_ar_phase_substitution(data, zimm_ref, w_phase_only, full_solution):
    full = full_solution
    assert full.info["osb_matching"] == "lenient" and full.info["bias_substitutions"] == {}
    strict = pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True, osb_matching="strict"),
                                **_files(data, w_phase_only))
    lenient = pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True), **_files(data, w_phase_only))
    # strict: the tracked L1C has no phase bias -> nothing to fix
    assert strict.info["ambiguity_resolution"]["fixed_epochs"] == 0 and not strict.info.get("final_fixed")
    # lenient: L1C takes the (identical) L1W value -> the result of the complete product
    subst = lenient.info["bias_substitutions"]
    assert list(subst) == ["G"] and [(a, b) for a, b, _ in subst["G"]] == [("L1C", "L1W")]
    assert lenient.info["ambiguity_resolution"] == full.info["ambiguity_resolution"]
    assert np.allclose(lenient.xyz, full.xyz, equal_nan=True) and np.allclose(lenient.final_xyz, full.final_xyz)
    assert "bias substitutions (lenient matching): G L1C <- L1W" in lenient.summary()
    assert "bias substitutions" not in full.summary()
    with pytest.raises(ValueError):
        pipeline.ppp_files(data / OBS, config=PPPConfig(osb_matching="exact"), **_files(data, w_phase_only))


def test_ppp_ar_bias_aware_selection(data, zimm_ref, reduced_bias, full_solution):
    strict = pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True, osb_matching="strict"),
                                **_files(data, reduced_bias))
    lenient = pipeline.ppp_files(data / OBS, config=PPPConfig(ambiguity_resolution=True), **_files(data, reduced_bias))
    assert strict.info["ambiguity_resolution"]["fixed_epochs"] == 0
    assert "C2W" in {b for _, b in strict.info["signals"]["G"]}
    # lenient: C2X/L2X selected where tracked (they have code biases), C2W
    # elsewhere (those satellites stay float), L1C takes the L1W phase bias
    ar = lenient.info["ambiguity_resolution"]
    assert ar["groups"] == ["G:C1C/C2X/L1C/L2X"]
    assert {b for _, b in lenient.info["signals"]["G"]} == {"C2W", "C2X"}
    # fewer satellites with biases: later and fewer fixes, same final position
    assert ar["fix_rate"] > 0.25 and lenient.info["final_fixed"]
    d = _enu(lenient.final_xyz, zimm_ref)
    assert abs(d[0]) < 0.006 and abs(d[1]) < 0.004 and abs(d[2]) < 0.02
    assert np.linalg.norm(lenient.final_xyz - full_solution.final_xyz) < 0.005


def test_uc_ppp_lenient_matching(data, zimm_ref, reduced_bias):
    f = _files(data, reduced_bias)
    P = pipeline.load_products([f["sp3"]], f["clk"], f["antex"], f["bias"], f["erp"], f["attitude"], f["satellite_antex"])
    obs = io.read_rinex_obs(data / OBS)
    sols = {}
    for m in MATCHING_MODES:
        cfg = UCPPPConfig(systems="G", mode="static", frequencies=2, osb_matching=m)
        sols[m] = ppp_uc(obs, P.ephemeris, P.antex, P.bias, P.erp, cfg, attitude=P.attitude)
    assert not sols["strict"].extra["fixed"].any()
    assert sols["lenient"].extra["fixed"].mean() > 0.6
    assert sols["lenient"].info["bias_substitutions"]["G"][0][:2] == ("L1C", "L1W")
    d = _enu(sols["lenient"].final_xyz, zimm_ref)
    assert np.all(np.abs(d[:2]) < 0.01) and abs(d[2]) < 0.03
    with pytest.raises(ValueError):
        ppp_uc(obs, P.ephemeris, config=UCPPPConfig(osb_matching="x"))


# ---------------------------------------------------------------------------
# ORBEX frame type
# ---------------------------------------------------------------------------

def test_orbex_frame_type():
    assert frame_type({"FRAME_TYPE": "ECEF"}) == ("ECEF", False)
    assert frame_type({"FRAME_TYPE": "ecef"}) == ("ECEF", False)
    assert frame_type({"FRAME_TYPE": "ECI"}) == ("ECI", False)
    assert frame_type({"FRAME_TYPE": "J2000"}) == ("ECI", False)
    assert frame_type({"FRAME_TYPE": "XYZ"}) == ("UNKNOWN", False)
    # empty FRAME_TYPE (GFZ): from the coordinate system
    for cs in ("IGc20", "IGS20", "IGb14", "ITRF2020", ""):
        assert frame_type({"FRAME_TYPE": "", "COORD_SYSTEM": cs}) == ("ECEF", True)
    assert frame_type({}) == ("ECEF", True)
    assert frame_type({"COORD_SYSTEM": "ICRF"}) == ("ECI", True)
    assert frame_type({"COORD_SYSTEM": "MOON"}) == ("UNKNOWN", True)


def _gfz_like(data, tmp_path, frame="", coord="IGc20"):
    """The CODE sample with the header of a GFZ file (empty FRAME_TYPE)."""
    lines = gzip.open(data / CODE["attitude"], "rt").read().splitlines()
    out = []
    for ln in lines:
        if ln.startswith(" FRAME_TYPE"):
            ln = f" FRAME_TYPE          {frame}".ljust(120)
        elif ln.startswith(" COORD_SYSTEM"):
            ln = f" COORD_SYSTEM        {coord}"
        out.append(ln)
    p = tmp_path / f"gfz_{frame or 'blank'}_{coord or 'none'}.obx"
    p.write_text("\n".join(out) + "\n")
    return p


def test_orbex_without_frame_type(data, tmp_path):
    ref = io.read_orbex(data / CODE["attitude"])
    att = io.read_orbex(_gfz_like(data, tmp_path))
    assert att.header["FRAME_TYPE"] == "ECEF" and att.header["FRAME_TYPE_INFERRED"] == "yes"
    assert "FRAME_TYPE_INFERRED" not in ref.header
    assert np.array_equal(att.quat, ref.quat, equal_nan=True)
    with pytest.raises(io.FormatError, match="inertial"):
        io.read_orbex(_gfz_like(data, tmp_path, coord="ICRF"))
    with pytest.raises(io.FormatError, match="inertial"):
        io.read_orbex(_gfz_like(data, tmp_path, frame="ECI"))
    with pytest.raises(io.FormatError, match="unknown"):
        io.read_orbex(_gfz_like(data, tmp_path, frame="BODY"))


def test_orbex_nadir_check(data, tmp_path):
    sp3 = io.read_sp3(data / CODE["sp3"])
    att = io.read_orbex(data / CODE["attitude"])
    assert att.nadir_misalignment(sp3) < 0.1
    # quaternions read in a wrong convention (conjugated): +z no longer points down
    bad = io.orbex.Orbex(att.epochs, att.sats, att.quat * np.array([1.0, -1.0, -1.0, -1.0]), dict(att.header))
    assert bad.nadir_misalignment(sp3) > 10.0
    # nothing in common
    empty = io.orbex.Orbex(att.epochs[:0], att.sats, att.quat[:0])
    assert np.isnan(empty.nadir_misalignment(sp3))
    # load_products rejects such a file with a warning
    f = {k: data / v for k, v in CODE.items()}
    P = pipeline.load_products([f["sp3"]], f["clk"], f["antex"], f["bias"], f["erp"], _gfz_like(data, tmp_path))
    assert P.attitude is not None and "attitude_rejected" not in P.files
    obx = tmp_path / "conj.obx"
    text = []
    for ln in gzip.open(data / CODE["attitude"], "rt").read().splitlines():
        if ln.startswith(" ATT"):
            p = ln.split()
            q = [float(x) for x in p[3:7]]
            ln = f" ATT {p[1]}              4 {q[0]: .16f} {-q[1]: .16f} {-q[2]: .16f} {-q[3]: .16f}"
        text.append(ln)
    obx.write_text("\n".join(text) + "\n")
    with pytest.warns(UserWarning, match="nominal attitude"):
        P = pipeline.load_products([f["sp3"]], f["clk"], f["antex"], f["bias"], f["erp"], obx)
    assert P.attitude is None and P.files["attitude_rejected"] > 10.0
    P = pipeline.load_products([f["sp3"]], f["clk"], f["antex"], f["bias"], f["erp"], obx, check_attitude=False)
    assert P.attitude is not None


def test_cli_osb_matching(data, capsys, w_phase_only):
    from pygnsslab import cli

    base = [
        "ppp", str(data / OBS), "--sp3", str(data / CODE["sp3"]), "--clk", str(data / CODE["clk"]),
        "--antex", str(data / CODE["antex"]), "--bias", str(w_phase_only), "--erp", str(data / CODE["erp"]),
        "--attitude", str(data / CODE["attitude"]), "--sat-antex", str(data / CODE["satellite_antex"]),
        "--ar", "--troposphere", "niell",
    ]
    assert cli.main(base) == 0
    out = capsys.readouterr().out
    assert "bias substitutions (lenient matching): G L1C <- L1W" in out and "final position fixed" in out
    assert cli.main(base + ["--osb-matching", "strict"]) == 0
    out = capsys.readouterr().out
    assert "bias substitutions" not in out and "ambiguity resolution: 0 epochs fixed" in out
    with pytest.raises(SystemExit):
        cli.main(base + ["--osb-matching", "fuzzy"])


@pytest.mark.parametrize("engine", ["ppp", "ppp_uc"])
def test_phase_biases_that_change_during_the_day(data, engine):
    """A phase bias that varies in the data and in the product (as L5 of GPS
    Block IIF) must leave the solution as it was."""
    from pygnsslab.positioning.ppp import PPPConfig, ppp
    from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

    f = lambda n: data / f"COD0OPSFIN_20241000000_{n}_sample"  # noqa: E731
    p = pipeline.load_products([str(f("ORB")) + ".SP3.gz"], str(f("CLK")) + ".CLK.gz", data / "igs20_sample.atx.gz",
                               data / "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz")
    obs = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(systems="G", end="2024-04-09T01:00:00")
    cfg = PPPConfig(systems="G") if engine == "ppp" else UCPPPConfig(systems="G", frequencies=2)
    run = lambda o, b: (ppp if engine == "ppp" else ppp_uc)(o, p.ephemeris, p.antex, b, config=cfg)  # noqa: E731
    base = run(obs, p.bias)
    half = obs.epochs[obs.n_epochs // 2]
    step = 0.02                                                       # [m] on L2 in the second half
    moved, bias = obs.select(), io.read_bias(p.bias.path)
    g = moved.systems["G"]
    g.values = g.values.copy()
    seen = [str(s) for s in g.sats[np.unique(g.sat_idx)]][::2]         # every other satellite
    for sat in seen:
        rows = (g.sat_idx == list(g.sats).index(sat)) & (obs.epochs[g.epoch_idx] >= half)
        for code in [c for c in g.codes if c.startswith("L2")]:
            g.values[rows, g.codes.index(code)] += step * 1227.60e6 / 299792458.0
            if (sat, code) in bias.osb:
                start, end, value, unit = bias.osb[sat, code][0]
                bias.osb[sat, code] = [(start, half, value, unit), (half, end, value + step / 0.299792458, unit)]
    after = run(moved, bias)
    assert np.abs(after.xyz - base.xyz).max() < 2e-3
    assert np.abs(run(moved, p.bias).xyz - base.xyz).max() > 1e-2
