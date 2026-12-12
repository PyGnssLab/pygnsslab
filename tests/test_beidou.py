"""BeiDou-2 support: satellite classification, Wanninger & Beer code
corrections, the separate BeiDou-2 inter-system bias and GEO exclusion.

The engine tests use two hours of BeiDou B1I/B3I data of the EPN/IGS station
JOZE (2025-11-27 20:00-22:00) with the Wuhan University rapid products
``WUM0MGXRAP``, whose BeiDou-2 clocks have a code datum about 15 m off from
that of the BeiDou-3 clocks.
"""

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.models import beidou
from pygnsslab.positioning.ppp import PPPConfig, _beidou_wanted
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

OBS = "JOZE00POL_R_20253312000_02H_30S_CO.rnx.gz"
FILES = dict(
    sp3="WUM0MGXRAP_20253310000_ORB_C_sample.SP3.gz",
    clk="WUM0MGXRAP_20253310000_CLK_C_sample.CLK.gz",
    antex="igs20_2388_beidou_sample.atx.gz",
    bias="WUM0MGXRAP_20253310000_OSB_C_sample.BIA.gz",
)
#: JOZE, IGS20 at 2025-11-27 (pipeline.reference_position)
JOZE = np.array([3664939.78297891, 1409154.18453382, 5009571.55779549])
EPOCH = np.datetime64("2025-11-27T20:00")


def _enu(xyz):
    lat, lon, _ = ecef_to_geodetic(JOZE)
    return ecef_to_enu(np.asarray(xyz) - JOZE, float(lat), float(lon))


# ---- classification ----------------------------------------------------------

@pytest.mark.parametrize("block, expected", [
    ("BEIDOU-2G", (2, "G")), ("BEIDOU-2I", (2, "I")), ("BEIDOU-2M", (2, "M")),
    ("BEIDOU-3M-CAST", (3, "M")), ("BEIDOU-3M-SECM", (3, "M")), ("BEIDOU-3I", (3, "I")),
    ("BEIDOU-3G-CAST", (3, "G")), ("BEIDOU-3SI-SECM", (3, "I")), ("BEIDOU-3SM-CAST", (3, "M")),
    ("BLOCK IIIA", None), ("GALILEO-2", None),
])
def test_classify_antex_type(block, expected):
    assert beidou.classify_antex_type(block) == expected


def test_classify_from_antex(data):
    atx = io.read_antex(data / FILES["antex"])
    c11 = beidou.classify("C11", atx, EPOCH)
    assert (c11.generation, c11.orbit, c11.source) == (2, "M", "antex")
    assert beidou.classify("C08", atx, EPOCH).orbit == "I"
    c01 = beidou.classify("C01", atx, EPOCH)
    assert c01.generation == 2 and c01.is_geo
    assert beidou.classify("C60", atx, EPOCH).is_geo
    assert beidou.classify("C38", atx, EPOCH).orbit == "I"
    assert beidou.classify("C25", atx, EPOCH).generation == 3
    assert beidou.classify("G01", atx, EPOCH) is None


def test_classify_without_antex():
    assert beidou.classify("C12").generation == 2 and beidou.classify("C12").source == "prn"
    assert beidou.classify("C03").is_geo
    assert beidou.classify("C30").generation == 3 and beidou.classify("C30").orbit == "M"
    assert beidou.classify("C61").is_geo and beidou.classify("C61").generation == 3
    assert beidou.classify("E11") is None


def test_wanninger_beer_corrections():
    el = np.radians([0.0, 45.0, 90.0, 95.0])
    # MEO B1I: nodes at 0 and 90 deg, linear in between, constant beyond
    np.testing.assert_allclose(beidou.code_variation_correction("M", "2", el), [-0.47, -0.025, 1.05, 1.05])
    np.testing.assert_allclose(beidou.code_variation_correction("I", "6", np.radians(30.0)), -0.15)
    np.testing.assert_allclose(beidou.code_variation_correction("I", "7", np.radians(5.0)), -0.535)
    # GEO and the new signals are not corrected
    assert not beidou.code_variation_correction("G", "2", el).any()
    assert not beidou.code_variation_correction("M", "1", el).any()
    assert np.ndim(beidou.code_variation_correction("M", "2", 0.3)) == 0


def test_selection_rules():
    b2m, b2g = beidou.BeiDouSatellite(2, "M", "prn"), beidou.BeiDouSatellite(2, "G", "prn")
    b3m, b3g = beidou.BeiDouSatellite(3, "M", "prn"), beidou.BeiDouSatellite(3, "G", "prn")
    assert _beidou_wanted(None, False, True)                 # other constellations
    assert _beidou_wanted(b3m, False, False) and not _beidou_wanted(b2m, False, False)
    assert _beidou_wanted(b2m, True, True) and not _beidou_wanted(b2g, True, True)
    assert _beidou_wanted(b3g, False, False) and not _beidou_wanted(b3g, False, True)


# ---- the engines with real data -----------------------------------------------

def _run(data, **kw):
    cfg = PPPConfig(systems="C", **kw)
    return pipeline.ppp_files(data / OBS, config=cfg, **{k: data / v for k, v in FILES.items()})


def _code_rms(sol):
    return float(np.sqrt(np.nanmean(sol.residuals["code"] ** 2)))


@pytest.fixture(scope="module")
def runs(data):
    return {
        "bds3": _run(data),
        "single": _run(data, beidou2=True, beidou2_isb=False, beidou2_code_correction=False),
        "isb": _run(data, beidou2=True, beidou2_code_correction=False),
        "full": _run(data, beidou2=True),
    }


def test_beidou2_off_by_default(runs):
    sats = [str(s) for s in runs["bds3"].info["satellites"]]
    assert sats and all(int(s[1:]) > 18 for s in sats)
    assert runs["bds3"].info["clock_groups"] == ["C"]


def test_single_isb_spoils_the_solution(runs):
    # the 15 m datum offset of the WUM BeiDou-2 clocks ends up in the
    # code residuals and in the position of the early epochs
    single = runs["single"]
    assert {"C08", "C11", "C12", "C13"} <= {str(s) for s in single.info["satellites"]}
    assert single.info["clock_groups"] == ["C"]
    assert _code_rms(single) > 3.0
    err = np.linalg.norm(_enu(single.xyz[single.valid]), axis=1)
    assert np.sqrt(np.mean(err ** 2)) > 0.8


def test_separate_isb_repairs_it(runs):
    isb = runs["isb"]
    assert isb.info["clock_groups"] == ["C", "C2"]
    assert "C2" in isb.clock and np.isfinite(isb.clock["C2"]).any()
    # the estimated BeiDou-2 inter-system bias reflects the ~15 m datum offset
    d = np.nanmedian(isb.clock["C2"] - isb.clock["C"])
    assert 10.0 < abs(d) < 20.0, d
    assert _code_rms(isb) < 1.6
    err = np.linalg.norm(_enu(isb.xyz[isb.valid]), axis=1)
    assert np.sqrt(np.mean(err ** 2)) < 0.3
    assert np.linalg.norm(_enu(isb.final_xyz)) < 0.05


def test_code_correction_reduces_code_residuals(runs):
    assert _code_rms(runs["full"]) < _code_rms(runs["isb"]) - 0.05
    assert np.linalg.norm(_enu(runs["full"].final_xyz)) < 0.05


def test_uncombined_ppp_with_beidou2(data):
    P = pipeline.load_products(**{k: data / v for k, v in FILES.items()})
    obs = io.read_rinex_obs(data / OBS)
    out = {}
    for name, kw in (("single", dict(beidou2_isb=False, beidou2_code_correction=False)), ("full", {})):
        cfg = UCPPPConfig(systems="C", mode="static", frequencies=2, bands={"C": ("2", "6")},
                          ambiguity_resolution=False, beidou2=True, **kw)
        out[name] = ppp_uc(obs, P.ephemeris, P.antex, P.bias, P.erp, config=cfg)
    assert out["full"].info["clock_groups"] == ["C", "C2"]
    assert out["single"].info["clock_groups"] == ["C"]
    e_full = np.linalg.norm(_enu(out["full"].xyz[out["full"].valid]), axis=1)
    e_single = np.linalg.norm(_enu(out["single"].xyz[out["single"].valid]), axis=1)
    assert np.sqrt(np.mean(e_full ** 2)) < 0.5 * np.sqrt(np.mean(e_single ** 2))
