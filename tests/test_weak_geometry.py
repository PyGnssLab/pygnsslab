"""Four satellites whose geometry becomes singular for some minutes (G07, G13, G14, G20 over Zimmerwald at 01:42)."""

import numpy as np
import pytest

from pygnsslab import io, pipeline
from pygnsslab.positioning.ppp import PPPConfig, _code_position_sigma, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.positioning.relative import RelativeConfig, relative

FOUR = ("G07", "G13", "G14", "G20")


@pytest.fixture(scope="module")
def few(data):
    out = {}
    for name, f in (("ZIMM", "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), ("ZIM2", "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz")):
        obs = io.read_rinex_obs(data / f)
        out[name] = obs.select(start=np.datetime64("2024-04-09T00:30"), end=np.datetime64("2024-04-09T02:40"), satellites=FOUR)
    out["products"] = pipeline.load_products(
        data / "COD0OPSFIN_20241000000_ORB_sample.SP3.gz", data / "COD0OPSFIN_20241000000_CLK_sample.CLK.gz", data / "igs20_sample.atx.gz",
        data / "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz", data / "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz")
    return out


def _solve(engine, few, zimm_ref):
    p = few["products"]
    if engine == "ppp":
        return ppp(few["ZIMM"], p.ephemeris, p.antex, p.bias, p.erp, config=PPPConfig(mode="kinematic", smoothing=False))
    if engine == "ppp-uc":
        return ppp_uc(few["ZIMM"], p.ephemeris, p.antex, p.bias, p.erp, config=UCPPPConfig(systems="G", frequencies=2, ambiguity_resolution=False))
    return relative(few["ZIM2"], few["ZIMM"], p.ephemeris, zimm_ref, p.antex, RelativeConfig(mode="kinematic", ambiguity_resolution=False))


@pytest.mark.parametrize("engine, limit", [("ppp", 15.0), ("ppp-uc", 15.0), ("relative", 3.0)])
def test_singular_epochs_are_left_out(engine, limit, few, zimm_ref, zim2_ref):
    sol = _solve(engine, few, zimm_ref)
    minutes = (sol.epochs - np.datetime64("2024-04-09T01:41:45")) / np.timedelta64(60, "s")
    # no position while the satellites do not determine one, but only for some minutes
    assert not sol.valid[np.abs(minutes) < 1.0].any()
    assert sol.valid[np.abs(minutes) > 5.0].all()
    # the positions before and after are as good as their standard deviations say
    error = np.linalg.norm(sol.xyz[sol.valid] - (zim2_ref if engine == "relative" else zimm_ref), axis=1)
    sigma = np.sqrt(np.trace(sol.cov[sol.valid], axis1=1, axis2=2))
    assert error.max() < limit and (error / sigma).max() < 3.0


def test_sigma_of_the_code_position():
    rng = np.random.default_rng(1)
    e = rng.normal(size=(6, 3))
    e /= np.linalg.norm(e, axis=1)[:, None]
    group = np.array([0, 0, 0, 0, 2, 2])
    idx = np.arange(6)
    h = np.column_stack([-e, group == 0, group == 2]).astype(float)
    expected = 0.9 * np.sqrt(np.trace(np.linalg.inv(h.T @ h)[:3, :3]))
    assert _code_position_sigma(e, idx, group, np.full(6, 0.9)) == pytest.approx(expected)
    # three satellites and two clocks do not give a position
    assert not _code_position_sigma(e, idx[1:5], group, np.full(6, 0.9)) < 1e6
    with np.errstate(all="raise"):                           # four satellites on a cone: singular but for rounding
        a = np.arange(4) * 1.1
        cone = np.column_stack([0.6 * np.cos(a), 0.6 * np.sin(a), np.full(4, 0.8)])
        assert not _code_position_sigma(cone, np.arange(4), np.zeros(4), np.full(4, 0.9)) < 1e6
