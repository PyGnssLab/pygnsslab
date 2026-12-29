"""Pipeline and command line of the uncombined PPP and network RTK
(``pipeline.ppp_uc_*``, ``pipeline.network_*``, ``pygnsslab ppp-uc`` and
``pygnsslab nrtk``)."""

import warnings

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.download import DownloadError, Downloader
from pygnsslab.download import manager as mgr
from pygnsslab.io.rinex_obs import ObsData, SystemObs
from pygnsslab.positioning.network import common_signals, restrict_signals, rover_config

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


def _with_codes(obs: ObsData, system: str, rename: dict) -> ObsData:
    """Copy of the observations with some observation codes renamed."""
    out = {}
    for k, s in obs.systems.items():
        codes = [rename.get(c, c) for c in s.codes] if k == system else list(s.codes)
        out[k] = SystemObs(k, codes, s.sats, s.epoch_idx, s.sat_idx, s.values, s.lli, s.ssi)
    return ObsData(obs.header, obs.epochs, obs.epoch_flags, obs.clock_offsets, out, [], obs.path)


# ---------------------------------------------------------------------------
# signal selection
# ---------------------------------------------------------------------------

def test_common_signals(data):
    zimm = io.read_rinex_obs(data / OBS)          # GPS: 1C 2W 2X 5X
    zim2 = io.read_rinex_obs(data / OBS2)         # GPS: 1C 2W
    both = common_signals([zimm, zim2], {"G": ("1", "2", "5")})
    assert both == [{"G": ["C1C", "L1C", "C2W", "L2W", "C5X", "L5X"]}, {"G": ["C1C", "L1C", "C2W", "L2W"]}]
    # one receiver: the attribute with the most data per band (2W before 2X)
    one = common_signals([zimm], {"G": ("1", "2", "5"), "E": ("1", "5")})
    assert one == [{"G": ["C1C", "L1C", "C2W", "L2W", "C5X", "L5X"]}]
    # no attribute common to both receivers: each keeps its own
    other = _with_codes(zim2, "G", {"C1C": "C1X", "L1C": "L1X", "S1C": "S1X"})
    mixed = common_signals([zimm, other], {"G": ("1", "2")})
    assert mixed[0]["G"][:2] == ["C1C", "L1C"] and mixed[1]["G"][:2] == ["C1X", "L1X"]
    # a receiver without the second band loses the constellation
    no_l2 = restrict_signals(zim2, {"G": ["C1C", "L1C"]})
    assert common_signals([zimm, no_l2], {"G": ("1", "2")})[1] == {}
    restricted = restrict_signals(zimm, both[0])
    assert set(restricted.systems["G"].codes) == {"C1C", "L1C", "C2W", "L2W", "C5X", "L5X"}


def test_rover_config():
    cfg = rover_config(systems="G", mode="static", bands={"G": ("1", "2")}, iono_sigma=0.03, phase_sigma=0.004)
    assert cfg.mode == "static" and cfg.systems == "G" and cfg.bands == {"G": ("1", "2")}
    assert cfg.estimate_troposphere is False and cfg.estimate_ionosphere is True
    assert cfg.iono_sigma_ppm == 0.0 and cfg.iono_sigma_floor == 0.03 and cfg.phase_sigma == 0.004
    assert rover_config().bands == {"G": ("1", "2"), "E": ("1", "5")}


# ---------------------------------------------------------------------------
# uncombined PPP through the pipeline and the command line
# ---------------------------------------------------------------------------

def test_ppp_uc_files(data, zimm_ref):
    from pygnsslab.positioning.ppp_uc import UCPPPConfig

    f = {k: data / v for k, v in CODE.items()}
    cfg = UCPPPConfig(systems="G", mode="static", frequencies=2)
    sol = pipeline.ppp_uc_files(data / OBS, f["sp3"], f["clk"], f["antex"], f["bias"], f["erp"], cfg,
                                attitude=f["attitude"], satellite_antex=f["satellite_antex"], ionex=data / GIM)
    assert sol.kind == "ppp-uc-static" and sol.info["station"].startswith("ZIMM")
    assert sol.info["ionosphere_map"] and sol.info["files"]["bias"]
    assert sol.info["ambiguity_resolution"]["groups"] == ["G:L1C", "G:L2W"]
    assert np.linalg.norm(sol.final_xyz - zimm_ref) < 0.05


def test_cli_ppp_uc_with_files(data, capsys, tmp_path, zimm_ref):
    csv = tmp_path / "uc.csv"
    rc = cli.main([
        "ppp-uc", str(data / OBS), "--systems", "G", "--frequencies", "2", "--mode", "kinematic",
        "--sp3", str(data / CODE["sp3"]), "--clk", str(data / CODE["clk"]), "--antex", str(data / CODE["antex"]),
        "--bias", str(data / CODE["bias"]), "--erp", str(data / CODE["erp"]),
        "--attitude", str(data / CODE["attitude"]), "--sat-antex", str(data / CODE["satellite_antex"]),
        "--ionex", str(data / GIM), "--troposphere", "niell", "--end", "2024-04-09T01:59:30",
        "--out", str(csv), "--ref", *[f"{v:.4f}" for v in zimm_ref],
    ])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "PPP-UC-KINEMATIC solution: 240 of 240" in out and "ionosphere map: yes" in out
    assert "ambiguity groups: G:L1C G:L2W" in out and "ambiguity resolution:" in out
    assert len(csv.read_text().splitlines()) == 241


def test_cli_ppp_uc_ocean_loading_and_gradients(data, capsys, tmp_path):
    record = "\n".join("  " + " ".join(f"{v:.5f}" for v in [a] + [0.0] * 10) for a in (0.030, 0.005, 0.005, 90.0, 0.0, 0.0))
    args = ["ppp-uc", str(data / OBS), "--systems", "G", "--frequencies", "2", "--gradients", "--troposphere", "niell",
            "--sp3", str(data / CODE["sp3"]), "--clk", str(data / CODE["clk"]), "--antex", str(data / CODE["antex"]),
            "--bias", str(data / CODE["bias"]), "--erp", str(data / CODE["erp"]), "--end", "2024-04-09T00:59:30"]
    height = {}
    for station in ("ZIMM", "WTZR"):
        path = tmp_path / f"{station}.blq"
        path.write_text(f"$$ test\n  {station}\n{record}\n")
        csv = tmp_path / f"{station}.csv"
        if station == "ZIMM":
            assert cli.main([*args, "--blq", str(path), "--out", str(csv)]) == 0
        else:                                          # the file has no record of the station
            with pytest.warns(UserWarning, match="ocean loading"):
                assert cli.main([*args, "--blq", str(path), "--out", str(csv)]) == 0
        head, *rows = csv.read_text().splitlines()
        assert "gradient_north" in head.split(",")
        height[station] = float(rows[-1].split(",")[head.split(",").index("height")])
    capsys.readouterr()
    assert abs(height["ZIMM"] - height["WTZR"]) > 0.002


def test_cli_bands_and_errors(capsys):
    assert cli._bands(["G125", "E:157", "c26"]) == {"G": ("1", "2", "5"), "E": ("1", "5", "7"), "C": ("2", "6")}
    with pytest.raises(ValueError):
        cli._bands(["125"])
    assert cli.main(["ppp-uc", "NOPE"]) == 2
    assert cli.main(["nrtk", "NOPE", "--master", "A", "--aux", "B", "C"]) == 2
    assert cli.main(["nrtk", "NOPE", "--master", "A", "--aux", "B", "--systems", "GC", "--date", "2024-04-09"]) == 2
    assert "band pair" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# network RTK through the pipeline
# ---------------------------------------------------------------------------

def test_network_files_and_rover_outside(data, zimm_ref, zim2_ref):
    from pygnsslab.positioning.network import NetworkConfig

    crd = {"ZIMM": zimm_ref, "ZIM2": zim2_ref}
    cfg = NetworkConfig(systems="G", bands={"G": ("1", "2")})
    net = pipeline.network_files(data / OBS, [data / OBS2], crd, nav=data / NAV, antex=data / CODE["antex"],
                                 config=cfg, end="2024-04-09T01:00:00")
    assert net.master == "ZIMM" and net.stations == ["ZIM2"]
    assert net.info["signals"] == {"ZIMM": {"G": ["C1C", "L1C", "C2W", "L2W"]},
                                   "ZIM2": {"G": ["C1C", "L1C", "C2W", "L2W"]}}
    assert net.epochs[-1] <= np.datetime64("2024-04-09T01:00:00")
    assert net.info["baselines"]["ZIM2"]["fixed_fraction"] > 0.5
    # one auxiliary station spans no area: the rover is never inside
    with pytest.raises(ValueError, match="outside the network"):
        pipeline.network_rtk_files(data / OBS2, data / OBS, [data / OBS2], crd, "vrs", nav=data / NAV,
                                   config=cfg, corrections=net, rover_position=zim2_ref)
    with pytest.raises(ValueError, match="method"):
        pipeline.network_rtk_files(data / OBS2, data / OBS, [], crd, "rtcm", nav=data / NAV, corrections=net)
    with pytest.raises(ValueError, match="auxiliary"):
        pipeline.network_files(data / OBS, [], crd, nav=data / NAV, config=cfg)


def test_station_coordinates_from_sinex(data, tmp_path):
    dl = Downloader(tmp_path, offline=True)
    crd = pipeline.station_coordinates(["ZIMM", "WTZR00DEU"], "2024-04-09", dl, sinex=data / "IGS20_sample.ssc.gz")
    assert set(crd) == {"ZIMM", "WTZR"} and crd.sources["ZIMM"] == "IGS20_sample.ssc.gz"
    assert np.linalg.norm(crd["ZIMM"]) > 6e6
    with pytest.raises(ValueError, match="XXXX"):
        pipeline.station_coordinates(["ZIMM", "XXXX"], "2024-04-09", dl, sinex=data / "IGS20_sample.ssc.gz")


class _Listing:
    """Stands in for the HTTP client: serves directory listings."""

    has_earthdata_login = False

    def __init__(self, listings):
        self.listings = listings

    def list_dir(self, url):
        return self.listings.get(url, [])

    def fetch(self, url, dest, overwrite=False):
        directory, name = url.rsplit("/", 1)
        if name not in self.listings.get(directory + "/", []):
            raise DownloadError(f"HTTP 404 for {url}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"x")
        return dest


def test_euref_sinex_names(tmp_path):
    FakeHttp = _Listing
    d = f"{mgr.BKG}/EUREF/products/2394/"
    names = ["EUR0OPSRAP_20253310000_01D_01D_SOL.SNX.gz", "EUR0OPSSNX_20253310000_01D_01D_SOL.SNX.gz",
             "EUR0OPSSNX_20253300000_01D_01D_SOL.SNX.gz", "EUR0OPSSNX_20253310000_07D_07D_SOL.SNX.gz"]
    dl = Downloader(tmp_path)
    dl.http = FakeHttp({d: names})
    assert dl.euref_sinex("2025-11-27").name == names[1]          # final daily solution preferred
    dl = Downloader(tmp_path / "b")
    dl.http = FakeHttp({d: names[:1]})
    assert dl.euref_sinex("2025-11-27").name == names[0]
    dl = Downloader(tmp_path / "c")
    dl.http = FakeHttp({d: names[2:]})
    with pytest.raises(DownloadError):
        dl.euref_sinex("2025-11-27")


@pytest.mark.network
def test_live_network_rtk(tmp_path):
    """Po Valley EPN network, one hour, FKP (as in studies/po_valley_rtk_ppp)."""
    dl = Downloader(tmp_path)
    sol = pipeline.network_rtk_auto("MOPS", "BOLG", ["CIMO", "MSEL", "PRAT", "VLFR", "ENZA", "GARI"], "2025-11-27",
                                    "fkp", downloader=dl, start="2025-11-27T00:00:00", end="2025-11-27T00:59:30")
    ref = pipeline.reference_position("MOPS", "2025-11-27", dl)
    fixed = sol.extra["fixed"]
    assert fixed.mean() > 0.5
    assert np.percentile(np.linalg.norm(sol.xyz[fixed] - ref, axis=1), 95) < 0.10
    assert sol.info["coordinate_sources"]["BOLG"] == "EPN daily"


def test_reference_position_says_when_it_is_extrapolated(monkeypatch, tmp_path):
    """The frame is years old for some stations: its coordinates are used, but not silently."""
    from pygnsslab.io import sinex

    place = np.array([4208829.9, 2334850.7, 4171267.4])

    class Solution:
        def __init__(self, stations):
            self.stations = stations

        def coordinates(self, station, epoch=None):
            return self.stations.get(station)

    class Archive:
        sinex = euref_sinex = lambda self, date: "daily"
        reference_frame = lambda self: "frame"  # noqa: E731

    files = {"daily": Solution({"WTZR": place}), "frame": Solution({"WTZR": place + 1.0, "ISTA": place + 2.0})}
    monkeypatch.setattr(sinex, "read_sinex", files.__getitem__)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.array_equal(pipeline.reference_position("WTZR", "2026-11-20", Archive()), place)
        assert pipeline.reference_position("NONE", "2026-11-20", Archive()) is None
    with pytest.warns(UserWarning, match="ISTA is in no daily solution of 2026-11-20"):
        assert np.array_equal(pipeline.reference_position("ista", "2026-11-20", Archive()), place + 2.0)
