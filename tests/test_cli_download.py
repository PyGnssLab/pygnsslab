import numpy as np
import pytest

from pygnsslab import cli
from pygnsslab.download import DownloadError, Downloader
from pygnsslab.download import manager as mgr


# ---------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------

def test_cli_info(data, capsys):
    rc = cli.main(["info", str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), str(data / "brdc1000.24n.gz")])
    out = capsys.readouterr().out
    assert rc == 0
    assert "rinex_obs" in out and "TRM29659.00" in out and "rinex_nav" in out


def test_cli_crx2rnx(data, tmp_path, capsys):
    out = tmp_path / "out.rnx"
    rc = cli.main(["crx2rnx", str(data / "ankr1000_20min.10d.gz"), "-o", str(out)])
    assert rc == 0 and out.exists()
    assert "RINEX VERSION / TYPE" in out.read_text().splitlines()[0]


def test_cli_spp_with_files(data, capsys, zimm_ref):
    rc = cli.main([
        "spp", str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), "--nav", str(data / "brdc1000.24n.gz"),
        "--systems", "G", "--ref", *[f"{v:.4f}" for v in zimm_ref],
    ])
    out = capsys.readouterr().out
    assert rc == 0 and "SPP solution: 360 of 360" in out and "difference to reference" in out


def test_cli_ppp_with_files(data, capsys, tmp_path, zimm_ref):
    csv = tmp_path / "ppp.csv"
    rc = cli.main([
        "ppp", str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"),
        "--sp3", str(data / "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz"),
        "--clk", str(data / "IGS0OPSFIN_20241000000_CLK_sample.CLK.gz"),
        "--antex", str(data / "igs20_sample.atx.gz"),
        "--bias", str(data / "CAS0OPSRAP_20241000000_01D_01D_DCB_sat.BIA.gz"),
        "--erp", str(data / "IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz"),
        "--interval", "60", "--out", str(csv), "--ref-sinex", str(data / "IGS20_sample.ssc.gz"),
    ])
    out = capsys.readouterr().out
    assert rc == 0 and "PPP-STATIC solution: 180 of 180" in out
    assert csv.exists() and len(csv.read_text().splitlines()) == 181


def test_cli_errors(tmp_path, capsys):
    assert cli.main(["spp", "NOPE"]) == 2
    junk = tmp_path / "x.rnx"
    junk.write_text("junk\n")
    assert cli.main(["crx2rnx", str(junk)]) == 1
    assert "error" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# downloader (file name resolution with a fake archive)
# ---------------------------------------------------------------------------

class FakeHttp:
    """Stands in for :class:`HttpClient`: serves listings and records fetches."""

    def __init__(self, listings=None, existing=()):
        self.listings = listings or {}
        self.existing = set(existing)
        self.fetched = []

    def list_dir(self, url):
        return self.listings.get(url if url.endswith("/") else url + "/", [])

    def fetch(self, url, dest, overwrite=False):
        directory, name = url.rsplit("/", 1)
        listed = name in self.listings.get(directory + "/", [])
        if not listed and url not in self.existing:
            raise DownloadError(f"HTTP 404 for {url}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"x")
        self.fetched.append(url)
        return dest


def _dl(tmp_path, listings=None, existing=()):
    dl = Downloader(tmp_path)
    dl.http = FakeHttp(listings, existing)
    return dl


def test_obs_long_and_short_names(tmp_path):
    day = f"{mgr.BKG}/IGS/obs/2024/100/"
    dl = _dl(tmp_path, {day: [
        "WTZR00DEU_S_20241000000_01D_30S_MO.crx.gz", "WTZR00DEU_R_20241000000_01D_30S_MO.rnx.gz",
        "WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz", "WTZR00DEU_R_20241000000_01D_MN.rnx.gz", "zimm1000.24d.gz",
    ]})
    assert dl.obs("wtzr", "2024-04-09").name == "WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz"
    assert dl.obs("ZIMM", "2024 100").name == "zimm1000.24d.gz"
    with pytest.raises(DownloadError):
        dl.obs("ABCD", "2024-04-09")
    # second request is served from the cache
    n = len(dl.http.fetched)
    dl.obs("WTZR00DEU", "2024-04-09")
    assert len(dl.http.fetched) == n
    assert dl.stations("2024-04-09") == ["WTZR00DEU", "ZIMM"]


def test_obs_other_networks(tmp_path):
    dl = _dl(tmp_path, {f"{mgr.BKG}/EUREF/obs/2024/100/": ["ISTA00TUR_R_20241000000_01D_30S_MO.crx.gz"]})
    assert dl.obs("ISTA", "2024-04-09").name.startswith("ISTA00TUR")
    assert "EUREF" in dl.http.fetched[0]


def test_nav_versions(tmp_path):
    d = f"{mgr.BKG}/IGS/BRDC/2024/100/"
    names = ["BRDC00IGS_R_20241000000_01D_MN.rnx.gz", "BRD400DLR_S_20241000000_01D_MN.rnx.gz", "brdc1000.24n.gz", "brdc1000.24g.gz"]
    assert _dl(tmp_path / "a", {d: names}).nav("2024-04-09").name == names[0]
    assert _dl(tmp_path / "b", {d: names}).nav("2024-04-09", 4).name == names[1]
    assert _dl(tmp_path / "c", {d: names}).nav("2024-04-09", 2).name == names[2]
    assert _dl(tmp_path / "d", {d: names[2:]}).nav("2024-04-09").name == names[2]
    assert _dl(tmp_path / "e", {d: names}).glonass_nav("2024-04-09").name == names[3]


def test_igs_products_long_names(tmp_path):
    d = f"{mgr.BKG}/IGS/products/2309/"
    names = [
        "IGS0OPSFIN_20241000000_01D_15M_ORB.SP3.gz", "IGS0OPSFIN_20241000000_01D_05M_CLK.CLK.gz",
        "IGS0OPSFIN_20241000000_01D_30S_CLK.CLK.gz", "IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz",
        "IGS0OPSRAP_20241000000_01D_15M_ORB.SP3.gz", "CAS0OPSRAP_20241000000_01D_01D_DCB.BIA.gz",
    ]
    dl = _dl(tmp_path, {d: names})
    assert dl.product("sp3", "2024-04-09", "IGS").name == names[0]
    assert dl.product("clk", "2024-04-09", "IGS").name == names[2]       # 30 s preferred
    assert dl.product("erp", "2024-04-09", "IGS").name == names[3]       # weekly file
    assert dl.product("sp3", "2024-04-09", "IGS", solution="RAP").name == names[4]
    assert dl.bias("2024-04-09", "IGS").name == names[5]                 # falls back to the CAS DCBs
    with pytest.raises(DownloadError):
        dl.product("snx", "2024-04-09", "IGS")
    with pytest.raises(ValueError):
        dl.product("nonsense", "2024-04-09")


def test_code_products(tmp_path):
    base = f"{mgr.AIUB}/CODE/2024"
    mgx = f"{mgr.AIUB}/CODE_MGEX/CODE/2024"
    existing = [
        f"{base}/COD0OPSFIN_20241000000_01D_05M_ORB.SP3.gz", f"{base}/COD0OPSFIN_20241000000_01D_30S_CLK.CLK.gz",
        f"{base}/COD0OPSFIN_20241000000_01D_01D_OSB.BIA.gz", f"{base}/COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
        f"{mgx}/COD0MGXFIN_20241000000_01D_05M_ORB.SP3.gz", f"{mgx}/COD0MGXFIN_20241000000_01D_12H_ERP.ERP.gz",
        f"{mgr.IGS_FILES}/station/general/igs20.atx.gz",
    ]
    dl = _dl(tmp_path, existing=existing)
    files = dl.ppp_products("2024-04-09")
    assert [p.name for p in files["sp3"]] == ["COD0OPSFIN_20241000000_01D_05M_ORB.SP3.gz"]
    assert files["clk"].name.endswith("30S_CLK.CLK.gz") and files["bias"].name.endswith("OSB.BIA.gz")
    assert files["antex"].name == "igs20.atx.gz"
    assert dl.erp("2024-04-09", campaign="MGX").name == "COD0MGXFIN_20241000000_01D_12H_ERP.ERP.gz"
    assert dl.product("sp3", "2024-04-09", campaign="MGX").name.startswith("COD0MGXFIN")


def test_legacy_names(tmp_path):
    d = f"{mgr.BKG}/IGS/products/orbits/1578/"
    names = ["igs15786.sp3.Z", "igs15786.clk.Z", "igs15786.clk_30s.Z", "igs15787.erp.Z", "igr15786.sp3.Z"]
    dl = _dl(tmp_path, {d: names}, existing=[
        f"{mgr.AIUB}/CODE/2010/COD15786.EPH.Z", f"{mgr.AIUB}/CODE/2010/COD15787.ERP.Z",
        f"{mgr.IGS_FILES}/station/general/igs08.atx",
    ])
    assert dl.product("sp3", "2010-04-10", "IGS").name == "igs15786.sp3.Z"
    assert dl.product("clk", "2010-04-10", "IGS").name == "igs15786.clk_30s.Z"
    assert dl.product("erp", "2010-04-10", "IGS").name == "igs15787.erp.Z"
    assert dl.product("sp3", "2010-04-10", "IGS", solution="RAP").name == "igr15786.sp3.Z"
    assert dl.product("sp3", "2010-04-10", "COD").name == "COD15786.EPH.Z"
    assert dl.product("erp", "2010-04-10", "COD").name == "COD15787.ERP.Z"
    assert dl.antex("2010-04-10").name == "igs08.atx"


def test_antex_by_epoch_and_offline(tmp_path):
    files = [f"{mgr.IGS_FILES}/station/general/{n}.atx.gz" for n in ("igs20", "igs14")]
    dl = _dl(tmp_path, existing=files)
    assert dl.antex("2024-04-09").name == "igs20.atx.gz"
    assert dl.antex("2019-06-01").name == "igs14.atx.gz"
    off = Downloader(tmp_path, offline=True)
    assert off.antex("2024-04-09").name == "igs20.atx.gz"    # cached
    with pytest.raises(DownloadError):
        off.obs("WTZR", "2024-04-09")


def test_default_campaign():
    from pygnsslab.pipeline import default_campaign

    assert default_campaign("G") == "OPS" and default_campaign("GRE") == "OPS"
    assert default_campaign("GC") == "MGX" and default_campaign("GREC") == "MGX"


# ---------------------------------------------------------------------------
# live archive access (run with:  pytest -m network)
# ---------------------------------------------------------------------------

@pytest.mark.network
def test_live_download_and_ppp(tmp_path):
    from pygnsslab import pipeline

    dl = Downloader(tmp_path)
    sol = pipeline.ppp_auto("WTZR", "2024-04-09", downloader=dl)
    ref = pipeline.reference_position("WTZR", "2024-04-09", dl)
    assert sol.final_xyz is not None and ref is not None
    assert np.linalg.norm(sol.final_xyz - ref) < 0.02


def test_cli_qc_and_convert(data, tmp_path, capsys):
    src = data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
    assert cli.main(["qc", str(src), "--satellites"]) == 0
    out = capsys.readouterr().out
    assert "Quality check of ZIMM" in out and "MP1" in out and "G05" in out
    dst = tmp_path / "zimm_5min.rnx"
    rc = cli.main(["convert", str(src), "-o", str(dst), "--interval", "300", "--end", "2024-04-09T01:00:00"])
    assert rc == 0 and "13 epochs" in capsys.readouterr().out
    from pygnsslab import io

    assert io.read_rinex_obs(dst).n_epochs == 13
    assert cli.main(["convert", str(src), "-o", str(tmp_path / "none.rnx"), "--systems", "E"]) == 1


def test_zenodo_from_cache(tmp_path):
    import json

    d = tmp_path / "zenodo" / "123"
    d.mkdir(parents=True)
    (d / "record.json").write_text(json.dumps({"files": [
        {"key": "a.rnx", "links": {"self": "https://zenodo.org/api/records/123/files/a.rnx/content"}},
        {"key": "b.nav", "links": {"self": "https://zenodo.org/api/records/123/files/b.nav/content"}},
    ]}))
    (d / "a.rnx").write_text("x")
    dl = Downloader(tmp_path, offline=True)
    got = dl.zenodo(123, ["a.rnx"])
    assert got == {"a.rnx": d / "a.rnx"}
    with pytest.raises(DownloadError):
        dl.zenodo(123)                       # b.nav is not in the cache
    with pytest.raises(DownloadError):
        dl.zenodo(123, ["c.obs"])            # not in the record
    with pytest.raises(DownloadError):
        dl.zenodo(456)                       # record unknown offline
