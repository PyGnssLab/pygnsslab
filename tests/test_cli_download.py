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

    def __init__(self, listings=None, existing=(), earthdata=False):
        self.listings = listings or {}
        self.existing = set(existing)
        self.fetched = []
        self.has_earthdata_login = earthdata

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


def _dl(tmp_path, listings=None, existing=(), earthdata=False):
    dl = Downloader(tmp_path)
    dl.http = FakeHttp(listings, existing, earthdata)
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


WUM_NAMES = [
    "WUM0MGXRAP_20253310000_01D_05M_ORB.SP3.gz", "WUM0MGXRAP_20253310000_01D_30S_CLK.CLK.gz",
    "WUM0MGXRAP_20253310000_01D_01D_OSB.BIA.gz", "WUM0MGXRAP_20253310000_01D_01D_ERP.ERP.gz",
    "WUM0MGXRAP_20253310000_01D_30S_ATT.OBX.gz",
]


def test_ar_products_wuhan_from_cddis(tmp_path):
    from pygnsslab.pipeline import resolve_products

    dl = _dl(tmp_path, {f"{mgr.CDDIS}/products/2394/": WUM_NAMES}, earthdata=True)
    assert dl.product("bia", "2025-11-27", "WUM", "MGX", "RAP").name == WUM_NAMES[2]   # source: cddis
    files, line = resolve_products("2025-11-27", "GEC", ambiguity_resolution=True, downloader=dl)
    assert line == ("WUM", "MGX", "RAP")
    assert files["clk"].name == WUM_NAMES[1] and files["attitude"].name == WUM_NAMES[4]
    # float PPP keeps the CODE products
    dl2 = _dl(tmp_path / "f", existing=[
        f"{mgr.AIUB}/CODE/2025/COD0OPSFIN_20253310000_01D_05M_ORB.SP3.gz",
    ], earthdata=True)
    _, line = resolve_products("2025-11-27", "G", downloader=dl2)
    assert line == ("COD", "OPS", "FIN")


def test_ar_products_fall_back_to_code(tmp_path):
    from pygnsslab.pipeline import resolve_products

    base = f"{mgr.AIUB}/CODE/2025"
    code = [f"{base}/COD0OPSFIN_20253310000_01D_05M_ORB.SP3.gz", f"{base}/COD0OPSFIN_20253310000_01D_30S_CLK.CLK.gz",
            f"{base}/COD0OPSFIN_20253310000_01D_01D_OSB.BIA.gz"]
    # no Earthdata login
    dl = _dl(tmp_path / "a", existing=code)
    with pytest.warns(UserWarning, match="Earthdata"):
        files, line = resolve_products("2025-11-27", "GE", ambiguity_resolution=True, downloader=dl)
    assert line == ("COD", "OPS", "FIN") and files["bias"].name.startswith("COD0OPSFIN")
    # login, but no Wuhan products for the day
    dl = _dl(tmp_path / "b", existing=code, earthdata=True)
    with pytest.warns(UserWarning, match="Wuhan"):
        _, line = resolve_products("2025-11-27", "GE", ambiguity_resolution=True, downloader=dl)
    assert line == ("COD", "OPS", "FIN")
    # an explicit product line is used as given
    dl = _dl(tmp_path / "c", existing=code)
    _, line = resolve_products("2025-11-27", "GE", True, ac="COD", downloader=dl)
    assert line == ("COD", "OPS", "FIN")


def test_earthdata_login(tmp_path, monkeypatch):
    import urllib.request

    from pygnsslab.download import http

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("NETRC", raising=False)
    monkeypatch.delenv("EARTHDATA_USERNAME", raising=False)
    monkeypatch.delenv("EARTHDATA_PASSWORD", raising=False)
    assert http.earthdata_credentials() is None
    monkeypatch.setenv("EARTHDATA_USERNAME", "user")
    monkeypatch.setenv("EARTHDATA_PASSWORD", "secret")
    assert http.earthdata_credentials() == ("user", "secret")
    assert http.HttpClient().has_earthdata_login
    # the credentials go to the login server only, before any challenge
    auth = http._EarthdataAuth("user", "secret")
    req = auth.https_request(urllib.request.Request("https://urs.earthdata.nasa.gov/oauth/authorize?x=1"))
    assert req.unredirected_hdrs["Authorization"] == "Basic dXNlcjpzZWNyZXQ="
    req = auth.https_request(urllib.request.Request("https://cddis.nasa.gov/archive/gnss/products/"))
    assert "Authorization" not in req.unredirected_hdrs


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


def test_listing_names_are_stripped(monkeypatch):
    import io as _io

    from pygnsslab.download import http

    page = b'<a href="WUM0MGXRAP_20253310000_01D_01D_OSB.BIA.gz ">x</a> <a href="/up/">up</a>'
    client = http.HttpClient()
    monkeypatch.setattr(client, "_open", lambda url: _io.BytesIO(page))
    assert client.list_dir("https://cddis.nasa.gov/archive/gnss/products/2394/") == [
        "WUM0MGXRAP_20253310000_01D_01D_OSB.BIA.gz"
    ]


# ---------------------------------------------------------------------------
# a server that does not answer is not an empty directory
# ---------------------------------------------------------------------------

class _Server:
    """A real server on this computer that closes the first connections without a word, as BKG did on 2027-01-02."""

    def __init__(self, silent=0, files=(), missing_is=404):
        import http.server
        import threading

        outer, self.silent, self.files, self.requests = self, silent, dict(files), []

        class Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                outer.requests.append(self.path)
                if outer.silent > 0:
                    outer.silent -= 1
                    self.close_connection = True
                    return
                names = [f.rsplit("/", 1)[1] for f in outer.files if f.rsplit("/", 1)[0] + "/" == self.path]
                data = outer.files.get(self.path) or "".join(f'<a href="{n}">x</a>' for n in names).encode()
                self.send_response(200 if data else missing_is)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def log_message(self, *args):
                pass

        self.server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.server.shutdown()
        self.server.server_close()


@pytest.fixture
def waits(monkeypatch):
    """The waiting times between the tries, without waiting."""
    from pygnsslab.download import http

    out = []
    monkeypatch.setattr(http.time, "sleep", out.append)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    return out


WTZR = "WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz"


def test_silent_server_is_asked_again(tmp_path, waits, monkeypatch):
    with _Server(silent=3, files={f"/IGS/obs/2024/100/{WTZR}": b"data"}) as server:
        monkeypatch.setattr(mgr, "BKG", server.url)
        assert Downloader(tmp_path).obs("WTZR", "2024-04-09").read_bytes() == b"data"
    assert waits == [1.5, 3.0, 6.0] and len(server.requests) == 5


def test_silent_server_is_not_a_missing_file(tmp_path, waits, monkeypatch):
    from pygnsslab.download import ServerUnavailable

    with _Server(silent=10**6, files={f"/IGS/obs/2024/100/{WTZR}": b"data"}) as server:
        monkeypatch.setattr(mgr, "BKG", server.url)
        dl = Downloader(tmp_path)
        with pytest.raises(ServerUnavailable, match=r"127\.0\.0\.1:\d+ does not answer .*Try again later.*IGS/obs/2024/100") as e:
            dl.obs("WTZR", "2024-04-09")
        assert "no observation file" not in str(e.value)
        assert len(server.requests) == 4 + 3                 # one directory patiently, the three others with one try each
        for ask in (lambda: dl.nav("2024-04-09"), lambda: dl.stations("2024-04-09"), lambda: dl.product("sp3", "2024-04-09", "IGS")):
            with pytest.raises(ServerUnavailable):
                ask()
        server.silent = 0                                    # it is back: the same object finds the file
        assert dl.obs("WTZR", "2024-04-09").name == WTZR
        with pytest.raises(DownloadError, match="no observation file found for ABCD") as e:
            dl.obs("ABCD", "2024-04-09")
        assert not isinstance(e.value, ServerUnavailable)


def test_missing_directory_is_not_a_silent_server(tmp_path, waits, monkeypatch):
    from pygnsslab.download import ServerUnavailable

    with _Server() as server:
        monkeypatch.setattr(mgr, "BKG", server.url)
        with pytest.raises(DownloadError, match="no observation file found") as e:
            Downloader(tmp_path).obs("WTZR", "2024-04-09")
    assert not isinstance(e.value, ServerUnavailable) and waits == []
    with _Server(missing_is=503) as server:                  # overloaded
        monkeypatch.setattr(mgr, "BKG", server.url)
        with pytest.raises(ServerUnavailable, match="HTTP 503"):
            Downloader(tmp_path).obs("WTZR", "2024-04-09")


def test_no_second_choice_because_of_a_silent_server(tmp_path):
    """Other products are taken if a file does not exist, not if its server did not answer."""
    from pygnsslab.download import ServerUnavailable

    class Http(FakeHttp):
        silent = ()

        def fetch(self, url, dest, overwrite=False):
            if any(s in url for s in self.silent):
                raise ServerUnavailable("x does not answer")
            return super().fetch(url, dest, overwrite)

    day, base = "2024-04-09", f"{mgr.AIUB}/CODE/2024/COD0OPSFIN_"
    orbits = [f"{base}{d}0000_01D_05M_ORB.SP3.gz" for d in ("2024099", "2024100", "2024101")]
    rest = [f"{base}20241000000_{x}.gz" for x in ("01D_30S_CLK.CLK", "01D_01D_ERP.ERP", "01D_01D_OSB.BIA")] + [f"{mgr.IGS_FILES}/station/general/igs20.atx.gz"]
    for k, silent in enumerate([(), ("OSB.BIA",), ("CLK.CLK",), ("igs20.atx",), ("2024101",)]):
        dl = Downloader(tmp_path / str(k))
        dl.http = Http(existing=orbits + rest)
        dl.http.silent = silent
        if silent:
            with pytest.raises(ServerUnavailable):
                dl.ppp_products(day)
        else:
            assert None not in dl.ppp_products(day).values()
    dl = Downloader(tmp_path / "missing")                    # not published: the entry is None, as before
    dl.http = Http(existing=orbits + rest[1:])
    assert dl.ppp_products(day)["clk"] is None


def test_programs_that_go_on_say_so(tmp_path):
    import warnings

    from pygnsslab.download import ServerUnavailable
    from pygnsslab.pipeline import reference_position

    class Silent(FakeHttp):
        def list_dir(self, url):
            raise ServerUnavailable("x does not answer")

        def fetch(self, url, dest, overwrite=False):
            raise ServerUnavailable("x does not answer")

    dl = Downloader(tmp_path)
    dl.http = Silent()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert reference_position("WTZR", "2024-04-09", dl) is None
    assert len(w) == 3 and str(w[-1].message) == "WTZR is not looked up in the IGS20 frame, because x does not answer"
    dl.http = FakeHttp()                                     # the files do not exist: no warning
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert reference_position("WTZR", "2024-04-09", dl) is None
