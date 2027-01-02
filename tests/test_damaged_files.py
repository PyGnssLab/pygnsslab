"""Files that are incomplete or damaged, downloads that break off, antennas without a calibration: a clear message, never silence."""

import bz2
import copy
import gzip
import lzma
import socket
import threading
import warnings
import zipfile

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.download import DownloadError
from pygnsslab.download.http import HttpClient
from pygnsslab.io.antex import receiver_calibration
from pygnsslab.io.common import FormatError, decompress_bytes
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.ppp_uc import UCPPPConfig
from pygnsslab.positioning.relative import RelativeConfig

OBS, BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
SP3 = "COD0OPSFIN_20241000000_ORB_sample.SP3.gz"
MARKED = {
    SP3: (io.read_sp3, "EOF"), "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz": (io.read_bias, "%=ENDBIA"), "igs20_sample.atx.gz": (io.read_antex, "END OF ANTENNA"),
    "IGS20_sample.ssc.gz": (io.read_sinex, "%ENDSNX"), "COD0OPSFIN_20241000000_ATT_sample.OBX.gz": (io.read_orbex, "%END_ORBEX"),
    "COD0OPSFIN_20241000000_TRO_sample.TRO.gz": (io.read_sinex_tro, "%=ENDTRO"),
}
UNMARKED = {BASE: io.read_rinex_obs, "brdc1000.24n.gz": io.read_rinex_nav, "COD0OPSFIN_20241000000_CLK_sample.CLK.gz": io.read_rinex_clk}


def _text(data, name):
    return decompress_bytes((data / name).read_bytes())


# ---- files ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["gz", "bz2", "xz", "zip"])
def test_half_a_compressed_file(data, tmp_path, kind):
    path = tmp_path / f"orbit.sp3.{kind}"
    if kind == "zip":
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("orbit.sp3", _text(data, SP3))
    else:
        path.write_bytes({"gz": gzip, "bz2": bz2, "xz": lzma}[kind].compress(_text(data, SP3)))
    assert io.read_sp3(path).epochs.size
    raw = path.read_bytes()
    path.write_bytes(raw[: len(raw) // 2])
    with pytest.raises(FormatError, match="damaged or incomplete; delete it and get it again") as caught:
        io.read_sp3(path)
    assert str(path) in str(caught.value)


def test_command_line_says_it_in_one_line(data, tmp_path, capsys):
    path = tmp_path / "half.crx.gz"
    path.write_bytes((data / OBS).read_bytes()[:60000])
    for command in (["spp", str(path), "--nav", str(data / "brdc1000.24n.gz")], ["info", str(path)]):
        assert cli.main(command) == 1
        text = capsys.readouterr().err
        assert text.startswith("error: ") and "half.crx.gz" in text and "incomplete" in text and "Traceback" not in text and text.count("\n") == 1


@pytest.mark.parametrize("name", MARKED)
def test_text_without_its_end_mark(data, tmp_path, name):
    read, mark = MARKED[name]
    text, path = _text(data, name), tmp_path / name[:-3]
    path.write_bytes(text)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        read(path)
        read(data / name)
    path.write_bytes(text[: int(0.8 * len(text))])
    with pytest.warns(UserWarning, match="probably incomplete") as caught:
        read(path)
    assert mark in str(caught[0].message) and str(path) in str(caught[0].message)


@pytest.mark.parametrize("name", UNMARKED)
def test_rinex_that_ends_in_the_middle_of_a_line(data, tmp_path, name):
    text, path = _text(data, name), tmp_path / name[:-3]
    cut = text.rindex(b"\n", 0, int(0.8 * len(text))) + 9
    path.write_bytes(text[:cut])
    with pytest.warns(UserWarning, match="middle of a line"):
        UNMARKED[name](path)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        UNMARKED[name](data / name)


def test_compact_rinex_that_cannot_be_decoded(data, tmp_path):
    text, path = _text(data, OBS), tmp_path / "half.crx"
    for share in (0.31, 0.5, 0.77):
        path.write_bytes(text[: int(share * len(text))])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with pytest.raises(FormatError, match="half.crx"):
                io.read_rinex_obs(path)


# ---- downloads --------------------------------------------------------------------------------------------------

def _server(answers):
    """A server that sends the given parts of an answer of 1000 bytes, one after the other, and breaks off."""
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    s.listen(5)

    def serve():
        for n in answers:
            c, _ = s.accept()
            c.recv(4096)
            c.sendall(b"HTTP/1.1 200 OK\r\nContent-Type: application/gzip\r\nContent-Length: 1000\r\nConnection: close\r\n\r\n" + b"x" * n)
            c.close()

    threading.Thread(target=serve, daemon=True).start()
    return f"http://127.0.0.1:{s.getsockname()[1]}/file.gz"


def test_a_download_that_breaks_off_is_not_kept(tmp_path, monkeypatch):
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    monkeypatch.setattr("pygnsslab.download.http.time.sleep", lambda s: None)
    with pytest.raises(DownloadError, match="400 of 1000 bytes"):
        HttpClient(retries=2).fetch(_server([400, 400]), tmp_path / "a" / "file.gz")
    assert not list((tmp_path / "a").iterdir())
    path = HttpClient(retries=3).fetch(_server([400, 999, 1000]), tmp_path / "b" / "file.gz")      # the third attempt succeeds
    assert path.stat().st_size == 1000 and [p.name for p in path.parent.iterdir()] == ["file.gz"]


# ---- antennas ---------------------------------------------------------------------------------------------------

def _messages(run):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sol = run()
    return sol, [str(w.message) for w in caught if "phase centre" in str(w.message) or "antenna calibration" in str(w.message)]


def test_antenna_without_calibration_is_reported(data):
    name = lambda kind: data / f"COD0OPSFIN_20241000000_{kind}"  # noqa: E731
    files = dict(sp3=name("ORB_sample.SP3.gz"), clk=name("CLK_sample.CLK.gz"), bias=name("OSB_GPS_sample.BIA.gz"), antex=data / "igs20_sample.atx.gz")
    obs = io.read_rinex_obs(data / OBS).select(interval=300)
    other, silent = copy.deepcopy(obs), copy.deepcopy(obs)
    other.header.antenna_type, silent.header.antenna_type = "TRM59800.99     NONE", " " * 20
    base = io.read_rinex_obs(data / BASE).select(interval=300)
    runs = {
        "ppp": lambda o, **k: pipeline.ppp_files(o, config=PPPConfig(systems="G", **k), **files),
        "ppp-uc": lambda o, **k: pipeline.ppp_uc_files(o, config=UCPPPConfig(systems="G", frequencies=2, mode="static", **k), **files),
        "relative": lambda o, **k: pipeline.relative_files(o, base, nav=data / "brdc1000.24n.gz", base_position=base.header.approx_position, antex=files["antex"],
                                                            config=RelativeConfig(systems="G", **k)),
    }
    for engine, run in runs.items():
        sol, text = _messages(lambda: run(obs))
        assert not text, engine
        sol, text = _messages(lambda: run(other))
        assert len(text) == 1 and "'TRM59800.99 NONE' of ZIMM in igs20_sample.atx.gz" in text[0] and "similar names: TRM59800.00" in text[0], (engine, text)
        assert (sol.info["antennas"]["rover"] if engine == "relative" else sol.info["receiver_antenna"]) is None
        _, text = _messages(lambda: run(silent))
        assert len(text) == 1 and "ZIMM does not name its antenna" in text[0]
        assert not _messages(lambda: run(other, receiver_antenna=False))[1]              # switched off on purpose


def test_satellite_without_calibration_is_reported(data):
    atx = io.read_antex(data / "igs20_sample.atx.gz")

    class Without:
        path, receiver, receiver_types = atx.path, atx.receiver, atx.receiver_types

        @staticmethod
        def satellite(sat, epoch):
            return None if sat == "G05" else atx.satellite(sat, epoch)

    name = lambda kind: data / f"COD0OPSFIN_20241000000_{kind}"  # noqa: E731
    p = pipeline.load_products(name("ORB_sample.SP3.gz"), name("CLK_sample.CLK.gz"), bias=name("OSB_GPS_sample.BIA.gz"))
    obs = io.read_rinex_obs(data / OBS).select(interval=300)
    _, text = _messages(lambda: pipeline.ppp(obs, p.ephemeris, Without(), p.bias, config=PPPConfig(systems="G")))
    assert len(text) == 1 and "no antenna calibration for G05:" in text[0]


def test_radome_without_calibration_falls_back(data):
    header = copy.deepcopy(io.read_rinex_obs(data / OBS).header)
    header.antenna_type = "TRM59800.00     SCIS"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert receiver_calibration(io.read_antex(data / "igs20_sample.atx.gz"), header).type == "TRM59800.00     NONE"      # usual in the IGS
    assert np.isfinite(io.read_antex(data / "igs20_sample.atx.gz").receiver("TRM59800.00").pco("G01")).all()
