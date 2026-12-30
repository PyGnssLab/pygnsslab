"""SINEX files of static solutions and networks: written, read again, and compared with the layout of a file of the EPN."""

import numpy as np
import pytest

from pygnsslab import cli, extensions, io, pipeline
from pygnsslab.io.sinex import _dms, _fortran, _snx_time
from pygnsslab.positioning.adjustment import Baseline, adjust_network
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.positioning.relative import RelativeConfig

OBS = "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz"
BASE = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
FILES = dict(sp3="IGS0OPSFIN_20241000000_ORB_sample.SP3.gz", clk="IGS0OPSFIN_20241000000_CLK_sample.CLK.gz", antex="igs20_sample.atx.gz")

# lines of the combined daily solution of the EPN of 2026-11-16 (EUR0OPSRAP_20263200000_01D_01D_SOL.SNX)
SITE = " ACOR  A 13434M001 P ACOR00ESP              351 36  3.9  43 21 51.8    66.8"
EPOCHS = " AAER  A    1 P 26:320:00000 26:320:86370 26:320:43185"
ECCENTRICITY = " ACOR  A    1 P 26:320:00000 26:320:86370 UNE   3.0460   0.0000   0.0000"
ESTIMATE = "     1 STAX   AAER  A    1 26:320:37800 m    2 0.411295712591569E+07 .212071E-03"
APRIORI = "     1 STAX   ABMF  A    1 22:348:43185 m    1 0.291978581095034E+07 .000000E+00"        # CODE, 2022-12-14
PHASE_CENTER = " AOAD/M_T        NONE ----- 0.0918 0.0007 -.0005 0.1203 -.0003 -.0007 IGS20_2233"
MATRIX = "     3     1  0.39015179752604E-07  0.33755824131035E-08  0.54053820277879E-07"


@pytest.fixture(scope="module")
def ppp_solution(data):
    return pipeline.ppp_files(data / OBS, config=PPPConfig(systems="G", interval=300.0), **{k: data / v for k, v in FILES.items()})


@pytest.fixture(scope="module")
def baseline(data):
    return pipeline.relative_files(data / OBS, data / BASE, data / "brdc1000.24n.gz", config=RelativeConfig(systems="G", interval=120.0))


def _columns(line):
    """Positions at which the fields of a line end."""
    return [k for k in range(len(line)) if line[k] != " " and (k + 1 == len(line) or line[k + 1] == " ")]


def test_numbers_have_the_form_of_fortran():
    assert _fortran(4112957.12591569, 15, 21) == "0.411295712591569E+07"
    assert _fortran(-360328.557133254, 15, 21) == "-.360328557133254E+06"
    assert _fortran(2.12071e-4, 6, 11) == ".212071E-03"
    assert _fortran(-1.23e-9, 14, 21) == "-0.12300000000000E-08"
    assert _fortran(0.0, 6, 11) == ".000000E+00"
    assert _fortran(0.99999999, 6, 12) == "0.100000E+01"                                      # rounded up
    assert _dms(351.6010833) == "351 36  3.9" and _dms(-5.2521944) == " -5 15  7.9" and _dms(-0.5) == " -0 30  0.0"
    assert _dms(9.99999999) == " 10  0  0.0"
    assert _snx_time("2026-11-16T11:59:45") == "26:320:43185" and _snx_time("2024-12-31T00:00") == "24:366:00000"


def test_solution(ppp_solution, data, tmp_path):
    sol, path = ppp_solution, tmp_path / "zimm.snx"
    sol.write(path)
    text = path.read_text(encoding="ascii").splitlines()
    assert text[0].startswith("%=SNX 2.02 --- ") and text[0].endswith(" P 00003 2 S") and text[-1] == "%ENDSNX"
    assert text[0][32:57] == "24:100:00000 24:100:10500"
    assert max(len(line) for line in text) <= 80
    opened = [line[1:] for line in text if line[0] == "+"]
    assert opened == [line[1:] for line in text if line[0] == "-"]                          # every block is closed
    # all blocks that the description of SINEX 2.02 calls mandatory for a covariance matrix from GPS
    assert opened == ["FILE/REFERENCE", "FILE/COMMENT", "SITE/ID", "SITE/RECEIVER", "SITE/ANTENNA", "SITE/GPS_PHASE_CENTER", "SITE/ECCENTRICITY",
                      "SOLUTION/EPOCHS", "SOLUTION/ESTIMATE", "SOLUTION/APRIORI", "SOLUTION/MATRIX_ESTIMATE L COVA"]

    assert io.detect_format(path) == "sinex"
    snx = io.read(path)
    assert snx.stations == ["ZIMM"]
    est = snx.estimates["ZIMM", "1"]
    assert np.allclose(est["xyz"], sol.final_xyz, atol=2e-8, rtol=0)
    assert np.allclose(est["sigma"], np.sqrt(np.diag(sol.final_cov)), rtol=1e-5)
    assert est["start"] == sol.epochs[0] and est["end"] == sol.epochs[-1]
    assert est["epoch"] == np.datetime64("2024-04-09T01:27:30")
    parameters, cov = io.read_sinex_covariance(path)
    assert parameters == [(f"STA{c}", "ZIMM", "1") for c in "XYZ"]
    assert np.allclose(cov, sol.final_cov, rtol=1e-12)
    h, site = io.read_rinex_obs(data / OBS).header, snx.sites["ZIMM"]
    assert site.domes == h.marker_number.strip() == "14001M004"
    assert site.receiver == h.receiver_type.strip()[:20] and site.antenna == h.antenna_type.rstrip()
    assert np.allclose(site.eccentricity, h.antenna_delta[[0, 2, 1]])                       # height, east, north -> up, north, east


def test_columns_are_those_of_the_epn(ppp_solution, tmp_path):
    ppp_solution.write(tmp_path / "z.snx")
    blocks = io.read_sinex_blocks(tmp_path / "z.snx")
    for line, real in ((blocks["SITE/ID"][0], SITE), (blocks["SOLUTION/EPOCHS"][0], EPOCHS), (blocks["SITE/ECCENTRICITY"][0], ECCENTRICITY),
                       (blocks["SOLUTION/ESTIMATE"][0], ESTIMATE), (blocks["SOLUTION/APRIORI"][0], APRIORI),
                       (blocks["SITE/GPS_PHASE_CENTER"][0], PHASE_CENTER), (blocks["SOLUTION/MATRIX_ESTIMATE L COVA"][2], MATRIX)):
        assert len(line) == len(real)
        a, b = _columns(line), _columns(real)
        assert a == b or line[21:43].strip() != real[21:43].strip() and [k for k in a if k > 43] == [k for k in b if k > 43], line


def test_baseline_and_several_solutions(baseline, ppp_solution, tmp_path):
    baseline.write(tmp_path / "b.snx")
    snx = io.read_sinex(tmp_path / "b.snx")
    assert snx.stations == ["ZIM2", "ZIMM"]
    assert np.allclose(snx.estimates["ZIM2", "1"]["xyz"], baseline.info["base_position"], atol=2e-8, rtol=0)
    assert np.all(snx.estimates["ZIM2", "1"]["sigma"] == 0.0)                              # held fixed
    lines = io.read_sinex_blocks(tmp_path / "b.snx")["SOLUTION/ESTIMATE"]
    assert [line[45] for line in lines] == list("000222")
    # two solutions of one station: numbers 1 and 2, no correlation
    io.write_sinex([ppp_solution, ppp_solution, baseline], tmp_path / "c.snx", agency="abc", organization="an institute", description="test", contact="nobody")
    snx = io.read_sinex(tmp_path / "c.snx")
    assert set(snx.estimates) == {("ZIMM", "1"), ("ZIMM", "2"), ("ZIM2", "1"), ("ZIMM", "3")}
    parameters, cov = io.read_sinex_covariance(tmp_path / "c.snx")
    assert len(parameters) == 12 and np.all(cov[:3, 3:] == 0.0) and np.allclose(cov[3:6, 3:6], ppp_solution.final_cov, rtol=1e-12)
    assert (tmp_path / "c.snx").read_text().startswith("%=SNX 2.02 ABC ")


def test_only_static_solutions(data, tmp_path):
    sol = pipeline.spp_files(data / OBS, data / "brdc1000.24n.gz")
    with pytest.raises(ValueError, match="static"):
        sol.write(tmp_path / "spp.snx")
    assert not (tmp_path / "spp.snx").exists()
    with pytest.raises(ValueError, match="no solutions"):
        io.write_sinex([], tmp_path / "none.snx")
    assert ".snx" in extensions.writers


def _network():
    rng = np.random.default_rng(3)
    xyz = {"AAAA": np.array([4331296.8, 567556.2, 4633134.2]), "BBBB": np.array([4335000.0, 560000.0, 4630500.0]),
           "CCCC": np.array([4329000.0, 575000.0, 4634400.0]), "DDDD": np.array([4333300.0, 572000.0, 4630700.0])}
    cov = 1e-6 * np.array([[4.0, 1.0, 2.0], [1.0, 3.0, 0.5], [2.0, 0.5, 5.0]])
    names = list(xyz)
    return xyz, [Baseline(a, b, xyz[b] - xyz[a] + rng.multivariate_normal(np.zeros(3), cov), cov) for i, a in enumerate(names) for b in names[i + 1:]]


def test_network(tmp_path, capsys):
    from pygnsslab.positioning.adjustment import write_baselines

    xyz, baselines = _network()
    net = adjust_network(baselines, {"AAAA": xyz["AAAA"]})
    with pytest.raises(ValueError, match="epoch"):
        io.write_sinex(net, tmp_path / "n.snx")
    io.write_sinex(net, tmp_path / "n.snx", epoch=("2026-06-15T10:00", "2026-06-15T12:00"))
    snx = io.read_sinex(tmp_path / "n.snx")
    for k, name in enumerate(net.stations):
        assert np.allclose(snx.estimates[name, "1"]["xyz"], net.xyz[k], atol=2e-8, rtol=0)
        assert snx.estimates[name, "1"]["epoch"] == np.datetime64("2026-06-15T11:00")
    _, cov = io.read_sinex_covariance(tmp_path / "n.snx")
    assert np.allclose(cov, net.cov, rtol=1e-12, atol=1e-25)                                 # with the correlations between the stations
    assert np.abs(cov[3:6, 6:9]).max() > 1e-7
    statistics = io.read_sinex_blocks(tmp_path / "n.snx")["SOLUTION/STATISTICS"]
    values = {line[1:31].strip(): float(line[32:54]) for line in statistics}
    assert values["NUMBER OF OBSERVATIONS"] == 18 and values["NUMBER OF UNKNOWNS"] == 9 and values["NUMBER OF DEGREES OF FREEDOM"] == net.dof == 9
    assert values["VARIANCE FACTOR"] == pytest.approx(net.variance_factor)

    write_baselines(baselines, tmp_path / "b.csv")
    args = ["adjust", str(tmp_path / "b.csv"), "--fix", "AAAA", *(repr(float(v)) for v in xyz["AAAA"]), "--out", str(tmp_path / "cli.snx")]
    assert cli.main([*args, "--epoch", "2026-06-15T11:00"]) == 0
    assert np.allclose(io.read_sinex(tmp_path / "cli.snx").coordinates("DDDD"), net.xyz[net.stations.index("DDDD")], atol=1e-4)
    assert cli.main(args) != 0 and "epoch" in capsys.readouterr().err

    twice = adjust_network([Baseline(b.start + "1", b.end + ("2" if b.end == "DDDD" else "1"), b.vector, b.cov) for b in baselines], {"AAAA1": xyz["AAAA"]})
    io.write_sinex(twice, tmp_path / "t.snx", epoch="2026-06-15")
    same = adjust_network([Baseline("ST" + "AB" + b.start[0], "ST" + "AB" + b.end[0], b.vector, b.cov) for b in baselines], {"STABA": xyz["AAAA"]})
    with pytest.raises(ValueError, match="not unique"):
        io.write_sinex(same, tmp_path / "s.snx", epoch="2026-06-15")


def test_antennas_and_a_priori_values(ppp_solution, baseline, data, tmp_path):
    ppp_solution.write(tmp_path / "z.snx")
    blocks = io.read_sinex_blocks(tmp_path / "z.snx")
    h = io.read_rinex_obs(data / OBS).header
    antenna = io.read_antex(data / FILES["antex"]).receiver(h.antenna_type)
    line = blocks["SITE/GPS_PHASE_CENTER"][0]
    assert line[1:21].rstrip() == h.antenna_type.rstrip() and line[22:27] == "-----" and line[70:80].strip() == antenna.sinex_code
    for start, band in ((28, "G01"), (49, "G02")):
        north, east, up = antenna.pco(band)
        assert np.allclose([float(line[k: k + 6]) for k in range(start, start + 21, 7)], [up, north, east], atol=6e-5)
    apriori = blocks["SOLUTION/APRIORI"]
    xyz, sigma = ppp_solution.info["a_priori"], ppp_solution.info["a_priori_sigma"]
    assert np.allclose([float(x[47:68]) for x in apriori], xyz, atol=2e-8, rtol=0) and np.linalg.norm(xyz - ppp_solution.final_xyz) > 1e-3
    assert [float(x[69:80]) for x in apriori] == [sigma] * 3 == [100.0] * 3
    # the base is held: code 0; without calibrations the offsets are zero and the model is unknown
    baseline.write(tmp_path / "b.snx")
    blocks = io.read_sinex_blocks(tmp_path / "b.snx")
    assert blocks["_header"][0].endswith(" P 00006 0 S")
    assert all(line.endswith("0.0000 0.0000 0.0000 0.0000 0.0000 0.0000 ----------") for line in blocks["SITE/GPS_PHASE_CENTER"])
    assert [x[45] for x in blocks["SOLUTION/APRIORI"]] == list("000222")


def test_network_with_headers_and_without_fixed_stations(tmp_path, data):
    xyz, baselines = _network()
    free = adjust_network(baselines, approximate=xyz)
    header = io.read_rinex_obs(data / OBS).header
    io.write_sinex(free, tmp_path / "f.snx", epoch="2026-06-15", headers={"BBBB": header}, antex=io.read_antex(data / FILES["antex"]))
    blocks = io.read_sinex_blocks(tmp_path / "f.snx")
    assert blocks["_header"][0].endswith(" P 00012 1 S")
    apriori = blocks["SOLUTION/APRIORI"]
    assert len(blocks["SOLUTION/ESTIMATE"]) == 12 and len(apriori) == 15
    assert [x[7:26] for x in apriori[12:]] == [f"T{c}     ---- -- ----" for c in "XYZ"] and {x[45] for x in apriori} == {"1"}
    assert "AAAA CCCC DDDD" in " ".join(blocks["FILE/COMMENT"])
    receivers = {x[1:5]: x[42:62].strip() for x in blocks["SITE/RECEIVER"]}
    assert receivers == {"AAAA": "-" * 20, "BBBB": header.receiver_type.strip()[:20], "CCCC": "-" * 20, "DDDD": "-" * 20}
    assert [x[1:21].strip() for x in blocks["SITE/GPS_PHASE_CENTER"]] == ["-" * 20, header.antenna_type.rstrip()]
    snx = io.read_sinex(tmp_path / "f.snx")
    assert np.allclose(snx.sites["BBBB"].eccentricity, header.antenna_delta[[0, 2, 1]]) and np.all(snx.sites["AAAA"].eccentricity == 0.0)


def test_correlations_are_read(ppp_solution, tmp_path):
    ppp_solution.write(tmp_path / "a.snx")
    cov = ppp_solution.final_cov
    sigma = np.sqrt(np.diag(cov))
    corr = cov / np.outer(sigma, sigma)
    np.fill_diagonal(corr, sigma)
    text = (tmp_path / "a.snx").read_text()
    head = text[:text.index("+SOLUTION/MATRIX_ESTIMATE")]
    rows = [f" {i + 1:5d} {1:5d} " + " ".join(_fortran(corr[i, j], 14, 21) for j in range(i + 1)) for i in range(3)]
    (tmp_path / "b.snx").write_text(head + "\n".join(["+SOLUTION/MATRIX_ESTIMATE L CORR", *rows, "-SOLUTION/MATRIX_ESTIMATE L CORR", "%ENDSNX", ""]))
    assert np.allclose(io.read_sinex_covariance(tmp_path / "b.snx")[1], cov, rtol=1e-10)
    (tmp_path / "c.snx").write_text(head + "%ENDSNX\n")
    with pytest.raises(io.FormatError):
        io.read_sinex_covariance(tmp_path / "c.snx")
