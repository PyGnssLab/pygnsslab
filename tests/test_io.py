import gzip

import numpy as np
import pytest

from pygnsslab import io
from pygnsslab.io.common import FormatError, fixed_width_floats, read_lines, unlzw
from pygnsslab.io.hatanaka import crx_to_rnx, crx_to_rnx_lines


def _numeric_equal(a: str, b: str) -> bool:
    """Lines equal up to the '-.123' / '-0.123' formatting variants."""
    fix = lambda s: s.rstrip().replace(" -.", "-0.").replace("  .", " 0.")  # noqa: E731
    return fix(a) == fix(b)


# ---------------------------------------------------------------------------
# compression / low level
# ---------------------------------------------------------------------------

def test_unlzw_roundtrip(data):
    raw = (data / "ankr1000.10m.Z").read_bytes()
    text = unlzw(raw).decode("ascii")
    assert "RINEX VERSION / TYPE" in text.splitlines()[0]
    assert text.rstrip().endswith("50.9")
    assert len(text) == 4765
    with pytest.raises(FormatError):
        unlzw(b"not compressed")


def test_fixed_width_floats():
    recs = [b"  23619095.450 7  -353059.03408", b"                  12345678.123 1"]
    arr = np.frombuffer(b"".join(r.ljust(32) for r in recs), dtype=np.uint8).reshape(2, 32)
    v = fixed_width_floats(arr, [0, 16], 14)
    assert v[0, 0] == 23619095.450 and v[0, 1] == -353059.034
    assert np.isnan(v[1, 0]) and v[1, 1] == 12345678.123


@pytest.mark.parametrize(
    "crx, rnx",
    [
        ("ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz"),
        ("ankr1000_20min.10d.gz", "ankr1000_20min.10o.gz"),
    ],
)
def test_hatanaka_matches_reference_tool(data, crx, rnx):
    mine = crx_to_rnx_lines(read_lines(data / crx))
    ref = read_lines(data / rnx)
    assert len(mine) == len(ref)
    bad = [i for i, (a, b) in enumerate(zip(mine, ref)) if not _numeric_equal(a, b)]
    assert not bad, f"first differing line {bad[0]}: {mine[bad[0]]!r} != {ref[bad[0]]!r}"


def test_crx_to_rnx_file(data, tmp_path):
    src = tmp_path / "zimm1000.24d.gz"
    src.write_bytes((data / "ankr1000_20min.10d.gz").read_bytes())
    out = crx_to_rnx(src)
    assert out.name == "zimm1000.24o"
    assert "RINEX VERSION / TYPE" in out.read_text().splitlines()[0]


# ---------------------------------------------------------------------------
# observations
# ---------------------------------------------------------------------------

def test_rinex3_obs_crx_equals_plain(data):
    a = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
    b = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
    assert a.n_epochs == b.n_epochs == 360
    assert a.header.marker_name == "ZIMM"
    assert a.header.antenna_type == "TRM29659.00     NONE"
    assert a.header.radome == "NONE"
    assert a.interval == 30.0
    assert a.epochs[0] == np.datetime64("2024-04-09T00:00:00")
    ga, gb = a.systems["G"], b.systems["G"]
    assert ga.codes == gb.codes
    assert np.array_equal(ga.values, gb.values, equal_nan=True)
    assert np.array_equal(ga.lli, gb.lli)
    assert np.allclose(a.header.approx_position, [4331297.348, 567555.639, 4633133.728])


def test_rinex3_obs_access(data):
    obs = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
    grid = obs.grid("G", "C1C")
    assert grid.shape == (360, obs.systems["G"].sats.size)
    sat = str(obs.systems["G"].sats[0])
    series = obs.series(sat, "C1C")
    assert np.array_equal(series, grid[:, 0], equal_nan=True)
    # pseudoranges are in a plausible range, phases in cycles
    ok = np.isfinite(grid)
    assert ok.sum() > 2000 and grid[ok].min() > 1.9e7 and grid[ok].max() < 2.7e7
    sub = obs.select(interval=300, systems="G")
    assert sub.n_epochs == 36
    with pytest.raises(KeyError):
        obs.grid("G", "C9Z")
    assert "ZIMM" in obs.summary()


def test_rinex2_obs(data):
    obs = io.read_rinex_obs(data / "ankr1000_20min.10d.gz")
    assert obs.header.version == pytest.approx(2.11)
    assert obs.n_epochs == 40
    assert set(obs.systems) == {"G", "R"}
    # RINEX 2 types are translated to RINEX 3 codes
    assert "C1C" in obs.codes("G") and "C2W" in obs.codes("G") and "L2W" in obs.codes("G")
    assert "C2P" in obs.codes("R")
    assert all(len(s) == 3 and s[0] in "GR" and s[1:].isdigit() for s in obs.satellites)
    plain = io.read_rinex_obs(data / "ankr1000_20min.10o.gz")
    for key in obs.systems:
        assert np.array_equal(obs.systems[key].values, plain.systems[key].values, equal_nan=True)


def test_obs_to_dataframe(data):
    pd = pytest.importorskip("pandas")
    obs = io.read_rinex_obs(data / "ankr1000_20min.10d.gz")
    df = obs.to_dataframe("G")
    assert isinstance(df, pd.DataFrame)
    assert df.index.names == ["epoch", "sat"]
    assert "L1C" in df.columns and len(df) == len(obs.systems["G"])


# ---------------------------------------------------------------------------
# navigation
# ---------------------------------------------------------------------------

def test_nav_rinex2(data):
    nav = io.read_rinex_nav(data / "brdc1000.24n.gz")
    assert nav.systems == ["G"]
    g = nav["G"]
    assert len(g) > 300 and len(g.satellites) >= 30
    row = g.select("G05", np.datetime64("2024-04-09T12:10:00"))
    rec = g.record(row)
    assert rec["toc"] == np.datetime64("2024-04-09T12:00:00")
    assert rec["sqrta"] == pytest.approx(5153.59, abs=0.5)
    assert rec["week"] == 2309
    alpha, beta = nav.klobuchar("G")
    assert alpha.shape == beta.shape == (4,)
    assert g.select("G05", np.datetime64("2024-04-12T00:00:00")) is None


def test_nav_rinex3_mixed(data):
    nav = io.read_rinex_nav(data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz")
    assert set("GREC") <= set(nav.systems)
    assert nav["R"].kind == "state" and nav["G"].kind == "kepler"
    # GLONASS epochs are converted from UTC to GPST (18 s in 2024)
    sec = (nav["R"].toc - nav["R"].toc.astype("datetime64[m]")).astype("timedelta64[s]").astype(int)
    assert set(np.unique(sec)) == {18}
    # BeiDou epochs are converted from BDT to GPST (14 s)
    sec = (nav["C"].toc - nav["C"].toc.astype("datetime64[m]")).astype("timedelta64[s]").astype(int)
    assert 14 in set(np.unique(sec))
    assert set(np.unique(nav["E"].msg)) <= {"INAV", "FNAV"}
    ch = nav.glonass_channels()
    assert all(-7 <= v <= 6 for v in ch.values()) and len(ch) > 15
    assert "GAL" in nav.header.iono and "GPSA" in nav.header.iono
    assert nav.header.leap_seconds == 18


def test_nav_rinex4(data):
    nav = io.read_rinex_nav(data / "BRD400DLR_S_20241000000_02H_MN.rnx.gz")
    assert nav.header.version >= 4.0
    assert {"LNAV", "CNAV"} <= set(np.unique(nav["G"].msg))
    assert {"INAV", "FNAV"} <= set(np.unique(nav["E"].msg))
    kinds = {r["type"] for r in nav.extra}
    assert "ION" in kinds
    assert nav.header.iono  # ionosphere records are mapped to the header table


def test_nav_merge(data):
    a = io.read_rinex_nav(data / "brdc1000.24n.gz")
    n = len(a["G"])
    merged = io.read_rinex_nav(data / "brdc1000.24n.gz", data / "BRDC00IGS_R_20241000000_02H_MN.rnx.gz")
    assert "R" in merged.systems and len(merged["G"]) >= n


# ---------------------------------------------------------------------------
# products
# ---------------------------------------------------------------------------

def test_sp3(data):
    sp3 = io.read_sp3(data / "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz")
    assert sp3.header.version == "c" and sp3.header.coord_system == "IGS20"
    assert sp3.sats.size == 32 and sp3.interval == 900.0
    assert sp3.epochs[0] == np.datetime64("2024-04-08T21:30:00")
    r = np.linalg.norm(sp3.pos, axis=2)
    assert np.nanmin(r) > 2.5e7 and np.nanmax(r) < 2.8e7
    assert np.nanmax(np.abs(sp3.clk)) < 1e-3
    k = int(np.searchsorted(sp3.epochs, np.datetime64("2024-04-09T00:00:00")))
    j = sp3.sat_index("G01")
    assert np.allclose(sp3.pos[k, j], [9420761.074, 12385917.794, -21929150.369])
    assert sp3.clk[k, j] == pytest.approx(178.754027e-6)
    mgx = io.read_sp3(data / "COD0MGXFIN_20241000000_ORB_sample.SP3.gz")
    assert {s[0] for s in mgx.sats} >= set("GREC")
    both = sp3.merge(mgx)
    assert both.sats.size == np.union1d(sp3.sats, mgx.sats).size


def test_clock(data):
    clk = io.read_rinex_clk(data / "IGS0OPSFIN_20241000000_CLK_sample.CLK.gz")
    assert clk.interval == 30.0 and clk.sats.size == 32
    assert clk.header.analysis_center == "IGS"
    assert clk.bias[0, 0] == pytest.approx(1.787540274487e-04)
    assert "ZIMM" not in clk.header.stations and "WTZR" in clk.header.stations
    assert np.allclose(clk.header.stations["WTZR"], [4075580.241, 931854.126, 4801568.323], atol=0.01)


def test_antex(data):
    atx = io.read_antex(data / "igs20_sample.atx.gz")
    assert len(atx.satellites) >= 31
    sat = atx.satellite("G05", "2024-04-09")
    assert sat.type.startswith("BLOCK IIR-M") and sat.is_satellite
    assert sat.pco("G01")[2] == pytest.approx(0.74263, abs=1e-5)
    assert atx.satellite("G05", "1990-01-01") is None
    rcv = atx.receiver("LEIAR25.R3      LEIT")
    assert rcv is not None and rcv.dazi == 5.0
    assert rcv.pcv("G01", 0.0) == pytest.approx(0.0, abs=1e-6)
    # unknown radome falls back to NONE, unknown type to None
    assert atx.receiver("TRM29659.00     XXXX").type.strip().endswith("NONE")
    assert atx.receiver("NO SUCH ANTENNA") is None
    # frequency fallback (the Trimble choke ring has no Galileo calibration in this file or uses GPS)
    assert rcv.resolve("E07") is not None


def test_erp(data):
    erp = io.read_erp(data / "IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz")
    assert len(erp) == 7
    xp, yp, ut1, lod = erp.at(np.datetime64("2024-04-09T12:00:18"))
    arcsec = np.pi / 180 / 3600
    assert xp / arcsec == pytest.approx(-0.009067, abs=1e-5)
    assert yp / arcsec == pytest.approx(0.359809, abs=1e-5)
    assert ut1 == pytest.approx(-0.0171689, abs=1e-6)


def test_bias(data):
    dsb = io.read_bias(data / "CAS0OPSRAP_20241000000_01D_01D_DCB_sat.BIA.gz")
    v = dsb.code_dsb("G01", "C1C", "C1W", "2024-04-09T10:00:00")
    assert v == pytest.approx(-0.6950e-9 * 299792458.0)
    assert dsb.code_dsb("G01", "C1W", "C1C", "2024-04-09") == pytest.approx(-v)
    assert dsb.code_dsb("G01", "C1C", "C9Z") is None
    osb = io.read_bias(data / "COD0OPSFIN_20241000000_OSB_sample.BIA.gz")
    assert osb.has_osb() and osb.code_osb("G01", "C1C", "2024-04-09") is not None
    assert osb.code_dsb("G01", "C1C", "C1W") == pytest.approx(
        osb.code_osb("G01", "C1C") - osb.code_osb("G01", "C1W")
    )


def test_sinex(data, zimm_ref):
    snx = io.read_sinex(data / "IGS20_sample.ssc.gz")
    assert set(snx.stations) == {"ISTA", "MATE", "WTZR", "ZIMM"}
    xyz = snx.coordinates("ZIMM", "2024-04-09")
    # reference frame propagated with its velocity agrees with the daily solution
    assert np.linalg.norm(xyz - zimm_ref) < 0.02
    assert snx.sites["ZIMM"].domes == "14001M004"
    assert snx.coordinates("NOPE") is None


def test_ionex(data):
    inx = io.read_ionex(data / "COD0OPSFIN_20241000000_GIM_sample.INX.gz")
    assert inx.tec.shape == (3, 71, 73) and inx.height == 450e3
    # exact at a grid node, smooth in between
    assert inx.vtec(inx.epochs[1], np.radians(inx.lats[10]), np.radians(inx.lons[20])) == pytest.approx(inx.tec[1, 10, 20])
    v = inx.vtec(np.datetime64("2024-04-09T00:30:00"), np.radians(41.1), np.radians(29.0))
    assert 1.0 < v < 100.0
    d = inx.slant_delay(np.datetime64("2024-04-09T00:30:00"), np.radians(41.1), np.radians(29.0), 0.3, np.radians(30), 1575.42e6)
    assert d > 0.162 * v  # more than the vertical delay
    # a satellite without orbit has no pierce point
    lat, lon = np.radians([41.1, np.nan]), np.radians([29.0, 29.0])
    two = inx.vtec(np.datetime64("2024-04-09T00:30:00"), lat, lon)
    assert two[0] == pytest.approx(v) and np.isnan(two[1])
    assert np.isnan(inx.vtec(np.datetime64("2024-04-09T00:30:00"), np.nan, 0.5))


def test_met(data):
    met = io.read_rinex_met(data / "ankr1000.10m.Z")
    assert met.header.types == ["PR", "TD", "HR"]
    assert met.epochs.size == 96 and met.values[0, 0] == 910.5
    assert met.at(met.epochs[0], "TD") == pytest.approx(2.8)


def test_sinex_tro(data):
    tro = io.read_sinex_tro(data / "COD0OPSFIN_20241000000_TRO_sample.TRO.gz")
    assert "ZIMM" in tro.stations
    assert 1.9 < tro.ztd("ZIMM", np.datetime64("2024-04-09T12:00:00")) < 2.4


def test_blq():
    from pygnsslab.io.blq import parse_blq

    text = ["$$ comment", "  ONSA", "$$ model"] + ["  " + " ".join(f"{0.001 * (r + 1) + 0.0001 * c:.5f}" for c in range(11)) for r in range(3)] + [
        "  " + " ".join(f"{10.0 * r + c:.1f}" for c in range(11)) for r in range(3)
    ]
    blq = parse_blq(text)
    assert blq["ONSA"]["amplitude"].shape == (3, 11) and blq["ONSA"]["phase"][2, 10] == 30.0


def test_detect_and_read(data):
    expected = {
        "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz": "rinex_obs",
        "ankr1000_20min.10o.gz": "rinex_obs",
        "brdc1000.24n.gz": "rinex_nav",
        "BRD400DLR_S_20241000000_02H_MN.rnx.gz": "rinex_nav",
        "ankr1000.10m.Z": "rinex_met",
        "IGS0OPSFIN_20241000000_CLK_sample.CLK.gz": "rinex_clk",
        "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz": "sp3",
        "igs20_sample.atx.gz": "antex",
        "IGS20_sample.ssc.gz": "sinex",
        "COD0OPSFIN_20241000000_TRO_sample.TRO.gz": "sinex_tro",
        "COD0OPSFIN_20241000000_OSB_sample.BIA.gz": "bias",
        "COD0OPSFIN_20241000000_GIM_sample.INX.gz": "ionex",
        "IGS0OPSFIN_20240980000_07D_01D_ERP.ERP.gz": "erp",
    }
    for name, kind in expected.items():
        assert io.detect_format(data / name) == kind, name
    assert type(io.read(data / "IGS0OPSFIN_20241000000_ORB_sample.SP3.gz")).__name__ == "SP3"


def test_wrong_format_raises(data, tmp_path):
    with pytest.raises(FormatError):
        io.read_rinex_obs(data / "brdc1000.24n.gz")
    with pytest.raises(FormatError):
        io.read_sp3(data / "brdc1000.24n.gz")
    junk = tmp_path / "junk.txt"
    junk.write_text("hello\n")
    assert io.detect_format(junk) == "unknown"
    with pytest.raises(FormatError):
        io.read(junk)


@pytest.mark.parametrize("name", ["ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", "ankr1000_20min.10d.gz"])
def test_rinex_writer_round_trip(data, tmp_path, name):
    a = io.read_rinex_obs(data / name)
    out = io.write_rinex_obs(a, tmp_path / "copy.rnx.gz")
    b = io.read_rinex_obs(out)
    assert b.header.version == pytest.approx(3.04)
    assert np.array_equal(a.epochs, b.epochs) and np.array_equal(a.epoch_flags, b.epoch_flags)
    assert set(a.systems) == set(b.systems)
    for key in a.systems:
        for code in a.codes(key):
            assert np.array_equal(a.grid(key, code), b.grid(key, code), equal_nan=True), (key, code)
            assert np.array_equal(a.grid(key, code, "lli"), b.grid(key, code, "lli"))
            assert np.array_equal(a.grid(key, code, "ssi"), b.grid(key, code, "ssi"))
    for attr in ("marker_name", "receiver_type", "antenna_type", "observer", "agency"):
        assert getattr(a.header, attr) == getattr(b.header, attr)
    assert np.allclose(a.header.approx_position, b.header.approx_position, atol=1e-4)
    assert np.allclose(a.header.antenna_delta, b.header.antenna_delta, atol=1e-4)


def test_rinex_writer_text_layout(data):
    from pygnsslab.io.rinex_writer import rinex_obs_lines

    obs = io.read_rinex_obs(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(interval=900)
    lines = rinex_obs_lines(obs)
    assert lines[0].endswith("RINEX VERSION / TYPE") and lines[0].startswith("     3.04           OBSERVATION DATA")
    end = next(i for i, l in enumerate(lines) if l.endswith("END OF HEADER"))
    assert all(len(l) <= 80 for l in lines[: end + 1])
    first = lines[end + 1]
    assert first.startswith("> 2024 04 09 00 00  0.0000000  0") and int(first[32:35]) == 10
    sat = lines[end + 2]
    assert sat[:3] == "G05" or sat[0] == "G"
    assert float(sat[3:17]) > 1.9e7           # first observable is a pseudorange
    assert sum(1 for l in lines if l.startswith(">")) == obs.n_epochs == 12


def test_antex_pcv_handles_nan(data):
    atx = io.read_antex(data / "igs20_sample.atx.gz")
    sat = atx.satellite("G05", "2024-04-09")
    v = sat.pcv("G01", np.array([0.1, np.nan, 0.2]))
    assert np.isfinite(v[0]) and np.isnan(v[1]) and np.isfinite(v[2])
    assert np.isnan(sat.pcv("G01", np.nan))
    rcv = atx.receiver("LEIAR25.R3      LEIT")
    w = rcv.pcv("G01", np.array([0.3, 0.4]), np.array([np.nan, 1.0]))
    assert np.isnan(w[0]) and np.isfinite(w[1])


def test_merge_obs(data, tmp_path):
    src = data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
    full = io.read_rinex_obs(src)
    a = full.select(end="2024-04-09T01:00:00")
    b = full.select(start="2024-04-09T00:50:00", end="2024-04-09T02:00:00")     # overlaps with a
    c = full.select(start="2024-04-09T02:00:30")
    merged = io.merge_obs([c, a, b])                                           # any order
    assert np.array_equal(merged.epochs, full.epochs)
    for code in full.codes("G"):
        assert np.array_equal(merged.grid("G", code), full.grid("G", code), equal_nan=True)
        assert np.array_equal(merged.grid("G", code, "lli"), full.grid("G", code, "lli"))
    # reading several files at once does the same
    pa, pb = io.write_rinex_obs(a, tmp_path / "a.rnx"), io.write_rinex_obs(c, tmp_path / "c.rnx")
    two = io.read_rinex_obs(pa, pb)
    assert two.n_epochs == a.n_epochs + c.n_epochs
    assert two.epochs[0] == full.epochs[0] and two.epochs[-1] == full.epochs[-1]
    # different code sets are united
    d = full.select(end="2024-04-09T00:10:00")
    s = d.systems["G"]
    keep = [j for j, name in enumerate(s.codes) if name[1] == "1"]
    s.codes, s.values, s.lli, s.ssi = [s.codes[j] for j in keep], s.values[:, keep], s.lli[:, keep], s.ssi[:, keep]
    mixed = io.merge_obs([d, c])
    assert set(mixed.codes("G")) == set(full.codes("G"))
    assert np.isnan(mixed.grid("G", "C2W")[0]).all() and np.isfinite(mixed.grid("G", "C1C")[0]).any()
    assert io.merge_obs([a]) is a
