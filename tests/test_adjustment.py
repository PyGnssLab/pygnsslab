"""Adjustment of baseline networks."""

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import enu_rotation, enu_to_ecef, geodetic_to_ecef
from pygnsslab.positioning.adjustment import Baseline, _as_normal, adjust_network, loop_misclosures, read_baselines, write_baselines
from pygnsslab.positioning.relative import RelativeConfig

LAT, LON = np.radians(41.0), np.radians(29.0)
A = np.array(geodetic_to_ecef(LAT, LON, 100.0), dtype=float)
OFFSETS = {"A": (0, 0, 0), "B": (8000, 1000, 20), "C": (3000, 7000, -10), "D": (9000, 9000, 50), "E": (-4000, 5000, 5)}
TRUE = {k: A + enu_to_ecef(np.array(v, dtype=float), LAT, LON) for k, v in OFFSETS.items()}
PAIRS = ["AB", "AC", "AE", "BC", "BD", "CD", "CE"]
ROT = enu_rotation(LAT, LON)


def _network(rng, scale=1.0, sigma=(0.003, 0.004, 0.009)):
    q = ROT.T @ np.diag(np.square(sigma)) @ ROT
    low = np.linalg.cholesky(q) * scale
    return [Baseline(p[0], p[1], TRUE[p[1]] - TRUE[p[0]] + low @ rng.normal(size=3), q) for p in PAIRS]


def test_against_a_direct_solution():
    """The same adjustment with one design matrix for all observations."""
    b = _network(np.random.default_rng(1))
    net = adjust_network(b, fixed={"A": TRUE["A"], "D": TRUE["D"]})
    names = ["B", "C", "E"]
    a, l, p = np.zeros((21, 9)), np.zeros(21), np.zeros((21, 21))
    for i, o in enumerate(b):
        rows = slice(3 * i, 3 * i + 3)
        l[rows], p[rows, rows] = o.vector, np.linalg.inv(o.cov)
        for s, sign in ((o.start, -1.0), (o.end, 1.0)):
            if s in names:
                a[rows, 3 * names.index(s): 3 * names.index(s) + 3] = sign * np.eye(3)
            else:
                l[rows] -= sign * TRUE[s]
    q = np.linalg.inv(a.T @ p @ a)
    x = q @ a.T @ p @ l
    v = a @ x - l
    s2 = v @ p @ v / 12
    assert net.dof == 12 and net.variance_factor == pytest.approx(s2, rel=1e-6)
    for i, s in enumerate(names):
        assert np.allclose(net.coordinates(s), x[3 * i: 3 * i + 3], rtol=0, atol=1e-6)
        k = net.stations.index(s)
        assert np.allclose(net.cov[3 * k: 3 * k + 3, 3 * k: 3 * k + 3], max(s2, 1.0) * q[3 * i: 3 * i + 3, 3 * i: 3 * i + 3], rtol=1e-6, atol=1e-14)
    assert np.array_equal(net.coordinates("A"), TRUE["A"]) and np.all(net.sigma("A") == 0.0)
    # redundancy numbers add up to the redundancy of the network
    assert 3 * sum(r.redundancy for r in net.baselines) == pytest.approx(12, abs=1e-6)


def test_uncertainties_and_variance_factor_are_right():
    """Many simulated networks whose baselines are three times worse than stated."""
    z, factor, tests = [], [], []
    for seed in range(300):
        net = adjust_network(_network(np.random.default_rng(seed), scale=3.0), fixed={"A": TRUE["A"]})
        factor.append(net.variance_factor)
        for s in "BCDE":
            z.append(ROT @ (net.coordinates(s) - TRUE[s]) / net.sigma(s))
        tests += [r.test for r in net.baselines]
    assert np.mean(factor) == pytest.approx(9.0, rel=0.08)
    assert np.sqrt(np.mean(np.square(z))) == pytest.approx(1.0, abs=0.12)
    low, high = net.limits
    assert net.dof == 9 and low == pytest.approx(2.700 / 9, rel=0.02) and high == pytest.approx(19.023 / 9, rel=0.02)      # table of chi-square


def test_an_outlier_is_found():
    b = _network(np.random.default_rng(4))
    b[3].vector = b[3].vector + enu_to_ecef(np.array([0.05, -0.03, 0.02]), LAT, LON)          # B - C
    kept = adjust_network(b, fixed={"A": TRUE["A"]})
    assert max(kept.baselines, key=lambda r: r.test).baseline is b[3] and kept.variance_factor > kept.limits[1]
    net = adjust_network(b, fixed={"A": TRUE["A"]}, remove_outliers=True)
    assert net.info["left_out"] == ["B - C"] and [r.used for r in net.baselines].count(False) == 1
    for s in "BCDE":
        assert np.linalg.norm(net.coordinates(s) - TRUE[s]) < 0.02
    left = [r for r in net.baselines if not r.used][0]
    assert np.allclose(left.residual, [-0.05, 0.03, -0.02], atol=0.02) and left.test > 5
    assert "left out" in net.summary()
    # something is removed from a good network only now and then: 21 values are tested with 1 : 1000 each
    lost = [len(adjust_network(_network(np.random.default_rng(s)), fixed={"A": TRUE["A"]}, remove_outliers=True).info["left_out"])
            for s in range(400)]
    assert np.mean(np.array(lost) > 0) < 0.045


def test_student_values_as_normal():
    # table of Student's distribution, two-sided 0.1 %: 5.041 (8), 3.850 (20), 3.373 (120 degrees of freedom)
    for t, dof in ((5.041, 8), (3.850, 20), (3.373, 120)):
        assert _as_normal(t, dof) == pytest.approx(3.2905, abs=0.02)


def test_free_network():
    b = _network(np.random.default_rng(2))
    near = {k: v + 0.5 for k, v in TRUE.items()}
    net = adjust_network(b, approximate=near)
    held = adjust_network(b, fixed={"A": TRUE["A"]})
    assert net.dof == held.dof and net.variance_factor == pytest.approx(held.variance_factor, rel=1e-6)
    # the shape is the same, the centre is that of the approximate coordinates
    d = net.xyz - held.xyz
    assert np.allclose(d, d[0], atol=1e-6)
    # and the uncertainties are the smallest on average
    assert np.trace(net.cov) < np.trace(held.cov)


def test_no_redundancy_and_errors():
    b = _network(np.random.default_rng(3))
    net = adjust_network(b[:3], fixed={"A": TRUE["A"]})
    assert net.dof == 0 and all(r.test == 0.0 and r.redundancy < 1e-6 for r in net.baselines) and "no redundancy" in net.summary()
    with pytest.raises(ValueError, match="not connected"):
        adjust_network([b[0], b[5]], fixed={"A": TRUE["A"]})
    with pytest.raises(ValueError, match="without a baseline"):
        adjust_network(b, fixed={"Z": TRUE["A"]})
    with pytest.raises(ValueError, match="at least one"):
        adjust_network(b)
    with pytest.raises(ValueError, match="itself"):
        Baseline("A", "A", [0, 0, 0], np.eye(3))


def test_ellipse_and_loops():
    q = ROT.T @ np.diag([0.002 ** 2, 0.006 ** 2, 0.01 ** 2]) @ ROT
    b = [Baseline("A", "B", TRUE["B"] - TRUE["A"], q)]
    a, c, az = adjust_network(b, fixed={"A": TRUE["A"]}).ellipse("B", confidence=1.0 - np.exp(-0.5))
    assert (a, c) == (pytest.approx(0.006, rel=1e-3), pytest.approx(0.002, rel=1e-3)) and min(az, 180.0 - az) < 0.5
    # a small network: the 95 % ellipse of the F-distribution, sqrt(2 * F(2, 9)) = sqrt(2 * 4.2565) from tables,
    # contains 95 % of the simulated errors
    inside = []
    for seed in range(1500):
        net = adjust_network(_network(np.random.default_rng(seed), scale=3.0), fixed={"A": TRUE["A"]})
        a, c, az = net.ellipse("D")
        e = ROT @ (net.coordinates("D") - TRUE["D"])
        s, t = np.sin(np.radians(az)), np.cos(np.radians(az))
        inside.append(((e[0] * s + e[1] * t) / a) ** 2 + ((e[0] * t - e[1] * s) / c) ** 2 < 1.0)
    assert net.dof == 9 and a / net.ellipse("D", 1.0 - np.exp(-0.5))[0] == pytest.approx(
        np.sqrt(2 * 4.2565) / np.sqrt(9 * (np.exp(1.0 / 9.0) - 1.0)), rel=1e-3)
    assert np.mean(inside) == pytest.approx(0.95, abs=0.015)
    exact = [Baseline(p[0], p[1], TRUE[p[1]] - TRUE[p[0]], q) for p in PAIRS]
    exact[1].vector = exact[1].vector + [0.0, 0.0, 0.01]                                       # A - C
    loops = dict(loop_misclosures(exact))
    assert set(loops) == {("A", "B", "C"), ("A", "C", "E"), ("B", "C", "D")}
    assert np.allclose(loops["A", "B", "C"], [0, 0, -0.01], atol=1e-8) and np.allclose(loops["B", "C", "D"], 0.0, atol=1e-8)


def test_file_and_command(tmp_path, capsys):
    b = _network(np.random.default_rng(6))
    path = write_baselines(b[:4], tmp_path / "net.csv")
    write_baselines(b[4:], path)                                             # added to the file
    back = read_baselines(path)
    assert [(o.start, o.end) for o in back] == [(o.start, o.end) for o in b]
    for o, p in zip(b, back):
        assert np.allclose(o.vector, p.vector, atol=1e-5) and np.allclose(o.cov, p.cov, rtol=1e-5, atol=1e-12)
    out = tmp_path / "xyz.csv"
    args = ["adjust", str(path), "--fix", "A", *(f"{v:.4f}" for v in TRUE["A"]), "--loops", "--remove-outliers", "--out", str(out)]
    assert cli.main(args) == 0
    text = capsys.readouterr().out
    assert "network of 5 stations, 7 baselines, 9 redundant" in text and "held fixed: A" in text and "A - B - C" in text
    rows = [line.split(",") for line in out.read_text().splitlines()]
    assert [r[0] for r in rows] == ["station", "A", "B", "C", "D", "E"]
    assert np.linalg.norm(np.array(rows[2][1:4], dtype=float) - TRUE["B"]) < 0.03
    (tmp_path / "x.csv").write_text("a,b\n1,2\n")
    with pytest.raises(ValueError, match="not a file of baselines"):
        read_baselines(tmp_path / "x.csv")


def test_baseline_of_a_solution(data, tmp_path, capsys):
    zimm, zim2 = (data / f for f in ("ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"))
    if not zimm.exists():
        zimm = data / "ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz"
    base, rover = (io.read_rinex_obs(f).select(end="2024-04-09T00:30:00") for f in (zimm, zim2))
    nav = data / "brdc1000.24n.gz"
    sol = pipeline.relative_files(rover, base, nav, config=RelativeConfig(systems="G"))
    b = Baseline.from_solution(sol)
    assert (b.start[:4], b.end[:4]) == ("ZIMM", "ZIM2") and b.length == pytest.approx(18.8, abs=0.1)
    kin = pipeline.relative_files(rover, base, nav, config=RelativeConfig(systems="G", mode="kinematic"))
    with pytest.raises(ValueError, match="static"):
        Baseline.from_solution(kin)
    io.write_rinex_obs(base, tmp_path / "b.rnx")
    io.write_rinex_obs(rover, tmp_path / "r.rnx")
    net = tmp_path / "net.csv"
    args = ["relative", str(tmp_path / "r.rnx"), str(tmp_path / "b.rnx"), "--nav", str(nav), "--troposphere", "niell",
            "--antex", str(data / "igs20_sample.atx.gz"), "--save-baseline", str(net)]
    assert cli.main(args) == 0 and "baseline added" in capsys.readouterr().out
    assert np.allclose(read_baselines(net)[0].vector, b.vector, atol=0.02)
