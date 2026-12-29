"""Extension points: every example of docs/extending.md, every built-in entry, and the effect in the engines."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from pygnsslab import extensions, io, pipeline
from pygnsslab.cli import main

ROOT = Path(__file__).parent.parent


@pytest.fixture(autouse=True)
def clean(monkeypatch):
    """Extensions registered by a test do not stay."""
    kept = {r: (dict(r._items), dict(r._text)) for r in extensions.REGISTRIES.values()}
    loaded, installed = dict(extensions._loaded), extensions._installed
    monkeypatch.setenv(extensions.ENVIRONMENT, "")
    yield
    for r, (items, text) in kept.items():
        r._items, r._text = items, text
    extensions._loaded.clear()
    extensions._loaded.update(loaded)
    extensions._installed = installed


def test_examples_of_the_guide(tmp_path, monkeypatch, capsys):
    from pygnsslab import gnss

    for name in ("tests/data", "studies/coordinate_series/results/positions"):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).symlink_to(ROOT / name)
    monkeypatch.chdir(tmp_path)
    for table in (gnss.SYSTEMS, gnss.FREQUENCIES, gnss.BAND_NAMES, gnss.ATTRIBUTE_PRIORITY, gnss.DEFAULT_BAND_PAIRS):
        monkeypatch.setitem(table, "L", {})
        monkeypatch.delitem(table, "L")
    text = (ROOT / "docs" / "extending.md").read_text(encoding="utf-8")
    space = {}
    for k, code in enumerate(re.findall(r"```python\n(.*?)```", text, flags=re.S), 1):
        exec(compile(code, f"docs/extending.md, example {k}", "exec"), space)
    out = capsys.readouterr().out
    assert "[1. 0. 0.]" in out or "[ 1. " in out                                   # orbits shifted by 1 m
    assert re.search(r"\[-5\.\s+-?0\.\s+-?0\.\]", out)                               # loading of 5 mm
    # the table names every extension point
    for name in extensions.REGISTRIES:
        assert f"`{name}`" in text, name


def test_every_builtin_entry_fits_its_interface():
    """Also those that are added later: importable, callable or with the methods of the interface."""
    for kind, registry in extensions.REGISTRIES.items():
        for name in registry.names():
            item = registry.get(name)
            assert registry.description(name), f"{kind} {name}: no description"
            if kind == "archives":
                assert item.centres or item.observations, name
            else:
                assert registry.resolve(item) is item, f"{kind} {name}"
    text = extensions.describe()
    assert "vmf3-site" in text and "(plugin)" not in text


def test_registry():
    r = extensions.Registry("toy", "function", builtin={"a": ("gtime:mjd", "text")})
    assert r.names() == ["a"] and callable(r.get("A"))
    with pytest.raises(ValueError, match="exists already"):
        r.register("a", len)
    r.register("a", len, replace=True)
    assert r.get("a") is len
    r.unregister("a")
    assert r.get("a") is not len
    with pytest.raises(ValueError, match="available: a"):
        r.get("b")
    with pytest.raises(TypeError, match="cannot be called"):
        r.resolve(3)
    with pytest.raises(TypeError, match="has no delay"):
        extensions.ionosphere.resolve(object())
    with pytest.raises(ValueError, match="unknown content"):
        extensions.Format(len, len, "nonsense")


def test_words_in_settings():
    """``--set smoothing=false`` was a text before, and a text counts as true."""
    from pygnsslab.positioning.relative import RelativeConfig

    c = extensions.apply_settings(RelativeConfig(), ["smoothing=true", "zwd_sigma=none", "estimate_ionosphere=FALSE", "hold_time=None", "iono_sigma_ppm=auto"])
    assert c.smoothing is True and c.zwd_sigma is None and c.estimate_ionosphere is False and c.hold_time is None and c.iono_sigma_ppm == "auto"


def test_settings():
    from pygnsslab.positioning.ppp import PPPConfig

    c = extensions.apply_settings(PPPConfig(), ["slip.gf_threshold=0.05", "ar.ratio=ffrt", "corrections=['a']", "interval=30", "outlier_sigma = 4"])
    assert (c.slip.gf_threshold, c.ar.ratio, c.corrections, c.interval, c.outlier_sigma) == (0.05, "ffrt", ["a"], 30, 4)
    for wrong in (["nonsense=1"], ["slip.nonsense=1"], ["nonsense.x=1"], ["interval"]):
        with pytest.raises(ValueError):
            extensions.apply_settings(PPPConfig(), wrong)


PLUGIN = '''
from pygnsslab import extensions
from pygnsslab.geoid import Geoid
import numpy as np

extensions.geoids.register("flat", lambda downloader: Geoid("flat", 40.0, 0.0, 10.0, 10.0, np.full((2, 3), 50.0)))

@extensions.corrections.register("nothing")
def nothing(t, satellites, azimuth, elevation, frequency, kind):
    """no correction at all"""
    return None
'''


def test_plugin_on_the_command_line(data, tmp_path, capsys):
    plugin = tmp_path / "mine.py"
    plugin.write_text(PLUGIN)
    run = ["spp", str(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), "--nav", str(data / "brdc1000.24n.gz")]
    assert main([*run, "--geoid", "flat"]) == 1                                      # unknown without the plugin
    assert "unknown geoid model" in capsys.readouterr().err
    assert main([*run, "--geoid", "flat", "--plugin", str(plugin), "--set", "corrections=['nothing']", "min_sats=5"]) == 0
    assert "(flat: N 50.000 m)" in capsys.readouterr().out
    assert main(["extensions", "--own"]) == 0
    out = capsys.readouterr().out
    assert "flat" in out and "no correction at all" in out and "vmf3" not in out
    assert main(["--plugin", str(tmp_path / "missing.py"), "extensions"]) == 1
    assert main([*run, "--set", "nonsense=1"]) == 1


def test_plugin_from_the_environment(tmp_path):
    """In a new process, by the first unknown name; processes started with jobs=... inherit it."""
    plugin = tmp_path / "mine.py"
    plugin.write_text(PLUGIN)
    code = "from pygnsslab.geoid import load_geoid; print(load_geoid('flat').height(45.0, 5.0))"
    import os

    env = {**os.environ, extensions.ENVIRONMENT: str(plugin), "PYTHONPATH": str(ROOT / "src")}
    assert subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, check=True).stdout.strip() == "50.0"
    extensions.load(plugin)
    assert str(plugin) in os.environ[extensions.ENVIRONMENT]


# ---------------------------------------------------------------------------
# the engines: an effect added to the observations and corrected by an extension
# must give the old result
# ---------------------------------------------------------------------------
def _effect(t, satellites, azimuth, elevation, frequency, kind):
    """Different for every satellite, epoch, frequency and for code and phase [m]."""
    s = float((np.datetime64(t, "ns") - np.datetime64("2024-04-09", "ns")) / np.timedelta64(1, "s"))
    n = np.array([int(x[1:]) for x in satellites], dtype=float)
    size = 0.8 if kind == "code" else 0.02
    return size * np.sin(n + s / 4000.0) * (1.57542e9 / np.asarray(frequency)) ** 1.5


def _with_effect(obs):
    from copy import copy
    from pygnsslab.gnss import frequency

    out = copy(obs)
    out.systems = {}
    for letter, s in obs.systems.items():
        s = copy(s)
        s.values = s.values.copy()
        for j, c in enumerate(s.codes):
            if c[0] not in "CL":
                continue
            f = frequency(letter, c[1])
            for k in np.unique(s.epoch_idx):
                rows = np.where(s.epoch_idx == k)[0]
                e = _effect(obs.epochs[k], s.sats[s.sat_idx[rows]], None, None, f, "code" if c[0] == "C" else "phase")
                s.values[rows, j] += e if c[0] == "C" else e * f / 299792458.0
        out.systems[letter] = s
    return out


@pytest.fixture(scope="module")
def short(data):
    f = lambda n: data / f"COD0OPSFIN_20241000000_{n}.gz"                              # noqa: E731
    p = pipeline.load_products(f("ORB_sample.SP3"), f("CLK_sample.CLK"), data / "igs20_sample.atx.gz", f("OSB_GPS_sample.BIA"))
    obs = io.read(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T00:50:00", systems="G")
    return obs, p


def _engines(p, nav):
    # the raw code gives the time of emission and the first approximate values: some 0.1 mm remain
    from pygnsslab.positioning.ppp import PPPConfig, ppp
    from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
    from pygnsslab.positioning.spp import SPPConfig, spp

    ar = {"ambiguity_resolution": True}
    return {
        "spp": (lambda o, **k: spp(o, p.ephemeris, nav, SPPConfig(systems="G", **k)), 1e-4),
        "ppp": (lambda o, **k: ppp(o, p.ephemeris, p.antex, p.bias, config=PPPConfig(mode="kinematic", **ar, **k)), 2e-4),
        "ppp-uc": (lambda o, **k: ppp_uc(o, p.ephemeris, p.antex, p.bias, config=UCPPPConfig(systems="G", mode="kinematic", frequencies=2, **ar, **k)), 5e-4),
    }


@pytest.mark.parametrize("name", ["spp", "ppp", "ppp-uc"])
def test_corrections_in_the_engines(short, data, name):
    obs, p = short
    run, limit = _engines(p, io.read(data / "brdc1000.24n.gz"))[name]
    plain, changed, corrected = run(obs), run(_with_effect(obs)), run(_with_effect(obs), corrections=[_effect])
    assert np.nanmax(np.abs(changed.xyz - plain.xyz)) > 0.02
    assert np.nanmax(np.abs(corrected.xyz - plain.xyz)) < limit


def test_corrections_and_displacements_of_a_baseline(short, data):
    from pygnsslab.positioning.relative import RelativeConfig

    base = short[0]
    rover = io.read(data / "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz").select(end="2024-04-09T00:50:00", systems="G")
    nav = data / "brdc1000.24n.gz"

    def run(r, b, **k):
        return pipeline.relative_files(r, b, nav, config=RelativeConfig(systems="G", mode="kinematic", **k)).xyz

    plain = run(rover, base)
    # corrected at both stations; a correction of both without an effect cancels, as the stations are close
    other = lambda *a: 0.5 * _effect(*a)                                              # noqa: E731
    assert np.nanmax(np.abs(run(_with_effect(rover), _with_effect(base), corrections=[_effect]) - plain)) < 5e-4
    assert np.nanmax(np.abs(run(rover, base, corrections=[other]) - plain)) < 5e-4
    # a displacement of both stations cancels, one that grows towards the rover does not
    x0 = np.array(base.header.approx_position)
    assert np.nanmax(np.abs(run(rover, base, displacements=[lambda t, x: np.array([0.01, 0.0, 0.0])]) - plain)) < 1e-4
    far = run(rover, base, displacements=[lambda t, x: np.array([0.0, 0.0, 0.01]) * (np.linalg.norm(x - x0) > 5.0)])
    assert np.allclose(np.nanmedian(far - plain, axis=0), [0.0, 0.0, -0.01], atol=2e-4)


def test_displacement_in_ppp(short, data):
    obs, p = short
    shift = np.array([0.004, -0.007, 0.010])
    for name in ("ppp", "ppp-uc"):
        run, _ = _engines(p, None)[name]
        d = run(obs, displacements=[lambda t, x: shift]).xyz - run(obs).xyz
        assert np.allclose(np.nanmedian(d, axis=0), -shift, atol=2e-4), name


def test_methods_in_the_engines(short):
    """Own copies of the built-in methods give the same result, other ones another."""
    from pygnsslab.positioning.ambiguity import ARConfig
    from pygnsslab.positioning.lambda_ar import lambda_search
    from pygnsslab.positioning.weighting import CodeWeights, elevation_scale
    from pygnsslab.preprocess.cycle_slip import SlipConfig, geometry_free_detector

    obs, p = short
    run, _ = _engines(p, None)["ppp-uc"]
    plain = run(obs)
    calls = {"slip": 0, "search": 0, "ratio": 0}

    def detector(*a):
        calls["slip"] += 1
        return geometry_free_detector(*a)

    def search(a, q, n):
        calls["search"] += 1
        return lambda_search(a, q, n)

    def threshold(size, success):
        calls["ratio"] += 1
        return 3.0

    same = run(obs, slip=SlipConfig(detector=detector), elevation_weighting=elevation_scale, code_weighting=lambda n, b: CodeWeights(n, b))
    assert calls["slip"] and np.nanmax(np.abs(same.xyz - plain.xyz)) < 1e-9
    own = run(obs, ar=ARConfig(min_arc_time=120.0, search=search, ratio=threshold))
    both = plain.extra["fixed"].astype(bool) & own.extra["fixed"].astype(bool)
    assert calls["search"] and calls["ratio"] and both.sum() > 20
    assert np.nanmax(np.abs(own.xyz[both] - plain.xyz[both])) < 0.01
    never = run(obs, ar=ARConfig(min_arc_time=120.0, ratio=lambda size, success: 1e9, round_max_fraction=0.0))
    assert not never.extra["fixed"].any()
    flat = run(obs, elevation_weighting=lambda el: np.ones_like(el))
    assert np.nanmax(np.abs(flat.xyz - plain.xyz)) > 1e-3


def test_folder_as_archive(data, tmp_path):
    from pygnsslab.download import Downloader, DownloadError

    name = "ZIMM00CHE_R_20241000000_01D_30S_MO.crx.gz"
    shutil.copy(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz", tmp_path / name)
    shutil.copy(data / "brdc1000.24n.gz", tmp_path / "brdc1000.24n.gz")
    dl = Downloader(tmp_path / "cache", offline=True, archive=str(tmp_path))
    assert dl.obs("ZIMM", "2024-04-09") == (tmp_path / name).resolve()
    assert dl.nav("2024-04-09", version=2).name == "brdc1000.24n.gz" and dl.stations("2024-04-09") == ["ZIMM00CHE"]
    with pytest.raises(DownloadError):
        dl.obs("WTZR", "2024-04-09")
    with pytest.raises(ValueError, match="unknown data archive"):
        Downloader(tmp_path / "cache", offline=True, archive="nowhere").obs("ZIMM", "2024-04-09")
    with pytest.raises(ValueError, match="has no observations"):
        dl.obs("ZIMM", "2024-04-09", source="code")


def test_observations_from_records(data):
    obs = io.read(data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T00:10:00")
    s = obs.systems["G"]
    order = np.random.default_rng(1).permutation(len(s))
    got = io.ObsData.from_records(obs.epochs[s.epoch_idx][order], s.sats[s.sat_idx][order],
                                  {c: s.values[order, j] for j, c in enumerate(s.codes)}, marker_name="ZIMM")
    for c in got.codes("G"):
        assert np.array_equal(got.grid("G", c), obs.grid("G", c), equal_nan=True)
    with pytest.raises(ValueError, match="two records"):
        io.ObsData.from_records(["2024-01-01", "2024-01-01"], ["G01", "G01"], {"C1C": [1.0, 2.0]})
    with pytest.raises(ValueError, match="RINEX 3 code"):
        io.ObsData.from_records(["2024-01-01"], ["G01"], {"P1": [1.0]})


def test_series_with_an_own_engine(tmp_path):
    from pygnsslab.positioning.solution import PositionSolution

    def engine(station, date, downloader=None, **options):
        sol = PositionSolution(np.datetime64(date, "ns") + np.arange(0, 24) * np.timedelta64(1, "h"), "mine")
        sol.xyz[:] = [4331297.0, 567555.0, 4633133.0]
        sol.sigma[:] = 0.001
        return sol

    s = pipeline.coordinate_series("ZIMM", ["2024-01-01", "2024-01-02"], tmp_path, blq=None, engine=engine)
    assert len(s) == 2 and np.allclose(s.xyz, [4331297.0, 567555.0, 4633133.0])


def test_own_part_of_the_motion():
    """A decaying motion after an earthquake, simulated and estimated."""
    from pygnsslab.timeseries import fit_component

    t = 22.0 + np.arange(0, 1800, 10) / 365.25
    after = lambda x: np.log1p(np.maximum(x - 24.0, 0.0) / 0.1)                      # noqa: E731
    rng = np.random.default_rng(5)
    y = 0.012 * (t - t[0]) - 0.040 * (t >= 24.0) + 0.009 * after(t) + 0.002 * np.cos(2 * np.pi * t) + rng.normal(0.0, 0.001, t.size)
    fit = fit_component(t, y, [24.0], terms=[after])
    assert fit.terms[0] == pytest.approx(0.009, abs=5e-4) and fit.steps.size == 1 and fit.steps[0] == pytest.approx(-0.040, abs=2e-3)
    assert fit.velocity == pytest.approx(0.012, abs=1e-3) and 0 < fit.term_sigmas[0] < 1e-3
    assert np.abs(fit.predict(t) - y).max() < 0.006
    wrong = fit_component(t, y, [24.0])
    assert wrong.terms.size == 0 and abs(wrong.velocity - 0.012) > 5 * abs(fit.velocity - 0.012)
