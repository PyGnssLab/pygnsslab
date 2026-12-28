"""Rover and base whose epochs do not have the same times (issue 13)."""

import warnings

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.constants import C
from pygnsslab.gnss import frequency
from pygnsslab.io.rinex_obs import ObsData, SystemObs
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.relative import RelativeConfig, _epoch_mismatch, relative

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"
NAV = "brdc1000.24n.gz"
SHIFT = "not time-aligned"


def _late_clock(obs, milliseconds):
    """The same observations by a receiver whose clock is ahead."""
    dt = np.broadcast_to(np.asarray(milliseconds, dtype=float) / 1e3, obs.n_epochs)
    out = obs.select(systems="G", end=obs.epochs[119])
    dt = dt[:120]
    out.epochs = out.epochs + np.round(dt * 1e9).astype("timedelta64[ns]")
    s = out.systems["G"]
    s.values = s.values.copy()
    for c, code in enumerate(s.codes):
        if code[0] == "C":
            s.values[:, c] += C * dt[s.epoch_idx]
        elif code[0] == "L":
            s.values[:, c] += frequency("G", code[1]) * dt[s.epoch_idx]
    return out


@pytest.fixture(scope="module")
def files(data):
    return io.read_rinex_obs(data / ROVER), io.read_rinex_obs(data / BASE), BroadcastEphemeris(io.read_rinex_nav(data / NAV))


def _run(files, rover, base=None, **kw):
    return relative(rover, base or files[1], files[2], config=RelativeConfig(systems="G", mode="kinematic", **kw))


def test_warning_and_alignment(files):
    rover = files[0]
    with warnings.catch_warnings():
        warnings.simplefilter("error")                       # aligned files: no warning
        want = _run(files, _late_clock(rover, 0.0))
    late = _late_clock(rover, np.linspace(-5.0, 5.0, rover.n_epochs).round(4) - 1.0)
    with pytest.warns(UserWarning, match=SHIFT) as record:
        nothing = _run(files, late)
    assert nothing.epochs.size == 0 and "120 of 120 epochs" in str(record[0].message) and "--align-epochs" in str(record[0].message)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = _run(files, late, align_epochs=True)
        both = _run(files, late, _late_clock(files[1], 2.0), align_epochs=True)
    for sol in (got, both):
        assert np.array_equal(sol.epochs, want.epochs) and np.array_equal(sol.extra["fixed"], want.extra["fixed"])
        assert np.nanmax(np.abs(sol.xyz - want.xyz)) < 1e-4


def test_some_common_epochs_are_not_enough(files):
    # every fourth epoch has the time of the base: the rest was dropped silently
    late = _late_clock(files[0], np.where(np.arange(files[0].n_epochs) % 4 == 0, 0.0, 3.0))
    with pytest.warns(UserWarning, match="90 of 120 epochs .* up to 3 ms"):
        assert _run(files, late).epochs.size == 30


def test_what_is_normal_and_what_is_not():
    start = np.datetime64("2024-04-09T00:00:00", "ns")
    grid = lambda n, step, first=0.0: start + np.round((first + step * np.arange(n)) * 1e9).astype("timedelta64[ns]")  # noqa: E731
    second = grid(600, 1.0)
    keep = np.random.default_rng(1).random(600) > 0.3
    for rover, base in ((second, second), (grid(6000, 0.1), second), (second, grid(20, 30.0)), (second[keep], second),
                        (second[keep], second[::-1][keep][::-1]), (grid(300, 1.0, 100.0), second), (grid(6000, 0.1), grid(20, 30.0))):
        assert _epoch_mismatch(rover, base) is None and _epoch_mismatch(base, rover) is None
    assert "up to 4 ms" in _epoch_mismatch(grid(6000, 0.1, 0.004), second)
    assert "--align" not in _epoch_mismatch(second + np.timedelta64(4, "ms"), second, aligned=True)
    assert "did not measure at the same times" in _epoch_mismatch(grid(600, 1.0, 0.4), second)
    assert "do not overlap" in _epoch_mismatch(second, second + np.timedelta64(3600, "s"))
    assert "no observations of the base" in _epoch_mismatch(second, second[:0])


def _obs(seconds, system="G", sat="G01", slots=None):
    n = len(seconds)
    epochs = np.datetime64("2024-04-09T10:00:00", "ns") + np.round(np.asarray(seconds) * 1e9).astype("timedelta64[ns]")
    values = np.tile([2.2e7, 1.2e8, -1500.0, 45.0], (n, 1))
    zeros = np.zeros((n, 4), dtype=np.int8)
    header = io.rinex_obs.ObsHeader()
    header.glonass_slots = slots or {}
    s = SystemObs(system, ["C1C", "L1C", "D1C", "S1C"], np.array([sat]), np.arange(n, dtype=np.int32), np.zeros(n, dtype=np.int16),
                  values, zeros, zeros)
    return ObsData(header, epochs, np.zeros(n, dtype=int), np.full(n, np.nan), {system: s})


def test_align_epochs():
    obs = _obs([0.996, 1.996, 3.001, 4.0, 5.3])
    out = obs.align_epochs()
    seconds = (out.epochs - out.epochs[0]) / np.timedelta64(1, "s")
    assert np.allclose(seconds, [0.0, 1.0, 2.0, 3.0, 4.3]) and str(out.epochs[0]).startswith("2024-04-09T10:00:01.000")
    dt = np.array([-0.004, -0.004, 0.001, 0.0, 0.0])          # the last one is too far from a full second
    v = out.systems["G"].values
    assert np.allclose(v[:, 0], 2.2e7 - C * dt, atol=1e-6) and np.allclose(v[:, 1], 1.2e8 - 1575.42e6 * dt, atol=1e-6)
    assert np.all(v[:, 2] == -1500.0) and np.all(v[:, 3] == 45.0)
    assert obs.systems["G"].values[0, 0] == 2.2e7             # the original is not changed
    # five epochs per second stay five epochs per second
    fast = _obs(np.arange(20) * 0.2 + 0.003).align_epochs()
    assert np.allclose((fast.epochs - fast.epochs[0]) / np.timedelta64(1, "s"), np.arange(20) * 0.2)
    with pytest.raises(ValueError, match="step"):
        obs.align_epochs(step=0)


def test_blank_phase_shifts_stay_blank(tmp_path):
    """RINEX 3.04, section 9.1: zero means "already aligned", blank "reference signal"; the header of a file written by convbin."""
    obs = _obs([0.002, 1.002])
    io.write_rinex_obs(obs, tmp_path / "a.rnx")
    text = (tmp_path / "a.rnx").read_text()
    records = ["G L1C", "G L2X  0.00000", "G L5X -0.25000", "C L2I"]
    end = [k for k in text.splitlines() if k.endswith("END OF HEADER")][0]
    text = text.replace(end, "".join(f"{r:60s}SYS / PHASE SHIFT\n" for r in records) + end)
    (tmp_path / "b.rnx").write_text(text)
    read = io.read_rinex_obs(tmp_path / "b.rnx")
    assert read.header.phase_shifts == {("G", "L1C"): None, ("G", "L2X"): 0.0, ("G", "L5X"): -0.25, ("C", "L2I"): None}
    aligned = read.align_epochs()
    aligned.systems["G"].codes[2] = "L2X"
    io.write_rinex_obs(aligned, tmp_path / "c.rnx")
    lines = [k for k in (tmp_path / "c.rnx").read_text().splitlines() if "PHASE SHIFT" in k]
    assert [k[:60].rstrip() for k in lines] == ["G L1C", "G L2X  0.00000"]


def test_flags_without_a_phase_are_written(tmp_path):
    obs = _obs([0.0, 1.0, 2.0])
    s = obs.systems["G"]
    s.lli[1, 1], s.values[1, 1] = 1, np.nan
    io.write_rinex_obs(obs, tmp_path / "a.rnx")
    copy = io.read_rinex_obs(tmp_path / "a.rnx").systems["G"]
    assert copy.lli[:, 1].tolist() == [0, 1, 0] and np.isnan(copy.values[1, 1]) and np.isfinite(np.delete(copy.values, 1, axis=0)).all()


def test_align_epochs_glonass():
    obs = _obs([0.996, 1.996], "R", "R03", {"R03": 5})
    f = 1602.0e6 + 5 * 0.5625e6
    assert np.allclose(obs.align_epochs().systems["R"].values[:, 1], 1.2e8 + f * 0.004, atol=1e-6)
    unknown = _obs([0.996, 1.996], "R", "R03").align_epochs().systems["R"].values
    assert np.isnan(unknown[:, 1]).all() and np.isfinite(unknown[:, 0]).all()     # phase in unknown cycles


def test_cli(data, files, tmp_path, capsys, monkeypatch):
    late = _late_clock(files[0], 4.0)
    io.write_rinex_obs(late, tmp_path / "rover.rnx")
    args = ["relative", str(tmp_path / "rover.rnx"), str(data / BASE), "--nav", str(data / NAV), "--mode", "kinematic", "--troposphere", "niell",
            "--antex", str(data / "igs20_sample.atx.gz")]
    with pytest.warns(UserWarning, match=SHIFT):
        cli.main(args)
    capsys.readouterr()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert cli.main(args + ["--align-epochs"]) == 0
    assert "120 of 120 epochs solved" in capsys.readouterr().out
    assert pipeline.relative_files(late, files[1], data / NAV, config=RelativeConfig(systems="G", align_epochs=True)).valid.all()
