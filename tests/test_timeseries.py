"""Coordinate time series: motion model, noise, batch processing."""

import numpy as np
import pytest

from pygnsslab import cli, pipeline
from pygnsslab.coords import enu_to_ecef, geodetic_to_ecef
from pygnsslab.timeseries import CoordinateSeries, decimal_years, fit_component, robust_velocity

LAT, LON = np.radians(47.0), np.radians(8.0)
XYZ = np.array(geodetic_to_ecef(LAT, LON, 500.0))


def _flicker(n, rng, past=10000):
    """Flicker noise that began ``past`` days before the first value."""
    m, k = n + past, np.arange(1, n + past)
    psi = np.cumprod(np.concatenate([[1.0], (k - 0.5) / k]))
    return np.fft.irfft(np.fft.rfft(psi, 2 * m) * np.fft.rfft(rng.normal(size=m), 2 * m), 2 * m)[past:m]


def _series(days, velocity=(0.021, 0.015, -0.002), step=None, noise=0.0, seed=1, antenna=None):
    epochs = np.datetime64("2022-12-15T12:00:00", "ns") + np.asarray(days) * np.timedelta64(86400, "s")
    t = decimal_years(epochs)
    enu = np.outer(t - t[0], velocity)
    enu[:, 2] += 0.004 * np.cos(2 * np.pi * (t - 0.6)) + 0.001 * np.sin(4 * np.pi * t)
    if step is not None:
        enu[t >= step[0]] += step[1]
    enu += np.random.default_rng(seed).normal(0.0, 1.0, enu.shape) * noise * np.array([1.0, 1.0, 3.0])
    xyz = XYZ + np.array([enu_to_ecef(e, LAT, LON) for e in enu])
    n = t.size
    return CoordinateSeries("TEST", epochs, xyz, np.full((n, 3), 5e-4), np.ones(n, bool),
                            np.array(["LEIAR25.R4      LEIT"] * n if antenna is None else antenna), np.array(["LEICA GR50"] * n))


def test_velocity_and_oscillation_without_noise():
    motion = _series(np.arange(0, 1461, 30.44)).fit()
    assert np.allclose(motion.velocity, [0.021, 0.015, -0.002], atol=2e-6)
    up = motion.components["up"]
    assert up.amplitudes[1.0] == pytest.approx(0.004, abs=1e-5) and up.phases[1.0] == pytest.approx(0.6, abs=0.002)
    assert up.amplitudes[0.5] == pytest.approx(0.001, abs=1e-5) and not up.outlier.any()
    assert "velocity" in motion.summary() and "TEST" in motion.summary()
    # the model at the epochs of the series, and a year later
    s = _series(np.arange(0, 1461, 30.44))
    assert np.allclose(motion.predict(s.epochs), s.enu, atol=1e-5)
    later = motion.predict(s.epochs[-1:] + np.timedelta64(int(365.25 * 86400), "s"))
    assert np.allclose(later[0] - s.enu[-1], [0.021, 0.015, -0.002], atol=1e-5)


def test_step_at_an_antenna_change_and_outlier():
    days = np.arange(0, 1461, 30.44)
    n = days.size
    names = ["LEIAR25.R4      LEIT"] * 20 + ["SEPCHOKE_B3E6   SPKE"] * (n - 20)
    epochs = _series(days).epochs
    at = decimal_years(epochs)[20] - 0.01
    s = _series(days, step=(at, (0.004, -0.003, 0.012)), noise=0.0008, antenna=names)
    s.xyz[7] += enu_to_ecef(np.array([0.06, 0.0, 0.0]), LAT, LON)
    change = s.equipment_changes()
    assert len(change) == 1 and change[0][1] == "antenna" and epochs[19] < change[0][0] < epochs[20]
    motion = s.fit()                                       # the change is taken as a step
    size = np.array([c.steps[0] for c in motion.components.values()])
    sig = np.array([c.step_sigmas[0] for c in motion.components.values()])
    assert np.all(np.abs(size - [0.004, -0.003, 0.012]) < 4 * sig) and np.all(sig < 0.003)
    assert motion.components["east"].outlier[7] and motion.components["east"].outlier.sum() == 1
    assert np.all(np.abs(motion.velocity - [0.021, 0.015, -0.002]) < 4 * motion.velocity_sigma)
    assert abs(s.fit(steps=[]).velocity[2] + 0.002) > 0.002     # without the step the velocity is wrong
    # the missing step is noticed, near its date
    hint = s.suggest_step(steps=[])
    assert epochs[19] < hint[0] < epochs[20] and hint[1] > 1.5 and s.suggest_step() is None
    # a step after the last position cannot be determined and does no harm
    late = _series(days).fit(steps=["2027-06-01"])
    assert np.isnan(late.components["up"].steps[0]) and np.allclose(late.velocity, [0.021, 0.015, -0.002], atol=2e-6)


def test_uncertainty_accounts_for_correlated_noise():
    t = 22.95 + np.arange(0, 1461, 7) / 365.25
    error, stated, white = [], [], []
    for seed in range(120):
        rng = np.random.default_rng(seed)
        y = 0.0015 * _flicker(1461, rng)[::7] + rng.normal(0, 0.002, t.size)
        fit = fit_component(t, y)
        error.append(fit.velocity)
        stated.append(fit.velocity_sigma)
        white.append(fit_component(t, y, flicker=0.0).velocity_sigma)
    rms = np.sqrt(np.mean(np.square(error)))
    assert 0.85 < rms / np.median(stated) < 1.25 and rms > 1.7 * np.median(white)


def test_flicker_noise_has_a_past():
    """The variance of the difference of two values is that of a noise that
    began long ago, for any spacing of the epochs."""
    from pygnsslab.timeseries import _flicker as covariance

    day = np.array([0, 1, 5, 6, 40, 400])
    c = covariance(22.0 + day / 365.25)
    d = np.diag(c)[:, None] + np.diag(c)[None, :] - 2 * c
    k = np.arange(1, 1_000_000)
    psi = np.cumprod(np.concatenate([[1.0], (k - 0.5) / k]))
    lags = [1, 4, 34, 394]
    direct = [np.sum(psi[:n] ** 2) + np.sum((psi[n:] - psi[:-n]) ** 2) for n in lags]
    got = [d[0, 1], d[1, 2], d[3, 4], d[3, 5]]
    assert np.allclose(np.array(got) / got[0], np.array(direct) / direct[0], rtol=1e-4)
    # nothing but flicker noise: the matrix is regular
    t = 22.0 + np.arange(0, 1461, 30) / 365.25
    fit = fit_component(t, 0.01 * (t - 24.0) + 1e-3 * np.sin(np.arange(t.size) ** 2), flicker=1.0)
    assert np.isfinite(fit.velocity_sigma) and abs(fit.velocity - 0.01) < 4 * fit.velocity_sigma


def test_robust_velocity():
    rng = np.random.default_rng(5)
    t = 23.0 + np.arange(0, 1461, 7) / 365.25
    y = 0.012 * t + 0.005 * np.sin(2 * np.pi * t) + rng.normal(0, 0.001, t.size)
    y[::15] += rng.normal(0, 0.1, y[::15].size)
    v, s = robust_velocity(t, y)
    assert abs(v - 0.012) < 3 * s < 0.003
    assert np.isnan(robust_velocity(t[:40], y[:40])[0])         # shorter than a year


def test_too_few_positions():
    with pytest.raises(ValueError, match="enough"):
        _series([0, 30, 60, 90]).fit()
    assert "less than 2.5 years" in _series(np.arange(0, 500, 10)).fit().summary()


def test_csv_and_dates(tmp_path):
    s = _series([60, 0, 30])
    assert np.all(np.diff(s.epochs) > np.timedelta64(0, "s"))       # sorted
    s.write_csv(tmp_path / "TEST.csv")
    r = CoordinateSeries.read_csv(tmp_path / "TEST.csv")
    assert r.station == "TEST" and np.allclose(r.xyz, s.xyz, atol=1e-5) and np.array_equal(r.epochs, s.epochs)
    assert np.allclose(s.enu_sigma, 5e-4) and list(r.antenna) == [a.strip() for a in s.antenna]
    dates = pipeline.series_dates
    assert [str(d) for d in dates("2024-01-31", "2024-04-30", "month")] == ["2024-01-31", "2024-02-29", "2024-03-31", "2024-04-30"]
    assert len(dates("2024-01-01", "2024-12-31", 7)) == 53


def test_batch_is_resumed(tmp_path, monkeypatch):
    calls = []

    def day(args):
        date, stations = args[0], args[1]
        calls.append((date, tuple(stations)))
        out = []
        for s in stations:
            if s == "BBBB" and date == "2024-01-02":
                out.append((s, None, "DownloadError: no file"))
            else:
                epoch = np.datetime64(date, "ns") + np.timedelta64(43200, "s")
                out.append((s, (epoch, XYZ + 0.001 * len(calls), np.full(3, 1e-3), True, "ANT", "REC"), None))
        return date, out

    monkeypatch.setattr(pipeline, "_series_day", day)
    days = pipeline.series_dates("2024-01-01", "2024-01-03")
    seen = []
    out = pipeline.coordinate_series(["AAAA", "BBBB"], days, directory=tmp_path, blq=None, progress=lambda *a: seen.append(a))
    assert len(out["AAAA"]) == 3 and len(out["BBBB"]) == 2 and "2024-01-02" in out["BBBB"].failed
    assert len(calls) == 3 and len(seen) == 6
    calls.clear()                                            # only the missing day and the new one are processed
    more = pipeline.coordinate_series(["AAAA", "BBBB"], pipeline.series_dates("2024-01-01", "2024-01-04"),
                                      directory=tmp_path, blq=None)
    assert calls == [("2024-01-02", ("BBBB",)), ("2024-01-04", ("AAAA", "BBBB"))] and len(more["AAAA"]) == 4
    with pytest.raises(ValueError, match="static"):
        pipeline.coordinate_series("AAAA", days, config=pipeline.PPPConfig(mode="kinematic"), blq=None)


def test_cli_and_figure(tmp_path, capsys):
    pytest.importorskip("matplotlib")
    _series(np.arange(0, 1461, 30.44), noise=0.001).write_csv(tmp_path / "TEST.csv")
    rc = cli.main(["series", str(tmp_path / "TEST.csv"), "--steps", "2024-06-01", "--plot", str(tmp_path / "a.png")])
    text = capsys.readouterr().out
    assert rc == 0 and "velocity [mm/yr]" in text and "step 2024-06-01" in text
    assert (tmp_path / "a.png").stat().st_size > 5000
    assert cli.main(["series", "TEST"]) != 0


def test_one_day_of_real_data(data, zimm_ref, tmp_path, monkeypatch):
    files = dict(sp3="COD0OPSFIN_20241000000_ORB_sample.SP3.gz", clk="COD0OPSFIN_20241000000_CLK_sample.CLK.gz",
                 antex="igs20_sample.atx.gz", bias="COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz",
                 erp="COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz", attitude="COD0OPSFIN_20241000000_ATT_sample.OBX.gz",
                 satellite_antex="igs20_2309_satellites_sample.atx.gz")

    def obs(self, station, date, **kwargs):
        if station != "ZIMM":
            raise pipeline.DownloadError(f"no observations of {station}")
        return data / "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"

    monkeypatch.setattr(pipeline, "resolve_products", lambda *a, **k: ({k: data / v for k, v in files.items()}, ("COD", "OPS", "FIN")))
    monkeypatch.setattr(pipeline, "troposphere_model", lambda *a, **k: None)
    monkeypatch.setattr(pipeline.Downloader, "obs", obs)
    out = pipeline.coordinate_series(["ZIMM", "NONE"], ["2024-04-09"], directory=tmp_path, systems="G", blq=None, min_hours=2)
    s = out["ZIMM"]
    assert list(out) == ["ZIMM"] and len(s) == 1 and np.linalg.norm(s.xyz[0] - zimm_ref) < 0.05
    assert str(s.epochs[0])[:13] == "2024-04-09T01" and s.antenna[0].startswith("TRM29659.00") and s.receiver[0]
    assert CoordinateSeries.read_csv(tmp_path / "ZIMM.csv").fixed[0] == s.fixed[0]
    # three hours are not a day
    with pytest.raises(pipeline.DownloadError, match="hours of data"):
        pipeline.coordinate_series("ZIMM", ["2024-04-09"], systems="G", blq=None)
