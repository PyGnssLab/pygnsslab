"""Baselines with one frequency."""

import warnings

import numpy as np
import pytest

from pygnsslab import cli, io, pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.io.rinex_obs import ObsData
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.relative import RelativeConfig, relative

ROVER = "ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz"
BASE = "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"


def _enu(xyz, ref):
    lat, lon, _ = ecef_to_geodetic(ref)
    return ecef_to_enu(xyz - ref, float(lat), float(lon))


def _rms(x):
    return np.sqrt(np.mean(np.asarray(x) ** 2, axis=0))


@pytest.fixture(scope="module")
def inputs(data):
    return dict(data=data, rover=io.read(data / ROVER), base=io.read(data / BASE), eph=BroadcastEphemeris(io.read(data / "brdc1000.24n.gz")),
                antex=io.read(data / "igs20_sample.atx.gz"))


def _run(inputs, base_position, rover=None, base=None, ionex=None, **kw):
    kw.setdefault("systems", "G")
    return relative(rover or inputs["rover"], base or inputs["base"], inputs["eph"], base_position, inputs["antex"],
                    RelativeConfig.single(**kw), ionex=ionex)


def _first_band(obs):
    """The same observations without the second frequency."""
    y, h = obs.systems["G"], obs.header
    keep = [j for j, c in enumerate(y.codes) if c[1] == "1"]
    return ObsData.from_records(
        obs.epochs[y.epoch_idx], y.sats[y.sat_idx], {y.codes[j]: y.values[:, j] for j in keep},
        lli={y.codes[j]: y.lli[:, j] for j in keep}, marker_name=h.marker_name, antenna_type=h.antenna_type,
        antenna_delta=h.antenna_delta, approx_position=h.approx_position, receiver_type=h.receiver_type)


def test_static(inputs, zimm_ref, zim2_ref):
    sol = _run(inputs, zimm_ref)
    fixed = sol.extra["fixed"].astype(bool)
    assert sol.info["frequencies"] == 1 and sol.info["ambiguity_resolution"]["groups"] == ["G:L1C"]
    assert sol.info["final_fixed"] and fixed[10:].all() and sol.info["cycle_slips"] == 0
    assert np.all(_rms(_enu(sol.xyz[fixed], zim2_ref)) < [0.0015, 0.0015, 0.004])
    assert np.all(np.abs(_enu(sol.final_xyz, zim2_ref)) < [0.0015, 0.002, 0.003])


def test_kinematic_and_smoothed(inputs, zimm_ref, zim2_ref):
    for smoothing in (False, True):
        sol = _run(inputs, zimm_ref, mode="kinematic", smoothing=smoothing)
        fixed = sol.extra["fixed"].astype(bool)
        assert fixed[0 if smoothing else 15:].all()
        assert np.all(_rms(_enu(sol.xyz[fixed], zim2_ref)) < [0.003, 0.004, 0.007])


def test_second_frequency_is_not_used(inputs, zimm_ref):
    """The same result from files that have L1 only, and from one of them and a base with two frequencies."""
    ref = _run(inputs, zimm_ref, interval=60.0)
    rover, base = _first_band(inputs["rover"]), _first_band(inputs["base"])
    for b in (base, inputs["base"]):
        sol = _run(inputs, zimm_ref, rover=rover, base=b, interval=60.0)
        # the approximate position the filter starts from is computed with all codes of the file
        assert np.array_equal(sol.extra["fixed"], ref.extra["fixed"])
        assert np.linalg.norm(sol.xyz - ref.xyz, axis=1)[ref.extra["fixed"].astype(bool)].max() < 1e-3
        assert np.linalg.norm(sol.final_xyz - ref.final_xyz) < 1e-4
    # two frequencies wanted: the message says what to do
    with pytest.warns(UserWarning, match="only one frequency"):
        sol = relative(rover, base, inputs["eph"], zimm_ref, inputs["antex"], RelativeConfig())
    assert not sol.valid.any()
    with pytest.raises(ValueError, match="frequencies"):
        _run(inputs, zimm_ref, frequencies=3)


@pytest.mark.parametrize("mode", ["static", "kinematic"])
def test_cycle_slips_are_found(inputs, zimm_ref, zim2_ref, mode):
    """Slips of one cycle put into the rover: found at their epoch, the position stays."""
    rover = inputs["rover"].select(end="2024-04-09T01:30:00")
    plain = _run(inputs, zimm_ref, rover=rover, mode=mode, record_ambiguities=True)
    arcs = plain.extra["arcs"][:, :, 0]
    sats = [str(s) for s in plain.info["satellites"]]
    bad = rover.select()
    y = bad.systems["G"]
    y.values = y.values.copy()
    col = [j for j, c in enumerate(y.codes) if c.startswith("L1")]
    put = []
    for k in range(40, 170, 13):
        steady = [j for j in range(len(sats)) if (arcs[k - 5:k + 5, j] > 0).all() and np.ptp(arcs[k - 5:k + 5, j]) == 0]
        j = steady[k % len(steady)]
        rows = (y.sats[y.sat_idx] == sats[j]) & (y.epoch_idx >= k)
        y.values[np.ix_(rows, col)] += 1.0 if k % 2 else -1.0
        put.append((k, j))
    sol = _run(inputs, zimm_ref, rover=bad, mode=mode, record_ambiguities=True)
    new = sol.extra["arcs"][:, :, 0]
    assert len(put) == 10 and all(new[k, j] == new[k - 1, j] + 1 for k, j in put)
    assert sol.info["cycle_slips"] == 10
    fixed = sol.extra["fixed"].astype(bool)
    assert fixed[20:].mean() > 0.9 and np.all(_rms(_enu(sol.xyz[fixed], zim2_ref)) < [0.003, 0.004, 0.008])


class _Tilted:
    """Ionosphere that grows to the east, ``slope`` metres per radian of longitude at the zenith."""

    def __init__(self, slope, origin=0.0):
        self.slope, self.origin = slope, origin

    def slant_delay(self, t, lat, lon, azimuth, elevation, frequency):
        return self.slope * (lon - self.origin) / np.maximum(np.sin(elevation), 0.1) * (1575.42e6 / np.asarray(frequency)) ** 2


@pytest.mark.parametrize("frequencies", [1, 2])
def test_ionosphere_map(inputs, zimm_ref, zim2_ref, frequencies):
    """A difference of 5 cm between the stations put into the observations is removed again by the map."""
    from pygnsslab.gnss import frequency

    def run(rover=None, ionex=None):
        return _run(inputs, zimm_ref, rover=rover, ionex=ionex, frequencies=frequencies, mode="kinematic", estimate_ionosphere=False)

    plain = run()
    lon = [float(ecef_to_geodetic(x)[1]) for x in (zimm_ref, zim2_ref)]
    maps = _Tilted(0.05 / (lon[1] - lon[0]), lon[0])
    rover = inputs["rover"].select()
    y = rover.systems["G"]
    y.values = y.values.copy()
    column = {str(sat): j for j, sat in enumerate(plain.info["satellites"])}
    known = np.array([str(sat) in column for sat in y.sats])
    el = np.full((rover.n_epochs, y.sats.size), np.nan)
    el[:, known] = plain.residuals["elevation"][:, [column[str(sat)] for sat in y.sats[known]]]
    zenith = 0.05 / np.sin(el[y.epoch_idx, y.sat_idx])
    for j, code in enumerate(y.codes):
        f = frequency("G", code[1])
        delay = np.nan_to_num(zenith) * (1575.42e6 / f) ** 2
        if code[0] == "C":
            y.values[:, j] += delay
        elif code[0] == "L":
            y.values[:, j] -= delay * f / 299792458.0
    fixed = plain.extra["fixed"].astype(bool)
    off, back = run(rover), run(rover, maps)
    assert plain.info["ionosphere_map"] is False and back.info["ionosphere_map"] is True
    assert np.array_equal(back.extra["fixed"], plain.extra["fixed"])
    # the map is evaluated at the position from the codes: 1 m matters with such a slope
    rest = np.linalg.norm(back.xyz - plain.xyz, axis=1)[fixed]
    assert rest.max() < 0.01 and np.median(rest) < 0.002
    assert np.nanmedian(np.linalg.norm(off.xyz - plain.xyz, axis=1)[fixed]) > 0.05


def test_map_and_a_satellite_without_orbit(inputs, zimm_ref, zim2_ref):
    """Such a satellite is left out; the real maps must not be asked for it."""
    class Missing:
        def __getattr__(self, name):
            return getattr(inputs["eph"], name)

        def state(self, sats, *args, **kwargs):
            out = inputs["eph"].state(sats, *args, **kwargs)
            for v in out:
                v[[i for i, s in enumerate(sats) if s == "G07"]] = np.nan
            return out

    maps = io.read(next(p for p in (inputs["data"]).iterdir() if "GIM" in p.name))
    sol = relative(inputs["rover"], inputs["base"], Missing(), zimm_ref, inputs["antex"],
                   RelativeConfig.single(systems="G", interval=120.0), ionex=maps)
    assert "G07" in sol.info["satellites"] and sol.info["final_fixed"]
    assert np.linalg.norm(sol.final_xyz - zim2_ref) < 0.004


def test_command(data, tmp_path, capsys, monkeypatch):
    from pygnsslab.download import DownloadError, Downloader

    def refuse(self, *a, **k):
        raise DownloadError("no network in the tests")

    monkeypatch.setattr(Downloader, "ionex", refuse)
    args = ["relative", str(data / ROVER), str(data / BASE), "--nav", str(data / "brdc1000.24n.gz"), "--antex",
            str(data / "igs20_sample.atx.gz"), "--frequencies", "1", "--interval", "120", "--troposphere", "niell"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert cli.main(args) == 0
        out = capsys.readouterr()
        assert "one frequency" in out.out and "final position fixed" in out.out and "without it" in out.err
        assert cli.main(args + ["--no-gim", "--systems", "G"]) == 0
        assert "without it" not in capsys.readouterr().err


def test_automatic_download(inputs, data, zimm_ref, zim2_ref):
    """``relative_auto`` takes the map with one frequency."""
    asked = []

    class Files:
        def obs(self, name, date):
            return data / (ROVER if name == "ZIM2" else BASE)

        def nav(self, date):
            return data / "brdc1000.24n.gz"

        def antex(self, date):
            return data / "igs20_sample.atx.gz"

        def ionex(self, date):
            asked.append(date)
            return _Tilted(0.0)

    for kw, n in ((dict(frequencies=1), 1), (dict(), 1), (dict(frequencies=1, ionosphere_map=False), 1), (dict(ionosphere_map=True), 2)):
        sol = pipeline.relative_auto("ZIM2", "ZIMM", "2024-04-09", systems="G", downloader=Files(), base_position=zimm_ref,
                                     troposphere="niell", **kw)
        assert len(asked) == n and sol.info["frequencies"] == kw.get("frequencies", 2)
        assert np.linalg.norm(sol.final_xyz - zim2_ref) < 0.006
