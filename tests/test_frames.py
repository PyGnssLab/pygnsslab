"""Reference frames: EPSG transformations, epochs and plate motion.

The expected coordinates were computed with PROJ 9.8.1 and the EPSG dataset
(pyproj 3.8.0), choosing the direct transformation between the two frames.
"""

import numpy as np
import pytest

from pygnsslab import cli
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.frames import PARAMETERS, decimal_year, frame_name, plate_velocity, transform

WTZR = np.array([4075580.2400, 931854.1300, 4801568.3200])


@pytest.mark.parametrize("source, target, expected", [
    ("ITRF2020", "ITRF2014", (4075580.23689, 931854.12778, 4801568.32124)),
    ("ITRF2020", "ETRF2000", (4075580.83656, 931853.56640, 4801567.90917)),
    ("ITRF2020", "ETRF2014", (4075580.79555, 931853.52138, 4801567.96473)),
    ("ITRF2014", "ETRF2000", (4075580.83967, 931853.56862, 4801567.90793)),
    ("ITRF2008", "ETRF2000", (4075580.83641, 931853.56634, 4801567.90500)),
    ("ITRF2005", "ETRF2000", (4075580.82730, 931853.56636, 4801567.90518)),
    ("ITRF2014", "ITRF2008", (4075580.24326, 931854.13228, 4801568.32293)),
    ("ITRF2020", "ITRF96", (4075580.26572, 931854.13606, 4801568.23781)),
])
def test_against_proj(source, target, expected):
    got, velocity = transform(WTZR, source, target, 2024.27)
    assert np.allclose(got, expected, rtol=0.0, atol=2e-5) and velocity is None


def test_there_and_back_and_through_another_frame():
    x = np.vstack([WTZR, -WTZR, [0.0, 0.0, 6356752.0]])
    for a in PARAMETERS:
        for b in PARAMETERS:
            there, _ = transform(x, a, b, 2020.5)
            assert np.allclose(transform(there, b, a, 2020.5)[0], x, rtol=0.0, atol=1e-7)
            via, _ = transform(transform(x, a, "ITRF2014", 2020.5)[0], "ITRF2014", b, 2020.5)
            assert np.allclose(via, there, rtol=0.0, atol=1e-7)


def test_velocity_is_the_change_of_the_coordinates():
    v = np.array([-0.0159, 0.0172, 0.0107])
    a, va = transform(WTZR, "ITRF2014", "ETRF2000", 2015.0, velocity=v)
    b, _ = transform(WTZR + 10.0 * v, "ITRF2014", "ETRF2000", 2025.0)
    assert np.allclose((b - a) / 10.0, va, atol=1e-8)
    later, vl = transform(WTZR, "ITRF2014", "ETRF2000", 2015.0, velocity=v, target_epoch=2025.0)
    assert np.allclose(later, b, atol=1e-6) and np.allclose(vl, va, atol=1e-9)
    # an epoch before
    early, _ = transform(WTZR, "IGS20", "IGS20", "2024-07-02", velocity=v, target_epoch=2010.0)
    assert np.allclose(early, WTZR - (decimal_year("2024-07-02") - 2010.0) * v, atol=1e-9)


@pytest.mark.parametrize("name, xyz, velocity", [
    # coordinates and velocities of the IGS20 reference frame (IGS20.ssc)
    ("POTS", (3800689.480, 882077.546, 5028791.417), (-0.01591, 0.01606, 0.00944)),
    ("WTZR", (4075580.390, 931853.968, 4801568.229), (-0.01593, 0.01721, 0.01006)),
    ("BOR1", (3738358.291, 1148173.866, 5021815.858), (-0.01723, 0.01577, 0.00860)),
    ("ONSA", (3370658.398, 711877.283, 5349787.048), (-0.01423, 0.01463, 0.01023)),
    ("BRUX", (4027881.446, 306998.663, 4919498.969), (-0.01346, 0.01694, 0.01040)),
])
def test_plate_motion_in_stable_europe(name, xyz, velocity):
    lat, lon, _ = (float(v) for v in ecef_to_geodetic(np.array(xyz)))
    moved = 1e3 * ecef_to_enu(plate_velocity(xyz, "EURA") - np.array(velocity), lat, lon)
    assert np.all(np.abs(moved[:2]) < 1.0)                    # mm/yr, horizontal
    # stable Europe rests in ETRS89
    _, rest = transform(xyz, "IGS20", "ETRF2000", 2024.0, velocity=velocity)
    assert np.all(np.abs(1e3 * ecef_to_enu(rest, lat, lon)[:2]) < 1.0)


def test_names_epochs_and_errors():
    assert frame_name("igs20") == frame_name("IGb20") == "ITRF2020" and frame_name("ETRF2000") == "ETRF2000"
    assert decimal_year(2010) == 2010.0 and decimal_year("2010.5") == 2010.5
    assert decimal_year("2024-01-01") == 2024.0 and decimal_year("2024-07-02") == pytest.approx(2024.5, abs=1e-9)
    with pytest.raises(ValueError, match="unknown reference frame"):
        transform(WTZR, "WGS72", "ITRF2020", 2020.0)
    with pytest.raises(ValueError, match="needs? a velocity"):
        transform(WTZR, "ITRF2020", "ITRF2020", 2020.0, target_epoch=2010.0)
    with pytest.raises(ValueError, match="either"):
        transform(WTZR, "ITRF2020", "ITRF2020", 2020.0, velocity=[0, 0, 0], plate="EURA")
    with pytest.raises(ValueError, match="unknown plate"):
        plate_velocity(WTZR, "ATLA")


def test_cli(capsys):
    xyz = [f"{v:.4f}" for v in WTZR]
    assert cli.main(["transform", *xyz, "--from", "IGS20", "--to", "ETRF2000", "--epoch", "2024-04-09", "--plate", "EURA", "--to-epoch", "2010"]) == 0
    text = capsys.readouterr().out
    want, _ = transform(WTZR, "IGS20", "ETRF2000", "2024-04-09", plate="EURA", target_epoch=2010.0)
    assert f"X {want[0]:.4f}" in text and "at 2010.0000" in text and "mm/yr" in text
    lat, lon, h = (float(v) for v in ecef_to_geodetic(WTZR))
    geo = [f"{np.degrees(lat):.12f}", f"{np.degrees(lon):.12f}", f"{h:.5f}"]
    assert cli.main(["transform", *geo, "--geodetic", "--from", "IGS20", "--to", "IGS20", "--epoch", "2020"]) == 0
    assert f"X {WTZR[0]:.4f}" in capsys.readouterr().out
    assert cli.main(["transform", *geo, "--from", "IGS20", "--to", "IGS20", "--epoch", "2020"]) == 1       # degrees without --geodetic
