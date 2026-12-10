import datetime

import numpy as np
import pytest

from pygnsslab import coords, gnss, gtime
from pygnsslab.constants import C


def test_calendar_roundtrip():
    t = gtime.from_calendar(2024, 2, 29, 23, 59, 59.1234567)
    y, m, d, h, mi, s = gtime.calendar(t)
    assert (y, m, d, h, mi) == (2024, 2, 29, 23, 59)
    assert s == pytest.approx(59.1234567, abs=1e-9)
    arr = gtime.from_calendar([1999, 2100], [12, 3], [31, 1], [23, 0], [59, 0], [59.5, 0.0])
    assert str(arr[0]) == "1999-12-31T23:59:59.500000000"
    assert str(arr[1]) == "2100-03-01T00:00:00.000000000"


def test_gps_week_doy_mjd():
    t = np.datetime64("2024-04-09T00:00:00", "ns")
    week, sow = gtime.gps_week_sow(t)
    assert (int(week), float(sow)) == (2309, 172800.0)
    assert gtime.from_gps_week(2309, 172800.0) == t
    assert tuple(int(v) for v in gtime.year_doy(t)) == (2024, 100)
    assert float(gtime.mjd(t)) == 60409.0
    assert gtime.from_mjd(60409.0) == t
    assert gtime.to_datetime64("2024 100") == t
    assert gtime.to_datetime64(datetime.date(2024, 4, 9)) == t
    assert gtime.from_year_doy(2024, 100, 3600.0) == np.datetime64("2024-04-09T01:00:00", "ns")


def test_time_scales():
    t = np.datetime64("2024-04-09T00:00:00", "ns")
    assert int(gtime.gpst_minus_utc(t)) == 18
    assert gtime.convert(t, "GPS", "UTC") == np.datetime64("2024-04-08T23:59:42", "ns")
    assert gtime.convert(gtime.convert(t, "GPS", "UTC"), "UTC", "GPS") == t
    assert gtime.convert(t, "GPS", "BDT") == np.datetime64("2024-04-08T23:59:46", "ns")
    assert gtime.convert(t, "GPS", "TT") == np.datetime64("2024-04-09T00:00:51.184", "ns")
    # leap second history
    assert int(gtime.gpst_minus_utc(np.datetime64("1980-01-06T00:00:00"))) == 0
    assert int(gtime.gpst_minus_utc(np.datetime64("2010-04-10T00:00:00"))) == 15
    assert int(gtime.tai_minus_utc(np.datetime64("2017-01-01T00:00:00"))) == 37


def test_gmst_at_j2000():
    # GMST at 2000-01-01 12:00 UT1 is 18h 41m 50.548s
    t = np.datetime64("2000-01-01T12:00:13", "ns")  # GPST = UTC + 13 s
    expected = (18 * 3600 + 41 * 60 + 50.548) / 86400 * 2 * np.pi
    assert float(gtime.gmst(t)) == pytest.approx(expected, abs=1e-6)


def test_geodetic_roundtrip():
    lat = np.radians([41.1, -89.99, 0.0, 90.0, 12.3])
    lon = np.radians([29.0, 10.0, 180.0, 0.0, -75.0])
    h = np.array([150.0, 3000.0, -50.0, 20000e3, 8848.0])
    xyz = coords.geodetic_to_ecef(lat, lon, h)
    lat2, lon2, h2 = coords.ecef_to_geodetic(xyz)
    assert np.allclose(lat, lat2, atol=1e-12)
    assert np.allclose(h, h2, atol=1e-5)
    assert np.allclose(np.cos(lat) * np.sin(lon - lon2), 0.0, atol=1e-12)


def test_enu_and_azel():
    ref = coords.geodetic_to_ecef(np.radians(45.0), np.radians(10.0), 100.0)
    enu = np.array([[0.0, 0.0, 100.0], [100.0, 0.0, 0.0], [0.0, 100.0, 0.0]])
    xyz = ref + coords.enu_to_ecef(enu, np.radians(45.0), np.radians(10.0))
    back = coords.ecef_to_enu(xyz - ref, np.radians(45.0), np.radians(10.0))
    assert np.allclose(back, enu, atol=1e-9)
    az, el = coords.azimuth_elevation(ref, xyz)
    assert np.degrees(el[0]) == pytest.approx(90.0, abs=1e-6)
    assert np.degrees(az[1]) == pytest.approx(90.0, abs=1e-6)
    assert np.sin(az[2]) == pytest.approx(0.0, abs=1e-8) and np.cos(az[2]) > 0.999


def test_frequencies_and_combinations():
    assert gnss.frequency("G", "1") == 1575.42e6
    assert gnss.frequency("E", "5") == 1176.45e6
    assert gnss.frequency("C", "2") == 1561.098e6
    assert gnss.frequency("R", "1", 0) == 1602.0e6
    assert gnss.frequency("R", "2", -7) == pytest.approx(1246.0e6 - 7 * 437.5e3)
    assert np.isnan(gnss.frequency("R", "1"))
    a, b = gnss.iono_free_coefficients(1575.42e6, 1227.60e6)
    assert a + b == pytest.approx(1.0)
    assert a == pytest.approx(2.5457, abs=1e-4)
    assert gnss.wide_lane_wavelength(1575.42e6, 1227.60e6) == pytest.approx(0.8619, abs=1e-4)
    assert gnss.wavelength("G", "1") == pytest.approx(C / 1575.42e6)


def test_satellite_ids_and_codes():
    assert gnss.normalize_sat(" 5") == "G05"
    assert gnss.normalize_sat("G 5") == "G05"
    assert gnss.normalize_sat("r07") == "R07"
    assert gnss.normalize_sat("   ") == ""
    assert gnss.make_sat("E", 3) == "E03"
    assert gnss.rinex2_to_rinex3_code("G", "P2") == "C2W"
    assert gnss.rinex2_to_rinex3_code("R", "P1") == "C1P"
    assert gnss.pick_signal(["C1C", "C1W", "C2W"], "C", "1", "G") == "C1W"
    assert gnss.pick_signal(["C1C", "C2L"], "C", "2", "G") == "C2L"
    assert gnss.pick_signal(["C1C"], "C", "5", "G") is None
