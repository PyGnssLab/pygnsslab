"""IONEX global ionosphere maps.

References
----------
* Schaer et al. (1998)

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from ..constants import K_IONO
from .common import FormatError, PathLike, names_its_file, read_lines

_ROT = 2.0 * np.pi / 86400.0  # rad/s: Sun-fixed rotation of the maps


class Ionex:
    """Vertical TEC maps.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n_maps,), UT as given in the file
    lats, lons : grid coordinates [deg] (latitude usually descending)
    tec : (n_maps, n_lat, n_lon) vertical TEC [TECU]; NaN = no value
    rms : same shape or None
    height : height of the single layer [m]
    base_radius : Earth radius used by the maps [m]
    satellite_bias, receiver_bias : differential code biases P1 - P2 [ns] of
        the auxiliary data block, by satellite (``"G01"``) and by constellation
        and station (``("G", "ZIMM")``); empty if the file has none
    """

    def __init__(self, epochs, lats, lons, tec, rms=None, height=450e3, base_radius=6371e3, path=None):
        self.epochs = epochs = np.asarray(epochs).astype("datetime64[ns]")
        self.lats = np.asarray(lats, dtype=float)
        self.lons = np.asarray(lons, dtype=float)
        self.tec = tec
        self.rms = rms
        self.height = height
        self.base_radius = base_radius
        self.path = path
        self.satellite_bias: Dict[str, float] = {}
        self.receiver_bias: Dict[Tuple[str, str], float] = {}
        self._t = (epochs - epochs[0]).astype(np.int64) / 1e9 if epochs.size else np.zeros(0)

    def _bilinear(self, k: int, lat_deg, lon_deg):
        lats, lons = self.lats, self.lons
        dlat = lats[1] - lats[0]
        dlon = lons[1] - lons[0]
        fi = np.clip((np.asarray(lat_deg, dtype=float) - lats[0]) / dlat, 0.0, lats.size - 1.0)
        span = dlon * lons.size if abs(dlon * (lons.size - 1) - 360.0) > 1e-6 else 360.0
        lon = np.mod(np.asarray(lon_deg, dtype=float) - lons[0], 360.0)
        fj = lon / dlon
        i0 = np.minimum(np.floor(fi).astype(int), lats.size - 2)
        j0 = np.floor(fj).astype(int)
        wi = fi - i0
        wj = fj - j0
        nlon = lons.size
        # longitudes -180..180 repeat the first column at the end
        wrap = nlon - 1 if abs(span - 360.0) < 1e-6 and abs(lons[-1] - lons[0] - 360.0) < 1e-6 else nlon
        j0 = np.mod(j0, wrap)
        j1 = np.mod(j0 + 1, wrap)
        m = self.tec[k]
        return (
            m[i0, j0] * (1 - wi) * (1 - wj) + m[i0, j1] * (1 - wi) * wj
            + m[i0 + 1, j0] * wi * (1 - wj) + m[i0 + 1, j1] * wi * wj
        )

    def vtec(self, t, lat, lon):
        """Vertical TEC [TECU] at epoch ``t`` and geographic position [rad].

        Linear interpolation in time between the two neighbouring maps, each
        rotated to compensate the diurnal motion of the Sun (the method
        recommended in the IONEX format description).

        Before the first and after the last map that map is used, rotated in the same
        way, for at most the interval between two maps; an epoch farther
        away is an error (``ValueError``): the maps belong to another day.
        Positions that are not finite (a satellite without orbit) give NaN.
        """
        if self.epochs.size == 0:
            raise ValueError("no maps")
        unknown = ~(np.isfinite(lat) & np.isfinite(lon))
        if np.any(unknown):
            return np.where(unknown, np.nan, self.vtec(t, np.where(unknown, 0.0, lat), np.where(unknown, 0.0, lon)))
        x = float(gtime.seconds_between(t, self.epochs[0]))
        lat_d = np.degrees(np.asarray(lat, dtype=float))
        lon_d = np.degrees(np.asarray(lon, dtype=float))
        n = self._t.size
        if n == 1:
            return self._bilinear(0, lat_d, lon_d + np.degrees(_ROT * x))
        if not self._t[0] <= x <= self._t[-1]:
            k = 0 if x < 0.0 else n - 1
            if abs(x - self._t[k]) > np.max(np.diff(self._t)) + 1.0:
                raise ValueError(f"the ionosphere maps cover {gtime.format_epoch(self.epochs[0], 0)} to "
                                 f"{gtime.format_epoch(self.epochs[-1], 0)}, not {gtime.format_epoch(gtime.to_datetime64(t), 0)}")
            return self._bilinear(k, lat_d, lon_d + np.degrees(_ROT * (x - self._t[k])))
        k = int(np.clip(np.searchsorted(self._t, x) - 1, 0, n - 2))
        t0, t1 = self._t[k], self._t[k + 1]
        w = (x - t0) / (t1 - t0)
        a = self._bilinear(k, lat_d, lon_d + np.degrees(_ROT * (x - t0)))
        b = self._bilinear(k + 1, lat_d, lon_d + np.degrees(_ROT * (x - t1)))
        return (1.0 - w) * a + w * b

    def slant_delay(self, t, lat: float, lon: float, azimuth, elevation, frequency: float):
        """Slant ionospheric group delay [m] for a receiver at (lat, lon) [rad]."""
        from ..models.ionosphere import pierce_point, slm_mapping

        plat, plon = pierce_point(lat, lon, azimuth, elevation, self.height, self.base_radius)
        v = self.vtec(t, plat, plon)
        mf = slm_mapping(elevation, self.height, self.base_radius)
        return K_IONO * v * 1e16 / (frequency * frequency) * mf

    def __repr__(self) -> str:
        return f"<Ionex {self.epochs.size} maps, grid {self.lats.size} x {self.lons.size}>"


def parse_ionex(lines: Sequence[str], path=None) -> Ionex:
    if not lines or "IONEX VERSION / TYPE" not in lines[0]:
        raise FormatError("not an IONEX file")
    exponent = -1
    lat1 = lat2 = dlat = lon1 = lon2 = dlon = 0.0
    height = 450e3
    radius = 6371e3
    sat_bias: Dict[str, float] = {}
    rec_bias: Dict[Tuple[str, str], float] = {}
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        label = line[60:80].strip()
        if label == "EXPONENT":
            exponent = int(line[:6])
        elif label == "LAT1 / LAT2 / DLAT":
            lat1, lat2, dlat = float(line[2:8]), float(line[8:14]), float(line[14:20])
        elif label == "LON1 / LON2 / DLON":
            lon1, lon2, dlon = float(line[2:8]), float(line[8:14]), float(line[14:20])
        elif label == "HGT1 / HGT2 / DHGT":
            height = float(line[2:8]) * 1e3
        elif label == "PRN / BIAS / RMS":
            sat_bias[(line[3] if line[3] != " " else "G") + line[4:6].replace(" ", "0")] = float(line[6:16])
        elif label == "STATION / BIAS / RMS":
            rec_bias[(line[3] if line[3] != " " else "G", line[6:10].strip().upper())] = float(line[26:36])
        elif label == "BASE RADIUS":
            radius = float(line[:8]) * 1e3
        elif label == "END OF HEADER":
            i += 1
            break
        i += 1
    if dlat == 0.0 or dlon == 0.0:
        raise FormatError("IONEX grid definition missing")
    lats = lat1 + dlat * np.arange(int(round((lat2 - lat1) / dlat)) + 1)
    lons = lon1 + dlon * np.arange(int(round((lon2 - lon1) / dlon)) + 1)
    nlat, nlon = lats.size, lons.size
    scale = 10.0 ** exponent
    tec_maps: List[np.ndarray] = []
    rms_maps: List[np.ndarray] = []
    epochs: List[np.datetime64] = []
    cur: Optional[np.ndarray] = None
    kind = ""
    row = -1
    buf: List[str] = []

    def flush():
        nonlocal buf
        if cur is not None and 0 <= row < nlat and buf:
            vals = np.array(" ".join(buf).split(), dtype=float)[:nlon]
            vals = np.where(vals >= 9999.0, np.nan, vals * scale)
            cur[row, : vals.size] = vals
        buf = []

    while i < n:
        line = lines[i]
        label = line[60:80].strip()
        if label in ("START OF TEC MAP", "START OF RMS MAP"):
            cur = np.full((nlat, nlon), np.nan)
            kind = "tec" if "TEC" in label else "rms"
            row = -1
        elif label == "EPOCH OF CURRENT MAP":
            if kind == "tec":
                p = line[:36].split()
                epochs.append(
                    gtime.from_calendar(int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]), float(p[5]))
                )
        elif label == "LAT/LON1/LON2/DLON/H":
            flush()
            lat = float(line[2:8])
            row = int(round((lat - lat1) / dlat))
        elif label in ("END OF TEC MAP", "END OF RMS MAP"):
            flush()
            if cur is not None:
                (tec_maps if kind == "tec" else rms_maps).append(cur)
            cur = None
        elif label == "EXPONENT":
            exponent = int(line[:6])
            scale = 10.0 ** exponent
        elif cur is not None and not label:
            buf.append(line)
        elif cur is not None and row >= 0 and label and label[0].isdigit():
            buf.append(line)  # value rows reach into the label columns
        elif label == "END OF FILE":
            break
        i += 1
    if not tec_maps:
        raise FormatError("IONEX file contains no TEC maps")
    tec = np.stack(tec_maps)
    rms = np.stack(rms_maps) if len(rms_maps) == len(tec_maps) else None
    out = Ionex(np.array(epochs, dtype="datetime64[ns]"), lats, lons, tec, rms, height, radius, path)
    out.satellite_bias, out.receiver_bias = sat_bias, rec_bias
    return out


@names_its_file
def read_ionex(path: PathLike) -> Ionex:
    """Read an IONEX file (optionally compressed)."""
    return parse_ionex(read_lines(path), path=str(path))
