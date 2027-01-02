"""RINEX meteorological files (versions 2, 3 and 4).

References
----------
* Gurtner and Estey (2007), https://files.igs.org/pub/data/format/rinex211.txt
* Romero (2020), https://files.igs.org/pub/data/format/rinex305.pdf
* Gini and Hauschild (2024), https://files.igs.org/pub/data/format/rinex_4.02.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, fortran_float, names_its_file, read_lines

#: meaning and unit of the observation types
MET_TYPES = {
    "PR": "pressure [hPa]",
    "TD": "dry temperature [deg C]",
    "HR": "relative humidity [%]",
    "ZW": "wet zenith path delay [mm]",
    "ZD": "dry zenith path delay [mm]",
    "ZT": "total zenith path delay [mm]",
    "WD": "wind azimuth [deg]",
    "WS": "wind speed [m/s]",
    "RI": "rain increment [0.1 mm]",
    "HI": "hail indicator",
}


@dataclass
class MetHeader:
    version: float = 0.0
    marker_name: str = ""
    marker_number: str = ""
    types: List[str] = field(default_factory=list)
    #: sensor description per observation type: (model, type, accuracy)
    sensors: Dict[str, tuple] = field(default_factory=dict)
    #: sensor position per observation type: (x, y, z, height)
    sensor_positions: Dict[str, tuple] = field(default_factory=dict)
    comments: List[str] = field(default_factory=list)


class MetData:
    """Meteorological observations.

    ``values`` has the shape (n_epochs, n_types); missing values are NaN.
    """

    def __init__(self, header: MetHeader, epochs: np.ndarray, values: np.ndarray, path=None):
        self.header = header
        self.epochs = epochs
        self.values = values
        self.path = path

    def get(self, obs_type: str) -> np.ndarray:
        """Time series of one observation type (``"PR"``, ``"TD"``, ``"HR"`` ...)."""
        return self.values[:, self.header.types.index(obs_type)]

    def at(self, t, obs_type: str) -> float:
        """Linear interpolation of one observation type to epoch ``t``."""
        v = self.get(obs_type)
        ok = np.isfinite(v)
        if not ok.any():
            return float("nan")
        x = (self.epochs[ok] - self.epochs[0]).astype(np.int64) / 1e9
        return float(np.interp(float(gtime.seconds_between(t, self.epochs[0])), x, v[ok]))

    def to_dataframe(self):
        import pandas as pd

        return pd.DataFrame(self.values, index=pd.Index(self.epochs, name="epoch"), columns=self.header.types)

    def __repr__(self) -> str:
        return f"<MetData {self.header.marker_name!r} {self.epochs.size} epochs, types {' '.join(self.header.types)}>"


def parse_rinex_met(lines: Sequence[str], path=None) -> MetData:
    if not lines or "RINEX VERSION / TYPE" not in lines[0][60:]:
        raise FormatError("not a RINEX file")
    h = MetHeader()
    end = -1
    for i, line in enumerate(lines):
        label = line[60:80].strip()
        if label == "RINEX VERSION / TYPE":
            h.version = fortran_float(line[:9], 0.0)
            if line[20:21].upper() != "M":
                raise FormatError("not a meteorological RINEX file")
        elif label == "MARKER NAME":
            h.marker_name = line[:60].strip()
        elif label == "MARKER NUMBER":
            h.marker_number = line[:20].strip()
        elif label == "# / TYPES OF OBSERV":
            for k in range(9):
                t = line[6 + 6 * k : 12 + 6 * k].strip()
                if t:
                    h.types.append(t)
        elif label == "SENSOR MOD/TYPE/ACC":
            h.sensors[line[57:59].strip()] = (line[:20].strip(), line[20:40].strip(), fortran_float(line[46:53]))
        elif label == "SENSOR POS XYZ/H":
            h.sensor_positions[line[57:59].strip()] = tuple(
                fortran_float(line[a:b], 0.0) for a, b in ((0, 14), (14, 28), (28, 42), (42, 56))
            )
        elif label == "COMMENT":
            h.comments.append(line[:60].rstrip())
        elif label == "END OF HEADER":
            end = i
            break
    if end < 0:
        raise FormatError("END OF HEADER not found")
    ntypes = len(h.types)
    v3 = h.version >= 3.0
    start = 20 if v3 else 18
    cal, rows = [], []
    i = end + 1
    n = len(lines)
    while i < n:
        line = lines[i]
        i += 1
        if not line.strip():
            continue
        try:
            if v3:
                year = int(line[1:5])
                rest = line[5:20].split()
            else:
                yy = int(line[1:3])
                year = yy + (1900 if yy >= 80 else 2000)
                rest = line[3:18].split()
            mo, d, hh, mi, ss = (int(x) for x in rest[:5])
        except (ValueError, IndexError):
            continue
        vals = [fortran_float(line[start + 7 * k : start + 7 * (k + 1)]) for k in range(min(ntypes, 8))]
        while len(vals) < ntypes and i < n:
            cont = lines[i]
            i += 1
            need = ntypes - len(vals)
            vals += [fortran_float(cont[4 + 7 * k : 4 + 7 * (k + 1)]) for k in range(min(need, 10))]
        cal.append((year, mo, d, hh, mi, ss))
        rows.append(vals)
    if cal:
        c = np.array(cal)
        epochs = gtime.from_calendar(c[:, 0], c[:, 1], c[:, 2], c[:, 3], c[:, 4], c[:, 5].astype(float))
        values = np.array(rows, dtype=float)
        values[np.abs(values) >= 9999.0] = np.nan
    else:
        epochs = np.empty(0, dtype="datetime64[ns]")
        values = np.empty((0, ntypes))
    return MetData(h, epochs, values, path)


@names_its_file
def read_rinex_met(path: PathLike) -> MetData:
    """Read a RINEX meteorological file (optionally compressed)."""
    return parse_rinex_met(read_lines(path), path=str(path))
