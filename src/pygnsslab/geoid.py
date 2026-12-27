"""Heights above sea level: geoid models on a grid.

GNSS gives the height ``h`` above the ellipsoid.  Maps and levelling use the
height ``H`` above the geoid, the surface of the gravity field that fits the mean
sea level::

    H = h - N

with the geoid height ``N`` (undulation), between about -106 and +85 m.  ``N``
comes from a model, given as a grid.  :meth:`Downloader.geoid
<pygnsslab.download.manager.Downloader.geoid>` fetches the global models EGM2008,
EGM96 and EGM84; a national model, which fits the height system of the
country better, can be read from a file:

* ``.pgm`` : grids of GeographicLib,
* ``.gtx`` : NOAA VDatum, also used by PROJ,
* ``.isg`` : format of the International Service for the Geoid (versions 1 and 2),
* any other format, and any other model, that is registered in
  :data:`pygnsslab.extensions.geoid_formats` and :data:`pygnsslab.extensions.geoids`.

Everywhere a geoid model is any object with ``height(lat, lon)``.

``H`` is only as good as the model.  EGM2008 is accurate to about a
decimetre where dense gravity data exist and to several decimetres in
mountains and in regions without data; and the zero of a national height
system differs from the geoid of a global model by up to some decimetres.

References
----------
* Pavlis et al. (2012), doi:10.1029/2011JB008916
* Karney, GeographicLib, https://geographiclib.sourceforge.io/C++/doc/geoid.html
* Keys (1981), doi:10.1109/TASSP.1981.1163711

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import re
import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Union

import numpy as np

from . import extensions
from .io.common import FormatError, read_bytes

#: model used if none is named
DEFAULT_MODEL = "egm2008-5"


@dataclass
class Geoid:
    """Geoid heights on a regular grid.

    Attributes
    ----------
    name : of the model
    lat, lon : latitude and longitude [deg] of the south-west node
    dlat, dlon : spacing [deg]
    values : (n_lat, n_lon) geoid heights [m], from south to north; NaN: no data
    """

    name: str
    lat: float
    lon: float
    dlat: float
    dlon: float
    values: np.ndarray

    def __post_init__(self):
        v = np.asarray(self.values, dtype=np.float32)
        n_lat, n_lon = v.shape
        if n_lat < 2 or n_lon < 2 or not self.dlat > 0 or not self.dlon > 0:
            raise FormatError(f"{self.name}: not a grid")
        turn = 360.0 / self.dlon
        #: the grid covers all longitudes
        self.periodic = abs(turn - round(turn)) < 1e-6 and n_lon >= round(turn)
        if self.periodic:
            v = v[:, : int(round(turn))]
            n_lon = v.shape[1]
        self.values = v
        # two more rows and columns on each side for the interpolation
        if self.periodic:
            p = np.concatenate([v[:, -2:], v, v[:, :2]], axis=1)
        else:
            p = np.concatenate([_extend(v[:, 0], v[:, 1]), v, _extend(v[:, -1], v[:, -2])[:, ::-1]], axis=1)
        rows = [_extend(p[0], p[1]).T, _extend(p[-1], p[-2]).T[::-1]]
        if self.periodic and n_lon % 2 == 0:                        # beyond a pole: the opposite meridian
            opposite = np.roll(v, n_lon // 2, axis=1)
            opposite = np.concatenate([opposite[:, -2:], opposite, opposite[:, :2]], axis=1)
            if abs(self.lat + 90.0) < 1e-9:
                rows[0] = opposite[[2, 1]]
            if abs(self.lat + (n_lat - 1) * self.dlat - 90.0) < 1e-9:
                rows[1] = opposite[[-2, -3]]
        self._padded = np.concatenate([rows[0], p, rows[1]], axis=0)

    def height(self, lat, lon, method: str = "cubic") -> np.ndarray:
        """Geoid height N [m] at latitudes and longitudes [deg]; NaN outside
        the grid.  ``method``: ``"cubic"`` or ``"linear"``."""
        if method not in ("cubic", "linear"):
            raise ValueError("method must be 'cubic' or 'linear'")
        lat, lon = np.broadcast_arrays(np.asarray(lat, dtype=float), np.asarray(lon, dtype=float))
        n_lat, n_lon = self.values.shape
        y = (lat - self.lat) / self.dlat
        x = np.mod(lon - self.lon, 360.0) / self.dlon
        x = np.where(np.abs(x - 360.0 / self.dlon) < 1e-7, 0.0, x)
        inside = (y >= -1e-7) & (y <= n_lat - 1 + 1e-7) & (self.periodic | (x <= n_lon - 1 + 1e-7))
        y, x = np.where(inside, y, 0.0), np.where(inside, x, 0.0)
        i = np.clip(np.floor(y).astype(int), 0, n_lat - 2)
        j = np.clip(np.floor(x).astype(int), 0, n_lon - (1 if self.periodic else 2))
        v, u = y - i, x - j
        g = self._padded

        def total(wy, wx, offsets):
            out = 0.0
            for a, oa in enumerate(offsets):
                for b, ob in enumerate(offsets):
                    w = wy[a] * wx[b]
                    out = out + np.where(w == 0.0, 0.0, w * g[i + 2 + oa, j + 2 + ob])      # a gap does not matter if its weight is 0
            return out

        linear = total((1 - v, v), (1 - u, u), (0, 1))
        if method == "cubic":
            cubic = total(_keys(v), _keys(u), (-1, 0, 1, 2))
            linear = np.where(np.isfinite(cubic), cubic, linear)     # next to a gap in the data
        out = np.where(inside, linear, np.nan)
        return out if out.ndim else float(out)

    def orthometric(self, lat, lon, h, method: str = "cubic"):
        """Height above the geoid ``H = h - N`` [m]."""
        return np.asarray(h, dtype=float) - self.height(lat, lon, method)

    def __repr__(self) -> str:
        n, m = self.values.shape
        return (f"<Geoid {self.name}: {self.lat:g}..{self.lat + (n - 1) * self.dlat:g} deg north, "
                f"{self.lon:g}..{self.lon + (m - (0 if self.periodic else 1)) * self.dlon:g} deg east, {60 * self.dlat:g}' x {60 * self.dlon:g}'>")


def _extend(edge, inner):
    """Two more values in front of ``edge`` on the straight line through it and its neighbour."""
    return np.stack([3 * edge - 2 * inner, 2 * edge - inner], axis=1)


def _keys(t):
    """Weights of the four nodes around ``t`` (0..1): cubic convolution (Keys 1981)."""
    return (((-0.5 * t + 1.0) * t - 0.5) * t, (1.5 * t - 2.5) * t * t + 1.0, ((-1.5 * t + 2.0) * t + 0.5) * t, (0.5 * t - 0.5) * t * t)


def _global_model(name: str):
    """Loader of a global model for :data:`pygnsslab.extensions.geoids`."""
    return lambda downloader: read_geoid(downloader.geoid(name))


def geoid_height(model, lat, lon) -> np.ndarray:
    """Geoid height [m] of any model; NaN where it has none."""
    return np.asarray(model.height(lat, lon), dtype=float)


def read_geoid(path: Union[str, Path], name: str = None) -> Geoid:
    """Read a geoid grid; the format is recognised from the contents."""
    path = Path(path)
    extensions.load_installed()
    for _, fmt in extensions.geoid_formats.own():
        from .io import file_head

        if fmt.detect(file_head(path), path):
            return fmt.read(path)
    raw = read_bytes(path)
    name = name or re.sub(r"\.(gz|z|bz2|zip)$", "", path.name, flags=re.IGNORECASE).rsplit(".", 1)[0]
    if raw[:2] == b"P5":
        return _read_pgm(raw, name)
    if re.search(rb"begin_of_head", raw[:20000]):
        return _read_isg(raw.decode("utf-8", errors="replace"), name)
    if path.name.lower().removesuffix(".gz").endswith(".gtx"):
        return _read_gtx(raw, name)
    raise FormatError(f"{path}: not a geoid grid in one of the formats PGM (GeographicLib), GTX, ISG")


def _read_pgm(raw: bytes, name: str) -> Geoid:
    lines, pos = [], 0
    numbers: list = []
    while len(numbers) < 4:                                          # P5, width, height, largest value
        end = raw.index(b"\n", pos)
        line = raw[pos:end].decode("ascii", errors="replace")
        pos = end + 1
        lines.append(line)
        numbers += line.split("#", 1)[0].split()
    meta = dict(re.findall(r"^# (\w+) (.+)$", "\n".join(lines), flags=re.M))
    width, height = int(numbers[1]), int(numbers[2])
    if "Offset" not in meta or "Scale" not in meta or int(numbers[3]) != 65535:
        raise FormatError(f"{name}: PGM file without the offset and scale of a geoid grid of GeographicLib")
    v = np.frombuffer(raw, dtype=">u2", count=width * height, offset=pos).reshape(height, width)
    v = (float(meta["Offset"]) + float(meta["Scale"]) * v[::-1]).astype(np.float32)
    return Geoid(name, -90.0, 0.0, 180.0 / (height - 1), 360.0 / width, v)


def _read_gtx(raw: bytes, name: str) -> Geoid:
    lat, lon, dlat, dlon, rows, cols = struct.unpack(">4d2i", raw[:40])
    if rows < 2 or cols < 2 or len(raw) < 40 + 4 * rows * cols:
        raise FormatError(f"{name}: damaged GTX file")
    v = np.frombuffer(raw, dtype=">f4", count=rows * cols, offset=40).reshape(rows, cols).astype(np.float32)
    return Geoid(name, lat, lon, dlat, dlon, np.where(np.abs(v + 88.8888) < 1e-4, np.nan, v))


def _read_isg(text: str, name: str) -> Geoid:
    head, _, body = text.partition("end_of_head")
    body = body.partition("\n")[2]
    meta = {}
    for line in head.splitlines():
        m = re.match(r"\s*([A-Za-z/() ]+?)\s*[:=]\s*(.*?)\s*$", line)
        if m:
            meta[m.group(1).lower()] = m.group(2)

    def angle(*keys):
        text_ = next((meta[k] for k in keys if meta.get(k, "---").strip("- ")), None)
        if text_ is None:
            raise FormatError(f"{name}: ISG header without {keys[0]!r}")
        m = re.fullmatch(r"(-?)(\d+)°\s*(\d+)['′]\s*([\d.]+)[\"″]", text_)
        if m:
            return (-1 if m.group(1) else 1) * (int(m.group(2)) + int(m.group(3)) / 60 + float(m.group(4)) / 3600)
        return float(text_)

    if meta.get("data format", "grid") != "grid" or meta.get("coord type", "geodetic") != "geodetic":
        raise FormatError(f"{name}: only ISG files with a grid in latitude and longitude can be read")
    if meta.get("data units", meta.get("units", "meters")).lower() not in ("meters", "m", "metres"):
        raise FormatError(f"{name}: ISG file with the unit {meta.get('data units', meta.get('units'))!r}")
    if meta.get("data ordering", "N-to-S, W-to-E") != "N-to-S, W-to-E":
        raise FormatError(f"{name}: ISG data ordering {meta['data ordering']!r}")
    rows, cols = int(meta["nrows"]), int(meta["ncols"])
    v = np.array(body.split(), dtype=float)
    if v.size != rows * cols:
        raise FormatError(f"{name}: {v.size} values instead of {rows} x {cols}")
    nodata = meta.get("nodata", "").strip("- ") and float(meta["nodata"])
    v = v.reshape(rows, cols)[::-1]
    if nodata != "":
        v = np.where(v == nodata, np.nan, v)
    south, north, west, east = (angle(k) for k in ("lat min", "lat max", "lon min", "lon max"))
    dlat, dlon = angle("delta lat"), angle("delta lon")
    # the limits are those of the nodes or of the cells around them
    cells = abs((north - south) / dlat - rows) < abs((north - south) / dlat - (rows - 1))
    if abs((north - south) / dlat - (rows if cells else rows - 1)) > 0.01 or abs((east - west) / dlon - (cols if cells else cols - 1)) > 0.01:
        raise FormatError(f"{name}: limits, spacing and size of the ISG grid contradict each other")
    half = 0.5 if cells else 0.0
    return Geoid(meta.get("model name") or name, south + half * dlat, west + half * dlon, (north - south) / (rows if cells else rows - 1),
                 (east - west) / (cols if cells else cols - 1), v)


def load_geoid(model: Union[str, Path, Geoid] = DEFAULT_MODEL, downloader=None) -> Geoid:
    """A geoid model from a file, or by the name of a global model, which is
    downloaded: ``"egm2008"`` (5' grid), ``"egm2008-1"``, ``"egm2008-2_5"``,
    ``"egm96"``, ``"egm84"``, or of a registered one
    (:data:`pygnsslab.extensions.geoids`).  An object with ``height(lat, lon)`` is
    returned as it is."""
    if hasattr(model, "height"):
        return model
    path = Path(model)
    if path.is_file():
        return read_geoid(path)
    if path.suffix.lower() in (".pgm", ".gtx", ".isg", ".gz") or len(path.parts) > 1:
        raise FileNotFoundError(f"geoid model {path} not found")
    from .download import Downloader

    dl = downloader or Downloader()
    try:
        load = extensions.geoids.get(str(model))
    except ValueError:
        return read_geoid(dl.geoid(str(model)))              # the other resolutions of the global models
    return load(dl)
