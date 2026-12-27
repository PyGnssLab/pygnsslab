"""SINEX solution files (station coordinates, velocities and metadata) and
SINEX_TRO troposphere files.

Large SINEX files carry covariance matrices that are not needed for most
uses; the reader streams the file and stops as soon as the requested blocks
have been read.

References
----------
* Rothacher and Thaller (2006), https://www.iers.org/SharedDocs/Publikationen/EN/IERS/Documents/ac/sinex/sinex_v202_pdf.pdf
* Pacione and Douša (2020), https://files.igs.org/pub/data/format/sinex_tro_v2.00.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, read_lines
from .bias import _snx_epoch

_DEFAULT_BLOCKS = (
    "SITE/ID", "SITE/RECEIVER", "SITE/ANTENNA", "SITE/ECCENTRICITY",
    "SOLUTION/EPOCHS", "SOLUTION/ESTIMATE",
)


def _iter_lines(path: PathLike) -> Iterator[str]:
    """Stream the lines of a plain or gzip-compressed text file."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                yield line.rstrip("\r\n")
    elif magic == b"\x1f\x9d":
        yield from read_lines(path)
    else:
        with open(path, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                yield line.rstrip("\r\n")


def read_sinex_blocks(path: PathLike, blocks: Optional[Iterable[str]] = None) -> Dict[str, List[str]]:
    """Read raw block contents of a SINEX-like file.

    Returns a dictionary block name -> list of data lines (comment lines
    starting with ``*`` are dropped).  With ``blocks`` given, reading stops
    once all of them have been collected.
    """
    wanted = set(blocks) if blocks is not None else None
    out: Dict[str, List[str]] = {}
    current: Optional[str] = None
    keep = False
    first = True
    for line in _iter_lines(path):
        if first:
            first = False
            out["_header"] = [line]
            if not line.startswith("%="):
                raise FormatError("not a SINEX file")
            continue
        if not line:
            continue
        c = line[0]
        if c == "+":
            current = line[1:].strip()
            keep = wanted is None or current in wanted
            if keep:
                out.setdefault(current, [])
        elif c == "-":
            if wanted is not None and keep and wanted.issubset(out.keys()):
                # all requested blocks seen: stop unless one may repeat later
                break
            current = None
            keep = False
        elif keep and c != "*":
            out[current].append(line)
    return out


@dataclass
class SinexSite:
    code: str
    point: str = "A"
    domes: str = ""
    description: str = ""
    receiver: str = ""
    antenna: str = ""
    antenna_serial: str = ""
    #: antenna eccentricity up, north, east [m]
    eccentricity: np.ndarray = field(default_factory=lambda: np.zeros(3))


class SinexSolution:
    """Station coordinates (and velocities) of a SINEX file.

    ``estimates[(site, soln)]`` holds a dictionary with the entries ``xyz``,
    ``sigma`` (metres), ``epoch`` (reference epoch), optionally ``vel`` and
    ``vel_sigma`` (m/year), and ``start`` / ``end`` of the data span.
    """

    def __init__(self, path=None):
        self.sites: Dict[str, SinexSite] = {}
        self.estimates: Dict[Tuple[str, str], dict] = {}
        self.path = path

    @property
    def stations(self) -> List[str]:
        return sorted({k[0] for k in self.estimates})

    def solutions(self, station: str) -> List[dict]:
        station = station.upper()[:4]
        return [v for (s, _), v in sorted(self.estimates.items()) if s == station]

    def coordinates(self, station: str, epoch=None) -> Optional[np.ndarray]:
        """ECEF coordinates [m] of a station.

        With several solutions (discontinuities) the one whose data span
        contains ``epoch`` is used, otherwise the closest.  If velocities are
        present the position is propagated linearly to ``epoch``.
        """
        sols = self.solutions(station)
        if not sols:
            return None
        if epoch is None:
            return sols[-1]["xyz"].copy()
        t = gtime.to_datetime64(epoch)

        def score(s):
            a, b = s.get("start"), s.get("end")
            if (a is None or t >= a) and (b is None or t <= b):
                return 0
            da = abs((t - a).astype(np.int64)) if a is not None else 0
            db = abs((t - b).astype(np.int64)) if b is not None else 0
            return min(da, db) if (a is not None and b is not None) else max(da, db)

        s = min(sols, key=score)
        xyz = s["xyz"].copy()
        if "vel" in s and s.get("epoch") is not None:
            years = gtime.seconds_between(t, s["epoch"]) / (365.25 * 86400.0)
            xyz = xyz + s["vel"] * float(years)
        return xyz

    def __repr__(self) -> str:
        return f"<SinexSolution {len(self.stations)} stations>"


def read_sinex(path: PathLike) -> SinexSolution:
    """Read station coordinates and metadata from a SINEX file (plain or
    compressed; ``.snx`` and ``.ssc`` files)."""
    blocks = read_sinex_blocks(path, _DEFAULT_BLOCKS)
    out = SinexSolution(str(path))
    for line in blocks.get("SITE/ID", []):
        code = line[1:5].strip().upper()
        if code:
            out.sites[code] = SinexSite(code, line[6:8].strip(), line[9:18].strip(), line[21:43].strip())
    for line in blocks.get("SITE/RECEIVER", []):
        code = line[1:5].strip().upper()
        if code in out.sites:
            out.sites[code].receiver = line[42:62].strip()
    for line in blocks.get("SITE/ANTENNA", []):
        code = line[1:5].strip().upper()
        if code in out.sites:
            out.sites[code].antenna = line[42:62].rstrip()
            out.sites[code].antenna_serial = line[63:68].strip()
    for line in blocks.get("SITE/ECCENTRICITY", []):
        code = line[1:5].strip().upper()
        if code in out.sites:
            try:
                out.sites[code].eccentricity = np.array(
                    [float(line[46:54]), float(line[55:63]), float(line[64:72])]
                )
            except ValueError:
                pass
    spans: Dict[Tuple[str, str], Tuple] = {}
    for line in blocks.get("SOLUTION/EPOCHS", []):
        code, soln = line[1:5].strip().upper(), line[9:13].strip()
        spans[(code, soln)] = (_snx_epoch(line[16:28]), _snx_epoch(line[29:41]))
    idx = {"STAX": ("xyz", 0), "STAY": ("xyz", 1), "STAZ": ("xyz", 2),
           "VELX": ("vel", 0), "VELY": ("vel", 1), "VELZ": ("vel", 2)}
    for line in blocks.get("SOLUTION/ESTIMATE", []):
        ptype = line[7:13].strip()
        if ptype not in idx:
            continue
        code, soln = line[14:18].strip().upper(), line[22:26].strip()
        try:
            value = float(line[47:68])
            sigma = float(line[69:80])
        except ValueError:
            continue
        rec = out.estimates.setdefault((code, soln), {
            "xyz": np.full(3, np.nan), "sigma": np.full(3, np.nan), "epoch": _snx_epoch(line[27:39]),
        })
        name, k = idx[ptype]
        if name == "vel" and "vel" not in rec:
            rec["vel"] = np.full(3, np.nan)
            rec["vel_sigma"] = np.full(3, np.nan)
        rec[name][k] = value
        rec["sigma" if name == "xyz" else "vel_sigma"][k] = sigma
    for key, rec in out.estimates.items():
        start, end = spans.get(key, (None, None))
        rec["start"], rec["end"] = start, end
    return out


# ---------------------------------------------------------------------------
# SINEX_TRO
# ---------------------------------------------------------------------------

class TropoSolution:
    """Zenith troposphere estimates of a SINEX_TRO file.

    ``data[station]`` is a dictionary with ``epochs`` and one array per
    parameter of the file (``TROTOT`` zenith total delay, ``TGNTOT`` /
    ``TGETOT`` gradients, ... all converted to metres).
    """

    def __init__(self, path=None):
        self.data: Dict[str, Dict[str, np.ndarray]] = {}
        self.path = path

    @property
    def stations(self) -> List[str]:
        return sorted(self.data)

    def ztd(self, station: str, t) -> float:
        """Zenith total delay [m] interpolated linearly to epoch ``t``."""
        d = self.data[station.upper()[:4]]
        x = gtime.seconds_between(t, d["epochs"][0])
        xs = (d["epochs"] - d["epochs"][0]).astype(np.int64) / 1e9
        return float(np.interp(x, xs, d["TROTOT"]))

    def __repr__(self) -> str:
        return f"<TropoSolution {len(self.data)} stations>"


def read_sinex_tro(path: PathLike) -> TropoSolution:
    """Read a SINEX_TRO troposphere file (versions 0.01 and 2.00)."""
    blocks = read_sinex_blocks(path, None)
    out = TropoSolution(str(path))
    lines = blocks.get("TROP/SOLUTION", [])
    names: List[str] = []
    # the column description is a comment line: read it again from the raw file
    for raw in _iter_lines(path):
        if raw.startswith("*") and "EPOCH" in raw.upper() and ("TRO" in raw.upper()):
            names = raw[1:].split()[2:]
            break
    if not names:
        names = ["TROTOT", "STDDEV"]
    rows: Dict[str, List[Tuple[np.datetime64, List[float]]]] = {}
    for line in lines:
        p = line.split()
        if len(p) < 3:
            continue
        t = _snx_epoch(p[1])
        if t is None:
            continue
        try:
            vals = [float(x) for x in p[2:]]
        except ValueError:
            continue
        rows.setdefault(p[0][:4].upper(), []).append((t, vals))
    for station, recs in rows.items():
        recs.sort(key=lambda r: r[0])
        arr = np.array([r[1][: len(names)] + [np.nan] * (len(names) - len(r[1])) for r in recs])
        d: Dict[str, np.ndarray] = {"epochs": np.array([r[0] for r in recs], dtype="datetime64[ns]")}
        for j, name in enumerate(names):
            d[name.upper()] = arr[:, j] * 1e-3  # mm -> m
        out.data[station] = d
    return out
