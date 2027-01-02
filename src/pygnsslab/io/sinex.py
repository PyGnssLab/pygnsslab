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
import re
import zlib
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

import numpy as np

from .. import gtime
from .common import ADVICE, FormatError, PathLike, check_end, names_its_file, read_lines
from .bias import _snx_epoch

_DEFAULT_BLOCKS = (
    "SITE/ID", "SITE/RECEIVER", "SITE/ANTENNA", "SITE/ECCENTRICITY",
    "SOLUTION/EPOCHS", "SOLUTION/ESTIMATE",
)


def _iter_lines(path: PathLike) -> Iterator[str]:
    """Stream the lines of a plain or gzip-compressed text file."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic not in (b"\x1f\x8b", b"%="):
        yield from read_lines(path)
        return
    first = last = ""
    try:
        with (gzip.open if magic == b"\x1f\x8b" else open)(path, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\r\n")
                first, last = first or line, line or last
                yield line
    except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise FormatError(f"{path}: {ADVICE} ({exc})") from exc
    check_end(first, last, path)


@names_its_file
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


@names_its_file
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
# output
# ---------------------------------------------------------------------------
def _fortran(value: float, digits: int, width: int) -> str:
    """Number in the E format of Fortran with the mantissa below one, ``0.123E+04``;
    the zero before the point is dropped where the field is too narrow."""
    if value == 0.0:
        text = "0." + "0" * digits + "E+00"
    else:
        mantissa, exponent = f"{abs(value):.{digits - 1}E}".split("E")
        text = f"0.{mantissa.replace('.', '')}E{int(exponent) + 1:+03d}"
    if len(text) + (value < 0.0) > width:
        text = text[1:]
    return (("-" if value < 0.0 else "") + text).rjust(width)


def _snx_time(t) -> str:
    t = np.datetime64(gtime.to_datetime64(t), "s")
    year = t.astype("datetime64[Y]")
    seconds = int((t - t.astype("datetime64[D]")).astype(int))
    doy = int((t.astype("datetime64[D]") - year.astype("datetime64[D]")).astype(int)) + 1
    return f"{(int(year.astype(int)) + 1970) % 100:02d}:{doy:03d}:{seconds:05d}"


def _dms(degrees: float) -> str:
    tenths = int(round(abs(degrees) * 36000.0))
    d, m, s = tenths // 36000, tenths // 600 % 60, tenths % 600 / 10.0
    return f"{('-' if degrees < 0 else '') + str(d):>3s} {m:2d} {s:4.1f}"


@dataclass
class _Point:
    """One station of one solution on the way into a file."""

    code: str
    xyz: np.ndarray
    span: Tuple
    #: header of the observation file and antenna calibration, if known
    header: object = None
    antenna: object = None
    #: a priori coordinates, their standard deviation, and 0 (held fixed), 1 (contributes to the datum) or 2 (free)
    apriori: Optional[np.ndarray] = None
    apriori_sigma: float = 0.0
    constraint: int = 2
    soln: int = 1


def _points_of_solutions(solutions) -> Tuple[List[_Point], np.ndarray]:
    points: List[_Point] = []
    blocks: List[np.ndarray] = []
    number: Dict[str, int] = {}

    def add(code, xyz, cov, sol, **details):
        number[code] = number.get(code, 0) + 1
        points.append(_Point(code, np.asarray(xyz, dtype=float), (sol.epochs[0], sol.epochs[-1]), soln=number[code], **details))
        blocks.append(cov)

    for sol in solutions:
        if sol.final_xyz is None or sol.final_cov is None:
            raise ValueError("SINEX files contain the coordinates of static solutions; this one has a position per epoch (use CSV, KML, GPX or GeoJSON)")
        info = sol.info
        base = info.get("base_position")
        if base is not None and info.get("base_header") is not None:         # not for a virtual station
            code = str(info.get("base_station") or "BASE")[:4].upper()
            if not any(p.constraint == 0 and p.code == code and np.allclose(p.xyz, base, atol=1e-5) for p in points):
                add(code, base, np.zeros((3, 3)), sol, header=info["base_header"], antenna=info.get("base_antenna"), constraint=0)
        add(str(info.get("station") or "XXXX")[:4].upper(), sol.final_xyz, sol.final_cov, sol,
            header=info.get("header"), antenna=info.get("antenna"), apriori=info.get("a_priori"), apriori_sigma=float(info.get("a_priori_sigma", 0.0)))
    cov = np.zeros((3 * len(points), 3 * len(points)))
    for k, block in enumerate(blocks):
        cov[3 * k: 3 * k + 3, 3 * k: 3 * k + 3] = block
    return points, cov


def _points_of_network(network, epoch, headers, antex) -> List[_Point]:
    if epoch is None:
        raise ValueError("the baselines of a network have no date: give the epoch of the coordinates")
    points = []
    for name, xyz in zip(network.stations, network.xyz):
        header = (headers or {}).get(name)
        antenna = antex.receiver(header.antenna_type) if antex is not None and header is not None else None
        constraint = 0 if name in network.fixed else 2 if network.fixed else 1
        points.append(_Point(str(name)[:4].upper(), xyz, (epoch, epoch), header, antenna, constraint=constraint))
    if len({p.code for p in points}) < len(points):
        raise ValueError("SINEX station names have four characters; the names of the network are not unique then")
    return points


def write_sinex(solution, path: PathLike, epoch=None, agency: str = "---", organization: str = "", description: str = "", contact: str = "",
                headers=None, antex=None, **_) -> None:
    """Write station coordinates with their full covariance matrix (SINEX 2.02).

    Parameters
    ----------
    solution : a static solution (PPP or baseline), a list of them, or the result of
        :func:`~pygnsslab.positioning.adjustment.adjust_network`.  Several solutions are
        taken as uncorrelated; several of one station get the solution numbers
        1, 2, ...
    path : output file (``.snx``)
    epoch : epoch of the coordinates, or their first and last epoch.  Needed for
        networks, solutions know it
    agency : three characters for the header line
    organization, contact, description : for the block FILE/REFERENCE: who made the file, an address, and what it contains
    headers : for networks: dictionary station -> header of an observation file
        (:class:`~pygnsslab.io.rinex_obs.ObsHeader`), for receiver, antenna and eccentricity.  Solutions know them
    antex : for networks: antenna calibrations (:class:`~pygnsslab.io.antex.Antex`) for the phase centre offsets

    The coordinates are those of the markers, in the frame of the orbits or of
    the fixed stations.  The base of a baseline and the fixed stations of a network have the constraint code 0
    and standard deviations of zero.  A network without fixed stations has the code 1 and the inner constraints of its datum as
    translations in SOLUTION/APRIORI.  The epochs are in GPS time, as in the files of the IGS, although the format
    says UTC.
    """
    from pathlib import Path

    from .. import __version__
    from ..coords import ecef_to_geodetic

    network = hasattr(solution, "variance_factor")
    span = None if epoch is None else tuple(epoch) if isinstance(epoch, (tuple, list)) else (epoch, epoch)
    if network:
        points, cov = _points_of_network(solution, epoch, headers, antex), solution.cov
    else:
        points, cov = _points_of_solutions(solution if isinstance(solution, (list, tuple)) else [solution])
        if not points:
            raise ValueError("no solutions to write")
    for p in points:
        p.span = tuple(gtime.to_datetime64(t) for t in span or p.span)

    first, last = min(p.span[0] for p in points), max(p.span[1] for p in points)
    n = 3 * len(points)
    agency = f"{agency[:3].upper():-<3s}"
    out = [f"%=SNX 2.02 {agency} {_snx_time(np.datetime64('now'))} {agency} {_snx_time(first)} {_snx_time(last)} P {n:05d} "
           f"{min(p.constraint for p in points)} S"]

    def block(name, *lines):
        out.extend(["*" + "-" * 79, "+" + name, *lines, "-" + name])

    def text(value, width):
        """A field without information is filled with dashes."""
        return (str(value or "").strip() or "-" * width)[:width].ljust(width)

    def start(p):
        return f" {p.code:4s}  A {p.soln:4d} P {_snx_time(p.span[0])} {_snx_time(p.span[1])}"

    rows = [("DESCRIPTION", organization), ("OUTPUT", description or ("adjusted network of baselines" if network else "static GNSS positions")),
            ("CONTACT", contact), ("SOFTWARE", f"pygnsslab {__version__}")]
    block("FILE/REFERENCE", "*INFO_TYPE_________ INFO" + "_" * 56, *(f" {k:18s} {v[:60]}" for k, v in rows if v))
    unknown = sorted({p.code for p in points if p.header is None})
    remarks = [" The epochs are in GPS time."]
    if unknown:
        remarks.append(" Receiver, antenna and eccentricity (written as 0) are not known for")
        remarks += ["   " + " ".join(unknown[k: k + 15]) for k in range(0, len(unknown), 15)]
    block("FILE/COMMENT", *remarks)
    if network:
        used = 3 * sum(r.used for r in solution.baselines)
        block("SOLUTION/STATISTICS", "*_STATISTICAL PARAMETER________ __VALUE(S)____________",
              f" {'NUMBER OF OBSERVATIONS':30s} {used:22d}", f" {'NUMBER OF UNKNOWNS':30s} {used - solution.dof:22d}",
              f" {'NUMBER OF DEGREES OF FREEDOM':30s} {solution.dof:22d}", f" {'VARIANCE FACTOR':30s} {solution.variance_factor:22.15f}")

    lines = []
    for p in {p.code: p for p in points}.values():
        domes = str(getattr(p.header, "marker_number", "") or "").strip()
        lat, lon, height = (float(v) for v in ecef_to_geodetic(p.xyz))
        lines.append(f" {p.code:4s}  A {domes if re.fullmatch('[0-9]{5}[MS][0-9]{3}', domes) else '-' * 9} P "
                     f"{text(getattr(p.header, 'marker_name', '') or p.code, 22)} {_dms(np.degrees(lon) % 360.0)} {_dms(np.degrees(lat))} {height:7.1f}")
    block("SITE/ID", "*CODE PT __DOMES__ T _STATION DESCRIPTION__ APPROX_LON_ APPROX_LAT_ _APP_H_", *lines)

    def of(p, name):
        return getattr(p.header, name, "")

    block("SITE/RECEIVER", "*SITE PT SOLN T DATA_START__ DATA_END____ DESCRIPTION_________ S/N__ FIRMWARE___",
          *(f"{start(p)} {text(of(p, 'receiver_type'), 20)} {text(of(p, 'receiver_number'), 5)} {text(of(p, 'receiver_version'), 11)}" for p in points))
    block("SITE/ANTENNA", "*SITE PT SOLN T DATA_START__ DATA_END____ DESCRIPTION_________ S/N__",
          *(f"{start(p)} {text(of(p, 'antenna_type'), 20)} {text(of(p, 'antenna_number'), 5)}" for p in points))

    def offsets(p, *bands):
        """Up, north, east of the phase centres; zero without a calibration."""
        values = []
        for band in bands:
            north, east, up = p.antenna.pco(band) if p.antenna is not None and band else (0.0, 0.0, 0.0)
            values += [f"{v:6.4f}" if v >= 0.0 else f"{v:.4f}".replace("-0.", "-.") for v in (round(float(x), 4) + 0.0 for x in (up, north, east))]
        return " ".join(values)

    antennas = {text(of(p, "antenna_type"), 20): p for p in points}
    model = {name: text(getattr(p.antenna, "sinex_code", ""), 10) for name, p in antennas.items()}
    block("SITE/GPS_PHASE_CENTER", "*                           UP____ NORTH_ EAST__ UP____ NORTH_ EAST__",
          "*DESCRIPTION_________ S/N__ L1->ARP(M)__________ L2->ARP(M)__________",
          *(f" {name} ----- {offsets(p, 'G01', 'G02')} {model[name]}" for name, p in sorted(antennas.items())))
    if not network and any("E" in str(s.info.get("systems", "")) for s in (solution if isinstance(solution, (list, tuple)) else [solution])):
        block("SITE/GAL_PHASE_CENTER", "*                           UP____ NORTH_ EAST__ UP____ NORTH_ EAST__",
              "*DESCRIPTION_________ S/N__ L1,L6,L8->ARP(M)____ L5,L7->ARP(M)_______",
              *(f" {name} ----- {offsets(p, *bands)} {model[name]}" for name, p in sorted(antennas.items())
                for bands in (("E01", "E05"), ("E06", "E07"), ("E08", ""))))
    lines = []
    for p in points:
        up, east, north = (float(v) for v in p.header.antenna_delta) if p.header is not None else (0.0, 0.0, 0.0)
        lines.append(f"{start(p)} UNE {up:8.4f} {north:8.4f} {east:8.4f}")
    block("SITE/ECCENTRICITY", "*                                             UP______ NORTH___ EAST____",
          "*SITE PT SOLN T DATA_START__ DATA_END____ AXE ARP->BENCHMARK(M)_________", *lines)

    middle = [p.span[0] + (p.span[1] - p.span[0]) // 2 for p in points]
    block("SOLUTION/EPOCHS", "*CODE PT SOLN T _DATA_START_ __DATA_END__ _MEAN_EPOCH_", *(f"{start(p)} {_snx_time(m)}" for p, m in zip(points, middle)))

    def parameter(index, kind, where, t, constraint, value, sigma):
        return f" {index:5d} {kind:6s} {where} {_snx_time(t)} m    {constraint} {_fortran(float(value), 15, 21)} {_fortran(float(sigma), 6, 11)}"

    estimated, apriori = [], []
    for k, (p, m) in enumerate(zip(points, middle)):
        before = p.xyz if p.apriori is None else p.apriori
        for c in range(3):
            j = 3 * k + c
            head = j + 1, f"STA{'XYZ'[c]}", f"{p.code:4s}  A {p.soln:4d}", m, p.constraint
            estimated.append(parameter(*head, p.xyz[c], np.sqrt(cov[j, j])))
            apriori.append(parameter(*head, before[c], p.apriori_sigma))
    if network and not solution.fixed:                               # the mean of the corrections is zero
        apriori += [parameter(n + c + 1, f"T{'XYZ'[c]}", "---- -- ----", middle[0], 1, 0.0, 0.0) for c in range(3)]
    title = "*INDEX TYPE__ CODE PT SOLN _REF_EPOCH__ UNIT S {} _STD_DEV___"
    block("SOLUTION/ESTIMATE", title.format("__ESTIMATED VALUE____"), *estimated)
    block("SOLUTION/APRIORI", title.format("__APRIORI VALUE______"), *apriori)
    lines = []
    for i in range(n):
        for j in range(0, i + 1, 3):
            values = [float(cov[i, k]) for k in range(j, min(j + 3, i + 1))]
            if any(values) or i < j + 3:                             # zero elements may be left out
                lines.append(f" {i + 1:5d} {j + 1:5d} " + " ".join(_fortran(v, 14, 21) for v in values))
    block("SOLUTION/MATRIX_ESTIMATE L COVA", "*PARA1 PARA2 ____PARA2+0__________ ____PARA2+1__________ ____PARA2+2__________", *lines)
    out.append("%ENDSNX")
    Path(path).write_text("\n".join(line.encode("ascii", "replace").decode() for line in out) + "\n", encoding="ascii")


@names_its_file
def read_sinex_covariance(path: PathLike) -> Tuple[List[Tuple[str, str, str]], np.ndarray]:
    """Covariance matrix of the parameters of a SINEX file.

    Returns the parameters as ``(type, station, solution)`` and the matrix, from the
    block SOLUTION/MATRIX_ESTIMATE with covariances (``COVA``) or correlations
    (``CORR``).  The matrices of large networks have hundreds of thousands of
    lines; :func:`read_sinex` does not read them.
    """
    blocks = read_sinex_blocks(path)
    name = next((b for b in blocks if b.startswith("SOLUTION/MATRIX_ESTIMATE")), None)
    if name is None or name.split()[-1] not in ("COVA", "CORR"):
        raise FormatError("no covariance matrix (SOLUTION/MATRIX_ESTIMATE, COVA or CORR) in this file")
    parameters = [(line[7:13].strip(), line[14:18].strip().upper(), line[22:26].strip()) for line in blocks["SOLUTION/ESTIMATE"]]
    q = np.zeros((len(parameters),) * 2)
    for line in blocks[name]:
        i, j = int(line[1:6]) - 1, int(line[7:12]) - 1
        for k, value in enumerate(line[13:].split()):
            q[i, j + k] = q[j + k, i] = float(value)
    if name.endswith("CORR"):                                    # standard deviations on the diagonal
        sigma = np.diag(q).copy()
        np.fill_diagonal(q, 1.0)
        q *= np.outer(sigma, sigma)
    return parameters, q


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


@names_its_file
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
