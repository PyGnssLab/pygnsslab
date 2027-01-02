"""Readers for GNSS file formats.

=====================  ==========================================  =====================
format                 reader                                      result
=====================  ==========================================  =====================
RINEX observation      :func:`read_rinex_obs`                      :class:`ObsData`
  2.x / 3.x / 4.x,     :func:`write_rinex_obs` (RINEX 3)
  Hatanaka compressed
RINEX navigation       :func:`read_rinex_nav`                      :class:`NavData`
  2.x / 3.x / 4.x
RINEX meteorological   :func:`read_rinex_met`                      :class:`MetData`
RINEX clock            :func:`read_rinex_clk`                      :class:`ClockData`
SP3 a/b/c/d            :func:`read_sp3`                            :class:`SP3`
ANTEX                  :func:`read_antex`                          :class:`Antex`
ORBEX (attitude)       :func:`read_orbex`                          :class:`Orbex`
SINEX                  :func:`read_sinex`                          :class:`SinexSolution`
SINEX_TRO              :func:`read_sinex_tro`                      :class:`TropoSolution`
SINEX-BIAS, CODE DCB   :func:`read_bias`                           :class:`BiasData`
IONEX                  :func:`read_ionex`                          :class:`Ionex`
ERP / IERS EOP         :func:`read_erp`                            :class:`ERP`
BLQ ocean loading      :func:`read_blq`                            dict
IMU measurements       :func:`read_imu` (tables, see there),       :class:`ImuData`
                       :func:`write_imu`
=====================  ==========================================  =====================

All readers accept gzip, Unix-compress (``.Z``), bzip2, xz and zip
compressed files; the compression is detected from the content.
:func:`read` detects the format as well.
"""

from __future__ import annotations

from .. import extensions
from .antex import Antenna, Antex, CombinedAntex, read_antex
from .bias import BiasData, read_bias
from .blq import read_blq
from .common import FormatError, decompress_file, read_lines, read_text
from .erp import ERP, read_erp, read_leap_seconds
from .hatanaka import crx_to_rnx, crx_to_rnx_lines
from .imu import ImuData, names_imu_columns, read_imu, write_imu
from .ionex import Ionex, read_ionex
from .orbex import Orbex, read_orbex
from .rinex_clk import ClockData, read_rinex_clk
from .rinex_met import MetData, read_rinex_met
from .rinex_nav import EphemerisTable, NavData, read_rinex_nav
from .rinex_obs import ObsData, ObsHeader, merge_obs, read_rinex_obs
from .rinex_writer import write_rinex_obs
from .sinex import SinexSolution, TropoSolution, read_sinex, read_sinex_blocks, read_sinex_covariance, read_sinex_tro, write_sinex
from .sp3 import SP3, read_sp3

__all__ = [
    "Antenna", "Antex", "BiasData", "ClockData", "CombinedAntex", "ERP", "EphemerisTable", "FormatError",
    "ImuData", "read_imu", "write_imu", "Ionex", "Orbex", "read_orbex",
    "MetData", "NavData", "ObsData", "ObsHeader", "SP3", "SinexSolution", "TropoSolution",
    "crx_to_rnx", "crx_to_rnx_lines", "decompress_file", "detect_format", "read", "read_antex", "read_as",
    "merge_obs", "read_bias", "read_blq", "read_erp", "read_ionex", "read_leap_seconds", "read_lines",
    "read_rinex_clk", "read_rinex_met", "read_rinex_nav", "read_rinex_obs", "read_sinex",
    "read_sinex_blocks", "read_sinex_covariance", "read_sinex_tro", "read_sp3", "read_text", "write_rinex_obs", "write_sinex",
]


def file_head(path) -> bytes:
    """The first 4096 bytes of a file, decompressed."""
    import gzip
    import zlib

    from .common import ADVICE

    # read only the beginning of the file: SINEX files can be huge
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        try:
            with gzip.open(path, "rb") as fh:
                head = fh.read(4096)
        except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
            raise FormatError(f"{path}: {ADVICE} ({exc})") from exc
    elif magic == b"\x1f\x9d":
        from .common import read_bytes

        head = read_bytes(path)[:4096]
    else:
        with open(path, "rb") as fh:
            head = fh.read(4096)
    return head


def _own_format(path, content=None, head=None):
    """Name and description of the registered format of a file, or ``None``
    (:data:`pygnsslab.extensions.formats`)."""
    extensions.load_installed()
    for name, fmt in extensions.formats.own():
        if content is not None and fmt.content != content:
            continue
        head = file_head(path) if head is None else head
        if fmt.detect(head, path):
            return name, fmt
    return None


def detect_format(path) -> str:
    """Identify a GNSS file from its first lines.

    Returns one of ``"rinex_obs"``, ``"rinex_nav"``, ``"rinex_met"``,
    ``"rinex_clk"``, ``"sp3"``, ``"antex"``, ``"sinex"``, ``"sinex_tro"``,
    ``"bias"``, ``"ionex"``, ``"erp"``, ``"blq"``, ``"orbex"``, ``"imu"``, the name of a
    registered format or ``"unknown"``.
    """
    head = file_head(path)
    own = _own_format(path, head=head)
    if own is not None:
        return own[0]
    lines = head.decode("ascii", "replace").splitlines()
    if not lines:
        return "unknown"
    first = lines[0]
    label = first[60:80]
    if "CRINEX VERS" in label:
        return "rinex_obs"
    if "RINEX VERSION / TYPE" in first:
        # file type letter: column 21 (or 22 in RINEX clock 3.04)
        kind = (first[9:40].strip()[:1] or " ").upper()
        if kind == "C":
            return "rinex_clk"
        return {"O": "rinex_obs", "M": "rinex_met"}.get(kind, "rinex_nav")
    if "IONEX VERSION / TYPE" in first:
        return "ionex"
    if "ANTEX VERSION / SYST" in first:
        return "antex"
    if first.startswith("%=SNX"):
        return "sinex"
    if first.startswith("%=TRO"):
        return "sinex_tro"
    if first.startswith("%=BIA"):
        return "bias"
    if first.startswith("%=ORBEX"):
        return "orbex"
    if first.startswith("#") and len(first) > 2 and first[1] in "abcd" and first[2] in "PV":
        return "sp3"
    if first.startswith("$$"):
        return "blq"
    if names_imu_columns(lines):
        return "imu"
    text = "\n".join(lines[:12]).lower()
    if first.lower().startswith("version 2") or ("mjd" in text and ("xpole" in text or "x-pole" in text)):
        return "erp"
    if "dcb" in text and "code" in text:
        return "bias"
    return "unknown"


_READERS = {
    "rinex_obs": read_rinex_obs,
    "rinex_nav": read_rinex_nav,
    "rinex_met": read_rinex_met,
    "rinex_clk": read_rinex_clk,
    "sp3": read_sp3,
    "antex": read_antex,
    "orbex": read_orbex,
    "sinex": read_sinex,
    "sinex_tro": read_sinex_tro,
    "bias": read_bias,
    "ionex": read_ionex,
    "erp": read_erp,
    "blq": read_blq,
    "imu": read_imu,
}


#: reader used for each content of :data:`pygnsslab.extensions.CONTENTS`
#: unless a registered format recognises the file
_CONTENT_READERS = {
    "observations": read_rinex_obs,
    "navigation": read_rinex_nav,
    "orbits": read_sp3,
    "clocks": read_rinex_clk,
    "antennas": read_antex,
    "biases": read_bias,
    "earth rotation": read_erp,
    "attitude": read_orbex,
    "ionosphere maps": read_ionex,
    "meteorology": read_rinex_met,
    "ocean loading": read_blq,
    "coordinates": read_sinex,
    "inertial": read_imu,
}


def read(path):
    """Read any supported GNSS file, detecting its format from the content."""
    own = _own_format(path)
    if own is not None:
        return own[1].read(path)
    kind = detect_format(path)
    if kind == "unknown":
        raise FormatError(f"cannot identify the format of {path}")
    return _READERS[kind](path)


def read_as(content: str, *paths):
    """Read files of which it is known what they contain, e.g.
    ``read_as("observations", path)``.

    ``content`` is one of :data:`pygnsslab.extensions.CONTENTS`.  A format
    registered in :data:`pygnsslab.extensions.formats` for this content is used
    if it recognises the first file, otherwise the usual reader.
    """
    if content not in _CONTENT_READERS:
        raise ValueError(f"unknown content {content!r}; one of {', '.join(_CONTENT_READERS)}")
    own = _own_format(paths[0], content)
    return own[1].read(*paths) if own is not None else _CONTENT_READERS[content](*paths)
