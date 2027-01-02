"""Shared helpers for the file readers: transparent decompression and
fixed-format number parsing."""

from __future__ import annotations

import bz2
import functools
import gzip
import io
import lzma
import os
import warnings
import zipfile
import zlib
from contextlib import contextmanager
from pathlib import Path
from typing import List, Union

import numpy as np

PathLike = Union[str, os.PathLike]


class FormatError(ValueError):
    """Raised when a file does not follow the expected format."""


#: what the decompressors raise if the data are damaged or end too early
DAMAGED = (EOFError, OSError, ValueError, zlib.error, lzma.LZMAError, zipfile.BadZipFile)
ADVICE = "the file is damaged or incomplete; delete it and get it again"


@contextmanager
def file_errors(path):
    """Errors in the contents of a file become a :class:`FormatError` with its name."""
    try:
        yield
    except FormatError as exc:
        if str(path) in str(exc):
            raise
        raise FormatError(f"{path}: {exc}") from exc
    except (ValueError, IndexError, KeyError) as exc:
        raise FormatError(f"{path}: {ADVICE} ({type(exc).__name__}: {exc})") from exc


def names_its_file(read):
    """Decorator for a reader of one file: :func:`file_errors`."""
    @functools.wraps(read)
    def reader(path, *args, **kwargs):
        with file_errors(path):
            return read(path, *args, **kwargs)
    return reader


def check_end(first: str, last: str, path, complete_line: bool = True) -> None:
    """Warn if a file does not end as its format prescribes.

    first, last : first line and last line that is not empty
    complete_line : the file ends with the end of a line; all that can be checked with RINEX, which has no end mark
    """
    marks = {"#a": "EOF", "#b": "EOF", "#c": "EOF", "#d": "EOF", "%=SNX": "%ENDSNX", "%=BIA": "%=ENDBIA", "%=TRO": "%=ENDTRO",
             "%=ORBEX": "%END_ORBEX"}
    mark = next((m for start, m in marks.items() if first.startswith(start)), None)
    if "ANTEX VERSION" in first:
        mark = "END OF ANTENNA"
    elif "IONEX VERSION" in first:
        mark = "END OF FILE"
    if mark is not None and mark not in last:
        problem = f"the end mark {mark!r} is missing"
    elif not complete_line and ("CRINEX VERS" in first or "RINEX VERSION" in first and first[20:21] != "M"):
        problem = "it ends in the middle of a line"
    else:
        return
    warnings.warn(f"{path}: {problem}; the file is probably incomplete, and only its first part is used", stacklevel=4)


# ---------------------------------------------------------------------------
# Unix "compress" (.Z) decompression
# ---------------------------------------------------------------------------

def unlzw(data: bytes) -> bytes:
    """Decompress data produced by the Unix ``compress`` utility (LZW).

    Pure-Python implementation so that legacy ``.Z`` GNSS files can be read
    without external tools.
    """
    n = len(data)
    if n < 3 or data[0] != 0x1F or data[1] != 0x9D:
        raise FormatError("not a compress (.Z) stream")
    flags = data[2]
    if flags & 0x60:
        raise FormatError("unsupported compress flags")
    maxbits = flags & 0x1F
    block = bool(flags & 0x80)
    if maxbits < 9 or maxbits > 16:
        raise FormatError("invalid compress code size")
    if maxbits == 9:
        maxbits = 10
    if n == 3:
        return b""
    if n == 4:
        raise FormatError("truncated compress stream")

    bits = 9
    mask = 0x1FF
    table: List[bytes] = [bytes((i,)) for i in range(256)]
    if block:
        table.append(b"")  # slot 256 is the clear code
    end = len(table) - 1

    buf = data[3] | (data[4] << 8)
    prev = buf & mask
    buf >>= bits
    left = 16 - bits
    if prev > 255:
        raise FormatError("invalid compress stream")
    out = [table[prev]]
    mark = 3
    nxt = 5

    while True:
        if end >= mask and bits < maxbits:
            # code size grows: the encoder pads to a multiple of 8 codes
            rem = (nxt - mark) % bits
            if rem:
                nxt += bits - rem
            buf = 0
            left = 0
            mark = nxt
            bits += 1
            mask = (mask << 1) | 1
        if nxt >= n:
            break
        buf |= data[nxt] << left
        nxt += 1
        left += 8
        if left < bits:
            if nxt >= n:
                break  # trailing partial code: ignore
            buf |= data[nxt] << left
            nxt += 1
            left += 8
        code = buf & mask
        buf >>= bits
        left -= bits

        if code == 256 and block:
            rem = (nxt - mark) % bits
            if rem:
                nxt += bits - rem
            buf = 0
            left = 0
            mark = nxt
            bits = 9
            mask = 0x1FF
            del table[256:]
            end = 255
            prev = 0
            continue

        if code <= end:
            entry = table[code]
        elif code == end + 1 and prev <= end:
            p = table[prev]
            entry = p + p[:1]
        else:
            raise FormatError("invalid compress stream")
        out.append(entry)
        if end < mask:
            table.append(table[prev] + entry[:1])
            end += 1
        prev = code
    return b"".join(out)


# ---------------------------------------------------------------------------
# opening files
# ---------------------------------------------------------------------------

_MAGIC = {
    b"\x1f\x8b": "gz",
    b"\x1f\x9d": "Z",
    b"BZh": "bz2",
    b"\xfd7zXZ\x00": "xz",
    b"PK\x03\x04": "zip",
}


def decompress_bytes(raw: bytes) -> bytes:
    """Decompress ``raw`` if it is gzip, compress (.Z), bzip2, xz or zip data.

    The type is detected from the magic number, not the file name, so
    mis-named files are handled.  Nested compression is unwrapped.
    """
    for _ in range(4):
        kind = None
        for magic, name in _MAGIC.items():
            if raw.startswith(magic):
                kind = name
                break
        if kind is None:
            return raw
        try:
            if kind == "gz":
                raw = gzip.decompress(raw)
            elif kind == "Z":
                raw = unlzw(raw)
            elif kind == "bz2":
                raw = bz2.decompress(raw)
            elif kind == "xz":
                raw = lzma.decompress(raw)
            elif kind == "zip":
                with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                    names = [n for n in zf.namelist() if not n.endswith("/")]
                    if not names:
                        raise FormatError("empty zip archive")
                    raw = zf.read(names[0])
        except DAMAGED as exc:
            raise FormatError(f"{ADVICE} ({kind}: {exc})") from exc
    return raw


def read_bytes(path: PathLike) -> bytes:
    """Read a file, transparently decompressing it."""
    with open(path, "rb") as fh:
        raw = fh.read()
    with file_errors(path):
        return decompress_bytes(raw)


def read_text(path: PathLike, encoding: str = "ascii") -> str:
    """Read a (possibly compressed) text file.  Undecodable bytes are replaced."""
    return read_bytes(path).decode(encoding, errors="replace")


def read_lines(path: PathLike) -> List[str]:
    """Read a (possibly compressed) text file as a list of lines without
    line terminators."""
    text = read_text(path)
    if "\r" in text:
        text = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    complete = lines[-1] == ""
    if complete:
        lines.pop()
    if lines:
        check_end(lines[0], next((x for x in reversed(lines) if x.strip()), ""), path, complete)
    return lines


def strip_compression_suffix(name: str) -> str:
    """Remove ``.gz``, ``.Z``, ``.bz2``, ``.xz`` or ``.zip`` from a file name."""
    for suf in (".gz", ".Z", ".z", ".bz2", ".xz", ".zip"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def decompress_file(path: PathLike, out_dir: PathLike = None, keep: bool = True) -> Path:
    """Decompress a file on disk and return the new path."""
    path = Path(path)
    out_dir = Path(out_dir) if out_dir else path.parent
    target = out_dir / strip_compression_suffix(path.name)
    if target == path:
        return path
    target.write_bytes(read_bytes(path))
    if not keep:
        path.unlink()
    return target


# ---------------------------------------------------------------------------
# number parsing
# ---------------------------------------------------------------------------

def fortran_float(text: str, default: float = float("nan")) -> float:
    """Parse a float that may use Fortran ``D`` exponents or be blank."""
    s = text.strip()
    if not s:
        return default
    try:
        return float(s)
    except ValueError:
        try:
            return float(s.replace("D", "E").replace("d", "e"))
        except ValueError:
            return default


def to_int(text: str, default: int = 0) -> int:
    s = text.strip()
    if not s:
        return default
    try:
        return int(s)
    except ValueError:
        try:
            return int(float(s))
        except ValueError:
            return default


def fixed_width_floats(records: np.ndarray, starts, width: int) -> np.ndarray:
    """Vectorised parse of fixed-width float columns.

    Parameters
    ----------
    records : 2-D ``uint8`` array (n_records, record_width) of ASCII codes
    starts : iterable of column start offsets
    width : field width in characters

    Returns an array (n_records, n_fields); blank fields become NaN.
    """
    starts = list(starts)
    n = records.shape[0]
    out = np.full((n, len(starts)), np.nan)
    if n == 0:
        return out
    blank = np.frombuffer(b" " * width, dtype=f"S{width}")[0]
    for j, s in enumerate(starts):
        field = np.ascontiguousarray(records[:, s : s + width]).view(f"S{width}").ravel()
        mask = field != blank
        # numpy strips trailing NULs/spaces itself; an all-blank field equals b''
        mask &= field != b""
        if not mask.any():
            continue
        vals = field[mask]
        try:
            out[mask, j] = vals.astype(np.float64)
        except ValueError:
            out[mask, j] = [fortran_float(v.decode("ascii", "replace")) for v in vals]
    return out
