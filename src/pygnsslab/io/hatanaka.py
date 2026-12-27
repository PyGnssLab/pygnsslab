"""Hatanaka (Compact RINEX) decompression.

Pure-Python implementation of the CRINEX 1.0 (RINEX 2) and CRINEX 3.0
(RINEX 3/4) formats defined by Y. Hatanaka (GSI).  Only decompression is
provided, which is what is needed to read archive data (``*.crx``,
``*.??d``).

References
----------
* Hatanaka (2008), https://www.gsi.go.jp/common/000045517.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

from .common import FormatError, PathLike, read_lines, strip_compression_suffix


def is_crinex(lines: List[str]) -> bool:
    """True if the lines are the start of a Compact RINEX file."""
    return bool(lines) and "CRINEX VERS" in lines[0][60:80]


def _repair(old: str, diff: str) -> str:
    """Apply a character-wise CRINEX text difference to ``old``."""
    if not diff:
        return old
    n_old = len(old)
    n = len(diff)
    if n > n_old:
        old = old + " " * (n - n_old)
    if diff.isspace():
        return old
    chars = list(old)
    for i, ch in enumerate(diff):
        if ch == " ":
            continue
        chars[i] = " " if ch == "&" else ch
    return "".join(chars)


def _fmt(v: int) -> str:
    """Format an integer in units of 0.001 as a 14-character F14.3 field."""
    if v < 0:
        v = -v
        s = f"-{v // 1000}.{v % 1000:03d}"
    else:
        s = f"{v // 1000}.{v % 1000:03d}"
    return s.rjust(14)


class _Arc:
    """Differential state of one data series."""

    __slots__ = ("order", "count", "dy")

    def __init__(self) -> None:
        self.order = -1
        self.count = 0
        self.dy: List[int] = []

    def update(self, field: str) -> int:
        amp = field.find("&")
        if amp >= 0:
            self.order = int(field[:amp])
            self.count = 0
            self.dy = [int(field[amp + 1 :])] + [0] * self.order
            return self.dy[0]
        if self.order < 0:
            raise FormatError("CRINEX data arc used before initialisation")
        dy = self.dy
        c = self.count
        if c < self.order:
            c += 1
            self.count = c
        dy[c] = int(field)
        for k in range(c - 1, -1, -1):
            dy[k] += dy[k + 1]
        return dy[0]


def crx_to_rnx_lines(lines: List[str]) -> List[str]:
    """Decompress Compact RINEX text lines into RINEX observation lines."""
    if not is_crinex(lines):
        raise FormatError("not a Compact RINEX file")
    try:
        crx_version = int(float(lines[0][:20]))
    except ValueError as exc:
        raise FormatError("cannot read CRINEX version") from exc
    if crx_version not in (1, 3):
        raise FormatError(f"unsupported CRINEX version {lines[0][:20].strip()}")

    out: List[str] = []
    # ---- header -----------------------------------------------------------
    i = 2
    n_lines = len(lines)
    ntypes_v1 = 0
    ntypes_sys: Dict[str, int] = {}
    last_sys = ""
    remaining = 0
    while i < n_lines:
        line = lines[i]
        out.append(line)
        label = line[60:80]
        if crx_version == 1 and "# / TYPES OF OBSERV" in label:
            if line[:6].strip():
                ntypes_v1 = int(line[:6])
        elif crx_version == 3 and "SYS / # / OBS TYPES" in label:
            if line[0] != " ":
                last_sys = line[0]
                ntypes_sys[last_sys] = int(line[3:6])
        i += 1
        if "END OF HEADER" in label:
            break
    else:
        raise FormatError("END OF HEADER not found")

    init_char = "&" if crx_version == 1 else ">"
    flag_col = 28 if crx_version == 1 else 31
    nsat_slice = slice(29, 32) if crx_version == 1 else slice(32, 35)
    sat_col = 32 if crx_version == 1 else 41

    epoch_line = ""
    clock_arc = _Arc()
    prev_sats: set = set()
    arcs: Dict[str, List[_Arc]] = {}
    flags: Dict[str, str] = {}
    blank16 = " " * 16

    while i < n_lines:
        line = lines[i]
        i += 1
        if not line:
            # blank lines between records are not expected; skip defensively
            continue
        initialised = line[0] == init_char
        if initialised:
            epoch_line = (" " + line[1:]) if crx_version == 1 else line
            prev_sats = set()
        else:
            if not epoch_line:
                raise FormatError("CRINEX data does not start with an initialised epoch")
            epoch_line = _repair(epoch_line, line)

        flag = epoch_line[flag_col : flag_col + 1]
        try:
            nsat = int(epoch_line[nsat_slice])
        except ValueError as exc:
            raise FormatError(f"bad CRINEX epoch line: {epoch_line!r}") from exc

        if flag > "1" and flag.isdigit():
            # event record: the following ``nsat`` lines are stored verbatim
            out.append(epoch_line.rstrip())
            out.extend(lines[i : i + nsat])
            i += nsat
            epoch_line = ""
            prev_sats = set()
            continue

        # ---- receiver clock offset ------------------------------------
        clock_line = lines[i] if i < n_lines else ""
        i += 1
        clock_txt = ""
        if clock_line.strip():
            c = clock_arc.update(clock_line.strip())
            if crx_version == 1:
                # F12.9 from an integer in units of 1e-9 s
                sign = "-" if c < 0 else ""
                c = abs(c)
                clock_txt = f"{sign}{c // 10**9}.{c % 10**9:09d}".rjust(12)
            else:
                sign = "-" if c < 0 else ""
                c = abs(c)
                clock_txt = f"{sign}{c // 10**12}.{c % 10**12:012d}".rjust(15)

        sats = [epoch_line[sat_col + 3 * k : sat_col + 3 * k + 3] for k in range(nsat)]

        # ---- epoch line(s) ----------------------------------------------
        if crx_version == 1:
            head = epoch_line[:32]
            first = head + "".join(sats[:12])
            if clock_txt:
                first = first.ljust(68) + clock_txt
            out.append(first.rstrip())
            for k in range(12, nsat, 12):
                out.append(" " * 32 + "".join(sats[k : k + 12]))
        else:
            head = epoch_line[:35].rstrip()
            if clock_txt:
                head = head.ljust(41) + clock_txt
            out.append(head)

        # ---- satellites ---------------------------------------------------
        current = set()
        for sat in sats:
            if i >= n_lines:
                raise FormatError("unexpected end of CRINEX file")
            data = lines[i]
            i += 1
            current.add(sat)
            if crx_version == 1:
                ntypes = ntypes_v1
            else:
                ntypes = ntypes_sys.get(sat[0], 0)
            if sat not in prev_sats or sat not in arcs:
                arcs[sat] = [_Arc() for _ in range(ntypes)]
                flags[sat] = " " * (2 * ntypes)
            sat_arcs = arcs[sat]
            parts = data.split(" ", ntypes)
            if len(parts) > ntypes:
                fl = _repair(flags[sat], parts[ntypes])
                flags[sat] = fl
            else:
                fl = flags[sat]
                parts.extend([""] * (ntypes - len(parts)))
            fields = []
            for j in range(ntypes):
                f = parts[j]
                if f:
                    fields.append(_fmt(sat_arcs[j].update(f)) + fl[2 * j : 2 * j + 2])
                else:
                    sat_arcs[j].order = -1
                    fields.append(blank16)
                    # the flags of a missing observation are implicitly blank:
                    # the encoder does not write '&' for them
                    if fl[2 * j : 2 * j + 2] != "  ":
                        fl = fl[: 2 * j] + "  " + fl[2 * j + 2 :]
                        flags[sat] = fl
            if crx_version == 1:
                for k in range(0, max(ntypes, 1), 5):
                    out.append("".join(fields[k : k + 5]).rstrip())
            else:
                out.append((sat + "".join(fields)).rstrip())
        prev_sats = current
    return out


def crx_to_rnx(source: PathLike, target: Optional[PathLike] = None) -> Path:
    """Decompress a Compact RINEX file (optionally gzip/Z compressed) to a
    plain RINEX observation file.

    If ``target`` is omitted the name is derived from ``source``:
    ``*.crx`` -> ``*.rnx`` and ``*.YYd`` -> ``*.YYo``.
    """
    source = Path(source)
    lines = crx_to_rnx_lines(read_lines(source))
    if target is None:
        name = strip_compression_suffix(source.name)
        if name.lower().endswith(".crx"):
            name = name[:-4] + (".RNX" if name.endswith(".CRX") else ".rnx")
        elif len(name) > 1 and name[-1] in "dD":
            name = name[:-1] + ("O" if name[-1] == "D" else "o")
        else:
            name = name + ".rnx"
        target = source.parent / name
    target = Path(target)
    target.write_text("\n".join(lines) + "\n", encoding="ascii", errors="replace")
    return target
