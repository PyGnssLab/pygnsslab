"""Writing RINEX 3 observation files.

Together with :meth:`ObsData.select` this gives the usual editing
operations: conversion of RINEX 2 and Hatanaka files to plain RINEX 3,
decimation, time windows and selection of constellations or satellites.

References
----------
* Romero (2020), https://files.igs.org/pub/data/format/rinex305.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

import datetime as _dt
import gzip
from pathlib import Path
from typing import List, Optional

import numpy as np

from .. import gtime
from .common import PathLike
from .rinex_obs import ObsData

_SYSTEM_ORDER = "GRECJIS"
_SYSTEM_TEXT = {
    "G": "G (GPS)", "R": "R (GLONASS)", "E": "E (GALILEO)", "C": "C (BDS)",
    "J": "J (QZSS)", "I": "I (IRNSS)", "S": "S (SBAS)", "M": "M (MIXED)",
}


def _h(content: str, label: str) -> str:
    return f"{content[:60]:<60}{label}"


def _header_lines(obs: ObsData, version: float, program: str, run_by: str, codes: dict) -> List[str]:
    h = obs.header
    systems = [s for s in obs.systems if s in codes]
    flag = systems[0] if len(systems) == 1 else "M"
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%d %H%M%S UTC")
    out = [
        _h(f"{version:9.2f}{'':11}{'OBSERVATION DATA':<20}{_SYSTEM_TEXT.get(flag, flag):<20}", "RINEX VERSION / TYPE"),
        _h(f"{program[:20]:<20}{run_by[:20]:<20}{now:<20}", "PGM / RUN BY / DATE"),
    ]
    for c in h.comments:
        out.append(_h(c, "COMMENT"))
    out.append(_h(h.marker_name, "MARKER NAME"))
    if h.marker_number:
        out.append(_h(h.marker_number, "MARKER NUMBER"))
    if h.marker_type:
        out.append(_h(h.marker_type, "MARKER TYPE"))
    out.append(_h(f"{h.observer[:20]:<20}{h.agency[:40]:<40}", "OBSERVER / AGENCY"))
    out.append(_h(f"{h.receiver_number[:20]:<20}{h.receiver_type[:20]:<20}{h.receiver_version[:20]:<20}", "REC # / TYPE / VERS"))
    out.append(_h(f"{h.antenna_number[:20]:<20}{h.antenna_type[:20]:<20}", "ANT # / TYPE"))
    p, d = h.approx_position, h.antenna_delta
    out.append(_h(f"{p[0]:14.4f}{p[1]:14.4f}{p[2]:14.4f}", "APPROX POSITION XYZ"))
    out.append(_h(f"{d[0]:14.4f}{d[1]:14.4f}{d[2]:14.4f}", "ANTENNA: DELTA H/E/N"))
    for s in systems:
        names = codes[s]
        for k in range(0, len(names), 13):
            head = f"{s}  {len(names):3d}" if k == 0 else " " * 6
            out.append(_h(head + "".join(f" {c:3s}" for c in names[k : k + 13]), "SYS / # / OBS TYPES"))
    if h.signal_strength_unit:
        out.append(_h(h.signal_strength_unit, "SIGNAL STRENGTH UNIT"))
    if obs.n_epochs > 1:
        out.append(_h(f"{obs.interval:10.3f}", "INTERVAL"))
    if obs.n_epochs:
        for t, label in ((obs.epochs[0], "TIME OF FIRST OBS"), (obs.epochs[-1], "TIME OF LAST OBS")):
            y, mo, dd, hh, mi, ss = gtime.calendar(t)
            out.append(_h(f"{int(y):6d}{int(mo):6d}{int(dd):6d}{int(hh):6d}{int(mi):6d}{float(ss):13.7f}     GPS", label))
    for (s, c), shift in sorted(h.phase_shifts.items()):
        if s in codes and (not c or c in codes[s]):
            out.append(_h(f"{s} {c:3s}" + ("" if shift is None else f" {shift:8.5f}"), "SYS / PHASE SHIFT"))
    if "R" in codes:
        slots = sorted(h.glonass_slots.items())
        for k in range(0, max(len(slots), 1), 8):
            head = f"{len(slots):3d} " if k == 0 else " " * 4
            out.append(_h(head + "".join(f"{sat:3s} {ch:2d} " for sat, ch in slots[k : k + 8]), "GLONASS SLOT / FRQ #"))
        bias = h.glonass_code_phase_bias
        out.append(_h("".join(f" {c:3s} {v:8.3f}" for c, v in list(bias.items())[:4]), "GLONASS COD/PHS/BIS"))
    if h.leap_seconds is not None:
        out.append(_h(f"{h.leap_seconds:6d}", "LEAP SECONDS"))
    out.append(_h("", "END OF HEADER"))
    return [line.rstrip() if line.endswith("COMMENT") is False else line for line in out]


def rinex_obs_lines(obs: ObsData, version: float = 3.04, program: str = "pygnsslab", run_by: str = "") -> List[str]:
    """Format observation data as the text lines of a RINEX 3 file."""
    # only regular three-character codes can be written
    codes = {s: [c for c in so.codes if len(c) == 3] for s, so in obs.systems.items()}
    codes = {s: c for s, c in codes.items() if c}
    lines = _header_lines(obs, version, program, run_by, codes)

    rec_epoch, rec_rank, rec_text = [], [], []
    for s, so in obs.systems.items():
        if s not in codes:
            continue
        n = len(so)
        cols = [so.codes.index(c) for c in codes[s]]
        text = np.char.add(so.sats[so.sat_idx].astype("U3"), "")
        for j in cols:
            v = so.values[:, j]
            fin = np.isfinite(v)
            field = np.full(n, " " * 16, dtype="U16")
            if fin.any():
                vv = np.where(np.abs(v[fin]) >= 1e10, np.fmod(v[fin], 1e10), v[fin])
                num = np.char.mod("%14.3f", vv)
                lli = so.lli[fin, j]
                ssi = so.ssi[fin, j]
                f1 = np.where(lli > 0, lli.astype("U1"), " ")
                f2 = np.where(ssi > 0, ssi.astype("U1"), " ")
                field[fin] = np.char.add(np.char.add(num, f1), f2)
            text = np.char.add(text, field)
        rec_epoch.append(so.epoch_idx)
        rank = _SYSTEM_ORDER.find(s) if s in _SYSTEM_ORDER else 99
        rec_rank.append(np.full(n, rank * 1000) + np.array([int(x[1:]) for x in so.sats])[so.sat_idx])
        rec_text.append(text)
    if rec_text:
        epoch_idx = np.concatenate(rec_epoch)
        rank = np.concatenate(rec_rank)
        text = np.concatenate([t.astype("U%d" % max(x.dtype.itemsize // 4 for x in rec_text)) for t in rec_text])
        order = np.lexsort((rank, epoch_idx))
        epoch_idx, text = epoch_idx[order], np.char.rstrip(text[order])
        bounds = np.searchsorted(epoch_idx, np.arange(obs.n_epochs + 1))
    else:
        text = np.empty(0, dtype="U1")
        bounds = np.zeros(obs.n_epochs + 1, dtype=int)
    y, mo, dd, hh, mi, ss = gtime.calendar(obs.epochs) if obs.n_epochs else ([],) * 6
    text_list = text.tolist()
    for k in range(obs.n_epochs):
        a, b = int(bounds[k]), int(bounds[k + 1])
        head = (
            f"> {int(y[k]):4d} {int(mo[k]):02d} {int(dd[k]):02d} {int(hh[k]):02d} {int(mi[k]):02d}"
            f"{float(ss[k]):11.7f}  {int(obs.epoch_flags[k]):1d}{b - a:3d}"
        )
        clk = obs.clock_offsets[k]
        if np.isfinite(clk):
            head += f"{'':6}{clk:15.12f}"
        lines.append(head)
        lines.extend(text_list[a:b])
    return lines


def write_rinex_obs(
    obs: ObsData, path: PathLike, version: float = 3.04, program: str = "pygnsslab", run_by: str = ""
) -> Path:
    """Write observations as a RINEX 3 file (gzip compressed if the name
    ends with ``.gz``).

    Observation codes are written as stored, i.e. in RINEX 3 naming also
    for data that were read from a RINEX 2 file.
    """
    path = Path(path)
    data = ("\n".join(rinex_obs_lines(obs, version, program, run_by)) + "\n").encode("ascii", "replace")
    if path.suffix == ".gz":
        with gzip.open(path, "wb") as fh:
            fh.write(data)
    else:
        path.write_bytes(data)
    return path
