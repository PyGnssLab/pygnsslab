"""ORBEX files with satellite attitude quaternions (``ATT`` records).

Analysis centres publish the attitude their clock and bias products refer
to.  Around orbit noon and midnight, in particular inside the Earth's
shadow, the satellites deviate from the nominal yaw-steering attitude; the
phase wind-up and the antenna offsets computed with the nominal attitude
are then wrong by centimetres, which matters for ambiguity resolution.

Reference frame
---------------
The ``FRAME_TYPE`` keyword of the ``FILE/DESCRIPTION`` block says whether
the quaternions refer to an Earth-fixed (``ECEF``) or an inertial (``ECI``)
frame.  Only Earth-fixed quaternions are supported.  Some producers leave
the keyword empty (the GFZ ``GFZ0MGXRAP`` files, which give
``COORD_SYSTEM IGc20``); the frame is then inferred from ``COORD_SYSTEM``:
a terrestrial reference frame name (IGS.., IGb.., IGc.., ITRF.., WGS84),
or no name at all, means Earth-fixed.  The inferred value is stored in
``header["FRAME_TYPE"]`` and ``header["FRAME_TYPE_INFERRED"]`` is set to
``"yes"``.  :meth:`Orbex.nadir_misalignment` checks the result against an
orbit: the body +z axis of a GNSS satellite points to the Earth's centre.

References
----------
* Loyer et al. (2021), doi:10.1016/j.asr.2021.04.049

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from .common import FormatError, PathLike, file_errors, read_lines

#: ``FRAME_TYPE`` values meaning Earth-fixed / inertial quaternions
EARTH_FIXED_FRAMES = ("ECEF", "ECF", "ITRF", "TRF", "EARTH-FIXED", "TERRESTRIAL")
INERTIAL_FRAMES = ("ECI", "ICRF", "GCRF", "J2000", "EME2000", "CRF", "INERTIAL", "CELESTIAL")
#: prefixes of ``COORD_SYSTEM`` names of terrestrial reference frames
_TERRESTRIAL_PREFIXES = ("IGS", "IGB", "IGC", "ITRF", "ITR", "WGS", "ETRF", "GTRF", "PZ", "CGCS")


def frame_type(header: Dict[str, str]) -> Tuple[str, bool]:
    """Frame of the attitude quaternions from an ORBEX header:
    ``("ECEF" | "ECI" | "UNKNOWN", inferred)``.

    ``inferred`` is True when ``FRAME_TYPE`` is missing or empty and the
    frame was deduced from ``COORD_SYSTEM``.

    >>> frame_type({"FRAME_TYPE": "ECEF"})
    ('ECEF', False)
    >>> frame_type({"FRAME_TYPE": "", "COORD_SYSTEM": "IGc20"})
    ('ECEF', True)
    >>> frame_type({"FRAME_TYPE": "ECI"})
    ('ECI', False)
    """
    ft = header.get("FRAME_TYPE", "").strip().upper()
    if ft:
        if ft in EARTH_FIXED_FRAMES:
            return "ECEF", False
        if ft in INERTIAL_FRAMES:
            return "ECI", False
        return "UNKNOWN", False
    cs = header.get("COORD_SYSTEM", "").strip().upper()
    if not cs or cs.startswith(_TERRESTRIAL_PREFIXES):
        return "ECEF", True
    if cs in INERTIAL_FRAMES:
        return "ECI", True
    return "UNKNOWN", True


class Orbex:
    """Attitude quaternions of the satellites.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n_epochs,) in GPS time
    sats : satellite ids (n_sats,)
    quat : (n_epochs, n_sats, 4) unit quaternions ``(q0, q1, q2, q3)`` with
        the scalar part first, as given in the file (Earth-fixed frame to
        satellite body frame); NaN = missing
    """

    def __init__(self, epochs: np.ndarray, sats: np.ndarray, quat: np.ndarray, header: Optional[Dict[str, str]] = None, path=None):
        self.epochs = epochs
        self.sats = sats
        self.quat = quat
        self.header = header or {}
        self.path = path
        self._index = {str(s): i for i, s in enumerate(sats)}
        self._t = epochs.astype("datetime64[ns]").astype(np.int64)

    def __repr__(self) -> str:
        span = f"{self.epochs[0]} .. {self.epochs[-1]}" if self.epochs.size else "empty"
        return f"<Orbex {self.sats.size} satellites, {self.epochs.size} epochs, {span}>"

    def has(self, sat: str) -> bool:
        return sat in self._index

    def quaternions(self, sats: Sequence[str], t, max_gap: float = 900.0) -> np.ndarray:
        """Quaternions of ``sats`` at epoch ``t`` (n, 4), linearly interpolated
        between the neighbouring epochs and normalised; NaN where there is no
        value within ``max_gap`` seconds on both sides."""
        out = np.full((len(sats), 4), np.nan)
        if self.epochs.size == 0:
            return out
        tn = int(gtime.to_datetime64(t).astype("datetime64[ns]").astype(np.int64))
        i1 = int(np.searchsorted(self._t, tn))
        i0 = max(i1 - 1, 0)
        i1 = min(i1, self._t.size - 1)
        cols = np.array([self._index.get(str(s), -1) for s in sats])
        ok = cols >= 0
        if not ok.any():
            return out
        qa = self.quat[i0, cols[ok]]
        qb = self.quat[i1, cols[ok]]
        dt = float(self._t[i1] - self._t[i0]) * 1e-9
        if dt <= 0.0:
            q = qa.copy()
            near = abs(tn - self._t[i0]) * 1e-9 <= max_gap
        else:
            w = min(max((tn - self._t[i0]) * 1e-9 / dt, 0.0), 1.0)
            # q and -q are the same rotation: align the signs first
            sign = np.where(np.sum(qa * qb, axis=1) < 0.0, -1.0, 1.0)
            q = (1.0 - w) * qa + w * sign[:, None] * qb
            near = dt <= 2.0 * max_gap and abs(tn - self._t[i0]) * 1e-9 <= max_gap + dt
            # one neighbour missing: use the other if it is close
            only_a = np.isfinite(qa[:, 0]) & ~np.isfinite(qb[:, 0]) & (abs(tn - self._t[i0]) * 1e-9 <= 60.0)
            only_b = np.isfinite(qb[:, 0]) & ~np.isfinite(qa[:, 0]) & (abs(tn - self._t[i1]) * 1e-9 <= 60.0)
            q[only_a] = qa[only_a]
            q[only_b] = qb[only_b]
        if not near:
            return out
        norm = np.linalg.norm(q, axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            q = q / norm[:, None]
        res = np.full((int(ok.sum()), 4), np.nan)
        good = np.isfinite(q).all(axis=1)
        res[good] = q[good]
        out[ok] = res
        return out

    def nadir_misalignment(self, orbit, n_epochs: int = 24) -> float:
        """Median angle [deg] between the body +z axis and the direction from
        the satellite to the Earth's centre, over up to ``n_epochs`` evenly
        spread epochs and all satellites that ``orbit`` (an
        :class:`~pygnsslab.io.sp3.SP3` with positions in metres, or anything
        with ``epochs``, ``sats`` and ``pos`` attributes) also holds.

        GNSS satellites keep +z towards the Earth, so a value of more than a
        few degrees means the quaternions were read in the wrong frame or
        convention.  NaN if no common epoch and satellite is found.
        """
        oep = np.asarray(orbit.epochs).astype("datetime64[ns]")
        common_t = np.intersect1d(oep, self.epochs.astype("datetime64[ns]"))
        if common_t.size == 0:
            return float("nan")
        pick = common_t[np.unique(np.linspace(0, common_t.size - 1, min(n_epochs, common_t.size)).astype(int))]
        osat = {str(s): i for i, s in enumerate(orbit.sats)}
        sats = [s for s in map(str, self.sats) if s in osat]
        if not sats:
            return float("nan")
        cols = [osat[s] for s in sats]
        angles = []
        for t in pick:
            k = int(np.searchsorted(oep, t))
            r = np.asarray(orbit.pos[k, cols], dtype=float)
            _, _, z = self.axes(sats, t)
            nadir = -r / np.linalg.norm(r, axis=1)[:, None]
            c = np.sum(z * nadir, axis=1)
            angles.append(np.degrees(np.arccos(np.clip(c[np.isfinite(c)], -1.0, 1.0))))
        a = np.concatenate(angles) if angles else np.empty(0)
        return float(np.median(a)) if a.size else float("nan")

    def axes(self, sats: Sequence[str], t) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Unit vectors of the body axes x, y, z in the Earth-fixed frame,
        each (n, 3); NaN for satellites without attitude."""
        rot = quaternion_to_matrix(self.quaternions(sats, t))
        # v_ecef = R v_body: the columns of R are the body axes in ECEF
        return rot[:, :, 0], rot[:, :, 1], rot[:, :, 2]


def quaternion_to_matrix(q: np.ndarray) -> np.ndarray:
    """Rotation matrices (n, 3, 3) from scalar-first unit quaternions (n, 4).

    With the quaternions of an ORBEX file the matrix turns body-frame
    vectors into Earth-fixed ones, ``v_ecef = R @ v_body`` (verified against
    the nominal yaw-steering attitude of the CODE products).
    """
    q = np.atleast_2d(np.asarray(q, dtype=float))
    q0, q1, q2, q3 = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    r = np.empty((q.shape[0], 3, 3))
    r[:, 0, 0] = q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3
    r[:, 0, 1] = 2.0 * (q1 * q2 + q0 * q3)
    r[:, 0, 2] = 2.0 * (q1 * q3 - q0 * q2)
    r[:, 1, 0] = 2.0 * (q1 * q2 - q0 * q3)
    r[:, 1, 1] = q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3
    r[:, 1, 2] = 2.0 * (q2 * q3 + q0 * q1)
    r[:, 2, 0] = 2.0 * (q1 * q3 + q0 * q2)
    r[:, 2, 1] = 2.0 * (q2 * q3 - q0 * q1)
    r[:, 2, 2] = q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3
    return r


def read_orbex(path: PathLike, *more: PathLike) -> Orbex:
    """Read the attitude records of one or several ORBEX files."""
    epochs: List[np.datetime64] = []
    rows: List[Dict[str, Tuple[float, float, float, float]]] = []
    header: Dict[str, str] = {}
    for p in (path,) + tuple(more):
        with file_errors(p):
            lines = read_lines(p)
            if not lines or not lines[0].startswith("%=ORBEX"):
                raise FormatError(f"{p}: not an ORBEX file")
            in_desc = in_data = False
            cur: Optional[Dict[str, Tuple[float, float, float, float]]] = None
            for line in lines[1:]:
                if line.startswith("+FILE/DESCRIPTION"):
                    in_desc = True
                elif line.startswith("-FILE/DESCRIPTION"):
                    in_desc = False
                elif line.startswith("+EPHEMERIS/DATA"):
                    in_data = True
                elif line.startswith("-EPHEMERIS/DATA"):
                    in_data = False
                elif in_desc and len(line) > 21 and not line.startswith("*"):
                    header[line[1:20].strip()] = line[20:].strip()
                elif in_data:
                    if line.startswith("##"):
                        f = line[2:].split()
                        t = gtime.from_calendar(int(f[0]), int(f[1]), int(f[2]), int(f[3]), int(f[4]), float(f[5]))
                        cur = {}
                        epochs.append(t)
                        rows.append(cur)
                    elif line.startswith(" ATT") and cur is not None:
                        f = line.split()
                        try:
                            cur[f[1]] = (float(f[3]), float(f[4]), float(f[5]), float(f[6]))
                        except (IndexError, ValueError):
                            continue
    frame, inferred = frame_type(header)
    if frame == "ECI":
        raise FormatError(
            f"{path}: the attitude quaternions refer to an inertial frame "
            f"(FRAME_TYPE {header.get('FRAME_TYPE', '')!r}, COORD_SYSTEM {header.get('COORD_SYSTEM', '')!r}); "
            "only Earth-fixed (ECEF) attitude records are supported"
        )
    if frame == "UNKNOWN":
        raise FormatError(
            f"{path}: unknown attitude frame (FRAME_TYPE {header.get('FRAME_TYPE', '')!r}, "
            f"COORD_SYSTEM {header.get('COORD_SYSTEM', '')!r}); only Earth-fixed (ECEF) records are supported"
        )
    header["FRAME_TYPE"] = frame
    if inferred:
        header["FRAME_TYPE_INFERRED"] = "yes"
    if not epochs:
        return Orbex(np.array([], dtype="datetime64[ns]"), np.array([], dtype="U3"), np.zeros((0, 0, 4)), header, path)
    ep = np.array(epochs, dtype="datetime64[ns]")
    order = np.argsort(ep, kind="stable")
    sats = np.array(sorted({s for r in rows for s in r}), dtype="U3")
    col = {s: i for i, s in enumerate(sats)}
    uniq, first = np.unique(ep[order], return_index=True)
    quat = np.full((uniq.size, sats.size, 4), np.nan)
    pos = np.searchsorted(uniq, ep)
    for k, r in enumerate(rows):
        for s, q in r.items():
            quat[pos[k], col[s]] = q
    return Orbex(uniq, sats, quat, header, path)
