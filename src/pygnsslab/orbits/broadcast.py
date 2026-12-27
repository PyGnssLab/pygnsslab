"""Satellite positions and clocks from broadcast ephemerides.

Implements the user algorithms of the interface control documents:
Keplerian elements for GPS, Galileo, BeiDou (including the GEO rotation),
QZSS and NavIC, numerical integration for GLONASS, and the polynomial model
for SBAS.

References
----------
* IS-GPS-200, https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf
* IS-GPS-705, https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf
* Galileo OS SIS ICD, https://www.gsc-europa.eu/sites/default/files/sites/all/files/Galileo_OS_SIS_ICD_in_force.pdf
* BeiDou ICD, http://en.beidou.gov.cn/SYSTEMS/ICD/
* GLONASS ICD, https://www.unavco.org/help/glossary/docs/ICD_GLONASS_5.1_(2008)_en.pdf
* IS-QZSS-PNT, https://qzss.go.jp/en/technical/ps-is-qzss/ps-is-qzss.html
* NavIC ICD, https://www.isro.gov.in/media_isro/pdf/SateliteNavigation/irnss_sps_icd_version1.1-2017.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import numpy as np

from .. import gtime
from ..constants import C, F_REL, GM, OMEGA_E, PZ90_A, PZ90_GM, PZ90_J2, PZ90_OMEGA
from ..io.rinex_nav import EphemerisTable, NavData

_BDS_GEO_INCLINATION = np.radians(-5.0)


def is_bds_geo(sat: str) -> bool:
    """True for BeiDou geostationary satellites (C01-C05, C59-C63)."""
    if sat[0] != "C":
        return False
    prn = int(sat[1:3])
    return prn <= 5 or prn >= 59


def solve_kepler(m, e, tol: float = 1e-14, max_iter: int = 30):
    """Solve Kepler's equation E - e sin E = M for the eccentric anomaly."""
    m = np.asarray(m, dtype=float)
    e = np.asarray(e, dtype=float)
    ecc = m + e * np.sin(m)
    for _ in range(max_iter):
        d = (ecc - e * np.sin(ecc) - m) / (1.0 - e * np.cos(ecc))
        ecc = ecc - d
        if np.all(np.abs(d) < tol):
            break
    return ecc


def kepler_state(table: EphemerisTable, rows, tk, geo=None):
    """Position [m] in ECEF and relativistic clock term [s] from Keplerian
    ephemerides.

    Parameters
    ----------
    table : ephemeris table of one Keplerian constellation
    rows : record indices (n,)
    tk : time since the ephemeris reference epoch ``toe`` [s] (n,)
    geo : boolean mask of BeiDou GEO satellites (n,) or None
    """
    rows = np.asarray(rows)
    tk = np.asarray(tk, dtype=float)
    system = table.system
    gm = GM.get(system, GM["G"])
    we = OMEGA_E.get(system, OMEGA_E["G"])
    c = table.columns
    sqrta = c["sqrta"][rows]
    e = c["e"][rows]
    a = sqrta * sqrta + c["adot"][rows] * tk
    n0 = np.sqrt(gm / (sqrta ** 6))
    n = n0 + c["dn"][rows] + 0.5 * c["dndot"][rows] * tk
    m = c["m0"][rows] + n * tk
    ecc = solve_kepler(m, e)
    sin_e, cos_e = np.sin(ecc), np.cos(ecc)
    nu = np.arctan2(np.sqrt(1.0 - e * e) * sin_e, cos_e - e)
    phi = nu + c["omega"][rows]
    s2, c2 = np.sin(2.0 * phi), np.cos(2.0 * phi)
    u = phi + c["cus"][rows] * s2 + c["cuc"][rows] * c2
    r = a * (1.0 - e * cos_e) + c["crs"][rows] * s2 + c["crc"][rows] * c2
    inc = c["i0"][rows] + c["idot"][rows] * tk + c["cis"][rows] * s2 + c["cic"][rows] * c2
    xp, yp = r * np.cos(u), r * np.sin(u)
    toe = c["toe"][rows]
    if geo is None:
        geo = np.zeros(rows.shape, dtype=bool)
    om = c["omega0"][rows] + (c["omegadot"][rows] - np.where(geo, 0.0, we)) * tk - we * toe
    so, co = np.sin(om), np.cos(om)
    si, ci = np.sin(inc), np.cos(inc)
    x = xp * co - yp * ci * so
    y = xp * so + yp * ci * co
    z = yp * si
    if np.any(geo):
        # BeiDou GEO: rotate from the inertial-like frame (ICD section 5.2.4.12)
        sx, cx = np.sin(_BDS_GEO_INCLINATION), np.cos(_BDS_GEO_INCLINATION)
        ang = we * tk
        sz, cz = np.sin(ang), np.cos(ang)
        y1 = y * cx + z * sx
        z1 = -y * sx + z * cx
        xg = x * cz + y1 * sz
        yg = -x * sz + y1 * cz
        x = np.where(geo, xg, x)
        y = np.where(geo, yg, y)
        z = np.where(geo, z1, z)
    rel = F_REL * e * sqrta * sin_e
    if system in ("E", "C"):
        rel = -2.0 * np.sqrt(gm * a) / (C * C) * e * sin_e
    return np.stack([x, y, z], axis=-1), rel


def _glonass_deriv(state, acc):
    x, y, z, vx, vy, vz = (state[..., k] for k in range(6))
    r2 = x * x + y * y + z * z
    r3 = r2 * np.sqrt(r2)
    a = 1.5 * PZ90_J2 * PZ90_GM * PZ90_A * PZ90_A / (r2 * r3)
    b = 5.0 * z * z / r2
    c = -PZ90_GM / r3 - a * (1.0 - b)
    w2 = PZ90_OMEGA * PZ90_OMEGA
    out = np.empty_like(state)
    out[..., 0] = vx
    out[..., 1] = vy
    out[..., 2] = vz
    out[..., 3] = (c + w2) * x + 2.0 * PZ90_OMEGA * vy + acc[..., 0]
    out[..., 4] = (c + w2) * y - 2.0 * PZ90_OMEGA * vx + acc[..., 1]
    out[..., 5] = (c - 2.0 * a) * z + acc[..., 2]
    return out


def glonass_state(table: EphemerisTable, rows, tk, step: float = 60.0):
    """GLONASS position [m] and velocity [m/s] by Runge-Kutta integration of
    the broadcast state vector over ``tk`` seconds."""
    rows = np.asarray(rows)
    tk = np.asarray(tk, dtype=float)
    c = table.columns
    state = np.stack(
        [c["x"][rows], c["y"][rows], c["z"][rows], c["vx"][rows], c["vy"][rows], c["vz"][rows]], axis=-1
    )
    acc = np.stack([c["ax"][rows], c["ay"][rows], c["az"][rows]], axis=-1)
    acc = np.nan_to_num(acc)
    if tk.size == 0:
        return state[..., :3], state[..., 3:]
    nstep = max(1, int(np.ceil(np.max(np.abs(tk)) / step)))
    h = (tk / nstep)[..., None]
    for _ in range(nstep):
        k1 = _glonass_deriv(state, acc)
        k2 = _glonass_deriv(state + 0.5 * h * k1, acc)
        k3 = _glonass_deriv(state + 0.5 * h * k2, acc)
        k4 = _glonass_deriv(state + h * k3, acc)
        state = state + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return state[..., :3], state[..., 3:]


class BroadcastEphemeris:
    """Orbit and clock provider based on broadcast navigation data.

    Parameters
    ----------
    nav : navigation data
    healthy_only : ignore ephemerides flagged unhealthy
    galileo_msg : Galileo message types to use, in order of preference
    """

    name = "broadcast"
    #: satellite positions refer to the antenna phase centre
    reference_point = "APC"

    def __init__(self, nav: NavData, healthy_only: bool = True, galileo_msg: Sequence[str] = ("INAV", "FNAV")):
        self.nav = nav
        self.healthy_only = healthy_only
        self.msg: Dict[str, Optional[Sequence[str]]] = {
            "G": ("LNAV",), "J": ("LNAV",), "E": tuple(galileo_msg), "C": ("D1D2", "D1", "D2"),
            "I": ("LNAV",), "R": None, "S": None,
        }
        self._sat_rows: Dict[str, Optional[tuple]] = {}
        self._delays: Dict[tuple, tuple] = {}
        #: validity window per constellation: seconds an ephemeris may be
        #: used after / before its reference epoch
        self._validity: Dict[str, Tuple[float, float]] = {
            "G": (7500.0, 7500.0), "J": (7500.0, 7500.0), "I": (7500.0, 7500.0),
            "E": (14400.0, 600.0), "C": (7200.0, 600.0),
            "R": (1500.0, 1500.0), "S": (600.0, 600.0),
        }

    def has(self, sat: str) -> bool:
        return self._prepared(sat) is not None

    def _prepared(self, sat: str):
        """Usable records of a satellite sorted by reference epoch:
        ``(rows, toe_ns)`` or None.  Built once per satellite."""
        if sat in self._sat_rows:
            return self._sat_rows[sat]
        out = None
        table = self.nav.tables.get(sat[0])
        if table is not None:
            rows = table.rows(sat)
            if rows.size and self.healthy_only:
                health = table.columns["health"][rows]
                if sat[0] == "J":
                    # QZSS: the last bit only says that L1C/B is not transmitted
                    rows = rows[(health.astype(np.int64) & 0x3E) == 0]
                else:
                    rows = rows[health == 0]
            msgs = self.msg.get(sat[0])
            if rows.size and msgs is not None:
                m = table.columns["msg"][rows]
                for name in msgs:
                    sel = rows[m == name]
                    if sel.size:
                        rows = sel
                        break
                else:
                    rows = rows[:0]
            if rows.size:
                out = (rows, table.columns["toe_time"][rows].astype(np.int64))
        self._sat_rows[sat] = out
        return out

    def _select(self, sat: str, t) -> Optional[int]:
        """Record to use for ``sat`` at epoch ``t`` (None if none is valid).

        GPS, QZSS, NavIC and GLONASS ephemerides are fitted around their
        reference epoch, so the nearest one is taken.  Galileo and BeiDou
        ephemerides are predictions that start at the reference epoch and
        degrade quickly before it, so the latest one that is not in the
        future is taken.
        """
        prep = self._prepared(sat)
        if prep is None:
            return None
        rows, toe = prep
        tn = int(np.datetime64(t, "ns").astype(np.int64))
        k = int(np.searchsorted(toe, tn))
        back, ahead = self._validity.get(sat[0], (7500.0, 7500.0))
        if sat[0] in "EC":
            # latest record whose reference epoch is at most ``ahead`` in the future
            k = int(np.searchsorted(toe, tn + int(ahead * 1e9), side="right")) - 1
            if k < 0:
                return None
            best = k
        elif k <= 0:
            best = 0
        elif k >= toe.size:
            best = toe.size - 1
        else:
            best = k if (toe[k] - tn) < (tn - toe[k - 1]) else k - 1
        age = (tn - int(toe[best])) / 1e9          # > 0: reference epoch in the past
        if age > back or -age > ahead:
            return None
        return int(rows[best])

    def _nearest_value(self, sat: str, tn: int, messages: Sequence[str], column: str) -> float:
        """Value of the record nearest in time that has one (these delays change
        every few months), NaN if there is none."""
        key = (sat, column, tuple(messages))
        if key not in self._delays:
            table = self.nav.tables[sat[0]]
            rows = table.rows(sat)
            values = table.columns[column][rows]
            use = np.isfinite(values) & np.isin(table.columns["msg"][rows], list(messages))
            self._delays[key] = table.columns["toc"][rows][use].astype(np.int64), values[use]
        time, values = self._delays[key]
        return float(values[np.argmin(np.abs(time - tn))]) if values.size else float("nan")

    def group_delays(self, sats: Sequence[str], t0, freqs, bands: Sequence[str]) -> np.ndarray:
        """Broadcast group delay [s] of each satellite for one signal.

        The broadcast clocks refer to a particular signal (combination); the
        value returned here is to be *subtracted* from the satellite clock
        offset when a single-frequency code on the given band is used.
        For an ionosphere-free combination with coefficients (a, b) use
        ``a * gd(band1) + b * gd(band2)``.

        ``bands`` are band digits or, better, observation codes (``"C5Q"``): data and
        pilot components can have different delays.

        The delays of GPS L5 and of BeiDou B1C, B2a and B2b are contained in the modernised
        messages only, that is in RINEX 4 files
        (``Downloader.nav(date, version=4)``).  Without them the result is NaN: they
        amount to metres.  The corrections of L1 C/A and L2C against the P code are
        below one metre and are applied if the file has them.
        """
        t0 = gtime.to_datetime64(t0)
        tn = int(np.datetime64(t0, "ns").astype(np.int64))
        freqs = np.broadcast_to(np.asarray(freqs, dtype=float), (len(sats),))
        out = np.zeros(len(sats))
        for i, sat in enumerate(sats):
            system = sat[0]
            table = self.nav.tables.get(system)
            if table is None or table.kind != "kepler":
                continue
            row = self._select(sat, t0)
            if row is None:
                continue
            c = table.columns
            tgd = c["tgd"][row]
            tgd = 0.0 if not np.isfinite(tgd) else float(tgd)
            tgd2 = c["tgd2"][row]
            tgd2 = 0.0 if not np.isfinite(tgd2) else float(tgd2)
            code = str(bands[i]) if not isinstance(bands, str) else bands
            band, component = (code[1], code[2:]) if len(code) == 3 else (code, "")
            f = freqs[i]
            if system in "GJ":
                if band == "5":
                    out[i] = tgd - self._nearest_value(sat, tn, ("CNAV",), "isc3" if component == "I" else "isc4")
                    continue
                out[i] = (1575.42e6 / f) ** 2 * tgd
                civil = {("1", "C"): "isc1", ("2", "S"): "isc2", ("2", "L"): "isc2", ("2", "X"): "isc2"}.get((band, component))
                correction = self._nearest_value(sat, tn, ("CNAV",), civil) if civil else np.nan
                if np.isfinite(correction):
                    out[i] = tgd - correction
            elif system == "E":
                bgd = tgd2 if c["msg"][row] == "INAV" else tgd
                out[i] = (1575.42e6 / f) ** 2 * bgd
            elif system == "C":
                out[i] = self._beidou_delay(sat, tn, band, component, tgd, tgd2)
            elif system == "I":
                out[i] = (1176.45e6 / f) ** 2 * tgd
        return out

    def _beidou_delay(self, sat: str, tn: int, band: str, component: str, tgd1: float, tgd2: float) -> float:
        """Delay of a BeiDou signal against B3I, to which the clocks refer."""
        if band == "6":
            return 0.0
        if band == "2":
            return tgd1
        if band == "7":
            # B2I of BeiDou-2; BeiDou-3 sends B2b there, and TGD2 of the old message is not its delay
            return tgd2 if int(sat[1:]) <= 18 else self._nearest_value(sat, tn, ("CNV3",), "tgd")
        if band in "15":
            value = self._nearest_value(sat, tn, ("CNV1", "CNV2"), "tgd" if band == "1" else "tgd2")
            if component == "D":                                    # data component, the pilot is the reference
                value += np.nan_to_num(self._nearest_value(sat, tn, ("CNV1",) if band == "1" else ("CNV2",), "isc1" if band == "1" else "isc3"))
            return value
        return float("nan")

    def state(self, sats: Sequence[str], t0, dt=0.0, velocity: bool = False):
        """Satellite positions and clock offsets at ``t0 + dt``.

        Parameters
        ----------
        sats : satellite ids (n,)
        t0 : reference epoch (GPST)
        dt : offset(s) from ``t0`` in seconds, scalar or (n,)
        velocity : also return ECEF velocities

        Returns
        -------
        pos : (n, 3) ECEF positions [m] in the frame of the given instant
        clk : (n,) satellite clock offsets [s] including the periodic
            relativistic term (group delays are *not* applied)
        vel : (n, 3) velocities [m/s], only if ``velocity`` is true

        Satellites without a usable ephemeris get NaN.
        """
        n = len(sats)
        dt = np.broadcast_to(np.asarray(dt, dtype=float), (n,))
        pos = np.full((n, 3), np.nan)
        clk = np.full(n, np.nan)
        vel = np.full((n, 3), np.nan) if velocity else None
        t0 = gtime.to_datetime64(t0)
        groups: Dict[str, list] = {}
        for i, sat in enumerate(sats):
            row = self._select(sat, t0)
            if row is not None:
                groups.setdefault(sat[0], []).append((i, row))
        for system, items in groups.items():
            table = self.nav.tables[system]
            idx = np.array([k for k, _ in items])
            rows = np.array([r for _, r in items])
            c = table.columns
            tk = (t0 - c["toe_time"][rows]).astype(np.int64) / 1e9 + dt[idx]
            tc = (t0 - c["toc"][rows]).astype(np.int64) / 1e9 + dt[idx]
            if table.kind == "kepler":
                geo = np.array([is_bds_geo(sats[k]) for k in idx]) if system == "C" else None
                p, rel = kepler_state(table, rows, tk, geo)
                pos[idx] = p
                clk[idx] = c["af0"][rows] + c["af1"][rows] * tc + c["af2"][rows] * tc * tc + rel
                if velocity:
                    h = 1e-3
                    p1, _ = kepler_state(table, rows, tk + h, geo)
                    p0, _ = kepler_state(table, rows, tk - h, geo)
                    vel[idx] = (p1 - p0) / (2.0 * h)
            elif system == "R":
                p, v = glonass_state(table, rows, tk)
                pos[idx] = p
                clk[idx] = c["af0"][rows] + c["af1"][rows] * tc
                if velocity:
                    vel[idx] = v
            else:  # SBAS
                p0 = np.stack([c["x"][rows], c["y"][rows], c["z"][rows]], axis=-1)
                v0 = np.stack([c["vx"][rows], c["vy"][rows], c["vz"][rows]], axis=-1)
                a0 = np.nan_to_num(np.stack([c["ax"][rows], c["ay"][rows], c["az"][rows]], axis=-1))
                t = tk[:, None]
                pos[idx] = p0 + v0 * t + 0.5 * a0 * t * t
                clk[idx] = c["af0"][rows] + c["af1"][rows] * tc
                if velocity:
                    vel[idx] = v0 + a0 * t
        if velocity:
            return pos, clk, vel
        return pos, clk
