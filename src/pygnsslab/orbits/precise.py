"""Satellite positions and clocks from precise products (SP3 and RINEX clock).

Orbits are interpolated with a Lagrange polynomial after removing the Earth
rotation between the nodes and the requested epoch; clocks are interpolated
linearly between adjacent nodes.

References
----------
* Schenewerk (2003), doi:10.1007/s10291-002-0036-0
* Kouba (2015), https://files.igs.org/pub/resource/pubs/UsingIGSProductsVer21_cor.pdf

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np

from .. import gtime
from ..constants import C, OMEGA_EARTH
from ..io.rinex_clk import ClockData
from ..io.sp3 import SP3


class PreciseEphemeris:
    """Orbit and clock provider based on SP3 orbits and (optionally) RINEX
    clock files.

    Parameters
    ----------
    sp3 : orbit data.  For processing a full day, merge the previous and
        next day as well so that the interpolation is supported at the day
        boundaries.
    clk : high-rate clock data; if omitted the SP3 clocks are used.
    degree : degree of the interpolating polynomial (default 10, i.e. 11 nodes)
    max_clock_gap : do not interpolate clocks across gaps longer than this [s]
    """

    name = "precise"
    #: satellite positions refer to the centre of mass
    reference_point = "COM"

    def __init__(
        self,
        sp3: SP3,
        clk: Optional[ClockData] = None,
        degree: int = 10,
        max_clock_gap: Optional[float] = None,
    ):
        self.sp3 = sp3
        self.clk = clk
        self.degree = int(degree)
        self._t_ref = sp3.epochs[0]
        self._nodes = (sp3.epochs - self._t_ref).astype(np.int64) / 1e9
        self._sat_index = {str(s): k for k, s in enumerate(sp3.sats)}
        if clk is not None:
            self._c_ref = clk.epochs[0]
            self._c_nodes = (clk.epochs - self._c_ref).astype(np.int64) / 1e9
            self._c_index = {str(s): k for k, s in enumerate(clk.sats)}
            self._c_gap = max_clock_gap if max_clock_gap is not None else max(2.5 * clk.interval, 61.0)
        else:
            self._c_gap = max_clock_gap if max_clock_gap is not None else 2.5 * sp3.interval

    def has(self, sat: str) -> bool:
        return sat in self._sat_index

    # ------------------------------------------------------------------
    def _positions(self, cols: np.ndarray, x: np.ndarray) -> np.ndarray:
        """Interpolated positions for satellite columns ``cols`` at node time ``x``."""
        nodes = self._nodes
        n_nodes = nodes.size
        npts = min(self.degree + 1, n_nodes)
        xm = float(np.mean(x))
        k = int(np.searchsorted(nodes, xm))
        i0 = int(np.clip(k - npts // 2, 0, n_nodes - npts))
        tj = nodes[i0 : i0 + npts]                        # (npts,)
        p = self.sp3.pos[i0 : i0 + npts][:, cols, :]      # (npts, n, 3)
        d = tj[None, :] - x[:, None]                      # (n, npts) node - target
        ang = OMEGA_EARTH * d
        sn, cs = np.sin(ang), np.cos(ang)
        px = p[:, :, 0].T
        py = p[:, :, 1].T
        pz = p[:, :, 2].T
        rx = cs * px - sn * py
        ry = sn * px + cs * py
        # Lagrange weights w[i, j] = prod_{m != j} (x_i - t_m) / (t_j - t_m)
        diff = tj[:, None] - tj[None, :]
        np.fill_diagonal(diff, 1.0)
        den = np.prod(diff, axis=1)                       # (npts,)
        num = np.empty_like(d)
        md = -d                                           # x - t_m
        for j in range(npts):
            num[:, j] = np.prod(np.delete(md, j, axis=1), axis=1)
        w = num / den[None, :]
        return np.stack([np.sum(w * rx, axis=1), np.sum(w * ry, axis=1), np.sum(w * pz, axis=1)], axis=-1)

    def _clock(self, sats: Sequence[str], t0, dt: np.ndarray) -> np.ndarray:
        n = len(sats)
        out = np.full(n, np.nan)
        if self.clk is not None:
            nodes, data, index, ref = self._c_nodes, self.clk.bias, self._c_index, self._c_ref
        else:
            nodes, data, index, ref = self._nodes, self.sp3.clk, self._sat_index, self._t_ref
        if nodes.size < 2:
            return out
        x0 = float((t0 - ref).astype(np.int64)) / 1e9
        for i, sat in enumerate(sats):
            col = index.get(sat)
            if col is None:
                continue
            x = x0 + dt[i]
            k = int(np.clip(np.searchsorted(nodes, x) - 1, 0, nodes.size - 2))
            c0, c1 = data[k, col], data[k + 1, col]
            t0n, t1n = nodes[k], nodes[k + 1]
            if not (np.isfinite(c0) and np.isfinite(c1)):
                # exact hit on a valid node is still usable
                if np.isfinite(c0) and abs(x - t0n) < 1e-6:
                    out[i] = c0
                elif np.isfinite(c1) and abs(x - t1n) < 1e-6:
                    out[i] = c1
                continue
            if t1n - t0n > self._c_gap or x < t0n - self._c_gap or x > t1n + self._c_gap:
                continue
            w = (x - t0n) / (t1n - t0n)
            out[i] = c0 * (1.0 - w) + c1 * w
        return out

    def state(self, sats: Sequence[str], t0, dt=0.0, velocity: bool = False):
        """Satellite positions and clock offsets at ``t0 + dt``.

        Same interface as :meth:`BroadcastEphemeris.state`.  Positions refer
        to the satellite centre of mass; the clock includes the periodic
        relativistic correction ``-2 r.v / c^2``.
        """
        n = len(sats)
        dt = np.array(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
        t0 = gtime.to_datetime64(t0)
        pos = np.full((n, 3), np.nan)
        vel = np.full((n, 3), np.nan)
        cols = np.array([self._sat_index.get(s, -1) for s in sats], dtype=int)
        ok = cols >= 0
        if np.any(ok) and self._nodes.size >= 2:
            x = float((t0 - self._t_ref).astype(np.int64)) / 1e9 + dt[ok]
            pos[ok] = self._positions(cols[ok], x)
            h = 1e-3
            p1 = self._positions(cols[ok], x + h)
            p0 = self._positions(cols[ok], x - h)
            # each position is expressed in the ECEF frame of its own epoch
            vel[ok] = (p1 - p0) / (2.0 * h)
        clk = self._clock(sats, t0, dt)
        rel = -2.0 * np.sum(pos * _inertial_velocity(pos, vel), axis=1) / (C * C)
        clk = clk + rel
        if velocity:
            return pos, clk, vel
        return pos, clk


def _inertial_velocity(pos: np.ndarray, vel: np.ndarray) -> np.ndarray:
    """ECEF velocity plus the Earth rotation term (omega x r)."""
    out = vel.copy()
    out[:, 0] -= OMEGA_EARTH * pos[:, 1]
    out[:, 1] += OMEGA_EARTH * pos[:, 0]
    return out
