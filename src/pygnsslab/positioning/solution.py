"""Container for epoch-wise positioning results."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional

import numpy as np

from .. import extensions, gtime
from ..coords import ecef_to_enu, ecef_to_geodetic, enu_rotation


class PositionSolution:
    """Epoch-wise positions and auxiliary estimates.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n,) time tags (GPST)
    xyz : (n, 3) ECEF positions [m]; NaN where no solution was obtained
    sigma : (n, 3) formal standard deviations of x, y, z [m]
    clock : dict constellation -> (n,) receiver clock offsets [m]
    n_sat : (n,) number of satellites used
    pdop : (n,) position dilution of precision
    rms : (n,) RMS of the post-fit residuals [m]
    extra : dict of further per-epoch series (e.g. ``"ztd"``)
    info : free-form metadata (station, mode, products, ...)
    """

    def __init__(self, epochs: np.ndarray, kind: str = "spp"):
        n = epochs.size
        self.kind = kind
        self.epochs = epochs
        self.xyz = np.full((n, 3), np.nan)
        self.sigma = np.full((n, 3), np.nan)
        self.cov = np.full((n, 3, 3), np.nan)
        self.clock: Dict[str, np.ndarray] = {}
        self.n_sat = np.zeros(n, dtype=np.int32)
        self.pdop = np.full(n, np.nan)
        self.rms = np.full(n, np.nan)
        self.extra: Dict[str, np.ndarray] = {}
        self.info: Dict[str, object] = {}
        #: final static estimate (PPP static mode) and its covariance
        self.final_xyz: Optional[np.ndarray] = None
        self.final_cov: Optional[np.ndarray] = None
        #: the same with errors that last (:mod:`.realistic`), only static PPP with two frequencies
        self.realistic_cov: Optional[np.ndarray] = None
        #: per-satellite residual records produced by the engine
        self.residuals: Optional[dict] = None

    # ------------------------------------------------------------------
    @property
    def valid(self) -> np.ndarray:
        return np.isfinite(self.xyz[:, 0])

    def mean_position(self) -> np.ndarray:
        """Median position of all valid epochs (robust against outliers)."""
        v = self.valid
        if not v.any():
            return np.full(3, np.nan)
        return np.median(self.xyz[v], axis=0)

    @property
    def position(self) -> np.ndarray:
        """Best single position: the final static estimate if available,
        otherwise the median of the epoch solutions."""
        if self.final_xyz is not None:
            return self.final_xyz
        return self.mean_position()

    def realistic_sigma(self) -> Optional[np.ndarray]:
        """Realistic standard deviations of the final static position in east, north and up [m], or ``None``.

        The formal ones (``final_cov``) take the errors of all epochs as independent and are several times too small."""
        if self.realistic_cov is None:
            return None
        lat, lon, _ = ecef_to_geodetic(self.final_xyz)
        r = enu_rotation(float(lat), float(lon))
        return np.sqrt(np.diag(r @ self.realistic_cov @ r.T))

    def reception_epochs(self, system: Optional[str] = None) -> np.ndarray:
        """Epochs corrected for the receiver clock offset.

        RINEX epochs are receiver time tags.  Receivers that do not steer
        their clock to GPS time (e.g. u-blox modules, often several
        milliseconds off) tag the measurements with that offset, whereas the
        estimated position belongs to the true time of signal reception,
        ``tag - clock``.  For a moving receiver this matters: 10 ms at
        20 m/s is 20 cm.  The clock of ``system`` (default: the first
        constellation of the solution) is used; epochs without a clock
        estimate, and solutions without clocks (relative positioning), keep
        their tags.
        """
        if not self.clock:
            return self.epochs.copy()
        name = system or str(self.info.get("systems") or "")[:1] or next(iter(self.clock))
        clk = self.clock.get(name)
        if clk is None:
            return self.epochs.copy()
        shift = np.rint(np.nan_to_num(np.asarray(clk, dtype=float)) / 299792458.0 * 1e9).astype(np.int64)
        return self.epochs.astype("datetime64[ns]") - shift.astype("timedelta64[ns]")

    def interpolate(self, times, correct_clock: bool = True, max_gap: Optional[float] = None) -> np.ndarray:
        """Positions (n, 3) ECEF at arbitrary times, e.g. camera exposures.

        Linear interpolation between neighbouring epoch solutions; with
        ``correct_clock`` the epochs are first moved to the true reception
        time (:meth:`reception_epochs`).  Times outside the solution or in
        gaps longer than ``max_gap`` seconds (default: 2.5 sampling
        intervals) give NaN.
        """
        t = gtime.to_datetime64(times)
        t = np.atleast_1d(t).astype("datetime64[ns]").astype(np.int64)
        ep = (self.reception_epochs() if correct_clock else self.epochs).astype("datetime64[ns]").astype(np.int64)
        v = self.valid
        out = np.full((t.size, 3), np.nan)
        if v.sum() < 2:
            return out
        te, xe = ep[v], self.xyz[v]
        order = np.argsort(te, kind="stable")
        te, xe = te[order], xe[order]
        step = float(np.median(np.diff(te)))
        limit = (max_gap * 1e9) if max_gap is not None else 2.5 * step
        i1 = np.searchsorted(te, t)
        ok = (i1 > 0) & (i1 < te.size)
        exact = (i1 < te.size) & (te[np.minimum(i1, te.size - 1)] == t)
        i1c = np.clip(i1, 1, te.size - 1)
        i0 = i1c - 1
        span = (te[i1c] - te[i0]).astype(float)
        ok &= span <= limit
        w = np.where(span > 0, (t - te[i0]) / np.where(span > 0, span, 1.0), 0.0)
        res = xe[i0] + w[:, None] * (xe[i1c] - xe[i0])
        out[ok] = res[ok]
        out[exact] = xe[np.minimum(i1, te.size - 1)][exact]
        return out

    def geodetic(self):
        """Latitude, longitude [deg] and ellipsoidal height [m] per epoch."""
        lat, lon, h = ecef_to_geodetic(self.xyz)
        return np.degrees(lat), np.degrees(lon), h

    def map_positions(self, projection="utm", geoid=None):
        """Easting, northing and height above the geoid per epoch, see
        :func:`pygnsslab.projection.map_positions`."""
        from ..projection import map_positions

        return map_positions(self.xyz, projection, geoid)

    def enu(self, reference=None) -> np.ndarray:
        """East, north, up [m] relative to ``reference`` (ECEF); the best
        position of the solution is used when no reference is given."""
        ref = np.asarray(reference, dtype=float) if reference is not None else self.position
        lat, lon, _ = ecef_to_geodetic(ref)
        return ecef_to_enu(self.xyz - ref, float(lat), float(lon))

    def statistics(self, reference=None, skip: int = 0) -> Dict[str, np.ndarray]:
        """Mean, standard deviation and RMS of the ENU differences to a
        reference position, optionally skipping the first ``skip`` epochs
        (convergence period)."""
        enu = self.enu(reference)[skip:]
        enu = enu[np.isfinite(enu[:, 0])]
        if enu.size == 0:
            nan = np.full(3, np.nan)
            return {"mean": nan, "std": nan, "rms": nan, "n": 0}
        return {
            "mean": enu.mean(axis=0),
            "std": enu.std(axis=0),
            "rms": np.sqrt((enu ** 2).mean(axis=0)),
            "n": enu.shape[0],
        }

    def to_dataframe(self, reference=None, projection=None, geoid=None):
        """Table of the epochs; the arguments are those of :meth:`write_csv`."""
        import pandas as pd

        lat, lon, h = self.geodetic()
        data = {
            "x": self.xyz[:, 0], "y": self.xyz[:, 1], "z": self.xyz[:, 2],
            "lat": lat, "lon": lon, "height": h,
            "sx": self.sigma[:, 0], "sy": self.sigma[:, 1], "sz": self.sigma[:, 2],
            "n_sat": self.n_sat, "pdop": self.pdop, "rms": self.rms,
        }
        for s, c in self.clock.items():
            data[f"clock_{s}"] = c
        for k, v in self.extra.items():
            if getattr(v, "ndim", 0) == 1 and v.size == self.epochs.size:
                data[k] = v
        if reference is not None:
            enu = self.enu(reference)
            data.update({"east": enu[:, 0], "north": enu[:, 1], "up": enu[:, 2]})
        if projection is not None or geoid is not None:
            data.update(self.map_positions(projection, geoid).columns())
        return pd.DataFrame(data, index=pd.Index(self.epochs, name="epoch"))

    def write(self, path, reference=None, projection=None, geoid=None) -> None:
        """Write the solution in the format given by the extension: ``.kml``
        (Google Earth), ``.gpx``, ``.geojson`` (see :mod:`pygnsslab.io.geo`),
        ``.snx`` (static solutions, :func:`pygnsslab.io.sinex.write_sinex`),
        a registered one (:data:`pygnsslab.extensions.writers`), anything else
        as the text file of :meth:`write_csv`.  With a ``geoid`` KML and GPX get
        heights above sea level."""
        extensions.load_installed()
        suffix = Path(path).suffix.lower()
        if suffix in dict(extensions.writers.own()):
            extensions.writers.get(suffix)(self, path, reference=reference, projection=projection, geoid=geoid)
        elif suffix not in extensions.writers:
            self.write_csv(path, reference, projection, geoid)
        elif suffix in (".geojson", ".snx"):                     # heights above the ellipsoid, coordinates
            extensions.writers.get(suffix)(self, path)
        else:
            extensions.writers.get(suffix)(self, path, geoid=geoid)

    def write_csv(self, path, reference=None, projection=None, geoid=None) -> None:
        """Write the epoch solutions to a text file (no pandas needed).

        ``reference`` (ECEF) adds the columns east, north, up; ``projection``
        (e.g. ``"utm"``) easting and northing, ``geoid`` (e.g. ``"egm2008"``)
        the height above the geoid, see :func:`pygnsslab.projection.map_positions`.
        """
        cols = ["epoch", "x", "y", "z", "lat", "lon", "height", "sx", "sy", "sz", "n_sat", "pdop", "rms"]
        lat, lon, h = self.geodetic()
        enu = self.enu(reference) if reference is not None else None
        if enu is not None:
            cols += ["east", "north", "up"]
        maps = self.map_positions(projection, geoid).columns() if projection is not None or geoid is not None else {}
        cols += list(maps)
        extra = [k for k, v in self.extra.items() if getattr(v, "ndim", 0) == 1 and v.size == self.epochs.size]
        cols += extra
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(",".join(cols) + "\n")
            for i in range(self.epochs.size):
                row = [
                    gtime.format_epoch(self.epochs[i], 3).replace(" ", "T"),
                    f"{self.xyz[i, 0]:.4f}", f"{self.xyz[i, 1]:.4f}", f"{self.xyz[i, 2]:.4f}",
                    f"{lat[i]:.10f}", f"{lon[i]:.10f}", f"{h[i]:.4f}",
                    f"{self.sigma[i, 0]:.4f}", f"{self.sigma[i, 1]:.4f}", f"{self.sigma[i, 2]:.4f}",
                    str(int(self.n_sat[i])), f"{self.pdop[i]:.2f}", f"{self.rms[i]:.4f}",
                ]
                if enu is not None:
                    row += [f"{enu[i, 0]:.4f}", f"{enu[i, 1]:.4f}", f"{enu[i, 2]:.4f}"]
                row += [f"{v[i]:.4f}" for v in maps.values()]
                for k in extra:
                    val = self.extra[k][i]
                    if self.extra[k].dtype.kind in "biu":
                        row.append(str(int(val)))
                    else:
                        row.append(f"{val:.5f}")
                fh.write(",".join(row) + "\n")

    def _speed_line(self):
        speed = self.extra.get("speed")
        if speed is None or not np.isfinite(speed).any():
            return []
        n = int(np.isfinite(speed).sum())
        source = "" if "imu" in self.info else " from Doppler"
        return [f"  horizontal speed{source}: median {np.nanmedian(speed):.3f}, largest {np.nanmax(speed):.3f} m/s ({n} epochs)"]

    def _heading_lines(self):
        if not self.info.get("moving_base"):
            return []
        use = self.valid & np.asarray(self.extra.get("fixed", self.valid), dtype=bool)
        if not use.any():
            return ["  vector between the moving antennas: no epoch with fixed ambiguities"]
        size, sh, sp = (self.extra[k][use] for k in ("baseline_length", "heading_sigma", "pitch_sigma"))
        return [f"  vector between the moving antennas: length {np.median(size):.4f} m (median), "
                f"scatter {1e3 * 1.4826 * np.median(np.abs(size - np.median(size))):.1f} mm",
                f"            sigma of the heading {np.median(sh):.3f} deg, of the pitch {np.median(sp):.3f} deg (median of {int(use.sum())} fixed epochs)"]

    def _inertial_lines(self):
        if "imu" not in self.info:
            return []
        ok = np.isfinite(self.extra.get("heading", np.full(1, np.nan)))
        if not ok.any():
            return []
        s = [float(np.median(self.extra[k + "_sigma"][ok])) for k in ("roll", "pitch", "heading")]
        without = int((self.n_sat[self.valid] == 0).sum())
        b, a = self.info["gyro_bias"], self.info["accel_bias"]
        return [f"  IMU {self.info['imu']}: sigma of roll {s[0]:.3f}, pitch {s[1]:.3f}, heading {s[2]:.3f} deg (median); {without} epochs without satellites",
                f"            biases: gyroscopes {b[0]:.0f} {b[1]:.0f} {b[2]:.0f} deg/h, accelerometers {a[0]:.2f} {a[1]:.2f} {a[2]:.2f} mg"]

    def summary(self, reference=None, projection=None, geoid=None) -> str:
        """Text about the solution; the arguments are those of :meth:`write_csv`."""
        v = self.valid
        lines = [f"{self.kind.upper()} solution: {int(v.sum())} of {self.epochs.size} epochs solved"]
        if not v.any():
            return lines[0]
        pos = self.position
        lat, lon, h = ecef_to_geodetic(pos)
        lines.append(f"  position  X {pos[0]:14.4f}  Y {pos[1]:14.4f}  Z {pos[2]:14.4f} m")
        lines.append(f"            lat {np.degrees(lat):.9f} deg  lon {np.degrees(lon):.9f} deg  h {float(h):.4f} m")
        if projection is not None or geoid is not None:
            from ..projection import map_positions

            lines += [f"            {t}" for t in map_positions(pos, projection, geoid).lines()]
        if self.final_cov is not None:
            s = np.sqrt(np.diag(self.final_cov))
            lines.append(f"  formal sigma  {s[0]:.4f} {s[1]:.4f} {s[2]:.4f} m")
        s = self.realistic_sigma()
        if s is not None:
            lines.append(f"  realistic sigma  east {s[0]:.4f}  north {s[1]:.4f}  up {s[2]:.4f} m")
        lines.append(f"  satellites per epoch: mean {self.n_sat[v].mean():.1f}, min {self.n_sat[v].min()}")
        if "baseline" in self.info:
            b = np.asarray(self.info["baseline"], dtype=float)
            bl, bo, _ = ecef_to_geodetic(np.asarray(self.info["base_position"], dtype=float))
            e, n, u = ecef_to_enu(b, float(bl), float(bo))
            lines.append(
                f"  baseline from {self.info.get('base_station') or 'base'}:  dX {b[0]:.4f}  dY {b[1]:.4f}  dZ {b[2]:.4f} m"
            )
            lines.append(f"            east {e:.4f}  north {n:.4f}  up {u:.4f} m   length {np.linalg.norm(b):.4f} m")
        lines += self._heading_lines()
        lines += self._inertial_lines()
        ar = self.info.get("ambiguity_resolution")
        if ar is not None:
            text = f"  ambiguity resolution: {ar['fixed_epochs']} epochs fixed ({100.0 * ar['fix_rate']:.1f} %)"
            if "final_fixed" in self.info:
                text += f", final position {'fixed' if self.info['final_fixed'] else 'float'}"
            if ar.get("note"):
                text += f" - {ar['note']}"
            lines.append(text)
        subst = self.info.get("bias_substitutions")
        if subst:
            parts = [f"{sys_} {obs} <- {used} ({n} sat)" for sys_, items in subst.items() for obs, used, n in items]
            lines.append("  bias substitutions (lenient matching): " + ", ".join(parts))
        if reference is not None:
            ref = np.asarray(reference, dtype=float)
            rl, ro, _ = ecef_to_geodetic(ref)
            d = ecef_to_enu(pos - ref, float(rl), float(ro))
            lines.append(
                f"  difference to reference: E {d[0] * 1e3:8.1f}  N {d[1] * 1e3:8.1f}  U {d[2] * 1e3:8.1f} mm"
                f"  (3D {np.linalg.norm(d) * 1e3:.1f} mm)"
            )
            st = self.statistics(ref)
            lines.append(
                f"  epoch-wise RMS vs reference: E {st['rms'][0]:.3f}  N {st['rms'][1]:.3f}  U {st['rms'][2]:.3f} m"
            )
        lines += self._speed_line()
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"<PositionSolution {self.kind} {int(self.valid.sum())}/{self.epochs.size} epochs>"
