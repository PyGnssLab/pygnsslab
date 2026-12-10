"""Container for epoch-wise positioning results."""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from .. import gtime
from ..coords import ecef_to_enu, ecef_to_geodetic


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

    def geodetic(self):
        """Latitude, longitude [deg] and ellipsoidal height [m] per epoch."""
        lat, lon, h = ecef_to_geodetic(self.xyz)
        return np.degrees(lat), np.degrees(lon), h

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

    def to_dataframe(self, reference=None):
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
        return pd.DataFrame(data, index=pd.Index(self.epochs, name="epoch"))

    def write_csv(self, path, reference=None) -> None:
        """Write the epoch solutions to a text file (no pandas needed)."""
        cols = ["epoch", "x", "y", "z", "lat", "lon", "height", "sx", "sy", "sz", "n_sat", "pdop", "rms"]
        lat, lon, h = self.geodetic()
        enu = self.enu(reference) if reference is not None else None
        if enu is not None:
            cols += ["east", "north", "up"]
        extra = [k for k, v in self.extra.items() if getattr(v, "ndim", 0) == 1 and v.size == self.epochs.size]
        cols += extra
        with open(path, "w") as fh:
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
                for k in extra:
                    val = self.extra[k][i]
                    if self.extra[k].dtype.kind in "biu":
                        row.append(str(int(val)))
                    else:
                        row.append(f"{val:.5f}")
                fh.write(",".join(row) + "\n")

    def summary(self, reference=None) -> str:
        v = self.valid
        lines = [f"{self.kind.upper()} solution: {int(v.sum())} of {self.epochs.size} epochs solved"]
        if not v.any():
            return lines[0]
        pos = self.position
        lat, lon, h = ecef_to_geodetic(pos)
        lines.append(f"  position  X {pos[0]:14.4f}  Y {pos[1]:14.4f}  Z {pos[2]:14.4f} m")
        lines.append(f"            lat {np.degrees(lat):.9f} deg  lon {np.degrees(lon):.9f} deg  h {float(h):.4f} m")
        if self.final_cov is not None:
            s = np.sqrt(np.diag(self.final_cov))
            lines.append(f"  formal sigma  {s[0]:.4f} {s[1]:.4f} {s[2]:.4f} m")
        lines.append(f"  satellites per epoch: mean {self.n_sat[v].mean():.1f}, min {self.n_sat[v].min()}")
        if "baseline" in self.info:
            b = np.asarray(self.info["baseline"], dtype=float)
            bl, bo, _ = ecef_to_geodetic(np.asarray(self.info["base_position"], dtype=float))
            e, n, u = ecef_to_enu(b, float(bl), float(bo))
            lines.append(
                f"  baseline from {self.info.get('base_station') or 'base'}:  dX {b[0]:.4f}  dY {b[1]:.4f}  dZ {b[2]:.4f} m"
            )
            lines.append(f"            east {e:.4f}  north {n:.4f}  up {u:.4f} m   length {np.linalg.norm(b):.4f} m")
        ar = self.info.get("ambiguity_resolution")
        if ar is not None:
            text = f"  ambiguity resolution: {ar['fixed_epochs']} epochs fixed ({100.0 * ar['fix_rate']:.1f} %)"
            if "final_fixed" in self.info:
                text += f", final position {'fixed' if self.info['final_fixed'] else 'float'}"
            if ar.get("note"):
                text += f" - {ar['note']}"
            lines.append(text)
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
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"<PositionSolution {self.kind} {int(self.valid.sum())}/{self.epochs.size} epochs>"
