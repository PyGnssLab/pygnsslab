"""Precipitable water vapour (PWV) from estimated zenith delays.

The zenith total delay (ZTD) of a PPP solution consists of a hydrostatic
part, which follows from the air pressure at the antenna (Saastamoinen), and
a wet part (ZWD) caused by the water vapour above it.  The wet delay is
proportional to the height of the water column that the vapour would form if
it were condensed (Bevis et al. 1992, 1994)::

    PWV = Q ZWD,   Q = 1e6 / (rho_w R_v (k3 / Tm + k2'))

with the mean temperature ``Tm`` of the vapour.  ``Q`` is about 0.15 to 0.16:
6.5 mm of delay are 1 mm of water.  An error of 1 hPa in the pressure changes
the PWV by 0.36 mm, an error of 5 K in ``Tm`` by 1.8 %.

References
----------
* Bevis et al. (1992), doi:10.1029/92JD01517
* Bevis et al. (1994), doi:10.1175/1520-0450(1994)033<0379:GMMZWD>2.0.CO;2
* Saastamoinen (1972), doi:10.1029/GM015p0247
* Thayer (1974), doi:10.1029/RS009i010p00803
* Rüeger (2002), https://www.fig.net/resources/proceedings/fig_proceedings/fig_2002/Js28/JS28_rueger.pdf
* Hersbach et al. (2020), doi:10.1002/qj.3803

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional, Union

import numpy as np

from .. import gtime
from ..coords import ecef_to_geodetic
from ..models.troposphere import model_delay, model_name, saastamoinen_zhd
from ..models.vmf3 import VMF3Grid, VMF3Sites

_K2_PRIME = 0.221        # [K/Pa]  (Bevis et al. 1994)
_K3 = 3739.0             # [K^2/Pa]
_R_V = 461.522           # gas constant of water vapour [J/kg/K]
_RHO_W = 1000.0          # density of liquid water [kg/m^3]
#: The hydrostatic delays of VMF3 are 0.11 % larger than Saastamoinen's for
#: the same pressure (20 stations against ERA5 and barometers), the ratio of
#: the refractivity constants 77.689 and 77.604 K/hPa.  The constants above
#: belong to the latter.
_VMF3_ZHD_SCALE = 77.689 / 77.604


def conversion_factor(tm) -> np.ndarray:
    """Precipitable water per wet zenith delay for a mean temperature [K]."""
    return 1e6 / (_RHO_W * _R_V * (_K3 / np.asarray(tm, dtype=float) + _K2_PRIME))


def mean_temperature(surface_temperature) -> np.ndarray:
    """Mean temperature [K] of the water vapour from the temperature at the
    surface [K], ``70.2 + 0.72 Ts`` (Bevis et al. 1992)."""
    return 70.2 + 0.72 * np.asarray(surface_temperature, dtype=float)


@dataclass
class WaterVapour:
    """Water vapour above a receiver; all delays in metres.

    Attributes
    ----------
    epochs : ``datetime64[ns]`` (n,) GPS time
    pwv : precipitable water vapour [mm]
    sigma : its standard deviation [mm]
    ztd, zhd, zwd : zenith total, hydrostatic and wet delay [m]
    pressure : air pressure at the antenna [hPa]
    tm : mean temperature of the water vapour [K]
    info : station, sources of pressure and temperature
    """

    epochs: np.ndarray
    pwv: np.ndarray
    sigma: np.ndarray
    ztd: np.ndarray
    zhd: np.ndarray
    zwd: np.ndarray
    pressure: np.ndarray
    tm: np.ndarray
    info: Dict[str, object] = field(default_factory=dict)

    def average(self, minutes: float) -> "WaterVapour":
        """Means over intervals of the given length, tagged with their centre."""
        step = int(round(minutes * 60e9))
        ns = self.epochs.astype("datetime64[ns]").astype(np.int64)
        good = np.isfinite(self.pwv)
        bins, idx = np.unique(ns[good] // step, return_inverse=True)
        count = np.bincount(idx)
        mean = lambda v: np.bincount(idx, weights=v[good]) / count  # noqa: E731
        names = ("pwv", "sigma", "ztd", "zhd", "zwd", "pressure", "tm")
        epochs = (bins * step + step // 2).astype("datetime64[ns]")
        return WaterVapour(epochs, *(mean(getattr(self, k)) for k in names), info=dict(self.info))

    def write_csv(self, path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("epoch,pwv_mm,sigma_mm,ztd_m,zhd_m,zwd_m,pressure_hpa,tm_k\n")
            for i, t in enumerate(self.epochs):
                fh.write(f"{gtime.format_epoch(t, 0).replace(' ', 'T')},{self.pwv[i]:.2f},{self.sigma[i]:.2f},{self.ztd[i]:.5f},"
                         f"{self.zhd[i]:.5f},{self.zwd[i]:.5f},{self.pressure[i]:.2f},{self.tm[i]:.1f}\n")

    def summary(self) -> str:
        v = self.pwv[np.isfinite(self.pwv)]
        if not v.size:
            return "water vapour: no epochs"
        return (f"precipitable water vapour {self.info.get('station') or ''}: mean {v.mean():.1f} mm, "
                f"range {v.min():.1f} - {v.max():.1f} mm, {v.size} epochs\n"
                f"  pressure: {self.info.get('pressure')}, mean {np.nanmean(self.pressure):.1f} hPa\n"
                f"  mean temperature: {self.info.get('temperature')}, {np.nanmean(self.tm):.1f} K")


def _series(epochs, function, step=600.0) -> np.ndarray:
    """``function(t)`` at all epochs, evaluated every ``step`` seconds."""
    x = (epochs - epochs[0]).astype("timedelta64[ns]").astype(np.int64) / 1e9
    nodes = np.unique(np.append(np.arange(0.0, x[-1], step), x[-1]))
    v = np.array([function(epochs[0] + np.timedelta64(int(round(s * 1e9)), "ns")) for s in nodes])
    return np.interp(x, nodes, v)


def water_vapour(
    solution,
    troposphere=None,
    temperature=None,
    met=None,
    ztd_sigma: float = 0.006,
    pressure_sigma: Optional[float] = None,
    tm_sigma: float = 4.0,
) -> WaterVapour:
    """Water vapour from the zenith delays of a PPP solution.

    Parameters
    ----------
    solution : :class:`~pygnsslab.positioning.solution.PositionSolution` of one
        of the PPP engines (``extra["ztd"]``)
    troposphere : model that gives the hydrostatic delay at the antenna if
        there is no measured pressure, normally the
        :class:`~pygnsslab.models.vmf3.VMF3Grid` of the day (weather model).
        The empirical models and the standard atmosphere (``None``) do not
        know the weather of the day and are too inaccurate.
    temperature : mean temperature of the vapour: a value or array [K], or a
        GPT2w / GPT3 model, or an own function (epochs, latitude, longitude
        [rad], height [m]) -> temperature [K].  ``None``: from the surface temperature of
        ``met``, else from the standard temperature of the height, both with
        :func:`mean_temperature`
    met : measured meteorological data
        (:func:`~pygnsslab.io.rinex_met.read_rinex_met`); the pressure
        ``PR`` is moved from the sensor to the antenna height
    ztd_sigma, pressure_sigma, tm_sigma : standard deviations [m], [hPa], [K]
        for the uncertainty of the result (``pressure_sigma`` default: 0.5
        with measured pressure, else 1.0)
    """
    ztd = solution.extra.get("ztd")
    if ztd is None or not np.isfinite(ztd).any():
        raise ValueError("the solution has no zenith delay estimates (only PPP solutions do)")
    ok = np.isfinite(ztd) & solution.valid
    epochs, ztd = solution.epochs[ok], np.asarray(ztd, dtype=float)[ok]
    lat, lon, h = (float(v) for v in ecef_to_geodetic(solution.position))
    source: Union[str, None] = None
    if met is not None and "PR" in met.header.types and np.isfinite(met.get("PR")).any():
        pos = met.header.sensor_positions.get("PR", (0.0, 0.0, 0.0, 0.0))
        dh = h - pos[3] if pos[3] != 0.0 else 0.0
        pressure = _met_series(met, "PR", epochs) * (1.0 - 2.26e-5 * dh) ** 5.225
        source = f"measured ({met.header.marker_name.strip() or 'met file'}, sensor {-dh:+.1f} m from the antenna)"
        zhd = np.array([saastamoinen_zhd(1.0, lat, h)]) * pressure
    else:
        up = np.array([np.pi / 2.0])
        zhd = _series(epochs, lambda t: model_delay(troposphere, t, lat, lon, h, up).zhd)
        if isinstance(troposphere, (VMF3Grid, VMF3Sites)):
            zhd /= _VMF3_ZHD_SCALE
        pressure = zhd / saastamoinen_zhd(1.0, lat, h)
        source = model_name(troposphere)
    if temperature is not None and hasattr(temperature, "at"):
        tm = _series(epochs, lambda t: temperature.at(t, lat, lon, h).tm, 3600.0)
        origin = getattr(temperature, "name", type(temperature).__name__)
    elif callable(temperature):
        tm = np.broadcast_to(np.asarray(temperature(epochs, lat, lon, h), dtype=float), ztd.shape).copy()
        origin = getattr(temperature, "__name__", type(temperature).__name__)
    elif temperature is not None:
        tm = np.broadcast_to(np.asarray(temperature, dtype=float), ztd.shape).copy()
        origin = "given"
    elif met is not None and "TD" in met.header.types and np.isfinite(met.get("TD")).any():
        tm = mean_temperature(_met_series(met, "TD", epochs) + 273.15)
        origin = "measured surface temperature (Bevis)"
    else:
        tm = np.full(ztd.shape, float(mean_temperature(288.15 - 0.0065 * h)))
        origin = "standard atmosphere (Bevis)"
    zwd = ztd - zhd
    q = conversion_factor(tm)
    pwv = 1e3 * q * zwd
    p_sigma = pressure_sigma if pressure_sigma is not None else 0.5 if met is not None and source.startswith("measured") else 1.0
    sigma = np.hypot(1e3 * q * np.hypot(ztd_sigma, saastamoinen_zhd(p_sigma, lat, h)), pwv * tm_sigma / tm)
    info = {"station": solution.info.get("station"), "pressure": source, "temperature": origin,
            "latitude": np.degrees(lat), "longitude": np.degrees(lon), "height": h}
    return WaterVapour(epochs, pwv, sigma, ztd, zhd, zwd, pressure, tm, info)


def _met_series(met, name: str, epochs) -> np.ndarray:
    """A measured quantity at the epochs; NaN more than an hour from a value."""
    v = met.get(name)
    good = np.isfinite(v)
    x0 = met.epochs[0]
    xm = (met.epochs[good] - x0).astype("timedelta64[ns]").astype(np.int64) / 1e9
    x = (epochs - x0).astype("timedelta64[ns]").astype(np.int64) / 1e9
    out = np.interp(x, xm, v[good])
    i = np.clip(np.searchsorted(xm, x), 1, max(xm.size - 1, 1))
    near = np.minimum(np.abs(x - xm[np.minimum(i - 1, xm.size - 1)]), np.abs(x - xm[np.minimum(i, xm.size - 1)]))
    return np.where(near <= 3600.0, out, np.nan)
