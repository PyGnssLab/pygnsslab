"""Map coordinates: Transverse Mercator (Gauss-Krüger, UTM, 3-degree zones).

Surveyors work with an easting and a northing in metres.  The Transverse
Mercator projection maps a strip along a central meridian; angles are kept,
lengths change by a known factor.  Zones differ only in the central meridian,
the scale on it and the constants added to the coordinates:

* UTM: zones of 6 degrees, scale 0.9996, easting + 500 km, northing + 10 000 km
  in the southern hemisphere,
* 3-degree zones, scale 1, easting + 500 km, as used for large scales, for
  example in Turkey (TUREF / TM27 ... TM45).

Other projections (Lambert, oblique Mercator) are not included, but any object
with ``forward(lat, lon)`` and ``inverse(easting, northing)`` can be used, also
by name (:data:`pygnsslab.extensions.projections`), for example one that calls
PROJ through its Python package ``pyproj``.

Method: ellipsoid -> sphere with the conformal latitude, Transverse Mercator of
the sphere, and a series that makes the scale on the central meridian constant
(Krüger 1912, in the form of Karney 2011).  The coefficients of the series are
the Fourier coefficients of the difference between the rectifying and the
conformal latitude; they are computed from the ellipsoid when a projection is
created.

All angles are in **degrees**.  The coordinates refer to the frame of the
latitudes and longitudes (see :mod:`pygnsslab.frames`).

References
----------
* Karney (2011), doi:10.1007/s00190-011-0445-3
* Krüger (1912), doi:10.2312/GFZ.b103-krueger28

Full entries: ``docs/references.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np

from . import extensions
from .constants import WGS84_A, WGS84_F
from .coords import ecef_to_geodetic

_TERMS = 8
#: largest distance from the central meridian [Earth radii] at which the series is used
_LIMIT = 0.8


def _conformal(tau, e):
    """Tangent of the conformal latitude from the tangent of the latitude."""
    root = np.sqrt(1.0 + tau * tau)
    sigma = np.sinh(e * np.arctanh(e * tau / root))
    return tau * np.sqrt(1.0 + sigma * sigma) - sigma * root


def _geodetic(tau_c, e):
    """Inverse of :func:`_conformal` (Newton's method)."""
    e2 = e * e
    tau = np.array(tau_c, dtype=float) / (1.0 - e2)
    for _ in range(6):
        t = _conformal(tau, e)
        root = np.sqrt(1.0 + tau * tau)
        tau = tau + (tau_c - t) / np.sqrt(1.0 + t * t) * (1.0 + (1.0 - e2) * tau * tau) / ((1.0 - e2) * root)
    return tau


def _series(f: float) -> Tuple[float, np.ndarray, np.ndarray]:
    """Rectifying radius (in units of the semi-major axis), coefficients of
    the series conformal -> rectifying latitude and of its inverse."""
    n = 64
    e2 = f * (2.0 - f)
    e = np.sqrt(e2)
    x = 0.5 * np.pi * (np.arange(n) + 0.5) / n                      # midpoints between equator and pole
    k = np.arange(1, 24)
    # length of the meridian: radius * latitude + sum of sines
    m = (1.0 - e2) * (1.0 - e2 * np.sin(x) ** 2) ** -1.5
    radius = m.mean()
    c = 2.0 * (m[:, None] * np.cos(2 * x[:, None] * k)).mean(axis=0) / (2 * k)

    def rectifying(lat):
        return lat + (np.sin(2 * lat[:, None] * k) @ c) / radius

    j = np.arange(1, _TERMS + 1)
    sines = np.sin(2 * x[:, None] * j)
    lat = np.arctan(_geodetic(np.tan(x), e))                         # x is the conformal latitude
    alpha = 2.0 * (sines * (rectifying(lat) - x)[:, None]).mean(axis=0)
    lat = x.copy()                                                   # x is the rectifying latitude
    for _ in range(12):
        lat = lat - (rectifying(lat) - x)
    beta = 2.0 * (sines * (x - np.arctan(_conformal(np.tan(lat), e)))[:, None]).mean(axis=0)
    return radius, alpha, beta


@dataclass(frozen=True)
class TransverseMercator:
    """A Transverse Mercator projection.

    Parameters
    ----------
    central_meridian : longitude [deg]
    scale : on the central meridian
    false_easting, false_northing : added to the coordinates [m]
    name : for output
    a, f : semi-major axis [m] and flattening of the ellipsoid (WGS84; with
        GRS80 the northing changes by about 0.1 mm)
    """

    central_meridian: float
    scale: float = 1.0
    false_easting: float = 500000.0
    false_northing: float = 0.0
    name: str = "Transverse Mercator"
    a: float = WGS84_A
    f: float = WGS84_F
    _coefficients: tuple = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        object.__setattr__(self, "_coefficients", _series(self.f))

    def _sphere(self, lat, lon):
        lat, lon = np.broadcast_arrays(np.asarray(lat, dtype=float), np.asarray(lon, dtype=float))
        dlon = np.radians(np.mod(lon - self.central_meridian + 180.0, 360.0) - 180.0)
        lat = np.radians(np.where((np.abs(dlon) < 0.5 * np.pi) & (np.abs(lat) <= 90.0), lat, np.nan))
        e = np.sqrt(self.f * (2.0 - self.f))
        tau_c = _conformal(np.tan(lat), e)
        r = np.hypot(tau_c, np.cos(dlon))
        eta = np.arcsinh(np.sin(dlon) / r)
        eta = np.where(np.abs(eta) < _LIMIT, eta, np.nan)
        return lat, dlon, tau_c, r, np.arctan2(tau_c, np.cos(dlon)) + 1j * eta

    def forward(self, lat, lon) -> Tuple[np.ndarray, np.ndarray]:
        """Easting and northing [m] of latitudes and longitudes [deg].

        The error is below 0.01 micrometres up to 1000 km from the central
        meridian and below 0.01 mm up to 5000 km; NaN beyond that."""
        radius, alpha, _ = self._coefficients
        z = self._sphere(lat, lon)[4]
        z = z + sum(c * np.sin(2 * (j + 1) * z) for j, c in enumerate(alpha))
        r = self.scale * self.a * radius
        return self.false_easting + r * z.imag, self.false_northing + r * z.real

    def inverse(self, easting, northing) -> Tuple[np.ndarray, np.ndarray]:
        """Latitude and longitude [deg] of map coordinates [m]."""
        radius, _, beta = self._coefficients
        r = self.scale * self.a * radius
        z = (np.asarray(northing, dtype=float) - self.false_northing) / r + 1j * (np.asarray(easting, dtype=float) - self.false_easting) / r
        z = np.where((np.abs(z.imag) < _LIMIT) & (np.abs(z.real) <= 0.5 * np.pi + 1e-9), z, np.nan)
        z = z - sum(c * np.sin(2 * (j + 1) * z) for j, c in enumerate(beta))
        s, c = np.sinh(z.imag), np.cos(z.real)
        tau_c = np.sin(z.real) / np.hypot(s, c)
        lat = np.arctan(_geodetic(tau_c, np.sqrt(self.f * (2.0 - self.f))))
        lon = self.central_meridian + np.degrees(np.arctan2(s, c))
        return np.degrees(lat), np.mod(lon + 180.0, 360.0) - 180.0

    def factors(self, lat, lon) -> Tuple[np.ndarray, np.ndarray]:
        """Meridian convergence [deg] and scale factor.

        The convergence is the azimuth of the northing axis, positive east of
        the central meridian in the northern hemisphere: grid azimuth =
        azimuth - convergence.  A length on the ellipsoid multiplied by the
        scale factor gives the length on the map.
        """
        radius, alpha, _ = self._coefficients
        phi, dlon, tau_c, r, z = self._sphere(lat, lon)
        d = 1.0 + sum(2 * (j + 1) * c * np.cos(2 * (j + 1) * z) for j, c in enumerate(alpha))
        e2 = self.f * (2.0 - self.f)
        gamma = np.arctan2(tau_c * np.sin(dlon), np.sqrt(1.0 + tau_c ** 2) * np.cos(dlon)) - np.angle(d)
        k = self.scale * radius * np.abs(d) * np.sqrt(1.0 - e2 * np.sin(phi) ** 2) * np.sqrt(1.0 + np.tan(phi) ** 2) / r
        return np.degrees(gamma), k


def utm_zone(lat: float, lon: float) -> int:
    """Number of the UTM zone, with the exceptions for south-west Norway
    (32) and Svalbard (31, 33, 35, 37)."""
    lon = (float(lon) + 180.0) % 360.0 - 180.0
    if 56.0 <= lat < 64.0 and 3.0 <= lon < 12.0:
        return 32
    if 72.0 <= lat <= 84.0 and 0.0 <= lon < 42.0:
        return 31 if lon < 9.0 else 33 if lon < 21.0 else 35 if lon < 33.0 else 37
    return int(np.floor((lon + 180.0) / 6.0)) + 1


def utm(zone: int, south: bool = False) -> TransverseMercator:
    """UTM zone 1 to 60 of the northern or southern hemisphere."""
    if not 1 <= int(zone) <= 60:
        raise ValueError(f"UTM zones are numbered 1 to 60, not {zone}")
    return TransverseMercator(6.0 * int(zone) - 183.0, 0.9996, 500000.0, 1.0e7 if south else 0.0, f"UTM zone {int(zone)}{'S' if south else 'N'}")


def tm(central_meridian: float) -> TransverseMercator:
    """Zone with the scale 1 and 500 km added to the easting (3-degree
    zones: central meridians at multiples of 3 degrees)."""
    return TransverseMercator(float(central_meridian), 1.0, 500000.0, 0.0, f"TM{float(central_meridian):g}")


def _registered(name) -> bool:
    try:
        extensions.projections.get(name)
    except ValueError:
        return False
    return True


def _zone_utm(lat=None, lon=None) -> TransverseMercator:
    return get_projection("utm", lat, lon)


def _zone_tm(lat=None, lon=None) -> TransverseMercator:
    return get_projection("tm", lat, lon)


def get_projection(name, lat: float = None, lon: float = None) -> TransverseMercator:
    """Projection from its name.

    ``"utm"``, ``"tm"`` : the UTM zone, or the 3-degree zone, of the position ``lat``, ``lon`` [deg]
    ``"utm35"``, ``"utm35n"``, ``"utm23s"`` : a UTM zone; without N or S the hemisphere of ``lat``
    ``"tm30"``, ``"tm-75"`` : central meridian 30 E, 75 W; scale 1
    ``"tm:9,0.9999,600000,0"`` : central meridian, scale, false easting and northing
    any other name : registered in :data:`pygnsslab.extensions.projections`

    An object with ``forward`` and ``inverse`` is returned as it is.
    """
    if hasattr(name, "forward"):
        return name
    text = str(name).strip().lower().replace(" ", "")
    if str(name) in dict(extensions.projections.own()) or (not text.startswith(("utm", "tm")) and _registered(name)):
        return extensions.projections.get(name)(lat, lon)
    try:
        if text.startswith("tm:"):
            v = [float(x) for x in text[3:].split(",")]
            if len(v) != 4:
                raise ValueError
            p = TransverseMercator(v[0], v[1], v[2], v[3], f"TM {text[3:]}")
        elif text in ("utm", "tm"):
            if lat is None or lon is None:
                raise TypeError(f"{name!r} needs a position to choose the zone")
            p = utm(utm_zone(lat, lon), lat < 0) if text == "utm" else tm((round(lon / 3.0) * 3.0 + 180.0) % 360.0 - 180.0)
        elif text.startswith("utm"):
            half = text[-1] if text[-1] in "ns" else ""
            zone = int(text[3:len(text) - len(half)])
            if not half and lat is None:
                raise TypeError(f"{name!r}: add N or S for the hemisphere")
            p = utm(zone, half == "s" if half else lat < 0)
        elif text.startswith("tm"):
            p = tm(float(text[2:]))
        else:
            raise ValueError
    except TypeError as exc:
        raise ValueError(str(exc)) from None
    except ValueError as exc:
        if str(exc).startswith("UTM"):
            raise
        own = "".join(f", {n}" for n, _ in extensions.projections.own())
        raise ValueError(f"unknown projection {name!r}; examples: utm, utm35n, tm, tm30, tm:9,0.9999,600000,0{own}") from None
    if lon is not None and abs((lon - p.central_meridian + 180.0) % 360.0 - 180.0) > 15.0:
        raise ValueError(f"{p.name} is far away from the longitude {lon:.2f}: 'utm' or 'tm' choose the zone of the position")
    return p


def model_name(model) -> str:
    """Name of a projection or a geoid model for output."""
    return str(getattr(model, "name", None) or type(model).__name__)


@dataclass
class MapPositions:
    """Map coordinates and heights above the geoid of Earth-fixed positions,
    see :func:`map_positions`."""

    projection: Optional[TransverseMercator]
    geoid: Optional[object]
    easting: Optional[np.ndarray] = None
    northing: Optional[np.ndarray] = None
    convergence: Optional[np.ndarray] = None
    scale: Optional[np.ndarray] = None
    geoid_height: Optional[np.ndarray] = None
    orthometric_height: Optional[np.ndarray] = None

    def columns(self) -> dict:
        """Name -> values [m] of what was asked for."""
        out = {}
        if self.projection is not None:
            out.update(easting=self.easting, northing=self.northing)
        if self.geoid is not None:
            out.update(orthometric_height=self.orthometric_height)
        return out

    def lines(self) -> List[str]:
        """Text for a single position."""
        out = []
        if self.projection is not None:
            text = f"{model_name(self.projection)}   E {float(self.easting):.4f}  N {float(self.northing):.4f} m"
            if self.scale is not None:
                text += f"   (scale {float(self.scale):.8f}, convergence {float(self.convergence):.5f} deg)"
            out.append(text)
        if self.geoid is not None:
            if np.isfinite(self.geoid_height):
                out.append(f"height above the geoid  H {float(self.orthometric_height):.3f} m   "
                           f"({model_name(self.geoid)}: N {float(self.geoid_height):.3f} m)")
            else:
                out.append(f"the geoid model {model_name(self.geoid)} does not cover this position")
        return out


def map_positions(xyz, projection=None, geoid=None) -> MapPositions:
    """Map coordinates and heights above the geoid of positions.

    Parameters
    ----------
    xyz : (3,) or (n, 3) Earth-fixed positions [m]
    projection : name for :func:`get_projection` or a projection; ``"utm"``
        and ``"tm"`` take one zone for all positions, that of their median
    geoid : :class:`~pygnsslab.geoid.Geoid`, name of a model or path of a grid
        for :func:`~pygnsslab.geoid.load_geoid`
    """
    lat, lon, h = ecef_to_geodetic(xyz)
    lat, lon = np.degrees(lat), np.degrees(lon)
    out = MapPositions(None, None)
    if projection is not None:
        ok = np.isfinite(lat)
        where = {}
        if ok.any():
            middle = np.nanmedian(np.asarray(xyz, dtype=float).reshape(-1, 3), axis=0)
            la, lo, _ = ecef_to_geodetic(middle)
            where = {"lat": float(np.degrees(la)), "lon": float(np.degrees(lo))}
        out.projection = get_projection(projection, **where)
        a, f = getattr(out.projection, "a", WGS84_A), getattr(out.projection, "f", WGS84_F)
        if (a, f) != (WGS84_A, WGS84_F):                         # the ellipsoid of the map
            lat, lon = (np.degrees(v) for v in ecef_to_geodetic(xyz, a, f)[:2])
        out.easting, out.northing = out.projection.forward(lat, lon)
        if hasattr(out.projection, "factors"):
            out.convergence, out.scale = out.projection.factors(lat, lon)
        lat, lon = (np.degrees(v) for v in ecef_to_geodetic(xyz)[:2])
    if geoid is not None:
        from .geoid import geoid_height, load_geoid

        out.geoid = load_geoid(geoid)
        out.geoid_height = geoid_height(out.geoid, lat, lon)
        out.orthometric_height = h - out.geoid_height
    return out
