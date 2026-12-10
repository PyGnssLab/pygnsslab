"""Ionospheric delay models for single-frequency use: Klobuchar broadcast
model and single-layer mapping."""

from __future__ import annotations

import numpy as np

from .. import gtime
from ..constants import C, EARTH_RADIUS, K_IONO

_F_L1 = 1575.42e6


def klobuchar(t_gpst, lat: float, lon: float, azimuth, elevation, alpha, beta, frequency: float = _F_L1):
    """Klobuchar ionospheric delay [m].

    Parameters
    ----------
    t_gpst : epoch (GPST)
    lat, lon : receiver geodetic latitude and longitude [rad]
    azimuth, elevation : satellite direction(s) [rad]
    alpha, beta : the eight broadcast coefficients
    frequency : carrier frequency [Hz] the delay is wanted for
    """
    az = np.asarray(azimuth, dtype=float)
    el = np.asarray(elevation, dtype=float)
    a = np.asarray(alpha, dtype=float)
    b = np.asarray(beta, dtype=float)
    sc = np.pi  # semicircle
    e = el / sc
    psi = 0.0137 / (e + 0.11) - 0.022
    phi = lat / sc + psi * np.cos(az)
    phi = np.clip(phi, -0.416, 0.416)
    lam = lon / sc + psi * np.sin(az) / np.cos(phi * sc)
    phi_m = phi + 0.064 * np.cos((lam - 1.617) * sc)
    tow = float(gtime.gps_week_sow(t_gpst)[1])
    tt = np.mod(43200.0 * lam + tow, 86400.0)
    f = 1.0 + 16.0 * (0.53 - e) ** 3
    amp = a[0] + phi_m * (a[1] + phi_m * (a[2] + phi_m * a[3]))
    per = b[0] + phi_m * (b[1] + phi_m * (b[2] + phi_m * b[3]))
    amp = np.maximum(amp, 0.0)
    per = np.maximum(per, 72000.0)
    x = 2.0 * np.pi * (tt - 50400.0) / per
    day = 5e-9 + amp * (1.0 - x * x / 2.0 + x ** 4 / 24.0)
    delay = C * f * np.where(np.abs(x) < 1.57, day, 5e-9)
    return delay * (_F_L1 / frequency) ** 2


def slm_mapping(elevation, height: float = 450e3, radius: float = EARTH_RADIUS):
    """Single-layer model mapping function for a shell at ``height`` [m]."""
    el = np.asarray(elevation, dtype=float)
    s = radius / (radius + height) * np.cos(el)
    return 1.0 / np.sqrt(1.0 - s * s)


def pierce_point(lat: float, lon: float, azimuth, elevation, height: float = 450e3, radius: float = EARTH_RADIUS):
    """Latitude and longitude [rad] of the ionospheric pierce point."""
    az = np.asarray(azimuth, dtype=float)
    el = np.asarray(elevation, dtype=float)
    psi = np.pi / 2.0 - el - np.arcsin(radius / (radius + height) * np.cos(el))
    plat = np.arcsin(np.sin(lat) * np.cos(psi) + np.cos(lat) * np.sin(psi) * np.cos(az))
    plon = lon + np.arcsin(np.sin(psi) * np.sin(az) / np.cos(plat))
    return plat, plon


def tec_to_delay(tec_tecu, frequency: float):
    """First-order group delay [m] of a total electron content in TECU."""
    return K_IONO * np.asarray(tec_tecu, dtype=float) * 1e16 / (frequency * frequency)
