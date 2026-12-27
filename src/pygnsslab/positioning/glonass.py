"""GLONASS ambiguity resolution: FDMA wavelengths and inter-frequency biases.

GLONASS satellites transmit on their own frequencies (frequency division,
FDMA): on band G1 satellite ``s`` with channel number ``k`` (-7 ... +6)
transmits on ``1602 MHz + k * 562.5 kHz``, on G2 on ``1246 MHz + k * 437.5
kHz``.  Two consequences make GLONASS ambiguities harder to fix than those
of the CDMA systems (GPS, Galileo, BeiDou, QZSS):

1. **Different wavelengths.**  The double difference of two satellites is
   not an integer multiple of one wavelength.  With the between-receiver
   (single difference) ambiguity of satellite ``i`` in metres,

       x_i = lam_i * N_i + d + beta * k_i,

   where ``d`` is the receiver phase bias common to all satellites and
   ``beta * k_i`` the inter-frequency bias (below), the difference of two
   satellites is

       x_i - x_r = lam_i * N_i - lam_r * N_r + beta * (k_i - k_r).

   ``d`` cancels, but ``N_r`` does not: it enters with the factor
   ``lam_i - lam_r``.  The reference integer ``N_r`` is therefore chosen
   (the *datum*, rounded from its float value when its arc starts) and the
   integers ``N_i`` of the other satellites are resolved relative to it.
   A datum that is off by ``M`` cycles changes every ``x_i - x_r`` by
   ``-(lam_i - lam_r) * M``, which, to first order, is linear in the
   channel number: about ``M * 0.066 mm`` per channel on G1, ``M * 0.084 mm``
   on G2.  The error is absorbed by the inter-frequency bias rate (Banville et
   al. 2013), so the datum does not have to be correct, only constant.

2. **Inter-frequency phase biases.**  Receivers delay the signals of
   different frequencies by different amounts.  Within one make and
   firmware the biases are the same and cancel between the receivers, but
   between makes they differ by up to several centimetres per channel
   number.  They are, to a very good approximation, linear in the
   frequency (Wanninger 2012; Sleewaegen et al. 2012): ``beta * k_i`` with
   a rate ``beta`` in metres per channel number.  The rate is

   * zero for receivers of the same make (``"zero"``),
   * predicted by the RINEX 3 header ``GLONASS COD/PHS/BIS`` of the two
     receivers (``"header"``, see :func:`header_ifb_rate`), or
   * estimated from the data (``"estimate"``, :class:`IFBCalibrator`): once
     the GPS/Galileo/BeiDou ambiguities are fixed, the GLONASS float
     ambiguities are known to a few millimetres, and the rate is the value
     that brings them closest to integers.  The cost function of this
     search is accumulated over the session, so a rate is accepted only
     when it is clearly better than all others.

   The default of the baseline engine (``"auto"``) uses the header
   prediction once a few epochs confirm it (:meth:`IFBCalibrator.confirms`)
   and the estimate otherwise; the header records of some receivers
   (Trimble in our tests) are several millimetres per channel off.  See
   ``docs/glonass.md`` for the validation.

References
----------
* Wanninger L (2012) Carrier-phase inter-frequency biases of GLONASS
  receivers. J Geod 86:139-148, doi:10.1007/s00190-011-0502-y
* Sleewaegen J-M, Simsky A, de Wilde W, Boon F, Willems T (2012)
  Demystifying GLONASS inter-frequency carrier phase biases. Inside GNSS
  7(3):57-61
* Banville S, Collins P, Lahaye F (2013) GLONASS ambiguity resolution of
  mixed receiver types without external calibration. GPS Solut 17:275-282,
  doi:10.1007/s10291-013-0319-7
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from ..gnss import GLO_G1_BASE, GLO_G1_STEP, GLO_G2_BASE, GLO_G2_STEP

#: relative frequency step of one channel number, the same on G1 and G2
#: (562.5 kHz / 1602 MHz = 437.5 kHz / 1246 MHz)
CHANNEL_STEP = GLO_G1_STEP / GLO_G1_BASE

#: valid values of the ``glonass_ifb`` option of the baseline engine
IFB_MODES = ("auto", "estimate", "header", "zero")


def channel_numbers(freq: np.ndarray, band: str) -> np.ndarray:
    """GLONASS frequency channel numbers from carrier frequencies [Hz] of
    the FDMA bands ``"1"`` (G1) and ``"2"`` (G2)."""
    if band == "1":
        base, step = GLO_G1_BASE, GLO_G1_STEP
    elif band == "2":
        base, step = GLO_G2_BASE, GLO_G2_STEP
    else:
        raise ValueError(f"band {band!r} is not an FDMA band")
    return np.round((np.asarray(freq, dtype=float) - base) / step).astype(int)


def channel_table(*sources) -> Dict[str, int]:
    """GLONASS frequency channel numbers merged from several sources.

    Each source is an observation header (its ``GLONASS SLOT / FRQ #``
    records), observation data, a broadcast ephemeris or navigation data,
    or a plain mapping; earlier sources take precedence.  Observation
    headers often list only the satellites tracked at the start of the
    file (11 of 24 in some EPN files), the broadcast navigation message has
    all of them.
    """
    out: Dict[str, int] = {}
    for src in reversed(sources):
        if src is None:
            continue
        table = None
        if isinstance(src, dict):
            table = src
        elif hasattr(src, "glonass_slots"):
            table = src.glonass_slots
        elif hasattr(src, "header") and hasattr(src.header, "glonass_slots"):
            table = src.header.glonass_slots
        elif hasattr(src, "glonass_channels"):
            table = src.glonass_channels()
        elif hasattr(src, "nav") and hasattr(src.nav, "glonass_channels"):
            table = src.nav.glonass_channels()
        if table:
            out.update({str(k): int(v) for k, v in table.items()})
    return out


def is_fdma(system: str, band: str) -> bool:
    """Whether a band of a constellation uses frequency division."""
    return system == "R" and str(band) in ("1", "2")


def same_make(receiver_a: str, receiver_b: str) -> bool:
    """Whether two IGS receiver type names (``"SEPT POLARX5"``, ``"LEICA
    GR50"`` ...) belong to the same manufacturer (first word)."""
    a, b = (receiver_a or "").split(), (receiver_b or "").split()
    return bool(a and b and a[0] == b[0])


def header_ifb_rate(rover_bias: Dict[str, float], base_bias: Dict[str, float], phase_signal_rover: str,
                    phase_signal_base: str) -> Optional[float]:
    """Inter-frequency phase bias rate [m per channel number] of a baseline
    from the ``GLONASS COD/PHS/BIS`` header records of the two receivers.

    The record gives, per code signal, the offset ``B`` [m] between the
    code and the phase of a receiver (Sleewaegen et al. 2012, RINEX 3.02):
    a time misalignment of code and phase tracking.  Converted to the
    phases of the individual channels, it is a bias of ``B * k * df/f``,
    i.e. a rate of ``B * 3.51e-4`` m per channel number (``df/f`` is the
    same on G1 and G2); the rate of the baseline is that of the rover
    minus that of the base, with the sign fixed by the validation in
    ``docs/glonass.md`` (the RINEX phases are not corrected).

    The record is keyed by code signals (``C1C``, ``C1P``, ``C2C``,
    ``C2P``); the code of the same band and attribute as the phase signal
    is used.  Returns ``None`` if a receiver has no value for it (an empty
    or incomplete record means *unknown*, not zero).
    """
    def one(bias, sig):
        if not sig or len(sig) != 3:
            return None
        return bias.get("C" + sig[1:])
    br, bb = one(rover_bias, phase_signal_rover), one(base_bias, phase_signal_base)
    if br is None or bb is None:
        return None
    return -(br - bb) * CHANNEL_STEP


def datum_offsets(x: np.ndarray, lam: np.ndarray, n0: np.ndarray, k: np.ndarray, rows_i: np.ndarray,
                  rows_r: np.ndarray, rate: np.ndarray) -> np.ndarray:
    """Offsets [m] that turn the differences ``x_i - x_r`` of FDMA
    single-difference ambiguities into integer multiples of ``lam_i``.

    ``n0`` is the datum integer of each ambiguity (the reference's one
    defines the datum, the others only remove the large integer part so
    that the integers searched are small), ``k`` its channel number and
    ``rate`` the inter-frequency bias rate of its group::

        (x_i - x_r - offset) / lam_i  is an integer,
        offset = rate * (k_i - k_r) - lam_r * n0_r + lam_i * n0_i
    """
    return (rate[rows_i] * (k[rows_i] - k[rows_r]) - lam[rows_r] * n0[rows_r] + lam[rows_i] * n0[rows_i])


@dataclass
class IFBEstimate:
    """State of the inter-frequency bias rate of one ambiguity group."""

    rate: float            # [m per channel number]
    rms: float             # RMS distance of the ambiguities from integers at that rate [cycles]
    contrast: float        # cost of the second best minimum / cost of the best
    epochs: int            # epochs that contributed
    span: float            # time between the first and the last of them [s]
    accepted: bool


class IFBCalibrator:
    """Inter-frequency phase bias rate of GLONASS ambiguity groups from
    single-difference ambiguities that are already precise (conditioned on
    the fixed ambiguities of the CDMA constellations).

    For every trial rate ``beta`` on a grid the squared distances of the
    double differences

        a_i(beta) = (x_i - x_r - lam_i n0_i + lam_r n0_r - beta (k_i - k_r)) / lam_i

    from their nearest integers are summed over satellites and epochs.  The
    rate with the smallest sum is accepted once it is

    * based on at least ``min_epochs`` epochs spanning ``min_span`` seconds,
    * consistent (RMS distance from integers below ``max_rms`` cycles), and
    * unique (every rate more than ``exclusion`` away has a cost at least
      ``min_contrast`` times larger).

    The grid covers one wavelength (shifting ``beta`` by ``lam`` shifts the
    double differences by about ``k_i - k_r`` integer cycles), centred on
    zero: +-9.4 cm per channel on G1, +-12 cm on G2, wider than the biases
    of all receivers known (Wanninger 2012: below 7 cm per channel).
    """

    def __init__(self, wavelength: float, step: float = 2.0e-4, min_epochs: int = 20, min_span: float = 300.0,
                 max_rms: float = 0.12, min_contrast: float = 2.5, exclusion: float = 0.004,
                 min_satellites: int = 4):
        half = 0.5 * wavelength
        self.grid = np.arange(-half, half + 0.5 * step, step)
        self.cost = np.zeros(self.grid.size)
        self.weight = 0.0
        self.epochs = 0
        self.t0: Optional[int] = None
        self.t1: Optional[int] = None
        self.min_epochs = min_epochs
        self.min_span = min_span
        self.max_rms = max_rms
        self.min_contrast = min_contrast
        self.exclusion = exclusion
        self.min_satellites = min_satellites
        self._accepted: Optional[float] = None

    def add(self, a0: np.ndarray, dk: np.ndarray, lam: np.ndarray, t_ns: int) -> bool:
        """Add one epoch: ``a0`` are the double differences [cycles] at rate
        zero, ``dk`` the channel differences, ``lam`` the wavelengths of the
        non-reference satellites.  Returns whether the epoch was used."""
        ok = np.isfinite(a0)
        if ok.sum() < max(self.min_satellites - 1, 1) or np.ptp(dk[ok]) == 0:
            return False
        a = a0[ok][None, :] - self.grid[:, None] * (dk[ok] / lam[ok])[None, :]
        r = a - np.round(a)
        self.cost += np.mean(r * r, axis=1)
        self.weight += 1.0
        self.epochs += 1
        # first and last epoch (the smoother of PPP feeds them backwards)
        self.t0 = t_ns if self.t0 is None else min(self.t0, t_ns)
        self.t1 = t_ns if self.t1 is None else max(self.t1, t_ns)
        return True

    def estimate(self) -> Optional[IFBEstimate]:
        """Current estimate (``None`` before the first epoch)."""
        if self.epochs == 0:
            return None
        c = self.cost / self.weight
        i = int(np.argmin(c))
        rate = float(self.grid[i])
        # refine by a parabola through the neighbours
        if 0 < i < c.size - 1:
            den = c[i - 1] - 2.0 * c[i] + c[i + 1]
            if den > 0:
                rate += 0.5 * (c[i - 1] - c[i + 1]) / den * (self.grid[1] - self.grid[0])
        far = np.abs(self.grid - self.grid[i]) > self.exclusion
        second = float(c[far].min()) if far.any() else np.inf
        rms = float(np.sqrt(max(c[i], 0.0)))
        contrast = second / max(float(c[i]), 1e-12)
        span = (self.t1 - self.t0) * 1e-9 if self.t0 is not None else 0.0
        accepted = (self.epochs >= self.min_epochs and span >= self.min_span and rms <= self.max_rms
                    and contrast >= self.min_contrast)
        if accepted:
            self._accepted = rate
        return IFBEstimate(rate, rms, contrast, self.epochs, span, accepted)

    def confirms(self, rate: float, min_epochs: int = 3, max_rms: float = 0.10, tolerance: float = 0.003) -> bool:
        """Whether the data collected so far confirm an a priori rate (from
        the RINEX header records): at least ``min_epochs`` epochs, the
        double differences within ``max_rms`` cycles (RMS) of integers at
        that rate, and the best rate of the search within ``tolerance``
        [m per channel] of it.  Much faster than an estimate of its own,
        and a wrong a priori value (several millimetres per channel off)
        fails because the double differences of satellites far apart in
        frequency then miss their integers by tenths of a cycle."""
        if rate is None or not np.isfinite(rate) or self.epochs < min_epochs:
            return False
        c = self.cost / self.weight
        if not self.grid[0] <= rate <= self.grid[-1]:
            return False
        at = float(np.interp(rate, self.grid, c))
        best = float(self.grid[int(np.argmin(c))])
        return np.sqrt(max(at, 0.0)) <= max_rms and abs(best - rate) <= tolerance

    @property
    def accepted_rate(self) -> Optional[float]:
        """The last accepted rate (``None`` until one was accepted)."""
        return self._accepted


def consistent(res_all, res, limit: float) -> bool:
    """Whether a fixed position with GLONASS (``res_all``) agrees with the
    one without (``res``): the normalised distance, with the covariance of
    the latter, is at most ``limit``."""
    d = res_all.x[:3] - res.x[:3]
    try:
        q = float(d @ np.linalg.solve(res.cov_position + np.eye(3) * 1e-8, d))
    except np.linalg.LinAlgError:
        return False
    return q <= limit * limit


@dataclass
class WidelaneRate:
    """Receiver wide-lane bias of GLONASS: ``offset + rate * k`` [cycles]."""

    offset: float          # [wide-lane cycles]
    rate: float            # [wide-lane cycles per channel number]
    rms: float             # RMS distance of the arc means from integers [cycles]
    contrast: float        # cost of the best rate outside the exclusion / cost of the best
    arcs: int              # arcs used
    channels: int          # distinct channel numbers among them
    accepted: bool

    def integers(self, mean: np.ndarray, k: np.ndarray, tolerance: float) -> np.ndarray:
        """Wide-lane integers of arcs with means ``mean`` [cycles] and
        channel numbers ``k``; NaN where the mean is further than
        ``tolerance`` from the integer."""
        v = np.asarray(mean, dtype=float) - self.offset - self.rate * np.asarray(k, dtype=float)
        n = np.round(v)
        return np.where(np.abs(v - n) <= tolerance, n, np.nan)


def widelane_rate(mean: np.ndarray, sigma: np.ndarray, k: np.ndarray, rate: Optional[float] = None,
                  step: float = 0.002, exclusion: float = 0.03, min_arcs: int = 8, min_channels: int = 4,
                  max_rms: float = 0.15, min_contrast: float = 2.0) -> Optional[WidelaneRate]:
    """Receiver wide-lane bias of GLONASS from the Melbourne-Wuebbena means
    of several arcs (satellite biases removed).

    The wide-lane code and phase biases of a receiver depend on the
    frequency, like the phase biases (:class:`IFBCalibrator`): on top of
    an offset they grow by ``rate`` cycles per channel number (-0.35 to
    +0.27 cycles per channel in the EPN, depending on the receiver and on
    the code biases of the product, see ``docs/glonass.md``).  For every
    rate of a grid over one period (a rate changed by one cycle per channel
    only changes the integers) the offset is the weighted circular mean of
    ``mean - rate * k``; the cost is the weighted mean squared distance from
    the integers.  With ``rate`` given only the offset is computed.

    The estimate is accepted with at least ``min_arcs`` arcs on
    ``min_channels`` channel numbers, an RMS of at most ``max_rms`` cycles
    and a cost at least ``min_contrast`` times smaller than at any rate
    more than ``exclusion`` cycles per channel away.
    """
    mean = np.asarray(mean, dtype=float)
    k = np.asarray(k, dtype=float)
    ok = np.isfinite(mean) & np.isfinite(k)
    mean, k = mean[ok], k[ok]
    if mean.size == 0:
        return None
    w = 1.0 / np.maximum(np.asarray(sigma, dtype=float)[ok], 0.02) ** 2
    grid = np.array([float(rate)]) if rate is not None else np.arange(-0.5, 0.5, step)
    v = mean[None, :] - grid[:, None] * k[None, :]
    ang = 2.0 * np.pi * v
    off = np.arctan2((w * np.sin(ang)).sum(1), (w * np.cos(ang)).sum(1)) / (2.0 * np.pi)
    r = v - off[:, None]
    r -= np.round(r)
    cost = (w * r * r).sum(1) / w.sum()
    i = int(np.argmin(cost))
    n_ch = int(np.unique(k).size)
    if rate is not None:
        rms = float(np.sqrt(cost[0]))
        return WidelaneRate(float(off[0]), float(rate), rms, np.inf, int(mean.size), n_ch,
                            bool(mean.size >= 2 and rms <= max_rms))
    d = np.abs(grid - grid[i])
    d = np.minimum(d, 1.0 - d)                     # the grid is periodic
    far = d > exclusion
    second = float(cost[far].min()) if far.any() else np.inf
    rms = float(np.sqrt(max(cost[i], 0.0)))
    contrast = second / max(float(cost[i]), 1e-12)
    accepted = (mean.size >= min_arcs and n_ch >= min_channels and rms <= max_rms
                and contrast >= min_contrast)
    return WidelaneRate(float(off[i]), float(grid[i]), rms, contrast, int(mean.size), n_ch, accepted)
