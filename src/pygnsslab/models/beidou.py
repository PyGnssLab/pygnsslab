"""BeiDou specifics: satellite generations and orbit types, and the
satellite-induced code variations of BeiDou-2.

BeiDou-2 and BeiDou-3
---------------------
The BeiDou constellation consists of two generations which differ in ways
that matter for precise positioning:

* **BeiDou-2** (regional system, launched 2007-2012, a few later
  replacements): five geostationary (GEO), seven inclined geosynchronous
  (IGSO) and three medium Earth orbit (MEO) satellites.  They transmit the
  B1I, B2I and B3I signals only (RINEX ``C2I``, ``C7I``, ``C6I``).
* **BeiDou-3** (global system, 2018-): mainly MEO plus three IGSO and
  three GEO satellites.  They transmit B1I and B3I, which they share with
  BeiDou-2, and the new B1C and B2a/B2b signals.

Two problems of BeiDou-2 are handled here and in the PPP engines:

1. **Inter-system bias.**  Precise clock products of some analysis centres
   (notably the Wuhan University ``WUM0MGXRAP`` products) have a different
   code datum for the BeiDou-2 and the BeiDou-3 clocks: on 2025-11-27 the
   ionosphere-free B1I/B3I code of BeiDou-2 was about 15 m (51 ns) off
   relative to BeiDou-3.  A single BeiDou receiver clock (one inter-system
   bias for all of BeiDou) then forces the error into the position.  The
   PPP engines therefore estimate a separate inter-system bias for
   BeiDou-2 (``PPPConfig.beidou2_isb``).
2. **Satellite-induced code variations.**  The code observations of the
   BeiDou-2 IGSO and MEO satellites contain an elevation-dependent error,
   up to more than 1 m from horizon to zenith on B1I of the MEO
   satellites (Wanninger and Beer 2015).  It is a property of the
   satellites, not of the receiver or of the site, and identical for all
   receivers.  BeiDou-3 satellites do not show it.  It is corrected with
   the piecewise linear model of Wanninger and Beer
   (:func:`code_variation_correction`).

Identification of a satellite
-----------------------------
PRN numbers are assigned by the system operator and are reused: which
satellite transmits as, say, ``C14`` can change.  The satellite generation
and orbit type are therefore taken from the satellite antenna calibration
(ANTEX), whose blocks are valid for given periods and carry the satellite
type, e.g. ``BEIDOU-2M`` or ``BEIDOU-3G-CAST``.  Only when no ANTEX entry
is available the PRN number is used (:data:`PRN_FALLBACK`), which is
correct for the constellation as of 2025.

Reference
---------
Wanninger L, Beer S (2015) BeiDou satellite-induced code pseudorange
variations: diagnosis and therapy.  GPS Solutions 19(4):639-648,
doi:10.1007/s10291-014-0423-3
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

#: Elevation nodes of the Wanninger and Beer model [deg]
WB_ELEVATIONS = np.arange(0.0, 91.0, 10.0)

#: Corrections of Wanninger and Beer (2015) [m] at :data:`WB_ELEVATIONS`,
#: per orbit type (``"I"`` IGSO, ``"M"`` MEO) and RINEX frequency band
#: (``"2"`` B1I, ``"7"`` B2I, ``"6"`` B3I).  They are *added* to the code
#: observations.  The GEO satellites are not covered (their elevation
#: hardly changes, so the variation cannot be separated from multipath).
WB_CORRECTIONS = {
    "I": {
        "2": (-0.55, -0.40, -0.34, -0.23, -0.15, -0.04, 0.09, 0.19, 0.27, 0.35),
        "7": (-0.71, -0.36, -0.33, -0.19, -0.14, -0.03, 0.08, 0.17, 0.24, 0.33),
        "6": (-0.27, -0.23, -0.21, -0.15, -0.11, -0.04, 0.05, 0.14, 0.19, 0.32),
    },
    "M": {
        "2": (-0.47, -0.38, -0.32, -0.23, -0.11, 0.06, 0.34, 0.69, 0.97, 1.05),
        "7": (-0.40, -0.31, -0.26, -0.18, -0.06, 0.09, 0.28, 0.48, 0.64, 0.69),
        "6": (-0.22, -0.15, -0.13, -0.10, -0.04, 0.05, 0.14, 0.27, 0.36, 0.47),
    },
}

#: Generation and orbit type by PRN, used when the ANTEX file has no entry
#: for a satellite (constellation of 2025).  Other PRNs up to C18 are taken
#: as BeiDou-2 of unknown orbit type (``"?"``: not GEO, no code
#: correction), all others as BeiDou-3 MEO.
PRN_FALLBACK = {
    **{n: (2, "G") for n in (1, 2, 3, 4, 5)},
    **{n: (2, "I") for n in (6, 7, 8, 9, 10, 13, 16)},
    **{n: (2, "M") for n in (11, 12, 14)},
    **{n: (3, "I") for n in (31, 38, 39, 40, 56)},
    **{n: (3, "G") for n in (59, 60, 61, 62, 63)},
}


@dataclass(frozen=True)
class BeiDouSatellite:
    """Generation and orbit type of a BeiDou satellite."""

    #: 2 (BeiDou-2) or 3 (BeiDou-3)
    generation: int
    #: ``"G"`` geostationary, ``"I"`` inclined geosynchronous, ``"M"`` MEO,
    #: ``"?"`` unknown (PRN fallback only)
    orbit: str
    #: where the information comes from: ``"antex"`` or ``"prn"``
    source: str

    @property
    def is_geo(self) -> bool:
        return self.orbit == "G"


def classify_antex_type(block: str) -> Optional[tuple]:
    """``(generation, orbit)`` from an ANTEX satellite type.

    Examples: ``"BEIDOU-2G"`` -> ``(2, "G")``, ``"BEIDOU-3M-CAST"`` ->
    ``(3, "M")``, ``"BEIDOU-3SI-SECM"`` (experimental IGSO) -> ``(3, "I")``.
    Returns ``None`` for anything that is not a BeiDou type.
    """
    t = block.strip().upper()
    if not t.startswith("BEIDOU-") or len(t) < 9 or t[7] not in "23":
        return None
    gen = int(t[7])
    rest = t[8:].split("-")[0]          # "G", "I", "M", "SI", "SM", "" ...
    rest = rest.lstrip("S")             # experimental BeiDou-3S satellites
    orbit = rest[:1] if rest[:1] in ("G", "I", "M") else "M"
    return gen, orbit


def classify(sat: str, antex=None, epoch=None) -> Optional[BeiDouSatellite]:
    """Generation and orbit type of a BeiDou satellite (``"Cnn"``).

    Parameters
    ----------
    sat : satellite identifier, e.g. ``"C11"``
    antex : :class:`~pygnsslab.io.antex.Antex` (or the combined receiver /
        satellite file); its block valid at ``epoch`` is used if there is one
    epoch : time at which the PRN is looked up (required with ``antex``)

    Returns ``None`` for satellites of other constellations.
    """
    sat = str(sat)
    if not sat.startswith("C"):
        return None
    if antex is not None and epoch is not None:
        ant = antex.satellite(sat, epoch)
        if ant is not None:
            gt = classify_antex_type(ant.type)
            if gt is not None:
                return BeiDouSatellite(gt[0], gt[1], "antex")
    prn = int(sat[1:])
    gen, orbit = PRN_FALLBACK.get(prn, (2, "?") if prn <= 18 else (3, "M"))
    return BeiDouSatellite(gen, orbit, "prn")


def code_variation_correction(orbit: str, band: str, elevation) -> np.ndarray:
    """Wanninger and Beer correction of BeiDou-2 code observations [m].

    Parameters
    ----------
    orbit : ``"I"`` (IGSO) or ``"M"`` (MEO); GEO and anything else give 0
    band : RINEX frequency band of the code observation: ``"2"`` (B1I),
        ``"7"`` (B2I) or ``"6"`` (B3I); other bands give 0
    elevation : satellite elevation [rad], scalar or array

    Returns the correction to *add* to the observed code (linear
    interpolation between the 10-degree nodes, constant beyond them).
    """
    el = np.degrees(np.asarray(elevation, dtype=float))
    table = WB_CORRECTIONS.get(orbit, {}).get(str(band))
    if table is None:
        return np.zeros_like(el)
    return np.interp(el, WB_ELEVATIONS, np.asarray(table))
