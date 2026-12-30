# BeiDou-2 in PPP

This page explains how pygnsslab treats the two generations of BeiDou
satellites in precise point positioning, why BeiDou-2 needs special care,
what each option does, and how much it matters on real data. It applies to
both PPP engines: the ionosphere-free one (`pygnsslab.positioning.ppp`,
`PPPConfig`) and the uncombined one (`pygnsslab.positioning.ppp_uc`,
`UCPPPConfig`).

Contents

1. [Summary](#1-summary)
2. [BeiDou-2 and BeiDou-3](#2-beidou-2-and-beidou-3)
3. [How a satellite is classified](#3-how-a-satellite-is-classified)
4. [Problem 1: a different clock datum for BeiDou-2](#4-problem-1-a-different-clock-datum-for-beidou-2)
5. [Problem 2: satellite-induced code variations](#5-problem-2-satellite-induced-code-variations)
6. [Geostationary satellites](#6-geostationary-satellites)
7. [Options](#7-options)
8. [Results](#8-results)
9. [Recommendations](#9-recommendations)
10. [Limitations](#10-limitations)
11. [References](#11-references)

## 1. Summary

* BeiDou-2 is **off by default** (`beidou2=False`), as before. Only the
  BeiDou-3 satellites are used.
* With `beidou2=True` the engines now do three things by default:
  1. They estimate a **separate inter-system bias (ISB) for BeiDou-2**
     (`beidou2_isb=True`). The receiver clock therefore has one group for
     BeiDou-3 (`"C"`) and one for BeiDou-2 (`"C2"`). This absorbs the 15 m
     code-datum offset that the Wuhan University (`WUM`) clocks have for
     BeiDou-2. Without it, BeiDou-2 ruins the solution: on the car drive
     the float error grows from 18 cm to 90 cm and no epoch is fixed.
  2. They correct the **satellite-induced code variations** of the
     BeiDou-2 IGSO and MEO satellites with the model of Wanninger and
     Beer (2015) (`beidou2_code_correction=True`). On JOZE this removes a
     2 m elevation trend from the code residuals of the MEO satellites.
  3. They leave the **BeiDou-2 ambiguities float**
     (`beidou2_ar=False`). BeiDou-2 then strengthens the
     float solution only.
* A new option `exclude_geo=True` leaves out the **geostationary
  satellites** of both generations.
* The generation and orbit type of each satellite come from the **ANTEX
  file**, not from the PRN number (`pygnsslab.models.beidou`).
* On a static station with BeiDou alone, BeiDou-2 with these options
  converges faster than BeiDou-3 alone and is more stable: from three
  hours on the 95th percentile of the 3D error drops from 22 cm to 4 cm.
  With GPS and Galileo also used, the gain is small (float height RMS
  8.9 → 8.2 cm on the car). On the car drive the fix rate drops from
  43 % to 35 %, which is why BeiDou-2 stays off by default.

## 2. BeiDou-2 and BeiDou-3

| | BeiDou-2 (regional) | BeiDou-3 (global) |
|---|---|---|
| launched | 2007-2012, a few later replacements | 2018 onwards |
| orbits | 5 GEO, 7 IGSO, 3 MEO (as of 2025) | about 24 MEO, 3 IGSO, 3 GEO |
| open signals | B1I, B2I, B3I (RINEX `C2I`, `C7I`, `C6I`) | B1I, B3I, B1C, B2a, B2b (`C2I`, `C6I`, `C1P`, `C5P`, `C7D`) |
| ANTEX types | `BEIDOU-2G`, `BEIDOU-2I`, `BEIDOU-2M` | `BEIDOU-3M-CAST`, `BEIDOU-3M-SECM`, `BEIDOU-3I`, `BEIDOU-3G-CAST`, ... |
| satellite-induced code variations | yes, up to > 1 m (IGSO, MEO) | no |

The broadcast clocks refer to B3I. The delays of the other signals against it are TGD1 (B1I) and, for BeiDou-2, TGD2 (B2I) of
the old messages D1 and D2, and TGD_B1Cp, TGD_B2ap, TGD_B2bI of the new messages B-CNAV1 to B-CNAV3, which are in RINEX 4 files only (`Downloader.nav(date, version=4)`).
B1C and B2a have a data and a pilot component; ISC_B1Cd and ISC_B2ad are the differences for the data component.

Both generations share B1I and B3I. The clock products of the analysis
centres refer to the ionosphere-free B1I/B3I code combination (`C2I`/`C6I`).
So a receiver tracking B1I/B3I sees both generations with the same
signals. This is the combination that the PPP engines pick by default.

The geostationary and inclined geosynchronous orbits are about 36 000 km
high. Seen from one site, a GEO satellite hardly moves, and an IGSO
satellite moves slowly. Orbit determination for both is harder than for
MEO satellites: the geometry of the tracking network changes little, and
solar radiation pressure on these large satellites is hard to model. Some
analysis centres, for example Wuhan University in `WUM0MGXRAP`, therefore
provide no orbits or clocks for the GEO satellites. In that case the
engines drop the GEOs anyway, because every satellite without an orbit is
left out.

## 3. How a satellite is classified

`pygnsslab.models.beidou.classify(sat, antex, epoch)` returns the
generation (2 or 3) and the orbit type (`"G"`, `"I"`, `"M"`) of a BeiDou
satellite:

```python
from pygnsslab import io
from pygnsslab.models import beidou

atx = io.read_antex("igs20.atx")
info = beidou.classify("C11", atx, "2025-11-27")
info.generation, info.orbit, info.source      # 2, "M", "antex"
beidou.classify("C60", atx, "2025-11-27").is_geo   # True
```

* **From the ANTEX file (preferred).** PRN numbers are assigned by the
  system operator and can be reused by another satellite. The ANTEX
  satellite blocks are valid for given periods, name the satellite type
  (for example `BEIDOU-2M`) and identify the satellite (SVN `C012`). The
  block valid at the first epoch of the data decides. The engines use the
  ANTEX file they are given, that is the satellite calibrations of the
  product line when `satellite_antex` is loaded.
* **From the PRN number (fallback),** when there is no ANTEX file or no
  block for the satellite. `beidou.PRN_FALLBACK` holds the constellation
  as of 2025: GEO C01-C05, IGSO C06-C10, C13, C16, MEO C11, C12, C14;
  other PRNs up to C18 are taken as BeiDou-2 of unknown orbit type (`"?"`,
  no code correction). All higher PRNs are BeiDou-3: GEO C59-C63, IGSO
  C38-C40 (and the experimental C31, C56), MEO for the rest.
  `info.source` is then `"prn"`. The fallback can be wrong for satellites launched after 2025,
  so give the engines an ANTEX file.

## 4. Problem 1: a different clock datum for BeiDou-2

### What happens

A PPP filter estimates one receiver clock per constellation: a clock for
the first one, plus an inter-system bias for each of the others. All the
satellites of a constellation then share the same receiver clock. That
only holds if the satellite clocks of the product all refer to the same
code datum, that is the same signal biases.

In the Wuhan University rapid products (`WUM0MGXRAP`) of 2025-11-27, the
BeiDou-2 clocks are about **15 m (about 51 ns) off** in the
ionosphere-free B1I/B3I code, relative to the BeiDou-3 clocks. The
observable-specific code biases (OSB) of the product do not compensate
for it. We found this in the earlier analysis of the car drive. It shows
up as follows:

* With one BeiDou clock, the code residuals of every BeiDou-2 satellite
  are about +11 m on average (ionosphere-free) on JOZE. The filter shares
  the error between the clock and the position: on the car the float
  error grows from 18 cm to 90 cm horizontally and 77 cm vertically, and
  ambiguity resolution fails completely.
* Shifting the BeiDou-2 code observations by a constant restores the
  solution.
* With the CODE MGEX final products of the same day, the offset is about
  1 m (a separate ISB estimates 0.9-1.1 m).

### What the engines do

With `beidou2_isb=True` (the default whenever `beidou2=True`), BeiDou-2
gets its own receiver clock group. The filter estimates an inter-system
bias `C2` for BeiDou-2 as a random walk, exactly like the bias of another
constellation. The datum offset of the product is absorbed into this
parameter, whatever its size. On JOZE, with WUM, the estimate is
+14.6 m.

* `sol.info["clock_groups"]` lists the groups, for example
  `["G", "E", "C", "C2"]`.
* `sol.clock["C2"]` is the receiver clock seen by the BeiDou-2
  satellites [m]. `sol.clock["C2"] - sol.clock["C"]` is the estimated
  BeiDou-2 ISB. The clock columns of `to_dataframe()` and `write_csv()`
  include `clock_C2`.
* For ambiguity resolution, BeiDou-2 forms groups of its own (named
  `C2:C2I/C6I/L2I/L6I`). Single differences are therefore never formed
  between a BeiDou-2 and a BeiDou-3 satellite.
* If all the BeiDou satellites of a solution are BeiDou-2, the BeiDou
  group is called `C2` and no extra parameter is set up.

The price of the separate ISB is one more parameter. With products that
have no offset, for example CODE, it can cost a little: the median error
on JOZE was 3.2 cm with the separate ISB and 2.5 cm without (section 8).
With products whose datum you do not know, keep it on.

## 5. Problem 2: satellite-induced code variations

### What happens

The code observations of the BeiDou-2 IGSO and MEO satellites contain an
error that depends on the elevation of the satellite. The error is
largest on B1I and for the MEO satellites, where it changes by more than
1 m between low and high elevations. It comes from the satellites
themselves, probably from multipath on the spacecraft: it is the same for
every receiver and every site. Wanninger and Beer (2015) estimated it
from the code-minus-carrier combinations of many stations, and give
corrections at elevation nodes every 10 degrees. These corrections are
**added** to the observed code. The BeiDou-3 satellites do not show the
effect.

### Check on our data

The multipath combination (code minus carrier, ionosphere removed, mean
of each arc removed) of a whole day of JOZE (Septentrio PolaRx5,
2025-11-27) shows the effect clearly for the MEO satellites, and confirms
the sign and the size of the published corrections:

| B1I (`C2I`), MEO, mean MP [m] relative to 40-50° | 30° | 50° | 60° | 70° | 80° | 90° |
|---|---|---|---|---|---|---|
| observed, BeiDou-2 C11, C12, C14 | +0.07 | -0.23 | -0.54 | -1.03 | -1.09 | -1.14 |
| Wanninger & Beer correction (same reference) | -0.12 | +0.17 | +0.45 | +0.80 | +1.08 | +1.16 |
| observed, BeiDou-3 MEO | +0.01 | -0.01 | -0.01 | -0.01 | 0.00 | 0.00 |

Fitting a scale factor to the published model gives -1.13 (B1I), -1.18
(B2I) and -1.12 (B3I) for the MEO satellites. The model has the right
shape and size, and it is to be added with the sign given. After the
correction, the scatter of the MP values drops from 0.57 m to 0.34 m
(B1I), from 0.46 m to 0.28 m (B2I) and from 0.31 m to 0.25 m (B3I). The
IGSO satellites stay below 50° elevation at JOZE (latitude 52°). There,
the effect is small compared with the site multipath and cannot be
verified on this data. The correction is applied to them all the same,
because it is a property of the satellites.

![BeiDou-2 code variations and BeiDou-only PPP of JOZE](images/beidou2.png)

*a) Mean B1I code multipath of the BeiDou-2 MEO satellites at JOZE over
one day, as observed (orange), after the Wanninger & Beer correction
(blue), and for the BeiDou-3 MEO satellites (green). b) 3D error of a
BeiDou-only kinematic PPP (forward filter) of the same day with the WUM
products: BeiDou-3 only (green), BeiDou-2 with one BeiDou clock (orange),
and BeiDou-2 with its own ISB and the code correction (blue).*

### What the engines do

With `beidou2_code_correction=True` (the default whenever
`beidou2=True`), every code observation of a BeiDou-2 IGSO or MEO
satellite gets the correction
`beidou.code_variation_correction(orbit, band, elevation)`. That is a
linear interpolation in the table `beidou.WB_CORRECTIONS`, constant
beyond the nodes:

| elevation [°] | 0 | 10 | 20 | 30 | 40 | 50 | 60 | 70 | 80 | 90 |
|---|---|---|---|---|---|---|---|---|---|---|
| IGSO B1I | -0.55 | -0.40 | -0.34 | -0.23 | -0.15 | -0.04 | 0.09 | 0.19 | 0.27 | 0.35 |
| IGSO B2I | -0.71 | -0.36 | -0.33 | -0.19 | -0.14 | -0.03 | 0.08 | 0.17 | 0.24 | 0.33 |
| IGSO B3I | -0.27 | -0.23 | -0.21 | -0.15 | -0.11 | -0.04 | 0.05 | 0.14 | 0.19 | 0.32 |
| MEO B1I | -0.47 | -0.38 | -0.32 | -0.23 | -0.11 | 0.06 | 0.34 | 0.69 | 0.97 | 1.05 |
| MEO B2I | -0.40 | -0.31 | -0.26 | -0.18 | -0.06 | 0.09 | 0.28 | 0.48 | 0.64 | 0.69 |
| MEO B3I | -0.22 | -0.15 | -0.13 | -0.10 | -0.04 | 0.05 | 0.14 | 0.27 | 0.36 | 0.47 |

(metres; RINEX bands: B1I = `2`, B2I = `7`, B3I = `6`)

* In the ionosphere-free engine the correction enters the
  ionosphere-free code combination, and also the Melbourne-Wübbena
  combination used for the wide lanes.
* In the uncombined engine it is applied to the code of every frequency
  before the slant ionospheric delays are initialised.
* GEO satellites, BeiDou-3 satellites and the other signals (B1C, B2a,
  B2b) are not corrected.
* The phase observations are not affected.

### Effect

The correction makes the code residuals flat in elevation. On the
24-hour JOZE solution with WUM, the mean ionosphere-free code residual of
the BeiDou-2 MEO satellites went from +1.07 m (10-25°) and -1.86 m
(70-85°) to +0.32 m and -0.11 m, and their RMS from 2.11 m to 1.76 m.
Because the phase dominates the position once the ambiguities have
converged, the effect on the position is small. The code matters during
convergence: with the CODE products, convergence to 10 cm (and staying
there for 30 minutes) took 0.3 h with the correction and 1.9 h without
(section 8; the convergence time is a fragile measure, one 30-minute
excursion above 10 cm moves it by an hour).

## 6. Geostationary satellites

`exclude_geo=True` drops the GEO satellites of both generations
(BeiDou-2 C01-C05, BeiDou-3 C59-C63). The reasons:

* Their orbits and clocks are the least accurate of all BeiDou
  satellites, often by decimetres to metres along track.
* The geometry hardly changes, so site multipath acts as a near-constant
  bias that does not average out.
* Several products do not contain them at all (WUM). The CODE MGEX
  products of 2025-11-27 had no GEO orbits either.

The option is off by default, because a GEO does help with very few
satellites in view (for example under trees, or BeiDou alone in the Asia-Pacific
region). GEO satellites are recognised through the ANTEX type
(`BEIDOU-2G`, `BEIDOU-3G-...`) or, without ANTEX, by PRN. On the test
data of this page the option changes nothing, because neither WUM nor
CODE provides GEO orbits for that day.

## 7. Options

Fields of `PPPConfig` (ionosphere-free PPP) and `UCPPPConfig` (uncombined
PPP):

| field | default | meaning |
|---|---|---|
| `beidou2` | `False` | use the BeiDou-2 satellites; only BeiDou-3 by default |
| `beidou2_isb` | `True` | with `beidou2`: separate inter-system bias for BeiDou-2 (clock group `"C2"`) |
| `beidou2_code_correction` | `True` | with `beidou2`: Wanninger & Beer correction of the BeiDou-2 IGSO/MEO code |
| `beidou2_ar` | `False` | `PPPConfig` only: also fix the BeiDou-2 ambiguities (in groups of their own); `ppp_uc` always treats BeiDou-2 phase biases like the others, in groups of their own |
| `exclude_geo` | `False` | leave out the GEO satellites (BeiDou-2 and BeiDou-3) |
| `exclude_satellites` | `()` | individual satellites to leave out, e.g. `("C05", "C13")` |

The old behaviour of `beidou2=True` (one BeiDou clock, no code
correction) is

```python
PPPConfig(systems="GEC", beidou2=True, beidou2_isb=False, beidou2_code_correction=False)
```

A typical BeiDou-2 set-up with ambiguity resolution of GPS, Galileo and
BeiDou-3:

```python
from pygnsslab.positioning.ppp import PPPConfig, ppp

cfg = PPPConfig(systems="GEC", mode="kinematic", beidou2=True, ambiguity_resolution=True)
sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=cfg, troposphere=gpt, attitude=prod.attitude)
sol.info["clock_groups"]                       # ['G', 'E', 'C', 'C2']
isb_bds2 = sol.clock["C2"] - sol.clock["C"]    # BeiDou-2 inter-system bias [m]
```

## 8. Results

All runs use 2025-11-27 and the B1I/B3I signals (`C2I/L2I/C6I/L6I`). The
scripts are `examples/beidou2_comparison.py` (JOZE, 24 hours) and
`examples/kinematic_zenodo.py` (car drive); the tests in
`tests/test_beidou.py` repeat the main points on two hours of JOZE.

The tables are from version 0.4.0. With version 0.9.0 the runs with the default setting and with `beidou2=True` were repeated for the Wuhan products: at JOZE the errors after three hours are the same within
1 mm (median) and the convergence within 2 minutes. On the car drive more epochs are fixed, 43 % with BeiDou-3 only and 35 % with BeiDou-2; the conclusions are the same.

### JOZE, 24 hours, BeiDou only

Static station, 30 s, kinematic mode with the forward filter only, so
that the convergence is visible. Errors against the IGS20 coordinate. "Converged" is the first
time after which the 3D error stays below 10 cm for 30 minutes.

| products | setting | satellites | converged | median after 3 h | 95 % after 3 h | max after 3 h |
|---|---|---|---|---|---|---|
| WUM | BeiDou-3 only (default) | 26 | 2.15 h | 4.2 cm | 21.9 cm | 26.6 cm |
| WUM | BeiDou-2+3, one BeiDou clock | 36 | 3.59 h | 6.8 cm | 12.9 cm | 20.3 cm |
| WUM | BeiDou-2+3, own BeiDou-2 ISB | 36 | 1.95 h | 2.2 cm | 4.2 cm | 11.8 cm |
| WUM | BeiDou-2+3, own ISB + W&B | 36 | **1.79 h** | 2.3 cm | **4.3 cm** | 11.9 cm |
| CODE | BeiDou-3 only (default) | 29 | 2.04 h | 3.3 cm | 6.2 cm | 10.8 cm |
| CODE | BeiDou-2+3, one BeiDou clock | 39 | 1.88 h | 2.5 cm | 6.1 cm | 10.5 cm |
| CODE | BeiDou-2+3, own BeiDou-2 ISB | 39 | 1.85 h | 3.2 cm | 6.7 cm | 10.8 cm |
| CODE | BeiDou-2+3, own ISB + W&B | 39 | **0.30 h** | 3.3 cm | 6.7 cm | 10.9 cm |

In static mode over the whole day, all settings end within about 1 cm
of the reference. The 24 hours of data are enough to average out both
problems.

### JOZE, 50 minutes at 1 Hz (base of the car drive)

Kinematic mode with the smoother, float solution, WUM products. Errors
against the IGS20 coordinate:

| systems | setting | horizontal median | horizontal 95 % | up median | up RMS |
|---|---|---|---|---|---|
| C | BeiDou-3 only | 28.3 cm | 29.5 cm | -6.7 cm | 7.0 cm |
| C | one BeiDou clock | 369 cm | 379 cm | 74 cm | 99 cm |
| C | own BeiDou-2 ISB | 15.8 cm | 16.6 cm | -4.7 cm | 4.8 cm |
| C | own ISB + W&B | **15.6 cm** | **16.5 cm** | -4.5 cm | **4.6 cm** |
| GEC | BeiDou-3 only | 0.4 cm | 0.8 cm | 0.2 cm | 0.8 cm |
| GEC | one BeiDou clock | 3.0 cm | 3.5 cm | 1.8 cm | 1.8 cm |
| GEC | own ISB + W&B | 0.4 cm | 0.7 cm | 0.1 cm | 0.7 cm |

The uncombined engine (`ppp_uc`, BeiDou only, B1I/B3I, float, same
data) behaves the same way: up RMS 23.8 cm (BeiDou-3 only), 186 cm (one
clock), 8.5 cm (own ISB) and 8.4 cm (own ISB + W&B).

### Car drive (WUT0, Warsaw, 50 minutes at 1 Hz)

GPS + Galileo + BeiDou, kinematic PPP-AR with the settings of
`examples/kinematic_zenodo.py`. Float and fixed solutions are compared
with the fixed epochs of the baseline solution to JOZE. The float
solution has an offset of about 18 cm horizontally in all settings; it is
not related to BeiDou.

| products | setting | fixed epochs | float H median | float H 95 % | float up RMS | float 3D max |
|---|---|---|---|---|---|---|
| WUM | BeiDou-3 only (default) | 33.7 % | 17.8 cm | 19.8 cm | 8.9 cm | 30 cm |
| WUM | one BeiDou clock | 0 % | 89.6 cm | 95.9 cm | 74.6 cm | 145 cm |
| WUM | one BeiDou clock + W&B | 0 % | 88.0 cm | 94.1 cm | 72.7 cm | 140 cm |
| WUM | own BeiDou-2 ISB | 28.5 % | 17.6 cm | 19.2 cm | 8.4 cm | 26 cm |
| WUM | own ISB + W&B | 28.5 % | 17.7 cm | 19.3 cm | **8.2 cm** | **26 cm** |
| CODE | BeiDou-3 only (default) | 18.6 % | 22.0 cm | 23.8 cm | 6.1 cm | 32 cm |
| CODE | one BeiDou clock | 13.4 % | 22.5 cm | 24.0 cm | 4.8 cm | 29 cm |
| CODE | own ISB + W&B | 13.4 % | 21.6 cm | 23.2 cm | 5.0 cm | 27 cm |

Where both the PPP and the baseline solution are fixed (764 epochs with
WUM), the fixed PPP positions are identical in all WUM settings:
horizontal median 1.3 cm, up median -3.7 cm. BeiDou-2 makes the float
solution slightly better, but there are fewer fixed epochs. Fixing the
BeiDou-2 ambiguities as well (`beidou2_ar=True`)
changes nothing here: with WUM only a few BeiDou-2 satellites have phase
biases, and with CODE no BeiDou satellite has them.

## 9. Recommendations

* **Products with a BeiDou-2 datum offset (WUM):** never use BeiDou-2
  with `beidou2_isb=False`.
* **BeiDou alone, or BeiDou as the main constellation** (for example in
  the Asia-Pacific region, or with a BeiDou-only receiver): use
  `beidou2=True`. Ten more satellites roughly halve the errors after
  convergence. In Asia, BeiDou-2 satellites are visible much more of the
  time than in Europe.
* **GPS + Galileo + BeiDou-3 with ambiguity resolution:** keep the default
  (BeiDou-2 off). In the city the higher fix rate counts more than the
  slightly better float solution.
* **Float solutions with few satellites** (urban canyons, forest):
  BeiDou-2 adds satellites, so try `beidou2=True`.
* Keep `beidou2_code_correction=True`. It has no known drawback, and it
  removes up to 1 m of systematic code error on the MEO satellites.
* Use `exclude_geo=True` with products that do contain GEO orbits,
  unless very few satellites are in view.

## 10. Limitations

* The Wanninger & Beer table is a mean model per orbit type (IGSO, MEO).
  Later work estimated corrections with a stochastic model, per
  satellite or with finer elevation nodes (for example Guo et al. 2016). The
  residual variations are at the level of 0.1-0.2 m.
* The code correction is checked here only for the MEO satellites, at
  one European station. The IGSO satellites do not rise high enough
  there.
* The BeiDou-2 ISB is modelled as a slow random walk (`isb_noise`, as
  for the other constellations). A product whose BeiDou-2 datum jumps
  within the day (for example at a day boundary of the clock product)
  would need a larger `isb_noise`.
* The fix-rate loss on the car drive with BeiDou-2 is not explained yet.
  The BeiDou-2 ambiguities are not fixed, so it must come from the
  changed float solution.
* The PRN fallback table reflects the constellation of 2025.

## 11. References

* Wanninger L, Beer S (2015) BeiDou satellite-induced code pseudorange
  variations: diagnosis and therapy. GPS Solutions 19(4):639-648,
  doi:10.1007/s10291-014-0423-3
* Guo F, Li X, Liu W (2016) Mitigating BeiDou satellite-induced code bias:
  taking into account the stochastic model of corrections. Sensors
  16(6):909, doi:10.3390/s16060909
* Data: JOZE observations (EUREF/IGS, BKG GNSS Data Center); Wuhan
  University `WUM0MGXRAP` and CODE `COD0MGXFIN` products (CDDIS, AIUB);
  car drive: D. Borio, K. Węzka, M. Susi (2026), Zenodo,
  doi:10.5281/zenodo.19347614 (CC BY 4.0).
