# GLONASS ambiguity resolution

This page explains how pygnsslab fixes the integer ambiguities of GLONASS
in relative positioning (baselines, RTK in post-processing), why GLONASS
needs a treatment of its own, what each option does, and how well it works
on real data. It also explains why GLONASS ambiguities stay float in PPP.

Contents

1. [Summary](#1-summary)
2. [GLONASS frequencies](#2-glonass-frequencies)
3. [Problem 1: a different wavelength for every satellite](#3-problem-1-a-different-wavelength-for-every-satellite)
4. [Problem 2: inter-frequency phase biases of the receivers](#4-problem-2-inter-frequency-phase-biases-of-the-receivers)
5. [How the baseline engine does it](#5-how-the-baseline-engine-does-it)
6. [Options](#6-options)
7. [Results](#7-results)
8. [Measured rates of receiver makes](#8-measured-rates-of-receiver-makes)
9. [Recommendations](#9-recommendations)
10. [PPP: why GLONASS stays float](#10-ppp-why-glonass-stays-float)
11. [Limitations](#11-limitations)
12. [References](#12-references)

## 1. Summary

* `relative()` (`pygnsslab relative`, `pipeline.relative_files`,
  `pipeline.relative_auto`) now **fixes the GLONASS ambiguities** together
  with those of GPS, Galileo, BeiDou and QZSS when `"R"` is among the
  constellations (`RelativeConfig(systems="GR")`, `"GER"` ...). It is on by
  default (`glonass_ar=True`).
* The two GLONASS-specific problems are handled:
  1. every satellite has its own wavelength: the integers are resolved
     relative to a *datum* integer of one satellite per group;
  2. receivers of different makes have different **inter-frequency phase
     biases**, linear in the frequency channel number. Their difference
     between the two receivers (the *rate*, in metres per channel number)
     is taken from the RINEX header records `GLONASS COD/PHS/BIS` once the
     data confirm it, and otherwise **estimated from the data** after the
     other constellations are fixed (`glonass_ifb="auto"`, the default).
* A solution with GLONASS integers is only accepted if its position agrees
  with the fixed solution of the other constellations alone.
* Validation on 12 zero and short baselines between Septentrio, Leica,
  Javad and Trimble receivers (EPN, 2026-10-12, four 6-hour kinematic
  sessions each, [Results](#7-results)): GLONASS is fixed in 97-100 % of
  the epochs; with an obstructed sky (30° mask) GPS + GLONASS has 33 wrong
  fixes where GPS alone has 588, and GPS + Galileo + GLONASS none where
  GPS + Galileo has 36. The estimated rates of different stations close
  within 0.3 mm per channel (Septentrio-Leica, Leica-Trimble,
  Trimble-Septentrio).
* **PPP**: no analysis centre publishes GLONASS satellite phase biases
  (checked on CDDIS: WUM, COD, GRG, GFZ, JAX, EMR, JGX, IGS), so GLONASS
  ambiguities stay float in both PPP engines. See
  [section 10](#10-ppp-why-glonass-stays-float).

## 2. GLONASS frequencies

GPS, Galileo, BeiDou and QZSS separate their satellites by codes (CDMA): all
satellites transmit on the same frequencies. GLONASS separates them by
frequency (FDMA): a satellite with the *frequency channel number* `k`
(-7 ... +6) transmits on

| band | frequency | wavelength at k = 0 | step per channel |
|---|---|---|---|
| G1 (RINEX band `1`) | 1602 MHz + k * 562.5 kHz | 18.71 cm | -0.066 mm |
| G2 (RINEX band `2`) | 1246 MHz + k * 437.5 kHz | 24.06 cm | -0.084 mm |

The relative step `df/f` is the same on both bands: 562.5 kHz / 1602 MHz =
437.5 kHz / 1246 MHz = 3.511e-4 (`glonass.CHANNEL_STEP`). Antipodal
satellites share a channel number. The newer CDMA signals of GLONASS-K
(G3, band `3`) have a common frequency like GPS; the engine treats only
bands `1` and `2` as FDMA.

The channel numbers come from the `GLONASS SLOT / FRQ #` records of the
observation headers and from the broadcast navigation data. Headers often
list only the satellites tracked when the file was started (the WTZS file
of the test data lists 11 of 24), so the engine merges both sources
(`glonass.channel_table`). With precise orbits and no navigation file only
the headers are available; satellites without a channel number are left
out.

## 3. Problem 1: a different wavelength for every satellite

The baseline engine estimates one ambiguity per satellite and band, in
metres, for the between-receiver difference of the phases (the single
difference). For satellite `i` it contains

    x_i = lam_i * N_i + d + beta * k_i

`lam_i * N_i`: the integer ambiguity times the wavelength of the satellite;
`d`: the difference of the receiver phase biases, the same for all
satellites (as long as the receivers have no inter-frequency biases, which
are the term `beta * k_i`, section 4).

For CDMA satellites `lam_i = lam_r`, and the difference of two satellites
`x_i - x_r = lam * (N_i - N_r)` is an integer multiple of the wavelength
(the double difference). For GLONASS

    x_i - x_r = lam_i * N_i - lam_r * N_r + beta * (k_i - k_r)
              = lam_i * (N_i - N_r) + (lam_i - lam_r) * N_r + beta * (k_i - k_r)

`d` cancels, but the reference integer `N_r` itself does not: it is
multiplied by the (small) difference of the wavelengths. `N_r` is not known
in absolute terms, only its float value. pygnsslab therefore

1. sets a **datum integer** `n0` for every GLONASS ambiguity when its arc
   starts (rounded from the float value; it does not change during the
   arc),
2. resolves the integers `N_i` of a group relative to the datum of its
   reference satellite: `(x_i - x_r - offset_i) / lam_i` must be an integer
   with `offset_i = beta * (k_i - k_r) - lam_r * n0_r + lam_i * n0_i`
   (`glonass.datum_offsets`; the term `lam_i * n0_i` only keeps the
   searched integers small),
3. passes these offsets to the integer search and to the conditioning of
   the float solution (`Resolver.fix_direct(..., fdma=...)`), so GLONASS
   is fixed together with the other constellations in one LAMBDA search.

A datum that is off by `M` cycles (the float value at the start of an arc
is off by a few cycles; more if `d` is large) leaves `(lam_i - lam_r) * M`
in every double difference. To first order this is
`-M * lam * CHANNEL_STEP * (k_i - k_r)`: about 0.066 mm per channel and
cycle on G1, i.e. **linear in the channel number, exactly like the
inter-frequency bias**. It is absorbed by the rate `beta` (Banville et al.
2013): the datum does not have to be correct, only constant during the arc.
This is why estimated rates differ by about a millimetre per channel
between G1 and G2 and between data sets (the datum errors differ), and why
the unit tests check that the conditioned differences equal the true ones
plus exactly `(lam_i - lam_r) * M`.

## 4. Problem 2: inter-frequency phase biases of the receivers

Receivers delay signals of different frequencies by different amounts.
In the carrier phases the effect is, to a very good approximation, linear
in the frequency (Wanninger 2012), i.e. `beta_receiver * k` metres. Within
one make (and firmware) the rates are equal and cancel in the baseline;
between makes they differ by up to several centimetres per channel number,
which over the 13 channels between `k = -7` and `k = +6` adds up to a
double difference error of more than a cycle. Without the right rate the
GLONASS ambiguities of a mixed baseline cannot be fixed, or worse, are
fixed to wrong integers.

Sleewaegen et al. (2012) showed that the rates come from a time offset
between the code and the phase tracking of a receiver. Since RINEX 3.02
the header record `GLONASS COD/PHS/BIS` gives this offset `B` in metres per
code signal; converted to the phases it is a rate of `B * df/f = B *
3.511e-4` metres per channel number. In our data:

| make | header `B` | predicted rate relative to a receiver with `B = 0` |
|---|---|---|
| Leica (GR50, GR30, GR10) | -71.94 m | +25.3 mm per channel |
| Septentrio (PolaRx5, 5S, 5TR) | 0.000 | 0 |
| Javad (TRE_3 DELTA, TRE_G3TH DELTA) | 0.000 | 0 |
| Trimble (Alloy) | 0.000 | 0 |
| Trimble (NetR9 at GOP7, Alloy at ZIM3) | empty record / no record | unknown |

The baseline rate is the rover's minus the base's, with the sign
`beta = -(B_rover - B_base) * df/f` (`glonass.header_ifb_rate`; the sign was
determined with the zero baseline WTZS-WTZ2, where it agrees with the
estimate within 1 mm per channel). The header values were right for
Leica, Septentrio and Javad, but **wrong by about 6 mm per channel for the
Trimble receivers** (section 8): the header is a useful first guess, not
something to rely on.

## 5. How the baseline engine does it

Every epoch, after the float filter update:

1. The ambiguities of the CDMA constellations are fixed as before (one
   LAMBDA search, partial fixing, ratio test).
2. If they were fixed, the float state conditioned on them gives the
   GLONASS single-difference ambiguities with millimetre precision (the
   position, clocks and atmosphere are then known). For each GLONASS group
   (band and pair of phase signals) the double differences of the
   ambiguities whose conditioned standard deviation is below
   `glonass_calibration_sigma` (2 cm) feed the rate estimation
   (`glonass.IFBCalibrator`):
   * for every trial rate on a grid of 0.2 mm over one wavelength (±9.4 cm
     on G1, ±12 cm on G2, wider than any known receiver difference) the
     mean squared distance of the double differences from their nearest
     integers is computed and **accumulated over the epochs**;
   * the minimum of the accumulated cost is the estimate (refined by a
     parabola); it is **accepted** once it rests on at least 20 epochs
     spanning at least 300 s, the double differences are within 0.12
     cycles (RMS) of integers, and every rate more than 4 mm away has at
     least 2.5 times the cost (a unique minimum);
   * an a priori rate (from the header records, or zero for receivers of
     the same make) is **confirmed** much earlier, after three epochs, if
     the double differences at that rate are within 0.1 cycles (RMS) of
     integers and the best rate of the search is within 3 mm of it
     (`IFBCalibrator.confirms`). A wrong a priori rate fails this test
     because the satellites far apart in frequency miss their integers by
     tenths of a cycle.
3. Once the rate of a group is confirmed or accepted, all ambiguities -
   CDMA and GLONASS - are searched together with the datum offsets of
   section 3. This joint solution is used if it fixes more integers than
   the CDMA one and, when the CDMA ambiguities were fixed, if its position
   agrees with theirs within `glonass_consistency` (4) times the standard
   deviation of the CDMA position. Otherwise the CDMA solution is kept
   (`info["glonass_rejected_epochs"]` counts these epochs).
4. When the CDMA constellations alone cannot be fixed (too few satellites,
   e.g. behind buildings) but the rate is known, the joint solution is used
   on its own: this is where GLONASS helps most.

In static mode the final position (all arcs of the session together) is
computed the same way: CDMA first, then all with GLONASS, with the same
consistency check.

The result tells what happened (`info["glonass"]`, one entry per group):

```python
sol.info["glonass"]
# {'R:L1P-L1C': {'band': '1', 'signals': ('L1P', 'L1C'),
#                'source': 'header, replaced by the estimate once accepted',
#                'a_priori': -0.02526, 'confirmed': True, 'rate': -0.0242,
#                'estimate': -0.02419, 'rms': 0.0084, 'contrast': 172.9,
#                'epochs': 241, 'span': 7200.0, 'accepted': True},
#  'R:L2P': {...}}
sol.extra["glonass_fixed"]        # epochs whose fixed solution includes GLONASS
sol.info["glonass_rejected_epochs"]
```

Group names are `R:<rover phase signal>` or `R:<rover>-<base>` when the two
receivers track different signals (here the Septentrio rover tracks L1P,
the Leica base L1C; both are the same carrier, the integers are fixed in
one group).

## 6. Options

`RelativeConfig` fields:

| field | default | meaning |
|---|---|---|
| `glonass_ar` | `True` | fix the GLONASS ambiguities (if `"R"` is in `systems`); `False` keeps them float as before |
| `glonass_ifb` | `"auto"` | where the inter-frequency bias rate comes from, see below |
| `glonass_ifb_rate` | `None` | known rate [m per channel number, rover minus base]: one value, or `(G1, G2)`; overrides `glonass_ifb` and is used from the first epoch on |
| `glonass_calibration_sigma` | `0.02` | largest conditioned standard deviation [m] of a GLONASS ambiguity for the rate estimation |
| `glonass_consistency` | `4.0` | largest normalised distance between the positions with and without GLONASS integers |

`glonass_ifb`:

| value | what is used | GLONASS fixed from |
|---|---|---|
| `"auto"` | the header records (or zero for two receivers of the same make without records) as a first guess, used once the data confirm it; then the estimate from the data. Without header values and of different makes: the estimate only | a few epochs after the CDMA ambiguities are fixed if the header is right, otherwise once the estimate is accepted (about 10 minutes) |
| `"estimate"` | the estimate from the data only | the acceptance of the estimate |
| `"header"` | the header records, trusted without confirmation; estimated if a receiver has none | the first epoch. Unsafe with the Trimble receivers we tested |
| `"zero"` | no inter-frequency bias, trusted | the first epoch. For receivers of the same make and firmware |

The rate of a receiver pair is stable (section 8), so the estimate of one
session can be given to the next one with `glonass_ifb_rate`, which then
fixes GLONASS from the first epoch, also when the CDMA constellations alone
cannot be fixed.

On the command line (`pygnsslab relative`): `--systems GR` (or `GER`),
`--glonass-ifb {auto,estimate,header,zero}`, `--glonass-ifb-rate RATE
[RATE_G2]`, `--no-glonass-ar`. The rates used are printed:

```
pygnsslab relative WTZS WTZ2 --date 2026-10-12 --systems GER --mode kinematic
...
GLONASS R:L1P-L1C: inter-frequency bias rate -24.2 mm per channel (header, replaced by the estimate once accepted)
GLONASS R:L2P: inter-frequency bias rate -25.0 mm per channel (header, replaced by the estimate once accepted)
```

## 7. Results

Data: 12 pairs of EPN stations on 2026-10-12, daily 30 s files and the
merged broadcast navigation data of the BKG GNSS Data Center. Each pair
was processed in four 6-hour windows in **kinematic** mode (a new position
at every epoch) with GPS (G), GPS + GLONASS (GR), GPS + Galileo (GE) and
all three (GER), at elevation masks of 10° and 30° (the latter as a
stand-in for an obstructed sky: about half the satellites). Reference: the
static GPS + Galileo solution of the whole day with all ambiguities fixed.
A fixed epoch more than 5 cm from it counts as a wrong fix. Reproduce with
`python examples/glonass_rtk_validation.py` (about an hour for all pairs;
the JSON files of this run are kept with the project files).

**Inter-frequency bias rates and GLONASS fixing, GR, 10° mask.** The rate
is the mean of the four windows (rover minus base). "Header rate" is what
the `GLONASS COD/PHS/BIS` records predict ("–": a receiver has no values).
The last three columns give the share of epochs whose fixed solution
includes GLONASS, with `glonass_ifb="auto"`, `"estimate"` and `"zero"`.

| rover - base | receivers | length | rate G1 / G2 [mm/ch] | header rate | GLONASS fixed: auto | estimate | zero |
|---|---|---:|---:|---:|---:|---:|---:|
| WTZS - WTZ2 | Septentrio PolaRx5TR / Leica GR50 | 0.1 m | -24.1 / -25.1 | -25.3 | 99.6 % | 97.2 % | 52.7 % |
| WTZA - WTZR | Septentrio PolaRx5S / Leica GR50 | 3.1 m | -23.9 / -24.9 | -25.3 | 99.6 % | 97.2 % | 52.6 % |
| WTZZ - WTZR | Javad TRE_3 Delta / Leica GR50 | 1.6 m | -24.6 / -25.2 | -25.3 | 99.6 % | 97.2 % | 55.2 % |
| WTZ3 - WTZ2 | Javad TRE_G3TH Delta / Leica GR50 | 0.1 m | -25.1 / -25.8 | -25.3 | 99.6 % | 97.2 % | 57.1 % |
| WTZZ - WTZA | Javad TRE_3 Delta / Septentrio PolaRx5S | 1.5 m | -0.7 / -0.3 | 0 | 99.6 % | 97.2 % | 100.0 % |
| WTZS - WTZ3 | Septentrio PolaRx5TR / Javad TRE_G3TH Delta | 0.0 m | +0.9 / +1.0 | 0 | 99.6 % | 97.2 % | 100.0 % |
| GOP6 - GOP7 | Septentrio PolaRx5 / Trimble NetR9 | 0.0 m | +6.0 / +5.9 | – | 97.3 % | 97.3 % | 56.4 % |
| VIS0 - VIS6 | Septentrio PolaRx5 / Trimble Alloy | 4.6 m | +5.8 / +6.0 | 0 | 97.3 % | 97.3 % | 54.0 % |
| ONSA - ONS1 | Septentrio PolaRx5TR / Trimble Alloy | 58.8 m | +5.9 / +5.8 | 0 | 97.3 % | 97.3 % | 51.5 % |
| ZIM2 - ZIM3 | Leica GR50 / Trimble Alloy | 0.0 m | +30.1 / +31.0 | – | 97.2 % | 97.2 % | 52.1 % |
| WTZL - WTZR | Leica GR50 / Leica GR50 | 3.3 m | +0.1 / +0.0 | 0 | 99.6 % | 97.2 % | 100.0 % |
| MATE - MAT1 | Leica GR30 / Leica GR30 | 10.7 m | -0.1 / -0.0 | 0 | 99.3 % | 93.9 % | 100.0 % |

* GLONASS is fixed in 97-100 % of the epochs on every baseline; the rest
  is the start of each window, before the rate is confirmed or estimated.
  Where the header is right (Leica, Septentrio, Javad) `"auto"` confirms it
  after three epochs (99.6 %); where it is wrong or missing (Trimble),
  `"auto"` waits for the estimate exactly like `"estimate"` (97.3 %).
* With `"zero"` on a mixed baseline the joint solution disagrees with the
  GPS one in about half of the epochs and is rejected by the consistency
  check (15 267 rejected epochs over all runs); **no wrong fix got
  through**, but the GLONASS benefit is lost. On same-make baselines
  `"zero"` is right and fixes from the first epoch.
* No wrong fix with any setting at the 10° mask.
* The rates are those of section 4: Leica receivers differ by -25 mm per
  channel from Septentrio and Javad, Trimble by +6 mm from Septentrio.

**Obstructed sky (30° mask): share of fixed epochs and wrong fixes**
(`glonass_ifb="auto"`; 2 880 epochs per baseline and constellation set)

| rover - base | G: fixed | wrong | GR: fixed | wrong | GE: fixed | wrong | GER: fixed | wrong |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZS - WTZ2 | 99.3 % | 13 | 99.7 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| WTZA - WTZR | 90.8 % | 69 | 99.3 % | 5 | 99.7 % | 17 | 99.9 % | 0 |
| WTZZ - WTZR | 99.2 % | 66 | 99.7 % | 2 | 100.0 % | 0 | 100.0 % | 0 |
| WTZ3 - WTZ2 | 99.3 % | 25 | 99.7 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| WTZZ - WTZA | 92.6 % | 50 | 99.6 % | 1 | 99.8 % | 19 | 99.9 % | 0 |
| WTZS - WTZ3 | 99.3 % | 24 | 99.7 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| GOP6 - GOP7 | 99.1 % | 25 | 99.7 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| VIS0 - VIS6 | 97.5 % | 63 | 99.7 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| ONSA - ONS1 | 98.2 % | 102 | 99.8 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| ZIM2 - ZIM3 | 98.9 % | 27 | 99.8 % | 0 | 100.0 % | 0 | 100.0 % | 0 |
| WTZL - WTZR | 98.8 % | 56 | 99.7 % | 2 | 100.0 % | 0 | 100.0 % | 0 |
| MATE - MAT1 | 98.4 % | 68 | 99.3 % | 23 | 100.0 % | 0 | 100.0 % | 0 |
| **all** | **97.6 %** | **588** | **99.6 %** | **33** | **99.9 %** | **36** | **100.0 %** | **0** |

* With only GPS above 30° (often 4-6 satellites) the ratio test lets
  wrong integers through: 588 wrong epochs (1.7 %). Adding GLONASS reduces
  them to 33 (0.1 %) and raises the fixed share from 97.6 to 99.6 %.
  23 of the 33 are one episode at MATE (16:38-16:53 UTC), where the GPS-only
  solution is wrong at the same epochs: a data problem at that station that
  GLONASS shortens but does not remove.
* With GPS + Galileo the 36 wrong epochs of two baselines disappear with
  GLONASS (0 of 34 556).
* The median 3D error of the fixed epochs per run drops from 67 mm (G,
  inflated by the wrong fixes) to 6 mm (GR), and from 5.3 to 4.7 mm (GE to
  GER).
* Time to the first fix at 30° (per 6 h window): G median 60 s, mean
  108 s, worst 840 s; GR mean 73 s, worst 450 s; GE mean 8 s; GER mean 6 s.

**Stability.** The same pair WTZZ - WTZR gave -24.8 / -25.2 mm per channel
on 2024-04-09 (the guide's example) and -24.6 / -25.2 mm on 2026-10-12;
within a day the four windows agree within 0.5 mm.

## 8. Measured rates of receiver makes

Rates relative to Septentrio, from the table above (rover minus base,
G1; G2 within 1 mm):

| make (models) | rate - Septentrio [mm per channel] | from | header predicts |
|---|---:|---|---:|
| Septentrio (PolaRx5, 5S, 5TR) | 0 | - | 0 |
| Javad (TRE_3 Delta, TRE_G3TH Delta) | -0.8 | WTZZ-WTZA, WTZS-WTZ3 | 0 |
| Leica (GR50, GR30) | +24.0 | WTZS-WTZ2, WTZA-WTZR | +25.3 |
| Trimble (NetR9, Alloy) | -5.9 | GOP6-GOP7, VIS0-VIS6, ONSA-ONS1 | 0 (Alloy), no value (NetR9) |

The estimates of different stations and sites are consistent: Leica minus
Trimble follows as 24.0 + 5.9 = 29.9 mm (measured at Zimmerwald, ZIM2 -
ZIM3: 30.1 mm), Javad minus Leica as -0.8 - 24.0 = -24.8 mm (measured:
-24.6 and -25.1 mm). The loop closes within 0.3 mm per channel.

The differences between the measured rates and the header predictions
(about 1 mm for Leica, 6 mm for Trimble) are partly the datum effect of
section 3 (a few tenths of a millimetre) and, for Trimble, a real
difference: its header value 0 is not right for the GLONASS phases of
these receivers. This is why the header is only a guess that the data have
to confirm.

The values are the rates of *these* receivers and firmware versions; they
agree with the magnitudes reported by Wanninger (2012) for the same makes,
but a firmware update can change them.

## 9. Recommendations

* Include GLONASS (`systems="GER"`, or `"GR"` where Galileo is weak): it
  costs nothing when the CDMA constellations fix anyway, and it adds
  satellites when they do not.
* Keep `glonass_ifb="auto"`. It is safe with wrong header records (they are
  not used until the data confirm them) and fast with right ones.
* For a fixed pair of receivers (a base and a rover used every day), run
  one session with plenty of sky, read `info["glonass"][...]["rate"]`, and
  give it as `glonass_ifb_rate` from then on: GLONASS is then fixed from the
  first epoch, which matters most when the sky is obstructed and GPS and
  Galileo alone are too few. Firmware updates can change the rate; check it
  after one.
* Use `"zero"` only for receivers of the same make and firmware, and
  `"header"` only when the header records are known to be right (Leica,
  Septentrio and Javad in our tests, not Trimble).

## 10. PPP: why GLONASS stays float

PPP fixes undifferenced ambiguities with satellite phase biases from an
analysis centre: the phase biases make the satellite part of the
ambiguities integer, consistent with the satellite clocks. For GLONASS no
centre provides them. On CDDIS (checked for 2025-11-27 and 2026-10-12) the
OSB files of WUM0MGXRAP (Wuhan, all-frequency rapid), COD0OPSFIN and
COD0MGXFIN (CODE), EMR0MGXFIN (NRCan) and IGS0DEMFIN (IGS demonstration
combination) contain GLONASS **code** biases only (`C1C`, `C1P`, `C2C`,
`C2P`, Wuhan also `C3Q`, `C3X`), no `L1`/`L2` phase biases; those of
GRG (CNES), GFZ0MGXRAP, JAX0MGXFIN and JGX0OPSFIN have no GLONASS records
at all.
Without them the GLONASS PPP ambiguities have no integer property and stay
float (they still improve the float solution).

Making GLONASS PPP-AR possible would need GLONASS satellite phase biases
of our own: estimated from a network of reference stations on top of the
clock product used, together with an inter-frequency bias rate per station
(the receiver-side problem of section 4 exists in PPP as well, and the
wavelength problem of section 3 too, with the narrow-lane ambiguity). This
is a product generation step of its own and not part of this version.

## 11. Limitations

* Only the relative engine fixes GLONASS. The network RTK corrections
  (`positioning.network`) and both PPP engines leave GLONASS out or float.
* The code inter-frequency biases of mixed receivers (up to metres) are not
  estimated; GLONASS code is down-weighted instead (`code_factor` 3), as
  before.
* The rate is assumed constant during a session and linear in the channel
  number. Both held in our data (RMS distance of the double differences
  from integers 0.3-1.2 % of a cycle at the estimated rate); receivers
  with non-linear biases (reported for some older models) would need a bias
  per channel, which is not implemented.
* The estimation needs the CDMA constellations to be fixed first. A
  session in which they never are (and no rate is given or confirmed)
  leaves GLONASS float.
* Validated on 30 s data of static receivers processed in kinematic mode,
  baselines up to 59 m. Longer baselines are handled by the same
  ionosphere and troposphere model as the CDMA systems, but were not part
  of this validation; a moving receiver with GLONASS was not available
  (the Zenodo car data have no GLONASS).

## 12. References

* Wanninger L (2012) Carrier-phase inter-frequency biases of GLONASS
  receivers. J Geod 86:139-148, doi:10.1007/s00190-011-0502-y
* Sleewaegen J-M, Simsky A, de Wilde W, Boon F, Willems T (2012)
  Demystifying GLONASS inter-frequency carrier phase biases. Inside GNSS
  7(3):57-61
* Banville S, Collins P, Lahaye F (2013) GLONASS ambiguity resolution of
  mixed receiver types without external calibration. GPS Solut
  17:275-282, doi:10.1007/s10291-012-0277-5
* RINEX 3.02 and later: header record `GLONASS COD/PHS/BIS`
