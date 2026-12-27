# How fast and how reliably PPP fixes its ambiguities

A benchmark of the two PPP engines (`ppp`, ionosphere-free, and `ppp_uc`,
uncombined) and the study behind the optional rules for an earlier first fix
(`ARConfig.fast()`, `UCPPPConfig.fast()`, `--fast-ar`). They are not the default,
except for the test of the integers against the float solution (`max_misfit`):
all settings come from four stations on one day and one car drive.

| file | |
|---|---|
| `benchmark.py` | one-hour cold starts of several stations and days for any configuration |
| `ratio_simulation.py`, `ratio_simulation.c` | thresholds of the ratio test for a fixed failure rate |
| `observation_errors.py` | code errors, accuracy of Melbourne-Wübbena means, variation of the L5 phase bias |
| `l5_bias.py` | whether the Wuhan products contain the variation of the L5 phase bias of Block IIF |
| `ppp_l1_l5.py` | kinematic PPP with L1 and L5 with the first value of the biases only, and with the value of every epoch |

```
python benchmark.py --group val "default=uc:" "option=uc:fast=1"
python benchmark.py --group dev --every 2 "test=uc:fast=1,ar.ratio_floor=1.35,ifcb=exclude"
```

A variant is `NAME=engine:option=value,...`; options are fields of `PPPConfig` or
`UCPPPConfig`, with the prefix `ar.` of `ARConfig`; `fast=1` starts from the
optional rules. Without other options GPS and Galileo are used. The products come from CDDIS
(NASA Earthdata login); input and day solutions are cached in
`$PYGNSSLAB_DATA/benchmark`. `results/validation_steps.csv` holds the table below with all
measures (times in minutes; empty: not reached within the hour by that share of
the sessions).

## Data and measures

* Development group: BRUX, WTZR, KOUR, HARB, 2026-11-16. All settings were chosen
  with it (and with the car drive of the main README).
* Validation group: POTS, KIRU, NKLG, MGUE, 2026-10-13 and 2026-11-20. It was
  processed with the final settings. The full-day runs with it revealed one error
  (`max_misfit` below), which was corrected afterwards; the results of the
  one-hour sessions are the same with and without this correction.
* Every session starts from nothing; 30 s, Wuhan rapid products, VMF3, forward
  filter without smoothing.
* *First fix*: median and 90 % of the sessions. *Float after the first fix*: sum
  over all sessions.
* A fixed epoch is *wrong* if it differs by more than 5 cm horizontally or 10 cm
  in height from the smoothed kinematic solution of the whole day. Comparing with
  the station coordinates instead would count errors common to all solutions as
  wrong integers: at KOUR the height of every solution moves by 12 cm between 8
  and 9 h UTC (probably the troposphere).

## Result

Validation group, 192 sessions per row, one step after the other:

| | mode | first fix, median / 90 % [min] | fixed epochs | float after the first fix [min] | wrong epochs (sessions) | RMS E / N / U of fixed epochs [mm] |
|---|---|---:|---:|---:|---:|---:|
| ionosphere-free, default rules, GPS+Galileo | static | 10.5 / 25.0 | 74.2 % | 294 | 4 (2) | 4.0 / 3.9 / 16.7 |
| + holding | static | 10.5 / 25.0 | 75.8 % | 108 | 6 (2) | 4.0 / 3.9 / 17.1 |
| + variable ratio threshold | static | 10.0 / 17.0 | 78.5 % | 106 | 5 (1) | 3.9 / 3.9 / 17.1 |
| + wide lanes by accuracy | static | 9.0 / 14.5 | 82.4 % | 101 | 12 (2) | 4.0 / 4.1 / 18.1 |
| + BeiDou-3 = `fast()` | static | 7.0 / 10.0 | 85.8 % | 98 | 5 (1) | 3.7 / 4.0 / 17.1 |
| ionosphere-free, default rules, GPS+Galileo | kinematic | 10.0 / 17.0 | 79.2 % | 50 | 5 (1) | 5.4 / 5.7 / 19.4 |
| + holding | kinematic | 10.0 / 17.0 | 79.5 % | 17 | 5 (1) | 5.4 / 5.7 / 19.4 |
| + variable ratio threshold | kinematic | 10.0 / 13.0 | 81.5 % | 6 | 17 (3) | 5.7 / 5.8 / 19.6 |
| + wide lanes by accuracy | kinematic | 7.5 / 12.0 | 85.3 % | 20 | 25 (4) | 5.7 / 5.8 / 20.0 |
| + BeiDou-3 = `fast()` | kinematic | 6.0 / 8.5 | 88.6 % | 24 | 0 (0) | 5.1 / 5.4 / 18.8 |
| uncombined, default rules, GPS+Galileo * | static | 14.5 / 29.5 | 70.6 % | 240 | 3 (1) | 3.9 / 4.0 / 19.2 |
| + holding | static | 14.5 / 29.5 | 71.5 % | 135 | 8 (1) | 3.9 / 4.0 / 19.4 |
| + variable ratio threshold | static | 6.0 / 16.5 | 85.5 % | 72 | 0 (0) | 4.2 / 4.4 / 19.4 |
| + ionosphere noise 2 cm/√s | static | 5.5 / 14.0 | 86.5 % | 78 | 0 (0) | 4.2 / 4.4 / 16.9 |
| + BeiDou-3 = `fast()` | static | 4.5 / 12.0 | 89.1 % | 36 | 0 (0) | 4.2 / 4.3 / 15.3 |
| uncombined, default rules, GPS+Galileo * | kinematic | 15.0 / 24.5 | 71.8 % | 220 | 52 (7) | 6.9 / 7.7 / 27.3 |
| + holding | kinematic | 15.0 / 24.5 | 72.4 % | 151 | 54 (7) | 6.9 / 7.7 / 27.4 |
| + variable ratio threshold | kinematic | 6.0 / 10.0 | 88.0 % | 48 | 89 (12) | 7.4 / 8.4 / 27.9 |
| + ionosphere noise 2 cm/√s | kinematic | 6.0 / 9.5 | 88.4 % | 19 | 11 (2) | 5.4 / 5.8 / 19.9 |
| + BeiDou-3 = `fast()` | kinematic | 4.5 / 7.0 | 91.6 % | 18 | 0 (0) | 5.1 / 5.4 / 18.0 |

\* With an ionosphere noise of 4 mm/√s, the default at the time of the study
(`iono_noise=0.004`).

**The larger ionosphere noise is now the default** of `ppp_uc`. On its own, with the default
rules and GPS+Galileo, it gives on the same 192 sessions (`"new=uc:"`):

| | mode | first fix, median / 90 % [min] | fixed epochs | float after the first fix [min] | wrong epochs (sessions) | RMS E / N / U of fixed epochs [mm] |
|---|---|---:|---:|---:|---:|---:|
| 4 mm/√s | static | 14.5 / 29.5 | 70.6 % | 240 | 3 (1) | 3.9 / 4.0 / 19.2 |
| 20 mm/√s | static | 13.0 / 28.0 | 73.3 % | 134 | 0 (0) | 3.9 / 4.0 / 16.0 |
| 4 mm/√s | kinematic | 15.0 / 24.5 | 71.8 % | 220 | 52 (7) | 6.9 / 7.7 / 27.3 |
| 20 mm/√s | kinematic | 13.0 / 23.5 | 75.2 % | 104 | 0 (0) | 5.1 / 5.4 / 19.4 |

The delay of a satellite changes steadily while it moves, by several centimetres to
decimetres in five minutes. A random walk of 4 mm/√s allows only 7 cm in this time; the rest
goes into height and troposphere. The effect grows with the sampling interval and
with the electron content. 24-hour static solutions with GPS and Galileo at eight stations
(final height, RMS against CODE):

| | 4 mm/√s | 20 mm/√s |
|---|---:|---:|
| 2026-11-16, 30 s | 6.4 mm | 4.7 mm |
| 2024-10-15 (high solar activity), 30 s | 11.9 mm | 6.6 mm |

The steps are not safe on their own. With GPS and Galileo only, the
ionosphere-free engine has 37 wrong epochs with all other steps against 9 with the
default rules (static and kinematic together); in the uncombined engine the
variable threshold needs the larger ionosphere noise. The option should be used
with GPS, Galileo and BeiDou-3 together.

In the car drive of the main README the option fixes 37 % of the epochs with the
uncombined engine (default rules: 2 %) and 51 % with the smoothed ionosphere-free
engine (34 % with the settings of `examples/kinematic_zenodo.py`). For about 30
seconds the uncombined solution differs by 17 cm in height from the baseline
solution, probably wrong integers.

## What decided the rules

* **Lost fixes.** A constant threshold of 3 rejects correct sets of 40 and more
  integers as soon as small model errors lower their ratio, and nothing was
  remembered from the epoch before.
* **Threshold.** Thresholds for a failure rate of 0.1 % (simulated with
  covariance matrices of real epochs) are only 1.2 for 40 ambiguities. Used as
  they are they give the fastest first fix and wrong integers in 8 of 64
  sessions, because real errors are larger than the formal ones. The wrong fixes
  of this screening had ratios below 1.35; with ratios of at least 1.5 nearly
  all wrong fixes had a formal position sigma above 3 cm. Hence the smallest
  threshold of 1.5 and the ratio of 3 for weak geometry.
* **Wide lanes.** Melbourne-Wübbena means of 10 minutes are wrong by 0.05 cycles
  for high and 0.12 cycles for low satellites (68 %); the errors are correlated
  over some minutes. Wide lanes of satellites above 25 to 40 degrees can be fixed
  after a minute, low ones need more than 10.
* **BeiDou-3** shortens the first fix of both engines in both modes and leaves
  fewer wrong fixes.
* **Integers against the float solution.** Ambiguities that seem certain on their own
  are rounded before the search. In the 24-hour uncombined solutions of POTS this
  went wrong for up to an hour on both days, with the default rules and with the
  option: the formal sigmas of a filter that has run for hours are far too small,
  one biased ambiguity was rounded to the wrong integer, the others followed, and
  the ratio test, which compares the two best integer vectors only, did not notice
  (up to 19 cm in height). The weighted square sum of the changes per integer shows
  it clearly: at most 87 for all other fixes, 476 and more for these. Above 200
  (`max_misfit`) all ambiguities are now searched together without rounding.

This last test is part of the default rules of both PPP engines. In the 24-hour
solutions of the validation group (default rules, static and kinematic) it changes
330 epochs, all at POTS in the uncombined engine: they stay fixed, with the right
integers, and the wrong epochs of the kinematic solutions go from 198 to 57. All
other solutions are bit-identical with and without it, as are the 768 one-hour
sessions, the full days of the development group and the car drive. The remaining
57 wrong epochs do not contradict the float solution (at most 15) and cannot be
found in this way.

## What did not help

| tried | result |
|---|---|
| leaving out the ambiguity that contradicts the others (`max_exclusions`) | 90 % value 3 minutes shorter, but wrong fixes; not part of the option |
| scaling the formal sigmas by 2 or 3 | first fix after 17-29 minutes |
| code weights by signal, signal strength or observed code errors (`code_weighting`) | float solution slightly faster, first fix not; fix rate of a car in a city lower; not part of the option |
| L5 phase of GPS Block IIF left out or its bias estimated (`ifcb`) | no gain: the bias varies by up to 16 cm in some hours, but the Wuhan products contain it every 15 minutes and 1 to 2 cm remain |
| ionospheric process noise scaled with the elevation, more tropospheric process noise, phase sigma 5 or 7 mm | no gain, or slower |

## Limits

Eight stations and three days show tendencies, not rates of rare events. Real-time
products and other sampling intervals were not tested. Ocean tide loading is not
modelled in the benchmark, which adds to the height RMS at coastal stations.
