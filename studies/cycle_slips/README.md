# Cycle slips in sparse data and in geomagnetic storms

The first part (up to [Geomagnetic storms](#geomagnetic-storms)) is about the detector `geometry-free`, which was the only one then. PPP uses the detector `ionosphere-free` now.

With several minutes between the epochs and an active ionosphere the geometry-free test of
`preprocess.cycle_slip.detect_cycle_slips` took changes of the ionosphere for cycle slips. The satellite got a new
arc, the next step was compared with the wide limit for the first step of an arc, exceeded it as well, and so on: arcs
of fewer than three epochs are not used, so good satellites were lost.

A slip happens once, a new rate of the ionosphere goes on. Since version 0.5.1 a jump in data with more than 45 seconds
between the epochs (`SlipConfig.gf_look_ahead`) is a slip only if it also disagrees with the following step.

| file | tests |
|---|---|
| `sparse.py` | false alarms and missed slips: 30-second data thinned out, eight stations on three days |
| `positions.py` | PPP with GPS and Galileo against the coordinates of CODE, six stations on four days |
| `full_rate.py` | the same stations and days: slips searched in all 30-second epochs before thinning, or in the thinned data |
| `storm.py` | days with geomagnetic storms: the detectors `geometry-free` and `ionosphere-free` |
| `one_second.py` | the same question with one-second data of four station-days, without orbits |

```
python sparse.py --jobs 4 > results/sparse.txt
python positions.py --jobs 4 > results/positions.txt
python positions.py --jobs 4 --slips > results/positions_slips.txt
python full_rate.py --jobs 4 --detection > results/full_rate_detection.txt
python full_rate.py --jobs 4 > results/full_rate.txt
python full_rate.py --jobs 4 --slips > results/full_rate_slips.txt
```

The rule was chosen with KOUR, POTS and KIRU on 2024-10-15. `positions.py` uses other days.

## False alarms

Where the detection at 30 seconds finds an unbroken arc, the thinned data have no slip either.

| interval | new arcs per 1000 steps without a slip: before | now | observations lost: before | now |
|---:|---:|---:|---:|---:|
| 30 s | 0.1 | 0.1 | 0.0 % | 0.0 % |
| 60 s | 10.8 | 1.7 | 1.1 % | 0.2 % |
| 120 s | 44.8 | 6.9 | 4.8 % | 0.7 % |
| 300 s | 162.8 | 32.8 | 17.0 % | 3.4 % |

The worst case is Kourou (French Guiana) on 2024-10-15 with one epoch every five minutes: 30 % of the observations were
lost, now 9 %.

## Missed slips

The price: small slips are missed more often. Share of added slips after which a new arc starts at once, away from
the start of an arc:

| cycles on the two frequencies | 120 s: before | now | 300 s: before | now |
|---|---:|---:|---:|---:|
| 1, 0 | 84 % | 73 % | 80 % | 52 % |
| 1, 1 | 46 % | 25 % | 33 % | 8 % |
| 9, 7 | 80 % | 73 % | 83 % | 75 % |
| 10, 0 | 100 % | 100 % | 100 % | 100 % |

Part of the old values is chance, because at 300 seconds every sixth step got a new arc anyway. Comparing the step with
the mean of the steps before and after it, and extrapolating the rate backwards at the start of an arc, were tried as
well; at three stations on one day they found mostly 2 to 6 % more of the small slips, with as many false alarms or
slightly more, and were not worth their complexity.

At 30 seconds looking ahead would only hide small slips: there it is not used, and all results stay the same.

## Positions

PPP with ambiguity resolution, KOUR, NKLG, PTVL, COCO, POTS and KIRU on 2023-10-15, 2024-04-15, 2025-03-15 (active
Sun) and 2026-07-15 (calm). RMS against CODE at the epochs that both versions solve, east / north / up [mm]:

| | before | now | farther off than 20 cm: before | now |
|---|---:|---:|---:|---:|
| static, 120 s | 1.4 / 2.7 / 4.6 | 1.3 / 2.7 / 4.5 | | |
| static, 300 s | 1.8 / 2.8 / 5.3 | 1.4 / 2.7 / 4.6 | | |
| as if moving, 120 s | 11.8 / 21.1 / 42.5 | 8.4 / 8.2 / 24.8 | 0.5 % | 0.0 % |
| as if moving, 300 s | 23.5 / 31.9 / 64.0 | 13.9 / 38.0 / 50.4 | 1.4 % | 0.3 % |

On the calm day nothing changes. At 300 seconds 38 epochs of 6907 have a position only now. Most of them are at KOUR on
2025-03-15, in the first two hours, where the errors reach metres: a position exists, but it is bad, and it is marked
as not fixed. The north component of the last row suffers from the same hours.

**It is not better everywhere.** At NKLG on 2024-04-15 with one epoch every five minutes about half an hour in the evening is
0.5 m off now and was 0.1 m off before; for the whole day 5.3 instead of 4.2 % of the epochs are farther off than 20 cm.

**Do the missed slips harm?** With slips of one or two cycles added to every satellite about every two hours, on one or both
frequencies (`--slips`):

| | before | now | farther off than 20 cm: before | now |
|---|---:|---:|---:|---:|
| static, 120 s | 1.7 / 2.7 / 4.4 | 1.6 / 2.8 / 4.8 | | |
| static, 300 s | 2.1 / 2.5 / 6.8 | 1.4 / 2.6 / 5.8 | | |
| as if moving, 120 s | 21.4 / 27.6 / 65.4 | 11.8 / 11.0 / 29.6 | 0.9 % | 0.0 % |
| as if moving, 300 s | 59.5 / 72.9 / 109.3 | 50.6 / 86.0 / 126.1 | 6.2 % | 1.8 % |

The test of the residuals in the filter finds most of the slips that the detection misses, and more satellites make this
test stronger. At 300 seconds the RMS of north and up is larger now because of few bad hours; the median of the position
error falls from 38 to 28 mm and 91 instead of 78 % of the epochs are fixed.

**Advice.** If you have the choice, process moving receivers with a short interval. For static positions one epoch every two
minutes is enough.

## Searching before thinning

If the file has an epoch every 30 seconds and only every fourth or tenth is processed, the slips can be searched in all of them first:
`SlipConfig(full_rate=True)`, `--set slip.full_rate=true`. A slip between two epochs that remain is noted at the next one. The option is
off by default.

One slip of known size at a random epoch of every unbroken arc, at least ten minutes from its ends (10 736 of each kind in the same 24 station days;
GPS L1/L2, Galileo E1/E5a):

| cycles on the two frequencies | found in all epochs (30 s) | thinned to 120 s | thinned to 300 s |
|---|---:|---:|---:|
| 1, 0 | 94 % | 78 % | 51 % |
| 0, 1 | 96 % | 83 % | 61 % |
| 1, 1 | 78 % | 26 % | 7 % |
| 2, 2 | 89 % | 66 % | 29 % |
| 5, 4 | 36 % | 20 % | 7 % |
| 9, 7 | 87 % | 79 % | 74 % |
| 4, 3 | 2 % | 2 % | 7 % |

Positions, same station days as above, RMS against CODE in east / north / up [mm] at the epochs that both versions solve:

| | thinned data | all epochs | farther off than 20 cm: thinned data | all epochs |
|---|---:|---:|---:|---:|
| static, 120 s | 1.3 / 2.7 / 4.5 | 1.3 / 2.7 / 4.6 | | |
| static, 300 s | 1.4 / 2.7 / 4.6 | 1.3 / 2.7 / 4.4 | | |
| as if moving, 120 s (*) | 8.5 / 8.5 / 24.9 | 9.0 / 8.3 / 25.7 | 0.0 % | 0.0 % |
| as if moving, 300 s | 28.9 / 99.5 / 110.2 | 10.3 / 10.4 / 25.9 | 0.6 % | 0.0 % |
| with added slips (`--slips`): static, 120 s | 1.3 / 2.7 / 5.8 | 1.3 / 2.7 / 5.0 | | |
| static, 300 s | 1.3 / 2.8 / 5.5 | 1.3 / 2.7 / 4.8 | | |
| as if moving, 120 s (*) | 18.4 / 19.9 / 47.7 | 10.1 / 8.8 / 32.7 | 1.1 % | 0.5 % |
| as if moving, 300 s | 42.9 / 111.2 / 198.6 | 39.0 / 18.0 / 38.2 | 2.9 % | 1.7 % |

(*) without one epoch, the first of KIRU on 2025-03-15. There only five satellites are usable, and with the search in all epochs the position is
27 m off, with a stated standard deviation of 22 m. With this epoch the RMS of the height at 120 s is 25 (thinned data) and 204 mm (all epochs), with
added slips 119 and 206 mm. `results/` contains all epochs.

So the search in all epochs helps where slips are missed otherwise: with five minutes between the epochs, or with many slips. With two minutes
and ordinary data the positions are the same. Most of the gain at 300 seconds comes from two of the 24 station days (KOUR on 2025-03-15 and NKLG on 2024-04-15).
It is not better everywhere: at NKLG on 2023-10-15 the RMS at 120 seconds grows from 15 / 13 / 41 to 21 / 16 / 47 mm, and at 300 seconds
89 instead of 93 % of the epochs are fixed. This is why the option is off by default.

## Geomagnetic storms

The accuracy table showed that a slip of one cycle can stay unseen when the ionosphere is very restless
([KIR0, 2026-01-21](../accuracy_matrix/README.md#weak-spots)). The reason lies in the method: the geometry-free phase contains the whole
ionosphere. The detector `ionosphere-free` uses the ionosphere-free phase
instead, from which the orbits and clocks of PPP remove the distance; clock and displacement of the receiver follow from all satellites together
([chapter 14 of the theory book](../../theory/14-data-quality.md#1412-when-the-ionosphere-is-disturbed)). Since these results it is the default of the two PPP engines;
`SlipConfig(detector="geometry-free")` or `--set slip.detector=geometry-free` gives the former behaviour. Baselines, the ROTI and the quality check do not use precise clocks and keep the geometry-free test.

The settings were chosen with 25 station-days (`DEVELOPMENT` in `storm.py`). The numbers below are from 26 other station-days on four other days
(`VALIDATION`), which were processed once at the end. Neither set contains a station-day of the accuracy table.

**Detection**, 30-second data, GPS and Galileo, above 10° elevation. What is a real slip was found with the known position of the station; the detector did not get it.

| | geometry-free | ionosphere-free |
|---|---:|---:|
| real slips found, of 602 | 472 (78 %) | 597 (99 %) |
| new arcs without a jump of the ionosphere-free phase, in 1.41 million steps | 11315 | 1 |

Most of the slips that the geometry-free detector misses are single cycles on the second frequency. The false alarms are most frequent at high latitudes (more than 1000 at TRO1 and SCOR on 2025-06-01), while
stations in middle latitudes have 1 to 20. The development days gave the same picture (`results/storm_detection.txt`).

**With one observation per second** (`one_second.py`) one can look at what happened between two epochs. This check uses no orbits, clocks or positions. Four station-days:

| | geometry-free | ionosphere-free |
|---|---:|---:|
| new arcs in 164 471 intervals in which neither the ionosphere-free phase nor the wide lane has a step | 1356 | 0 |
| clear slips found, of 59 | 33 | 54 |

**Positions** of the 26 station-days, PPP with ambiguity resolution, products and reference coordinates of CODE:

| | RMS east / north / up [mm] | median of the days, 3D [mm] | farther off than 20 cm | epochs fixed | better / worse by more than 1 mm |
|---|---:|---:|---:|---:|---:|
| GPS + Galileo, as if moving: geometry-free | 6.3 / 7.0 / 23.5 | 21.3 | 0.12 % | 99.9 % | |
| ionosphere-free | 6.2 / 6.5 / 20.7 | 20.0 | 0.00 % | 100.0 % | 7 / 1 |
| Galileo, as if moving: geometry-free | 9.5 / 9.8 / 29.4 | 27.5 | 0.10 % | 98.3 % | |
| ionosphere-free | 7.2 / 7.7 / 24.2 | 26.0 | 0.02 % | 99.8 % | 12 / 0 |
| GPS, as if moving: geometry-free | 32.7 / 18.8 / 53.5 | 28.0 | 1.08 % | 97.8 % | |
| ionosphere-free | 11.9 / 10.7 / 28.6 | 26.6 | 0.24 % | 100.0 % | 13 / 0 |
| GPS + Galileo, static, 24 hours: geometry-free | 1.1 / 2.0 / 2.3 | 2.6 | | 98.8 % | |
| ionosphere-free | 1.1 / 2.0 / 2.3 | 2.6 | | 99.1 % | 2 / 1 |

The gain is much smaller than the table of the slips suggests. The test of the residuals in the filter notices a jump of the ionosphere-free phase, too, and starts a new
ambiguity; and with some 20 satellites a needless new arc costs little. With one constellation the filter often cannot tell which satellite is wrong, and then single hours are far off:
the median of the days hardly changes, the RMS does. For daily static positions it does not matter which detector is used.

**The uncombined engine** (`--engine ppp-uc`, three frequencies, products of Wuhan) gains more. It has no smoother, so a new ambiguity costs more there:

| | RMS east / north / up [mm] | median of the days, 3D [mm] | farther off than 20 cm | epochs fixed | better / worse by more than 1 mm |
|---|---:|---:|---:|---:|---:|
| GPS + Galileo, as if moving: geometry-free | 22.7 / 22.8 / 54.5 | 44.9 | 0.84 % | 96.2 % | |
| ionosphere-free | 20.3 / 17.9 / 39.0 | 41.3 | 0.65 % | 98.8 % | 10 / 3 |
| Galileo, as if moving: geometry-free | 36.3 / 36.8 / 96.7 | 74.5 | 2.06 % | 86.5 % | |
| ionosphere-free | 23.4 / 27.6 / 64.9 | 55.7 | 1.26 % | 96.8 % | 15 / 1 |

It is not better everywhere: at REYK on 2025-06-01 the RMS error of the height grows from 52 to 71 mm with both constellations and from 102 to 131 mm with Galileo alone, although more epochs are fixed.

The case that started this, KIR0 on 2026-01-21 with Galileo alone, as if moving (products of Wuhan): the RMS error of the first five hours falls from 276 to 12 mm, that of the day from 133 to
16 mm. It belongs to the accuracy table and was computed after all settings were fixed.

**Thinned data** (`--interval`), PPP with GPS and Galileo, as if moving, 24 station-days of the development set:

| | RMS up [mm], median of the days, 3D [mm]: geometry-free | ionosphere-free | epochs fixed: geometry-free | ionosphere-free |
|---|---:|---:|---:|---:|
| 120 s | 28.2, 26.4 | 25.1, 22.7 | 99.6 % | 100.0 % |
| 120 s, slips searched in all epochs (`full_rate`) | 211.5, 25.9 | 24.2, 22.1 | 98.9 % | 100.0 % |
| 300 s | 114.9, 36.7 | 37.4, 23.7 | 95.6 % | 98.2 % |
| 300 s, slips searched in all epochs (`full_rate`) | 326.8, 26.9 | 24.0, 22.0 | 95.7 % | 100.0 % |

The new detector should be combined with `full_rate=True` here (off by default). Without it, it is worse than the geometry-free one on 6 of the 24 days with one epoch every five minutes (at KIRU on 2025-11-12 the RMS of the height is 138 instead of
74 mm), with it on one. For the geometry-free detector, searching all epochs is a risk on such days: the false alarms at 30 seconds cut the arcs. At KIRU on 2025-03-15 a few
epochs (0.3 to 0.7 %) are then off by many metres, so that the RMS of the height exceeds one metre.

**Limits.** Levels below 5° elevation are not used: errors of the troposphere model change them by decimetres. The orbits and clocks of the broadcast messages jump when a new message
begins, so PPP with them keeps the geometry-free test. During strong scintillation near the equator
(KOUR, 2025-03-15, 0 to 2 h, one of the development days) the positions with Galileo alone stay wrong by decimetres with both detectors.
