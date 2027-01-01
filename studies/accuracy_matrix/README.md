# How accurate is every engine, with every constellation and signal?

The other studies answer single questions, each with its own stations and days, so their numbers
cannot be compared with each other. Here every engine works on the same data. The table is made again
before every release and compared with the one before; a change that nobody intended shows up.

```bash
python matrix.py run --out raw --jobs 4                      # some hours; continues where it was stopped
python matrix.py table raw --json results/0.9.0.json         # the table, and the numbers of all solutions
python matrix.py compare results/0.9.0.json results/1.0.0.json   # an earlier table and a later one
```

The Wuhan products come from the archive of NASA (Earthdata login).

## Rules

They were fixed before the first result was known. Only the statistics were extended after the first four station-days: the median, and the comparison of
the errors with the standard deviations.

* **No setting of the software is chosen with these data.** Otherwise the table would describe the
  data and no longer the software. Whoever wants to improve an engine works with the other studies and looks
  here at the end.
* **Days**: one Wednesday per season, 2026-01-21, 2026-04-08, 2026-07-29 and 2026-10-21. None of them was used before. For
  22 April and 22 July the archive has no Wuhan products, so the nearest Wednesdays with products were taken.
* **Stations**: the Earth is divided into twelve regions. From each comes the first station in alphabetical order that is in the
  daily solution of CODE and records all four constellations with all signals of the table, at least 95 % of the time, on all four days.
  Stations with which settings had been chosen earlier (BRUX, WTZR, KOUR, HARB, POTS, KIRU, NKLG, MGUE, REYK) are left out. Every station is
  used on two days, 24 station-days in total.
* **Baselines**: for lengths up to 1 km, 1 to 5, 5 to 20 and 20 to 100 km the first two pairs in alphabetical order whose receivers
  record all four constellations on all four days. Between 5 and 20 km there is only one.
* **Reference**: the coordinates of the daily solution of CODE. They come from the data of the same receivers, so an error that all
  programs share (the antenna, the surroundings of the station) is not visible here. The coordinates themselves are good to a few millimetres.
* **Settings**: the defaults, except for what the row says, with ocean loading, and with the same products (`WUM0MGXRAP`) in
  all rows of PPP except those marked with CODE. In the rows `ppp-uc … fixed` the option `fix_final` is on.
* **As if moving**: a new position at every epoch of 30 s although the antenna stands still. This shows the noise and the
  convergence, but not what a vehicle adds (obstructions, vibration); see `studies/moving_base` and `studies/po_valley_rtk_ppp`.
* A solution that fails or crashes is counted and never left out silently.
* **Statistics**: the median over the stations and days (a typical day) and the RMS over all of them (with the bad days). A station
  stays in the table even if it turns out to be a difficult one: BREW receives E5a, L5 and B2a from only four of ten satellites. For the
  kinematic solutions the table also gives the share of the epochs whose error is more than five times the standard deviation that the
  solution itself states. A weak solution that says so is acceptable, a wrong one that claims to be good is not.
* `ppp` smooths kinematic solutions by default, `ppp-uc` only filters forward. The row `ppp GE fixed, not smoothed` is the one to compare `ppp-uc` with.

Network RTK is not in the table yet.

## Result

Version 0.9.0, all numbers in `results/0.9.0.json`. PPP and baselines were computed on 2026-12-29 and 30 with commit 84674a7; after it nothing was changed that concerns them, and GUAM and KOUG-KOUR (two days each, 374 solutions) were computed again
with the version number 0.9.0 and have the same values. The positions from the code were computed on 2027-01-01, after their test for outliers had changed (last section). Errors in millimetres:
the median over the stations and days (horizontal / up) and the RMS over all of them (east / north / up). `G` is GPS, `R` GLONASS, `E` Galileo, `C` BeiDou-3. *Fixed* means integer ambiguities.

### PPP, station at rest (24 station-days, 72 sessions of one hour)

| PPP | static 24 h: median H / U | RMS E / N / U | fixed | static 1 h: median H / U | RMS E / N / U | fixed |
|---|---:|---:|---:|---:|---:|---:|
| ppp G float | 3.5 / 2.8 | 4.3 / 2.6 / 6.4 |  | 18.4 / 12.8 | 27.7 / 10.0 / 31.6 |  |
| ppp R float | 4.2 / 4.3 | 4.3 / 2.7 / 5.8 |  | 21.4 / 21.1 | 55.8 / 46.8 / 200 (2 of 72 without result) |  |
| ppp E float | 3.9 / 2.1 | 5.0 / 2.7 / 10.0 |  | 25.8 / 14.6 | 37.1 / 16.3 / 64.4 (4 of 72 without result) |  |
| ppp C float | 4.2 / 6.8 | 5.0 / 4.0 / 8.7 |  | 26.6 / 19.4 | 40.1 / 14.8 / 42.6 |  |
| ppp GE float | 3.4 / 2.6 | 4.1 / 2.5 / 5.3 |  | 15.1 / 10.9 | 19.4 / 8.6 / 25.6 |  |
| ppp GREC float | 3.4 / 2.5 | 3.8 / 2.5 / 4.6 |  | 10.7 / 6.5 | 13.7 / 6.7 / 16.9 |  |
| ppp G fixed | 2.1 / 3.0 | 2.9 / 2.5 / 5.0 | 100 % | 5.2 / 12.7 | 5.2 / 4.5 / 17.7 | 100 % |
| ppp E fixed | 2.7 / 2.2 | 3.4 / 2.3 / 7.3 | 100 % | 7.0 / 13.7 | 19.2 / 9.7 / 39.2 (4 of 72 without result) | 91 % |
| ppp C fixed | 4.2 / 5.6 | 4.3 / 4.2 / 8.3 | 100 % | 10.4 / 17.6 | 12.1 / 10.2 / 38.1 | 85 % |
| ppp GE fixed | 1.8 / 2.5 | 2.8 / 2.2 / 4.2 | 100 % | 4.6 / 8.0 | 4.7 / 4.2 / 14.3 | 100 % |
| ppp GEC fixed | 2.2 / 2.5 | 2.9 / 2.4 / 4.2 | 100 % | 4.4 / 7.1 | 4.6 / 4.3 / 12.2 | 100 % |
| ppp GREC fixed | 2.3 / 2.6 | 2.9 / 2.3 / 4.0 | 100 % | 4.3 / 6.6 | 4.6 / 4.3 / 11.3 | 100 % |
| ppp G L1/L5 fixed | 3.2 / 5.5 | 3.1 / 2.4 / 10.8 | 92 % | 11.9 / 26.8 | 78.4 / 34.1 / 73.3 (3 of 72 without result) | 59 % |
| ppp E E1/E5b fixed | 2.7 / 2.4 | 2.9 / 2.4 / 4.5 | 100 % | 7.1 / 12.4 | 18.5 / 9.8 / 38.8 | 85 % |
| ppp C B1C/B2a fixed | 3.4 / 4.8 | 3.4 / 2.9 / 8.5 | 100 % | 10.3 / 14.7 | 63.8 / 64.3 / 61.5 (2 of 72 without result) | 81 % |
| ppp GE float, CODE | 2.6 / 2.3 | 2.2 / 2.6 / 4.3 |  | 14.6 / 11.4 | 19.8 / 8.0 / 24.9 |  |
| ppp GE fixed, not smoothed | 1.8 / 2.5 | 2.8 / 2.2 / 4.2 | 100 % | 4.6 / 8.0 | 4.7 / 4.2 / 14.3 | 100 % |
| ppp GE fixed, CODE | 2.1 / 2.5 | 2.2 / 2.5 / 3.8 | 100 % | 3.6 / 7.9 | 4.1 / 4.4 / 12.0 | 100 % |
| ppp-uc G three frequencies fixed | 3.0 / 3.1 | 5.7 / 2.5 / 5.2 | 100 % | 5.2 / 12.8 | 16.8 / 7.2 / 21.0 | 86 % |
| ppp-uc E three frequencies fixed | 3.4 / 2.9 | 3.5 / 2.4 / 6.0 | 100 % | 5.3 / 13.3 | 15.8 / 11.3 / 41.1 (4 of 72 without result) | 88 % |
| ppp-uc C three frequencies fixed | 3.9 / 5.5 | 3.7 / 2.7 / 10.6 | 100 % | 8.9 / 12.7 | 18.5 / 8.7 / 36.8 | 76 % |
| ppp-uc GE three frequencies fixed | 2.9 / 2.6 | 4.5 / 2.4 / 4.7 | 100 % | 4.2 / 7.9 | 8.9 / 5.6 / 12.8 | 97 % |
| ppp-uc GEC three frequencies fixed | 3.1 / 2.5 | 4.0 / 2.3 / 5.5 | 100 % | 4.2 / 6.9 | 8.4 / 5.2 / 11.9 | 99 % |
| ppp-uc GE two frequencies fixed | 3.0 / 1.9 | 3.4 / 2.4 / 4.3 | 100 % | 4.0 / 6.4 | 8.4 / 5.2 / 12.8 | 99 % |
| ppp-uc GE three frequencies float | 3.6 / 3.3 | 4.4 / 2.6 / 5.3 |  | 12.8 / 8.1 | 20.1 / 8.5 / 23.8 |  |
| ppp-uc GE one frequency | 26.4 / 18.5 | 31.5 / 30.4 / 29.1 |  | 86.1 / 54.7 | 106 / 73.3 / 81.0 |  |

### PPP, a new position every 30 s

| PPP | as if moving: median H / U | RMS E / N / U | fixed | epochs with a position | beyond 5 sigma |
|---|---:|---:|---:|---:|---:|
| ppp G float | 12.0 / 20.6 | 9.9 / 8.8 / 24.6 |  | 100.0 % | 0.0 % |
| ppp R float | 60.0 / 94.9 | 330 / 265 / 398 |  | 89.5 % | 0.4 % |
| ppp E float | 13.8 / 22.0 | 118 / 54.2 / 414 |  | 95.0 % | 0.0 % |
| ppp C float | 15.9 / 28.3 | 15.0 / 18.1 / 36.6 |  | 99.9 % | 0.0 % |
| ppp GE float | 9.5 / 15.7 | 7.9 / 7.5 / 19.9 |  | 100.0 % | 0.0 % |
| ppp GREC float | 8.1 / 13.5 | 7.3 / 7.0 / 17.1 |  | 100.0 % | 0.1 % |
| ppp G fixed | 9.2 / 19.4 | 7.7 / 8.0 / 22.3 | 100 % | 100.0 % | 0.0 % |
| ppp E fixed | 11.4 / 22.6 | 117 / 53.9 / 414 | 92 % | 95.0 % | 0.0 % |
| ppp C fixed | 14.5 / 25.5 | 12.6 / 17.5 / 35.7 | 100 % | 99.9 % | 0.0 % |
| ppp GE fixed | 8.1 / 15.3 | 6.9 / 7.0 / 18.8 | 100 % | 100.0 % | 0.0 % |
| ppp GEC fixed | 7.5 / 14.2 | 6.7 / 6.8 / 17.2 | 100 % | 100.0 % | 0.1 % |
| ppp GREC fixed | 7.2 / 13.3 | 6.6 / 6.6 / 16.4 | 100 % | 100.0 % | 0.1 % |
| ppp G L1/L5 fixed | 19.7 / 41.2 | 156 / 293 / 478 | 81 % | 93.9 % | 1.9 % |
| ppp E E1/E5b fixed | 11.4 / 22.1 | 9.0 / 8.7 / 26.2 | 100 % | 100.0 % | 0.0 % |
| ppp C B1C/B2a fixed | 12.8 / 25.5 | 76.5 / 109 / 134 | 92 % | 95.5 % | 0.0 % |
| ppp GE float, CODE | 9.3 / 14.3 | 7.3 / 7.7 / 19.1 |  | 100.0 % | 0.1 % |
| ppp GE fixed, not smoothed | 30.8 / 37.7 | 27.3 / 19.0 / 46.7 | 99 % | 100.0 % | 0.1 % |
| ppp GE fixed, CODE | 8.1 / 13.2 | 6.8 / 7.3 / 18.1 | 100 % | 100.0 % | 0.1 % |
| ppp-uc G three frequencies fixed | 36.1 / 53.5 | 30.1 / 23.7 / 73.4 | 96 % | 100.0 % | 0.0 % |
| ppp-uc E three frequencies fixed | 41.5 / 65.3 | 130 / 77.1 / 377 | 89 % | 95.0 % | 0.1 % |
| ppp-uc C three frequencies fixed | 91.6 / 130 | 80.5 / 73.3 / 176 | 93 % | 99.9 % | 0.3 % |
| ppp-uc GE three frequencies fixed | 30.2 / 37.2 | 26.1 / 19.6 / 48.1 | 99 % | 100.0 % | 0.2 % |
| ppp-uc GEC three frequencies fixed | 27.3 / 38.4 | 25.7 / 23.1 / 48.8 | 99 % | 100.0 % | 0.2 % |
| ppp-uc GE two frequencies fixed | 29.4 / 39.4 | 27.0 / 19.2 / 48.6 | 99 % | 100.0 % | 0.1 % |
| ppp-uc GE three frequencies float | 33.8 / 40.1 | 29.2 / 21.0 / 50.4 |  | 100.0 % | 0.2 % |
| ppp-uc GE one frequency | 123 / 157 | 129 / 96.7 / 242 |  | 100.0 % | 0.1 % |

### Baselines from 15 m to 92 km (14 days, 42 sessions of one hour)

| Baselines | static 24 h: median H / U | RMS E / N / U | fixed | static 1 h: median H / U | RMS E / N / U | fixed |
|---|---:|---:|---:|---:|---:|---:|
| relative G two frequencies | 2.9 / 2.9 | 2.9 / 3.3 / 8.9 | 100 % | 5.2 / 10.4 | 4.8 / 5.5 / 21.9 | 93 % |
| relative R two frequencies | 4.5 / 4.4 | 4.2 / 4.1 / 9.1 | 0 % | 15.6 / 12.1 | 76.9 / 21.6 / 55.2 | 0 % |
| relative E two frequencies | 2.8 / 9.3 | 2.8 / 2.5 / 10.9 | 100 % | 4.3 / 8.6 | 12.5 / 4.2 / 21.5 | 98 % |
| relative C two frequencies | 4.0 / 7.3 | 4.3 / 3.1 / 13.5 | 100 % | 5.3 / 12.4 | 10.8 / 8.1 / 24.0 | 90 % |
| relative GE two frequencies | 2.6 / 7.7 | 2.8 / 3.0 / 10.1 | 100 % | 4.7 / 7.8 | 4.0 / 4.1 / 16.4 | 100 % |
| relative GREC two frequencies | 2.4 / 3.7 | 3.2 / 3.1 / 9.6 | 100 % | 4.6 / 8.6 | 6.9 / 5.3 / 14.8 | 93 % |
| relative G one frequency | 3.7 / 8.3 | 8.2 / 10.7 / 37.4 | 79 % | 4.5 / 13.3 | 55.7 / 39.1 / 65.7 | 74 % |
| relative GE one frequency | 3.6 / 8.2 | 7.4 / 11.7 / 31.9 | 93 % | 4.3 / 14.9 | 43.6 / 31.7 / 69.7 | 76 % |
| relative GREC one frequency | 3.4 / 8.2 | 4.1 / 10.8 / 23.3 | 100 % | 4.2 / 13.3 | 42.9 / 28.9 / 56.8 | 76 % |

| Baselines | as if moving: median H / U | RMS E / N / U | fixed | epochs with a position | beyond 5 sigma |
|---|---:|---:|---:|---:|---:|
| relative G two frequencies | 17.1 / 28.2 | 26.5 / 24.5 / 60.1 | 97 % | 100.0 % | 0.1 % |
| relative R two frequencies | 233 / 420 | 396 / 392 / 972 | 0 % | 90.1 % | 0.4 % |
| relative E two frequencies | 22.5 / 48.6 | 57.7 / 54.2 / 172 | 95 % | 99.8 % | 0.3 % |
| relative C two frequencies | 29.5 / 34.4 | 136 / 231 / 216 | 94 % | 97.7 % | 0.1 % |
| relative GE two frequencies | 10.9 / 23.8 | 30.3 / 20.4 / 42.8 | 98 % | 100.0 % | 0.3 % |
| relative GREC two frequencies | 9.2 / 17.3 | 13.9 / 11.9 / 35.6 | 98 % | 100.0 % | 0.4 % |
| relative G one frequency | 34.2 / 57.5 | 90.5 / 135 / 239 | 78 % | 100.0 % | 2.4 % |
| relative GE one frequency | 21.1 / 33.4 | 49.2 / 50.5 / 148 | 82 % | 100.0 % | 1.7 % |
| relative GREC one frequency | 12.7 / 27.8 | 35.9 / 45.1 / 99.2 | 83 % | 100.0 % | 2.4 % |

### Position from the code alone, every 30 s

| Position from the code | as if moving: median H / U | RMS E / N / U | epochs with a position | beyond 5 sigma |
|---|---:|---:|---:|---:|
| spp G one frequency | 1305 / 3342 | 799 / 1791 / 3496 | 100.0 % | 1.6 % |
| spp G two frequencies | 815 / 1528 | 582 / 621 / 1705 | 100.0 % | 0.0 % |
| spp R one frequency | 3936 / 6870 | 2753 / 3124 / 7600 | 99.4 % | 0.0 % |
| spp R two frequencies | 5350 / 8207 | 4317 / 3871 / 9267 | 96.6 % | 0.0 % |
| spp E one frequency | 1367 / 3126 | 817 / 1757 / 3420 | 100.0 % | 0.5 % |
| spp E two frequencies | 656 / 1280 | 778 / 901 / 1722 | 96.6 % | 0.0 % |
| spp C one frequency | 1364 / 3266 | 891 / 1991 / 3614 | 99.9 % | 0.6 % |
| spp C two frequencies | 1494 / 2818 | 1122 / 1193 / 2980 | 99.9 % | 0.0 % |
| spp GE one frequency | 1246 / 3042 | 738 / 1737 / 3292 | 100.0 % | 8.1 % |
| spp GE two frequencies | 541 / 1153 | 384 / 388 / 1208 | 100.0 % | 0.0 % |
| spp GREC one frequency | 1165 / 2971 | 723 / 1765 / 3295 | 100.0 % | 13.1 % |
| spp GREC two frequencies | 568 / 1192 | 405 / 421 / 1248 | 100.0 % | 0.0 % |

## What the table shows

* **More constellations help most where data are short.** In 24 hours GPS alone is as good as four constellations. In one hour the median height error
  falls from 13 to 7 mm, and as if moving from 19 to 13 mm.
* **No session with integer ambiguities of two or more constellations is wrong**: of 72 (`ppp`) and 70 to 71 (`ppp-uc`) fixed sessions none is off by
  more than 3 cm horizontally or 10 cm in height, and none of the 81 of the baselines with two frequencies (`GE`, `GREC`). With Galileo or BeiDou alone up to 2 of about 60 are.
* **The products matter little**: CODE and Wuhan give the same accuracy with GPS and Galileo.
* `ppp` and `ppp-uc` agree to about a millimetre for stations at rest. As if moving, compare `ppp-uc` with `ppp GE fixed, not smoothed`: both 30 to 40 mm. The smoother
  brings this down to 8 and 15 mm.
* The daily baselines have offsets of some millimetres that are the same for every constellation (GRAC-GRAS 4 / 2 / 9 mm, ARHT-MCM4 16 to 24 mm in height). They belong to the
  antennas and to the reference coordinates, not to the engines.

## Weak spots

* **GPS L1/L5**: too few satellites send L5. Only 59 % of the one-hour sessions are fixed.
* **One constellation as if moving**: with four or five satellites the geometry fails for some time. The first run of this study found positions that were wrong by kilometres then;
  this is corrected. Now 10 % of the epochs have no position with GLONASS alone. With Galileo alone it is 5 %, all of them at BREW.
* **BREW**, where L5, E5a and B2a are received from only four of ten satellites, causes most of the large RMS values of `E`, `L1/L5` and `B1C/B2a`. Without it the RMS of `ppp E fixed` as if
  moving is 9 / 9 / 27 mm instead of 117 / 54 / 414 mm. The rows with E5b instead of E5a do not have the problem.
* **The uncombined engine in the first hour of a disturbed day.** It has no smoother, and slips every few epochs keep it from converging. After the change of the slip detector it takes longer on two of the 24 station-days, see the next section.
* **Integers of the uncombined engine with GPS alone, static**: at DGAR on 2026-01-21 the last epoch is fixed to wrong integers, and with `fix_final=True` the daily position is off by 22 mm in east. With Galileo in addition the
  error is 15 mm on this day.
* **Baselines with one frequency** beyond 20 km near the equator (KOUG-KOUR) often fix wrong integers: with GPS alone four of the five sessions that were fixed. The ionosphere differs too much between the ends.
* **GLONASS alone is never fixed in baselines.** The biases between receivers of different make are calibrated with the other constellations.
* **Position from the code with one frequency**: the standard deviation is too optimistic (up to 13 % of the epochs beyond five sigma). The broadcast model leaves half of the ionospheric delay, an
  error that all satellites share, but the standard deviation treats the errors as independent.

## Compared with the table before

This is the first table that belongs to a release; there is none for 0.8.0. Two tables were made during the development. The last one, of 2026-12-27 and 28, has the same values as this one in all 4038 solutions. What follows compares it with the one before.

On 2026-12-28 the detector for cycle slips in PPP changed ([study](../cycle_slips/README.md#geomagnetic-storms)); it had been developed with other station-days. The table was computed before (commit 01239ca) and after, with
no other difference. Of the 3120 solutions of PPP the same 19 have no result.

This table had shown the reason for the change: at KIR0 on 2026-01-21 a slip of E5a stayed unseen, and with Galileo alone, as if moving, the first five hours were wrong by 10 to 25 cm while the solution claimed 5 cm. The RMS of this day falls
from 133 to 16 mm (3D). The epochs beyond five sigma of `E` (0.8 %) and `C` (0.2 %) were of this kind and are gone.

* **Daily static positions** of `ppp` change by 0.2 mm (median, 3D), on 95 % of the days by less than 2 mm and at most by 5.6 mm. Those of `ppp-uc` change by 0.6 mm (median), one of them by 22 mm.
* **As if moving** the result gets better on disturbed days and stays the same on the others. The median error (3D) falls from 144 to 112 mm with GLONASS alone, from 30 to 27 mm with Galileo and from 26 to 24 mm with GPS (float). With two and more
  constellations it does not change.

These rows changed by more than 5 % and 1 mm (RMS over all stations and days, `matrix.py compare`):

| row | | | before [mm] | after [mm] | better / worse |
|---|---|---|---:|---:|---:|
| ppp R float | static 1 h | horizontal | 66.1 | 72.8 | 14 / 10 |
| ppp R float | static 1 h | up | 154.1 | 200.0 | 11 / 15 |
| ppp C float | as if moving | horizontal | 37.5 | 23.5 | 12 / 5 |
| ppp C float | as if moving | up | 41.3 | 36.6 | 15 / 6 |
| ppp G fixed | as if moving | up | 23.5 | 22.3 | 8 / 4 |
| ppp E fixed | static 1 h | horizontal | 19.5 | 21.5 | 7 / 9 |
| ppp C fixed | as if moving | horizontal | 36.0 | 21.5 | 8 / 4 |
| ppp C fixed | as if moving | up | 40.2 | 35.7 | 11 / 8 |
| ppp E E1/E5b fixed | static 1 h | horizontal | 23.0 | 21.0 | 13 / 7 |
| ppp E E1/E5b fixed | static 1 h | up | 42.2 | 38.8 | 13 / 13 |
| ppp C B1C/B2a fixed | static 1 h | horizontal | 80.9 | 90.6 | 11 / 13 |
| ppp C B1C/B2a fixed | static 1 h | up | 57.9 | 61.5 | 14 / 14 |
| ppp-uc G three frequencies fixed | static 24 h | horizontal | 4.3 | 6.3 | 3 / 9 |
| ppp-uc G three frequencies fixed | as if moving | horizontal | 45.0 | 38.3 | 8 / 3 |
| ppp-uc G three frequencies fixed | as if moving | up | 68.0 | 73.4 | 6 / 9 |
| ppp-uc E three frequencies fixed | static 1 h | horizontal | 18.3 | 19.4 | 9 / 10 |
| ppp-uc E three frequencies fixed | static 1 h | up | 52.5 | 41.1 | 12 / 14 |

What became worse:

* `ppp-uc G`, static: DGAR on 2026-01-21, 3 to 22 mm, a wrong fix at the last epoch. The epochs before it are within 4 mm in east, and with `fix_final=False` (the default) the error in east is 4 mm. Without this day the row does not change.
* `ppp-uc`, as if moving: ACRG on 2026-01-21 (GPS alone 80 to 192 mm, GPS and Galileo 55 to 86 mm) and KIR0 on the same day with BeiDou alone (82 to 256 mm). At ACRG the difference comes from the first half hour after midnight, at KIR0 from
  the first hour, while the filter converges and some satellites slip at nearly every epoch; later the two solutions agree at ACRG, and at KIR0 the new one is better.
* `ppp R`, one hour: one session at GUAM (0.5 to 1.0 m). The median falls.
* `ppp C B1C/B2a`, one hour: one session at BREW (0.5 to 0.6 m).
* `ppp E`, one hour: more sessions are fixed (91 instead of 85 %); the number of wrong ones stays one.
* `ppp G L1/L5`, as if moving: the median of the height grows from 36 to 41 mm, the RMS stays. Ten station-days are worse and six better by more than 1 mm.

No setting was changed after this comparison, because the settings must not depend on these data.

**Position from the code.** On 2027-01-01 `spp` got a new test for outliers ([study](../single_point/README.md)), developed with other station-days. No row changes by more than 1 % (RMS over all stations and days). With two frequencies the RMS changes on 11 of 144 station-days, always to the better, by at most 0.12 m. With one
frequency it changes on 40 of 144, 16 times to the better and 24 times to the worse, by at most 0.43 m (Galileo at GUAM on 2026-04-08): the delay that the broadcast model leaves is sometimes taken for an outlier. The gain of the new test, a wrong code among few satellites, hardly occurs in these data.
