# How accurate is every engine, with every constellation and signal?

The other studies answer single questions, each with its own stations and days, so their numbers
cannot be compared with each other. Here every engine works on the same data. The table is made again
before every release and compared with the one before; a change that nobody intended shows up.

```bash
python matrix.py run --out raw --jobs 4                      # some hours; continues where it was stopped
python matrix.py table raw --json results/0.9.0.json         # the table, and the numbers of all solutions
python matrix.py compare results/0.8.0.json results/0.9.0.json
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

Version 0.9.0 in development (commit 01239ca), computed on 2026-12-27; all numbers in `results/0.9.0-dev.json`. Errors in millimetres:
the median over the stations and days (horizontal / up) and the RMS over all of them (east / north / up). `G` is GPS, `R` GLONASS, `E` Galileo, `C` BeiDou-3. *Fixed* means integer ambiguities.

### PPP, station at rest (24 station-days, 72 sessions of one hour)

| PPP | static 24 h: median H / U | RMS E / N / U | fixed | static 1 h: median H / U | RMS E / N / U | fixed |
|---|---:|---:|---:|---:|---:|---:|
| ppp G float | 3.7 / 3.2 | 4.4 / 2.6 / 6.2 |  | 17.7 / 13.2 | 27.4 / 10.0 / 30.4 |  |
| ppp R float | 4.1 / 4.0 | 4.4 / 2.7 / 6.0 |  | 23.1 / 22.5 | 45.4 / 48.1 / 154 (2 of 72 without result) |  |
| ppp E float | 4.1 / 2.7 | 5.1 / 2.7 / 10.1 |  | 27.0 / 15.3 | 36.0 / 16.1 / 67.4 (4 of 72 without result) |  |
| ppp C float | 5.3 / 6.6 | 5.3 / 4.0 / 8.6 |  | 26.1 / 21.4 | 39.9 / 14.1 / 42.8 |  |
| ppp GE float | 3.4 / 2.4 | 4.2 / 2.5 / 5.2 |  | 14.7 / 12.2 | 19.2 / 8.5 / 25.3 |  |
| ppp GREC float | 3.4 / 2.0 | 3.8 / 2.5 / 4.6 |  | 11.0 / 6.9 | 13.4 / 6.5 / 17.2 |  |
| ppp G fixed | 2.2 / 3.1 | 2.9 / 2.5 / 5.0 | 100 % | 5.2 / 12.4 | 5.2 / 4.5 / 17.4 | 100 % |
| ppp E fixed | 2.8 / 2.1 | 3.4 / 2.3 / 7.4 | 100 % | 7.0 / 14.1 | 17.4 / 8.9 / 40.2 (4 of 72 without result) | 85 % |
| ppp C fixed | 4.2 / 5.7 | 4.4 / 4.2 / 8.3 | 100 % | 9.7 / 15.7 | 11.8 / 9.7 / 37.5 | 82 % |
| ppp GE fixed | 2.0 / 2.4 | 2.8 / 2.3 / 4.2 | 100 % | 4.7 / 8.5 | 4.8 / 4.2 / 14.2 | 100 % |
| ppp GEC fixed | 2.3 / 2.6 | 3.0 / 2.5 / 4.1 | 100 % | 4.4 / 7.1 | 4.6 / 4.3 / 12.2 | 100 % |
| ppp GREC fixed | 2.3 / 2.4 | 3.0 / 2.4 / 3.9 | 100 % | 4.4 / 6.5 | 4.6 / 4.3 / 11.3 | 100 % |
| ppp G L1/L5 fixed | 3.0 / 5.3 | 3.1 / 2.4 / 10.4 | 88 % | 12.8 / 26.8 | 78.8 / 34.0 / 73.5 (3 of 72 without result) | 55 % |
| ppp E E1/E5b fixed | 2.7 / 2.5 | 2.9 / 2.4 / 4.5 | 100 % | 7.1 / 13.8 | 20.6 / 10.3 / 42.2 | 81 % |
| ppp C B1C/B2a fixed | 3.3 / 4.8 | 3.5 / 2.8 / 8.6 | 100 % | 10.1 / 14.3 | 63.8 / 49.8 / 57.9 (2 of 72 without result) | 81 % |
| ppp GE float, CODE | 2.6 / 2.0 | 2.2 / 2.6 / 4.0 |  | 14.2 / 11.7 | 19.6 / 8.0 / 24.5 |  |
| ppp GE fixed, not smoothed | 2.0 / 2.4 | 2.8 / 2.3 / 4.2 | 100 % | 4.7 / 8.5 | 4.8 / 4.2 / 14.2 | 100 % |
| ppp GE fixed, CODE | 2.1 / 2.4 | 2.2 / 2.5 / 3.7 | 100 % | 3.6 / 7.7 | 4.1 / 4.4 / 11.9 | 100 % |
| ppp-uc G three frequencies fixed | 2.7 / 2.8 | 3.6 / 2.4 / 5.0 | 100 % | 5.1 / 12.9 | 16.0 / 6.9 / 20.6 | 86 % |
| ppp-uc E three frequencies fixed | 3.2 / 3.3 | 3.5 / 2.4 / 6.2 | 100 % | 5.6 / 13.4 | 15.1 / 10.4 / 52.5 (4 of 72 without result) | 85 % |
| ppp-uc C three frequencies fixed | 3.8 / 5.7 | 3.8 / 3.0 / 10.0 | 100 % | 8.9 / 13.1 | 18.7 / 9.3 / 36.9 | 75 % |
| ppp-uc GE three frequencies fixed | 2.8 / 2.8 | 4.3 / 2.4 / 5.3 | 100 % | 4.4 / 8.1 | 8.7 / 5.5 / 12.5 | 97 % |
| ppp-uc GEC three frequencies fixed | 2.9 / 2.3 | 3.8 / 2.4 / 5.6 | 100 % | 4.3 / 7.9 | 8.2 / 5.2 / 11.9 | 99 % |
| ppp-uc GE two frequencies fixed | 2.9 / 1.6 | 3.4 / 2.3 / 4.4 | 96 % | 4.4 / 5.9 | 8.2 / 5.1 / 12.6 | 99 % |
| ppp-uc GE three frequencies float | 3.5 / 3.1 | 4.4 / 2.6 / 5.4 |  | 14.5 / 9.3 | 19.7 / 8.4 / 24.1 |  |
| ppp-uc GE one frequency | 26.4 / 18.5 | 31.5 / 30.4 / 29.1 |  | 86.1 / 54.7 | 106 / 73.3 / 81.0 |  |

### PPP, a new position every 30 s

| PPP | as if moving: median H / U | RMS E / N / U | fixed | epochs with a position | beyond 5 sigma |
|---|---:|---:|---:|---:|---:|
| ppp G float | 12.7 / 21.7 | 10.1 / 9.5 / 25.5 |  | 100.0 % | 0.0 % |
| ppp R float | 85.7 / 110 | 333 / 270 / 418 |  | 89.6 % | 0.4 % |
| ppp E float | 13.8 / 24.4 | 120 / 54.5 / 414 |  | 95.0 % | 0.8 % |
| ppp C float | 18.0 / 31.0 | 26.2 / 26.7 / 41.3 |  | 99.9 % | 0.2 % |
| ppp GE float | 9.5 / 15.9 | 7.9 / 7.5 / 19.9 |  | 100.0 % | 0.0 % |
| ppp GREC float | 8.0 / 13.9 | 7.3 / 7.1 / 17.3 |  | 100.0 % | 0.1 % |
| ppp G fixed | 10.4 / 20.4 | 7.8 / 8.5 / 23.5 | 100 % | 100.0 % | 0.0 % |
| ppp E fixed | 11.8 / 24.4 | 119 / 54.2 / 414 | 91 % | 95.0 % | 0.8 % |
| ppp C fixed | 15.0 / 27.2 | 24.6 / 26.3 / 40.2 | 99 % | 99.9 % | 0.2 % |
| ppp GE fixed | 8.0 / 15.3 | 6.9 / 7.0 / 18.8 | 100 % | 100.0 % | 0.0 % |
| ppp GEC fixed | 7.4 / 14.2 | 6.7 / 6.7 / 17.2 | 100 % | 100.0 % | 0.1 % |
| ppp GREC fixed | 7.2 / 13.6 | 6.6 / 6.6 / 16.6 | 100 % | 100.0 % | 0.1 % |
| ppp G L1/L5 fixed | 20.2 / 36.4 | 157 / 289 / 479 | 80 % | 93.9 % | 1.7 % |
| ppp E E1/E5b fixed | 11.4 / 22.8 | 9.0 / 8.7 / 26.3 | 100 % | 100.0 % | 0.0 % |
| ppp C B1C/B2a fixed | 14.1 / 28.0 | 78.6 / 111 / 135 | 93 % | 95.5 % | 0.3 % |
| ppp GE float, CODE | 8.8 / 14.3 | 7.3 / 7.6 / 19.2 |  | 100.0 % | 0.1 % |
| ppp GE fixed, not smoothed | 32.2 / 39.2 | 28.7 / 19.4 / 48.3 | 99 % | 100.0 % | 0.1 % |
| ppp GE fixed, CODE | 7.9 / 13.2 | 6.7 / 7.2 / 18.1 | 100 % | 100.0 % | 0.1 % |
| ppp-uc G three frequencies fixed | 37.7 / 55.1 | 35.1 / 28.1 / 68.0 | 95 % | 100.0 % | 0.2 % |
| ppp-uc E three frequencies fixed | 41.4 / 64.2 | 131 / 79.1 / 378 | 87 % | 95.0 % | 0.5 % |
| ppp-uc C three frequencies fixed | 90.0 / 134 | 88.5 / 68.3 / 178 | 92 % | 99.9 % | 0.3 % |
| ppp-uc GE three frequencies fixed | 30.2 / 41.9 | 27.2 / 19.6 / 48.1 | 98 % | 100.0 % | 0.2 % |
| ppp-uc GEC three frequencies fixed | 27.8 / 37.9 | 25.7 / 20.9 / 46.7 | 99 % | 100.0 % | 0.2 % |
| ppp-uc GE two frequencies fixed | 32.5 / 41.4 | 28.5 / 19.5 / 48.8 | 99 % | 100.0 % | 0.1 % |
| ppp-uc GE three frequencies float | 35.1 / 44.2 | 30.3 / 21.0 / 50.5 |  | 100.0 % | 0.2 % |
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
| spp G one frequency | 1321 / 3257 | 800 / 1801 / 3488 | 100.0 % | 1.5 % |
| spp G two frequencies | 815 / 1528 | 582 / 621 / 1705 | 100.0 % | 0.0 % |
| spp R one frequency | 3911 / 6865 | 2743 / 3122 / 7565 | 99.4 % | 0.0 % |
| spp R two frequencies | 5350 / 8207 | 4318 / 3871 / 9270 | 96.6 % | 0.0 % |
| spp E one frequency | 1367 / 3098 | 814 / 1756 / 3385 | 100.0 % | 0.5 % |
| spp E two frequencies | 656 / 1280 | 778 / 901 / 1722 | 96.6 % | 0.0 % |
| spp C one frequency | 1364 / 3266 | 891 / 1991 / 3615 | 99.9 % | 0.6 % |
| spp C two frequencies | 1512 / 2818 | 1124 / 1196 / 2990 | 99.9 % | 0.0 % |
| spp GE one frequency | 1246 / 3061 | 740 / 1740 / 3298 | 100.0 % | 8.1 % |
| spp GE two frequencies | 541 / 1153 | 384 / 388 / 1208 | 100.0 % | 0.0 % |
| spp GREC one frequency | 1168 / 2955 | 723 / 1767 / 3296 | 100.0 % | 12.9 % |
| spp GREC two frequencies | 568 / 1192 | 405 / 421 / 1248 | 100.0 % | 0.0 % |

## What the table shows

* **More constellations help most where data are short.** In 24 hours GPS alone is as good as four constellations. In one hour the median height error
  falls from 12 to 7 mm, and as if moving from 20 to 14 mm.
* **No session with integer ambiguities of two or more constellations is wrong**: of 72 (`ppp`) and 70 to 71 (`ppp-uc`) fixed sessions none is off by
  more than 3 cm horizontally or 10 cm in height, and none of the 81 of the baselines with two frequencies (`GE`, `GREC`). With Galileo or BeiDou alone up to 2 of about 58 are.
* **The products matter little**: CODE and Wuhan give the same accuracy with GPS and Galileo.
* `ppp` and `ppp-uc` agree to about a millimetre for stations at rest. As if moving, compare `ppp-uc` with `ppp GE fixed, not smoothed`: both 30 to 40 mm. The smoother
  brings this down to 8 and 15 mm.
* The daily baselines have offsets of some millimetres that are the same for every constellation (GRAC-GRAS 4 / 2 / 9 mm, ARHT-MCM4 16 to 24 mm in height). They belong to the
  antennas and to the reference coordinates, not to the engines.

## Weak spots

* **GPS L1/L5**: too few satellites send L5. Only 55 % of the one-hour sessions are fixed.
* **One constellation as if moving**: with four or five satellites the geometry fails for some time. The first run of this study found positions that were wrong by kilometres then;
  this is corrected. Now 10 % of the epochs have no position with GLONASS alone. With Galileo alone it is 5 %, all of them at BREW.
* **BREW**, where L5, E5a and B2a are received from only four of ten satellites, causes most of the large RMS values of `E`, `L1/L5` and `B1C/B2a`. Without it the RMS of `ppp E fixed` as if
  moving is 23 / 11 / 32 mm instead of 119 / 54 / 414 mm. The rows with E5b instead of E5a do not have the problem.
* **A slip of one cycle can stay unseen if the ionosphere is very restless.** At KIR0 on 2026-01-21 the difference of the two frequencies jumps by up to 30 cm every 30 s. A slip of E5a
  (25 cm) at 04:28 was not found, and the first five hours of the Galileo solution are wrong by 10 to 25 cm while the solution claims 5 cm. The combination of Melbourne and Wübbena shows the slip, but the detector
  ignores steps below 1.8 cycles there. With GPS and Galileo together the effect is not visible. The detector `ionosphere-free`, an option of PPP, finds such slips
  ([study](../cycle_slips/README.md#geomagnetic-storms)); the table is computed with the default detector.
* **Baselines with one frequency** beyond 20 km near the equator (KOUG-KOUR) often fix wrong integers: with GPS alone four of the five sessions that were fixed. The ionosphere differs too much between the ends.
* **GLONASS alone is never fixed in baselines.** The biases between receivers of different make are calibrated with the other constellations.
* **Position from the code with one frequency**: the standard deviation is too optimistic (up to 13 % of the epochs beyond five sigma). The broadcast model leaves half of the ionospheric delay, an
  error that all satellites share, but the standard deviation treats the errors as independent.
