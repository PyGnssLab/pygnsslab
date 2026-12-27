# Precise point positioning with one frequency

How accurate is `UCPPPConfig.single` (`pygnsslab ppp-uc --frequencies 1`), the PPP for
receivers that observe L1 and E1 only?

## Method

The ionospheric delay cannot be eliminated with one frequency. It is taken from the global
ionosphere map of CODE, and the difference to the map is estimated for every satellite as a
Gauss-Markov process, together with an offset of the vertical electron content that all
satellites share. The delay enters code and phase with opposite signs, so that the
data correct the map. Cycle slips are found by comparing the change of the phases between
two epochs with the change of the geometry over all satellites.

## Accuracy with geodetic receivers

`validate.py` removes everything but L1 and E1 from the files of eight stations and compares
with the daily coordinates of CODE. The settings had been chosen on six other stations (POTS,
NKLG, KOUR, REYK, HARB, WTZR) and other days (2024-10-15, 2026-11-16). RMS of 16 station days
[mm]:

| | east | north | up |
|---|---:|---:|---:|
| static, 24 h | 24 | 25 | 61 |
| static, 3 h (128 sessions) | 41 | 31 | 66 |
| static, 1 h (128 sessions) | 134 | 60 | 107 |
| as if moving, every epoch after the first hour | 59 | 60 | 131 |
| code alone with the same map and code biases | 468 | 613 | 1501 |

Without the map, from the difference of code and phase alone (`--no-map`):

| | east | north | up |
|---|---:|---:|---:|
| static, 24 h | 25 | 25 | 93 |
| static, 3 h | 46 | 32 | 107 |
| static, 1 h | 106 | 61 | 99 |
| as if moving | 91 | 92 | 241 |

The map reduces the error of the height by a third in 24 hours and by 43 % in kinematic mode; one
hour is too short in either case for better than a decimetre.

## What limits a whole day

Some offsets stay the same on both days: at SUTM north is 4 to 5 cm and the height 13 to 14 cm off, at KIRU
east and north are about 5 cm off. The horizontal ones appear with GPS and with Galileo alone, with
and without the map. `code_errors.py` replaces the code by one without multipath and antenna effects
(derived from the phases of two frequencies) and leaves everything else unchanged. GPS, 2023-09-15,
with the map, east / north / up [mm]:

| | observed code | code without these errors |
|---|---:|---:|
| SUTM | 18 / -39 / -143 | 3 / -6 / -8 |
| KIRU | 43 / -45 / -30 | 12 / -1 / 26 |
| MATE | -52 / 10 / 17 | -44 / 4 / -58 |
| HOB2 | 27 / 20 / 20 | 7 / 3 / 32 |

So the horizontal offsets are caused by errors of the code that depend on the direction of the satellite
(the multipath of the site, the antenna) and do not average out over a day. With one frequency they enter the
position because the code is needed at all times to separate the ionosphere. More data of the
same kind do not help. Without the map the height remains 2 to 3 dm off in this test even with the better code
(GPS only); this part comes from the ionosphere.

## Low-cost receivers

`low_cost.py` uses open data of five u-blox ZED-F9P receivers with patch antennas in Wrocław (Marut 2022,
[Zenodo 6488497](https://doi.org/10.5281/zenodo.6488497), CC BY 4.0), only L1 and E1 of them. The positions
to compare with are the fixed 24-hour baselines of the same data with two frequencies to the EPN
station WROC (2 to 11 km). The operational CODE products of these days contain
no Galileo satellites, so that these are GPS L1 solutions. RMS of ten
station days [mm]:

| | east | north | up |
|---|---:|---:|---:|
| static, 24 h | 74 | 76 | 138 |
| static, 3 h (76 sessions) | 168 | 111 | 222 |
| as if moving, every epoch after the first hour | 264 | 279 | 479 |
| code alone with the same map and code biases | 519 | 728 | 1557 |

A larger standard deviation of the code (`code_sigma=1.0` instead of 0.3 m), which fits the noise of such an antenna better,
changes little: 87 / 76 / 133, 147 / 115 / 234 and 275 / 281 / 461 mm.

These data also uncovered an error in the first version of the slip detection: with few satellites it took out
the wrong ones, the rest agreed by chance on a wrong position, and the kinematic solutions were off by up to
165 m. No geodetic receiver had shown this. The search now looks for the smallest group of satellites that
explains the contradiction, and starts all ambiguities anew if none does
(`preprocess.cycle_slip.time_difference_slips`).

## The settings do not matter much

On the six stations and 2026-11-16, with correlation times of 20 minutes, 1 hour and 3 hours, a code error
of 0.5 instead of 0.3 m, and a zenith delay that is free to move, the 24-hour heights changed
between 75 and 81 mm RMS and the kinematic heights between 155 and 182 mm. The defaults are not
tuned to the last millimetre.

Two things that one would expect to matter do not: the mapping function that belongs to the CODE maps (506.7 km,
0.9782; slant delays 4 to 7 % smaller below 30 degrees) instead of the plain single layer, and maps that are not rotated
with the Sun between two epochs. The estimated difference to the map absorbs both (kinematic, 2024-10-15, one epoch per
minute: 99 / 82 / 228 mm with the defaults, 99 / 87 / 231 and 116 / 84 / 233 mm with these changes).

## Repeat it

```
python validate.py 2023-09-15 2025-03-15 --jobs 4
python validate.py 2023-09-15 2025-03-15 --jobs 4 --no-map
python low_cost.py --jobs 4
python low_cost.py --jobs 4 --code-sigma 1.0
python code_errors.py --jobs 4
```
