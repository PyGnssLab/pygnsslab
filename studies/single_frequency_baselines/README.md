# Baselines with one frequency

How long does it take until the ambiguities of a baseline are fixed if both receivers observe L1 and E1 only, how accurate is the result
then, and up to which length can it be trusted? (`RelativeConfig.single`, `pygnsslab relative --frequencies 1`)

## Method

* **Pairs of permanent stations** of the public archive with everything but L1 and E1 left out: 15 pairs from 84 m to 24 km on
  2025-03-20 and 2026-06-15, among them two on tropical islands (FAA1 - THTI, GUAM - GUUG).
* **Low-cost receivers** (u-blox ZED-F9P with patch antennas on roofs in Wrocław, Zenodo
  [6488497](https://doi.org/10.5281/zenodo.6488497), CC BY 4.0), seven receivers on 2021-03-19 and 2021-03-24, 2 to 10 km from the EPN station WROC.
* Sessions of two hours, one every three hours, start without any information; each is processed as static and as if the rover moved.
* Compared with the static baseline of the whole day with *two* frequencies. For the permanent stations these agree with
  the coordinates of CODE or the EPN within 1.8 / 3.2 / 4.9 mm (RMS east / north / up).
* The settings had been chosen with other pairs, receivers and days (see below).

## Permanent stations

224 sessions, broadcast orbits, ionosphere map of CODE:

| length | sessions | static: fixed after 5 / 10 / 20 / 60 min [%] | RMS after 2 h, east / north / up [mm] | as if moving: epochs fixed | first fix (median) | RMS of the fixed epochs [mm] | fixed and more than 5 cm off (horizontal) |
|---|---:|---:|---:|---:|---:|---:|---:|
| up to 3 km | 80 | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 98 % | 1 min | 3 / 8 / 11 | 17 epochs, all in Tahiti |
| 3 to 10 km | 56 | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 93 % | 9 min | 6 / 7 / 17 | 0 |
| 11 km | 8 | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 86 % | 15 min | 9 / 9 / 26 | 0 |
| 19 to 24 km | 80 | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 45 % | 55 min | 13 / 24 / 48 | 510 epochs |

* **Up to about 10 km** all sessions are fixed after one hour, nearly all after 20 minutes, and end at 2 to 11 mm (RMS).
* **Beyond some 15 km it cannot be trusted blindly.** The sessions are fixed within one to two hours, but one in ten of them is more
  than 3 cm off. At the four pairs of middle latitudes the RMS after two hours is 13 / 15 / 44 mm; at Guam it reached
  17 / 9 / 23 cm on one day.
* **Near the magnetic equator** the limit is much lower: 2.5 km in Tahiti gave errors of 2 cm, 19 km in Guam wrong integers.

## Compared with two frequencies

The same sessions with L1 and L2, E1 and E5a (`--variant two`, the default settings with GPS and Galileo):

| length | static: fixed after 5 / 10 / 20 / 60 min, one - two frequencies [%] | RMS after 2 h, one - two [mm] | as if moving: epochs fixed, one - two | RMS of the fixed epochs, one - two [mm] |
|---|---:|---:|---:|---:|
| up to 3 km | 94 / 96 / 99 / 100 - 94 / 94 / 98 / 100 | 2 / 7 / 8 - 2 / 3 / 5 | 98 - 98 % | 3 / 8 / 11 - 4 / 6 / 11 |
| 3 to 10 km | 34 / 88 / 100 / 100 - 98 / 98 / 100 / 100 | 4 / 5 / 11 - 2 / 2 / 7 | 93 - 97 % | 6 / 7 / 17 - 5 / 6 / 15 |
| 11 km | 0 / 25 / 100 / 100 - 75 / 100 / 100 / 100 | 5 / 4 / 15 - 3 / 1 / 13 | 86 - 95 % | 9 / 9 / 26 - 6 / 6 / 20 |
| 19 to 24 km | 0 / 0 / 0 / 80 - 5 / 31 / 59 / 89 | 52 / 30 / 81 - 4 / 7 / 19 | 45 - 76 % | 13 / 24 / 48 - 9 / 11 / 31 |

Up to 10 km the second frequency saves some minutes and makes a static position of two hours one and a half to two times more accurate; for a moving receiver
the difference is small. At 20 km it decides whether the result can be trusted. (The comparison favours two frequencies a little: the baselines
compared with are computed from the same data with two frequencies.)

## The ionosphere map

The same sessions without the map (`--variant nomap`):

| length | RMS after 2 h, without / with the map [mm] | fixed epochs more than 5 cm off, without / with |
|---|---:|---:|
| up to 3 km | 2 / 5 / 9 - 2 / 7 / 8 | 15 / 17 |
| 3 to 10 km | 8 / 7 / 11 - 4 / 5 / 11 | 0 / 0 |
| 11 km | 11 / 7 / 16 - 5 / 4 / 15 | 0 / 0 |
| 19 to 24 km | 56 / 35 / 82 - 52 / 30 / 81 | 1457 / 510 |

The map does not make the fix faster. It removes the systematic part: a uniform ionosphere shortens a baseline with one frequency by about 0.05 ppm
per TECU ([section 18.4 of the theory book](../../theory/18-baselines.md)). At PASA - SCOA (22 km, nearly east - west) the RMS of the
fixed epochs in east fell from 35 to 13 mm.

## GPS alone

The same sessions with L1 of GPS only (`--variant gps`): at 3 to 10 km 0 / 18 / 59 / 100 % of the sessions are fixed after 5 / 10 / 20 / 60
minutes, instead of 34 / 88 / 100 / 100 % with Galileo; as if moving, 77 instead of 93 % of the epochs, the first one after 26 instead of 9 minutes. The accuracy once the
ambiguities are fixed is nearly the same. So the second constellation saves time.

## Low-cost receivers

`results/low_cost.txt`, 104 sessions. Nine of the 13 station days (BX06, BX08, BX09, BX15, BX22) end at 2 to 9 mm in east and north and 5 to
39 mm in height; processed as if they moved, 54 to 85 % of their epochs are fixed, and none of these is more than 5 cm off. It takes longer than with geodetic antennas: 62 to
100 % of the sessions are fixed after one hour.

Two receivers have a poor view of the sky, with 7.5 satellites on average instead of 11. BX05 (2 km) is fixed late and in 21 to 37 % of the epochs only. **BX17
is practically never fixed**: 7 % of its observations are flagged as loss of lock, and even its baselines of whole days with two frequencies differ by 6 cm
between the two days. These of the other receivers that were compared (BX05, BX09, BX22) agree within 6 mm.

Without BX17, 3 to 10 km, 72 sessions (`results/low_cost_without_BX17.txt`): 34 / 71 / 77 / 94 % are fixed after 5 / 10 / 20 / 60 minutes, 5 / 5 / 25 mm (RMS) after two
hours; as if moving, 66 % of the epochs are fixed, 5 / 6 / 29 mm, none more than 5 cm off.

## Cycle slips

One slip of a whole cycle was put into the rover every 2.5 minutes, at six baselines (four hours, 30 s): found at 455 of 455 places in static and
452 of 455 in kinematic mode. The three that were missed belong to the pair with the fewest satellites (9). Half cycles were found at 444
and 289 of 455 places; those that are missed usually keep the solution from being fixed. Between IENG and TORI the detector found 80 jumps where the processing with two frequencies has 8. They are real: at the two satellites with the most
jumps all are whole cycles (-0.95, -16.97, 3.98 ...). Nearly all happen below 15 degrees while the second frequency is not tracked, so that
the processing with two frequencies does not use these observations at all.

## How the settings were chosen

With nine other pairs (HERS - HERT 0.1 km ... KOUG - KOUR 25 km) on 2024-04-09 and 2025-11-27 and eight other low-cost receivers on
2021-03-10. The most important setting is the assumed size of the ionosphere, `iono_sigma_ppm` (`results/development.txt`, 10 to 15 km, 16 sessions;
the last column 15 to 40 km):

| | static: fixed after 10 / 20 / 60 min [%] | RMS after 2 h, east / north / up [mm] | as if moving: epochs fixed / more than 5 cm off | 15 to 40 km: epochs fixed / more than 5 cm off |
|---|---:|---:|---:|---:|
| 3 ppm, no map (setting for two frequencies) | 0 / 0 / 94 | 16 / 12 / 31 | 42 % / 45 | 0 % / 0 |
| 1.5 ppm, no map | 19 / 75 / 100 | 16 / 16 / 21 | 79 % / 66 | 30 % / 253 |
| 3 ppm, map | 0 / 0 / 100 | 8 / 9 / 23 | 42 % / 3 | 0 % / 0 |
| **1.5 ppm, map** | 25 / 75 / 100 | 6 / 10 / 17 | 81 % / 0 | 38 % / 189 |
| 1 ppm, map | 88 / 88 / 100 | 5 / 11 / 16 | 88 % / 0 | 53 % / 216 |

1 ppm was faster still and not worse here. 1.5 ppm was preferred as the more cautious value, because two days say little about a restless ionosphere;
`--set iono_sigma_ppm=1` or `RelativeConfig.single(iono_sigma_ppm=1.0)` is worth a trial for a few kilometres in a quiet ionosphere. Other weights of the code, an elevation mask of 15 degrees, the other
acceptance tests of the integers, BeiDou in addition, and leaving out observations that are flagged as possible half cycles did not
improve the result.

## Repeat it

```
python validate.py --day 2025-03-20 2026-06-15 --jobs 4                       # results/one_frequency.txt
python validate.py --day 2025-03-20 2026-06-15 --variant nomap --jobs 4       # one_frequency_without_map.txt; also: two, gps
python validate.py --day 2021-03-19 2021-03-24 --low-cost --jobs 4            # results/low_cost.txt
python validate.py --development --day 2024-04-09 2025-11-27 --variant nomap --ppm 3 --every 6 --jobs 4
```

About 300 MB of data are downloaded.
