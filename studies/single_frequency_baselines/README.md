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

## The ionosphere map

The same sessions without the map (`--variant nomap`):

| length | RMS after 2 h, without / with the map [mm] | fixed epochs more than 5 cm off, without / with |
|---|---:|---:|
| up to 3 km | 2 / 5 / 9 - 2 / 7 / 8 | 14 / 17 |
| 3 to 10 km | 8 / 7 / 11 - 4 / 5 / 11 | 0 / 0 |
| 11 km | 11 / 7 / 16 - 5 / 4 / 15 | 0 / 0 |
| 19 to 24 km | 56 / 35 / 82 - 52 / 30 / 81 | 1457 / 510 |

The map does not make the fix faster. It removes the systematic part: a uniform ionosphere shortens a baseline with one frequency by about 0.05 ppm
per TECU ([section 18.4 of the theory book](../../theory/18-baselines.md)). At PASA - SCOA (22 km, nearly east - west) the RMS of the
fixed epochs in east fell from 35 to 13 mm.

## Low-cost receivers

`results/low_cost.txt`, 104 sessions. Nine of the 13 station days (BX06, BX08, BX09, BX15, BX22) end at 2 to 9 mm in east and north and 5 to
39 mm in height; processed as if they moved, 54 to 85 % of their epochs are fixed, and none of these is more than 5 cm off. It takes longer than with geodetic antennas: 62 to
100 % of the sessions are fixed after one hour.

Two receivers have a poor view of the sky, with 7.5 satellites on average instead of 11. BX05 (2 km) is fixed late and in 21 to 36 % of the epochs only. **BX17
is practically never fixed**: 7 % of its observations are flagged as loss of lock, and even its baselines of whole days with two frequencies differ by 6 cm
between the two days. These of the other receivers that were compared (BX05, BX09, BX22) agree within 6 mm.

## Cycle slips

One slip of a whole cycle was put into the rover every 2.5 minutes, at six baselines (four hours, 30 s): found at 455 of 455 places in static and
452 of 455 in kinematic mode. The three that were missed belong to the pair with the fewest satellites (9). Half cycles were found at 444
and 289 of 455 places; those that are missed usually keep the solution from being fixed. Between IENG and TORI the detector found 80 jumps where the processing with two frequencies has 8. They are real: at the two satellites with the most
jumps all are whole cycles (-0.95, -16.97, 3.98 ...). Nearly all happen below 15 degrees while the second frequency is not tracked, so that
the processing with two frequencies does not use these observations at all.

## How the settings were chosen

With nine other pairs (HERS - HERT 0.1 km ... KOUG - KOUR 25 km) on 2024-04-09 and 2025-11-27 and eight other low-cost receivers on
2021-03-10. A small assumed size of the ionosphere (`iono_sigma_ppm`) gives an earlier fix, a large one fewer wrong integers; 1.5 ppm with the map is
a compromise between 1 and 3 ppm. Other weights of the code, an elevation mask of 15 degrees, the other
acceptance tests of the integers, BeiDou in addition, and leaving out observations that are flagged as possible half cycles did not
improve the result.

## Repeat it

```
python validate.py --day 2025-03-20 2026-06-15 --jobs 4                       # results/one_frequency.txt
python validate.py --day 2025-03-20 2026-06-15 --variant nomap --jobs 4       # one_frequency_without_map.txt
python validate.py --day 2021-03-19 2021-03-24 --low-cost --jobs 4            # results/low_cost.txt
python validate.py --development --day 2024-04-09 2025-11-27 --variant nomap --ppm 3 --every 6 --jobs 4
```

About 300 MB of data are downloaded.
