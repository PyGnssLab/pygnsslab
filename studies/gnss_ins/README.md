# GNSS with an inertial measurement unit

What does an IMU add to RTK and PPP on a vehicle, how much better is the tight than the loose coupling, and how far does it carry without satellites?

## Summary

| 3D error below 10 cm / 50 cm / 1 m, share of all seconds, smoothed | RTK without IMU | RTK + IMU, tight |
|---|---:|---:|
| Austin (development), base station at most 3 km away | 64 / 75 / 82 % | 92 / 100 / 100 % |
| Tokyo (validation), at most 5.7 km | 45 / 63 / 72 % | 74 / 92 / 97 % |
| Nagoya (validation), 7 to 10 km | 3 / 28 / 58 % | 6 / 18 / 65 % |

The IMU closes the gaps and removes the large errors. It does not replace the integers: where they are not found, the errors stay at decimetres, and the stated accuracy is too good.

## Rules

Written on 2026-12-28, before any file of the validation data had been opened.

* **Development**: one drive through Austin, TEX-CUP (2019-05-09, Narula et al., 2020, [doi:10.1109/PLANS46316.2020.9109873](https://doi.org/10.1109/PLANS46316.2020.9109873)).
  All settings were chosen with it, so its numbers are optimistic.
* **Validation**: the six drives of the [Precise Positioning Challenge 2024](https://github.com/taroz/PPC-Dataset) in Tokyo and Nagoya (T. Suzuki, MIT licence).
  They are processed with the default settings of the software. The class of the IMU (ADIS16505-2: `industrial`) comes from its type, not from a test.
* Three things may be taken from the validation data before the results are computed, because the descriptions could be wrong: the layout of the files, the point and frame to which the
  reference belongs (a constant difference, from the fixed epochs of RTK), and the lever arm, estimated from the motion as with TEX-CUP, if the description contradicts itself.
* Every drive is reported, also a bad one. If a drive shows an error in the program, the error is corrected, all drives are computed again, and this page says so.
* Epochs without a position count as misses: the percentages refer to all epochs of the reference.

## Development: Austin (TEX-CUP)

83 minutes and 20 km through Austin, partly between tall buildings, 1 Hz, GPS, GLONASS and Galileo on two frequencies, one Septentrio receiver, base station at most 3.2 km away. The car stands for the first eight minutes.
Two inertial sensors: LORD 3DM-GX5-25 (class `industrial`) and Bosch BMX055 (class `consumer`). Every line contains all 4957 seconds; seconds without a position count as misses.

| | no position [s] | 3D < 10 cm | < 50 cm | < 1 m | horizontal, median | 95 % | largest | fixed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RTK alone, smoothed | 138 | 64.3 % | 75.0 % | 82.4 % | 0.017 m | 0.97 m | 1488 m | 66.6 % |
| RTK + LORD, loose, smoothed | 0 | 75.8 % | 90.0 % | 92.3 % | 0.016 m | 1.96 m | 3.43 m | |
| **RTK + LORD, tight, smoothed** | 0 | **92.1 %** | 100.0 % | 100.0 % | 0.012 m | 0.107 m | 0.49 m | 94.8 % |
| RTK + LORD, tight, forward only | 0 | 75.2 % | 84.6 % | 89.1 % | 0.015 m | 0.49 m | 0.79 m | 78.3 % |
| RTK + Bosch, loose, smoothed | 0 | 70.9 % | 88.6 % | 90.7 % | 0.020 m | 2.36 m | 15.4 m | |
| RTK + Bosch, tight, smoothed | 0 | 82.4 % | 94.4 % | 99.0 % | 0.013 m | 0.193 m | 0.68 m | 85.4 % |
| PPP alone, smoothed | 122 | 10.9 % | 57.9 % | 72.2 % | 0.125 m | 1.71 m | 23.3 m | 4.6 % |
| PPP + LORD, tight, smoothed | 0 | 41.2 % | 93.5 % | 100.0 % | 0.076 m | 0.40 m | 0.52 m | 19.9 % |
| PPP + Bosch, tight, smoothed | 0 | 40.1 % | 84.4 % | 100.0 % | 0.090 m | 0.46 m | 0.59 m | 30.0 % |

* **Part of these errors belongs to the reference.** Its own standard deviation (3D) is below 3 cm at 3702 of the 4957 seconds. There, 99.2 % of the positions of RTK + LORD (tight, smoothed) are within 10 cm, and 99.6 % are fixed.
* Attitude (tight, smoothed, RMS after removal of a constant): LORD roll 0.02°, pitch 0.03°, heading 0.08°; Bosch 0.07°, 0.07° and 0.33°.
* 26 of the fixed epochs of the best line are more than 20 cm from the reference, all where the reference itself is uncertain by more than 3 cm except two.
* Before the lever arm was right, the filter rejected good observations again and again. The receiver is connected to another antenna than the description suggests (see `texcup.py`).

### Interruptions

Every two minutes all observations are taken away for 60 seconds (339 m, median). 17 interruptions lie where the reference is good and RTK alone agrees with it before and afterwards.
Horizontal error [m], median (90 %):

| tight coupling | after 10 s | after 30 s | at the end | largest |
|---|---:|---:|---:|---:|
| LORD, forward | 0.29 (0.64) | 4.2 (6.7) | 6.2 (33.5) | 13.1 (33.5) |
| LORD, forward, vehicle constraint | 0.21 (0.63) | 1.7 (5.6) | 2.2 (8.0) | 3.6 (14.6) |
| LORD, smoothed | 0.17 (0.42) | 0.51 (1.2) | 0.01 (0.06) | 0.51 (1.4) |
| LORD, smoothed, vehicle constraint | 0.14 (0.42) | 0.35 (1.2) | 0.01 (0.06) | 0.35 (1.4) |
| Bosch, forward | 0.87 (2.4) | 7.5 (26.9) | 16.1 (112) | 24.3 (112) |
| Bosch, forward, vehicle constraint | 0.65 (1.3) | 2.0 (9.5) | 5.0 (21.0) | 8.5 (29.2) |
| Bosch, smoothed | 0.76 (1.4) | 2.0 (3.4) | 0.03 (0.75) | 2.1 (3.6) |
| Bosch, smoothed, vehicle constraint | 0.41 (0.79) | 1.0 (2.1) | 0.02 (0.13) | 1.1 (2.8) |

In a complete interruption the loose coupling is as good as the tight one (`results/texcup.txt`). The tight coupling wins where *some* satellites are visible.

## Validation: Tokyo and Nagoya (PPC-Dataset)

Six drives, 46 km, 3 hours 16 minutes, in streets with tall buildings; Septentrio mosaic-X5, IMU Analog Devices ADIS16505-2. One position per second (the base station does not measure more often), GPS, GLONASS and Galileo, all settings at
their defaults. The base station is 0.2 to 5.7 km away in Tokyo and 7.2 to 10.3 km in Nagoya.

### What was wrong in the description of the data

Checked with `ppc.py check` before anything with the IMU was computed (`results/ppc_check.txt`):

* The IMU measures forward, **left**, **up**. The description says forward, right, down. All six drives show it, in the accelerations and in the angular rates.
* In Nagoya the positions of the reference belong to the antenna, its velocities to a point about 1.25 m behind it and 0.45 m to the left. Doppler velocities of the receiver and the differences of the reference positions show the same.
* The lever arm of Nagoya in the description (0.593, −0.670 m) contradicts the motion, which gives 1.46 m forward and 0.31 m to the right; these were used, with the height of the description (1.216 m above the IMU).
  In Tokyo the motion agrees with the first of the two values in the description (0.31, 0.00, −0.55 m).
* In Tokyo the fixed positions of RTK without IMU lie 6.3 cm below the reference in all three drives; this constant was removed.
* **In Nagoya the reference is off by a similar amount. This was found only on 2026-12-29**, with RTKLIB-EX, which fixes 81 to 93 % of the epochs there ([comparison](../other_software/README.md)); pygnsslab has too few fixed epochs to
  see it. The fixed positions lie 4.6 cm north, 3.3 cm east and 6.2 cm below the reference, and another 2.8 cm forward and 4.2 cm to the left in the frame of the car. These constants are removed now, and the numbers for Nagoya were computed
  again from the same solutions. Before, 1.5 instead of 6.1 % of the positions with IMU were within 10 cm, 21.0 instead of 18.1 % within 50 cm and 70.3 instead of 65.4 % within 1 m. Some centimetres of scatter remain in the reference, so the
  share below 10 cm says little in Nagoya.

The method (`common.lever_arm`) was tested with the Austin data. It finds the component across the vehicle to 1 cm, the two others only to about 10 cm.

### Results

Smoothed solutions, except where "forward" is written; a solution in real time would be like the latter.

| | no position [s] | 3D < 10 cm | < 50 cm | < 1 m | horizontal, median | 95 % | largest | fixed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Tokyo**, 7283 s: RTK alone | 733 | 44.5 % | 63.4 % | 71.8 % | 0.05 m | 4.2 m | 40.7 m | 50 % |
| RTK + IMU, loose | 5 | 56.3 % | 76.3 % | 84.2 % | 0.03 m | 5.2 m | 8.3 m | |
| **RTK + IMU, tight** | 0 | **73.6 %** | **92.0 %** | **96.7 %** | 0.02 m | 0.71 m | 1.5 m | 79 % |
| RTK + IMU, tight, forward | 0 | 64.0 % | 79.7 % | 85.2 % | 0.03 m | 1.8 m | 19.1 m | 70 % |
| PPP alone | 704 | 0.0 % | 29.6 % | 64.6 % | 0.37 m | 2.0 m | 42.9 m | 0 % |
| PPP + IMU, tight | 0 | 0.0 % | 41.6 % | 94.2 % | 0.26 m | 0.60 m | 0.8 m | 1 % |
| **Nagoya**, 4463 s: RTK alone | 469 | 3.0 % | 27.5 % | 57.9 % | 0.39 m | 4.8 m | 27.7 m | 5 % |
| RTK + IMU, loose | 2 | 0.9 % | 18.6 % | 36.1 % | 0.47 m | 4.4 m | 5.4 m | |
| **RTK + IMU, tight** | 0 | **6.1 %** | **18.1 %** | **65.4 %** | 0.37 m | 1.0 m | 2.0 m | 11 % |
| RTK + IMU, tight, forward | 0 | 0.9 % | 23.4 % | 49.2 % | 0.48 m | 1.7 m | 8.3 m | 1 % |
| PPP alone | 470 | 0.0 % | 0.1 % | 23.2 % | 0.82 m | 1.9 m | 23.7 m | 0 % |
| PPP + IMU, tight | 0 | 0.0 % | 12.9 % | 29.8 % | 0.48 m | 1.6 m | 2.6 m | 0 % |

Attitude (tight, smoothed, RMS after removal of a constant): roll and pitch 0.02 to 0.03°, heading 0.3 to 0.4° in Tokyo and 0.1° in Nagoya. Every drive is listed in `results/ppc.txt`.
PPP was compared after subtracting the difference between its frame and that of the base station, determined with static PPP of the base station (0.1 m in Tokyo, 0.5 m in Nagoya).

### What went wrong

* **Nagoya: few integers.** RTK fixes 5 % of the epochs without IMU and 11 % with it (smoothed). The data are not the reason: during three stops of the car (runs 1 and 2) all phases of GPS, Galileo and QZSS agree with integers at one single position, 8 to
  20 cm from the reference. The reason is the default for the ionosphere between the stations (`iono_sigma_ppm=3`), which was chosen for days with a disturbed ionosphere and makes the ambiguities uncertain on baselines of
  7 to 10 km. With 1 ppm, recommended in the guide for 5 to 15 km, 32 % are fixed. This was tried after the result was known.
* **The stated accuracy is too good where the ambiguities are not fixed.** In run 2 of Nagoya the height is 3 to 4 m wrong for five minutes, with a stated standard deviation of 0.2 m. It begins while three to seven satellites are visible: the vertical velocity becomes wrong by
  0.13 m/s, twenty times its stated standard deviation. Position and velocity agree with each other, and the reference has no jump, so the filter believed wrong observations. Reflected signals are the most likely reason.
* **Wrong integers.** 273 of 6237 fixed epochs (4.4 %) are more than 20 cm from the reference, nearly all in Tokyo.
* **PPP** resolves no ambiguities in these drives, apart from 58 epochs that are wrong. There is no time for it between the interruptions.
* In Nagoya fewer positions are within 50 cm with the IMU than without it after smoothing (18 against 28 %), but more within 1 m (65 against 58 %).

### Tried afterwards

These settings were tried *after* the results above were known, so they are no validation. They show where the reserves are.

| tight coupling, smoothed | Tokyo: < 10 cm / < 50 cm / < 1 m | fixed | Nagoya: < 10 cm / < 50 cm / < 1 m | fixed |
|---|---:|---:|---:|---:|
| default: GPS, GLONASS, Galileo, `iono_sigma_ppm=3` | 74 / 92 / 97 % | 79 % | 6 / 18 / 65 % | 11 % |
| `iono_sigma_ppm=1` | 76 / 94 / 97 % | 84 % | 22 / 35 / 64 % | 32 % |
| with BeiDou and QZSS | 80 / 94 / 100 % | 87 % | 8 / 40 / 75 % | 13 % |
| both | 87 / 97 / 100 % | 93 % | 18 / 62 / 70 % | 33 % |

BeiDou and QZSS add six satellites (median of the third drive through Nagoya: 16 instead of 10). To use all constellations that both receivers observe is good advice in every city: `--systems GRECJ`. The computation then takes 1.7 times as long.

### Compared with others

The data come from a competition, the Precise Positioning Challenge 2024. Its measure is the percentage of the way with a 3D error of at most 50 cm, in real time (no later observations), as the mean over six drives. The best
three reached 85.6, 80.3 and 78.0 % ([results](https://taroz.net/data/PPC2024_results.pdf), in Japanese), with programs made for these drives, five positions per second, and an intermediate score to learn from. The published drives have the names of those of the competition; that they
are the same is likely but not stated.

| the same measure, mean of the six drives | forward | smoothed |
|---|---:|---:|
| RTK without IMU | 34 % | 45 % |
| RTK + IMU, tight, default | 49 % | 55 % |
| tried afterwards: BeiDou and QZSS, `iono_sigma_ppm=1` | 64 % | 80 % |

For the Austin data Yoder and Humphreys (2023, [doi:10.33012/navi.561](https://doi.org/10.33012/navi.561)) report a horizontal error (95 %) of 10.1 cm with an industrial and 12.0 cm with a consumer IMU, with several GNSS antennas on the vehicle.
Here, with one antenna, it is 10.7 and 19.3 cm after smoothing, and 49 and 89 cm without.

## Files

* `common.py`: comparison with the reference, axes, lever arm, interruptions
* `texcup.py fetch|run DIR`: download and results of the Austin drive, about a quarter of an hour with four processes
* `ppc.py check|run|table DIR`: the six drives in Japan, about 40 minutes with four processes
* `results/`: complete tables. The data are not part of the repository. The page of TEX-CUP names no licence; the PPC-Dataset has the MIT licence.
