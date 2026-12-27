# Two antennas that move: vector, heading and pitch

How accurate are the vector between two moving antennas and its direction (`RelativeConfig(moving_base=True)`, `pygnsslab relative --moving-base`)?

No public data set was found that contains the raw observations of two antennas on one moving platform. So the test has three parts, and none of them is
a real vehicle with two antennas:

* `stations.py`: neighbouring permanent stations of known positions, processed as if both moved. Real antennas, reflections and receivers, no motion.
* `drive.py`: real observations of such stations, moved by calculation onto two antennas of a vehicle that drives and turns. Known motion, real noise.
* `car.py`: a car as base and a station at rest as rover. Real motion, but no heading.

## Car

The vector from the car to the station JOZE, computed without any knowledge of the position of the car, against the ordinary baseline of the same
data (Zenodo [19347614](https://doi.org/10.5281/zenodo.19347614), CC BY 4.0, 50 minutes, 1 Hz, 72 m to 13.8 km, up to 16.7 m/s). The same 1019 epochs are fixed.

| difference of the vectors [mm] | median | 95 % | largest |
|---|---:|---:|---:|
| way of the car between the two measurements (0.84 ms) taken into account | 0.04 | 0.20 | 8.5 |
| not taken into account | 7.14 | 11.89 | 14.5 |

## Stations at rest

Fourteen pairs of neighbouring stations, 3 to 30 m apart, that were not used during the development, on 2025-03-20 and 2026-06-15: one hour every four hours, one
epoch every 30 s, 28 pair days, about 20 000 epochs for each line. The program computes both positions anew at every epoch and does not know that the stations stand still.
"Wrong": the vector is more than 5 cm and more than 4 standard deviations off.

| | distance not known: epochs fixed / first fix (median) / wrong | distance known: epochs fixed / first fix / wrong |
|---|---:|---:|
| two frequencies, GPS and Galileo | 99.3 % / epoch 1 / 36 | 99.5 % / epoch 1 / 9 |
| one frequency | 95.7 % / epoch 2 / 8 | 97.8 % / epoch 1 / 4 |
| one frequency, GPS only | 91.1 % / epoch 7 / 20 | 96.7 % / epoch 1 / 7 |
| two frequencies, satellites above 30° only | 95.8 % / epoch 2 / 165 | 98.3 % / epoch 1 / 50 |
| one frequency, above 30° | 84.4 % / epoch 7 / 75 | 92.9 % / epoch 1 / 11 |
| one frequency, GPS only, above 25° (6 satellites) | 70.3 % / epoch 22 / 32 | 91.3 % / epoch 1 / 35 |

All wrong epochs with two frequencies, and nearly all others, belong to two of the fourteen pairs (MOP2 - MOPI and WUH2 - WUHN).

The error of an angle decreases with the distance of the antennas. RMS of the fixed epochs, two frequencies:

| pair | distance | heading | pitch |
|---|---:|---:|---:|
| WTZA - WTZR | 3.1 m | 0.025 - 0.029° | 0.066 - 0.071° |
| GOP6 - GOPE | 4.1 m | 0.011 - 0.012° | 0.027 - 0.029° |
| NYA1 - NYAL | 8.2 m | 0.009 - 0.010° | 0.020 - 0.021° |
| DELF - DLF1 | 14.3 m | 0.004° | 0.008 - 0.009° |
| BOGE - BOGI | 30.3 m | 0.004° | 0.008 - 0.011° |
| the worst: WUH2 - WUHN | 3.9 m | 0.069 - 0.074° | 0.140 - 0.163° |

With the pairs of the development (2025-11-27) that are only 1.6 and 1.8 m apart it was 0.05 to 0.06° for the heading and 0.13 to 0.16° for the pitch. These are geodetic
antennas with a free view of the sky. Simple antennas on a car roof are worse.

## Simulated drive

Six drives of one hour at 15 m/s, straight stretches and circles of 60 m radius in turn, 3° of pitch, observations of SPT0 - SPT7, GOP6 - GOPE and KIR0 - KIR8 on
2026-06-15:

| antennas | rover measures later by | frequencies | epochs fixed | heading, RMS / largest | pitch, RMS | heading without the time correction, RMS |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 m, one behind the other | 0 ms | 2 | 100 % | 0.126 / 0.48° | 0.291° | 0.12° |
| 1.0 m, one behind the other | 0 ms | 2 | 100 % | 0.067 / 0.25° | 0.146° | 0.06° |
| 1.0 m, one behind the other | 0 ms | 1 | 98.9 % | 0.081 / 0.27° | 0.166° | 0.08° |
| 2.0 m, one behind the other | 0 ms | 2 | 100 % | 0.039 / 0.15° | 0.074° | 0.03° |
| 1.0 m, one behind the other | 4 ms | 2 | 100 % | 0.072 / 0.25° | 0.154° | 0.06° |
| 1.0 m, side by side | 0 ms | 2 | 100 % | 0.075 / 0.30° | 0.145° | 0.12° |
| 1.0 m, side by side | 4 ms | 2 | 100 % | 0.080 / 0.30° | 0.154° | 3.39° |
| 1.0 m, side by side | 20 ms | 2 | 100 % | 0.151 / 0.54° | 0.325° | 16.66° |

(To the time given in the table comes the difference of the real clocks, up to some tenths of a millisecond.) The time matters for antennas that stand side by side: 4 ms at 15 m/s are 6 cm across the vector. For
antennas in the direction of travel it changes the distance only.

## Limits

* No test with two antennas on a real vehicle. A recording of half an hour with two receivers that store raw observations, antennas at a measured
  distance on the roof, some minutes of rest and many bends would close this gap.
* The angles are only as good as the geometry of the satellites: use `heading_sigma`. With satellites above 30° and right integers errors of some degrees occurred
  at 1.6 m distance, with a sigma of the same size.
* The way of the vehicle between the two measurements is unknown if neither receiver records the Doppler and the interval is longer than 5 s. A message says so.
* A wrong `baseline_length`: 5 cm go unnoticed (the vectors are right, but with few satellites fewer epochs are fixed). With 20 cm practically nothing is fixed, and a message gives the
  distance that the observations show; it was right to 2 mm in the test.
* Roll needs a third antenna.

## Repeat it

```
python stations.py --day 2026-06-15 2025-03-20 --jobs 4 > results/stations.txt
python drive.py --jobs 4 > results/drive.txt
python car.py > results/car.txt
```
