# Smoothing and adjustment of baselines

Two tests with stations whose coordinates are known from the EPN daily solution of 2025-11-27: six stations in
northern Italy, GPS and Galileo, 30 s, broadcast orbits.

## Smoothing of kinematic baselines (`smoothing.py`)

Four stations are processed as if they moved, relative to BOLG, in windows of two hours that start without
any information. RMS over all stations [mm], and the share of epochs with fixed ambiguities:

| elevation mask | | all epochs, east / north / up | fixed | fixed epochs, east / north / up | fixed and more than 5 cm off (horizontal) |
|---|---|---:|---:|---:|---:|
| 10° | filter | 25.5 / 20.6 / 57.3 | 87.8 % | 4.3 / 5.7 / 15.1 | 0 of 10115 |
| 10° | smoothed | 4.2 / 5.7 / 13.6 | 100.0 % | 4.2 / 5.7 / 13.6 | 0 of 11519 |
| 30° | filter | 35.2 / 29.4 / 84.6 | 82.8 % | 5.3 / 6.9 / 44.5 | 0 of 9538 |
| 30° | smoothed | 7.2 / 7.5 / 38.0 | 90.6 % | 5.2 / 6.7 / 37.6 | 0 of 10434 |

The fixed epochs themselves become only slightly more accurate. The gain is that the minutes in which the filter
is still looking for the ambiguities are as good as the others. (Baselines of 23 to 71 km, table per
station in `results/smoothing.txt`.)

**With a receiver in motion** (Zenodo 19347614, 1 Hz, 50 minutes through a city towards the base,
[documentation](../../docs/accuracy.md#moving-receivers-open-data-from-zenodo)) there is no reference trajectory, only an RTKLIB solution of the same data. Compared at the 550
epochs where two variants of RTKLIB are fixed and agree within 3 cm:

| | fixed epochs of the drive | median difference to RTKLIB | more than 5 cm | more than 10 cm |
|---|---:|---:|---:|---:|
| filter | 34 % | 15 mm | 1.2 % | 0.0 % |
| smoothed | 46 % | 11 mm | 3.0 % | 0.2 % |
| filter, `iono_sigma_ppm=1` | 49 % | 10 mm | 0.8 % | 0.0 % |
| smoothed, `iono_sigma_ppm=1` | 60 % | 9 mm | 2.6 % | 0.0 % |

In the city smoothing gives more fixed epochs, but also some more that differ by 5 to 8 cm. Which of
the two programs is right there cannot be decided without a reference.

This drive also showed that a rule was missing: at the end of a signal outage four satellites with known ambiguities
from later epochs were counted as a fixed solution although they do not determine a position (17 m off).
`RelativeConfig.smoothing_fix_sigma` now requires a position that is determined to 10 cm.

## Adjustment of a network (`network.py`)

Six sessions of four hours with five independent baselines each, another tree through the stations in every
session: 30 baselines of 23 to 103 km, all with fixed ambiguities. BOLG is held fixed.

| | east | north | up |
|---|---:|---:|---:|
| single baselines minus EPN, RMS [mm] | 1.6 | 2.5 | 7.3 |
| adjusted coordinates minus EPN, RMS of five stations [mm] | 0.9 | 0.6 | 3.9 |
| the same with one baseline falsified by 5 cm, nothing left out | 4.6 | 0.6 | 3.5 |
| the same, outliers left out | 0.8 | 0.6 | 4.8 |

The variance factor is 7.4: the formal standard deviations of the baselines are 2.7 times too small. After
scaling with it the differences to the EPN coordinates are 1.1 times the standard deviations (RMS), so these can be
taken at face value here. The falsified baseline has by far the largest test value; a second one (CIMO - PRAT,
7.5 mm off in north, with the largest value also before the falsification) is left out as well.

## Repeat it

```
python smoothing.py --jobs 4
python network.py --jobs 4
```
