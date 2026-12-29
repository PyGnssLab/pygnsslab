# Why are so few ambiguities resolved in the city?

In Nagoya, with the base station 7 to 10 km away, pygnsslab resolves the ambiguities for 2 to 5 % of the epochs without an IMU, RTKLIB-EX with the settings of its authors for 87 %
([comparison](../other_software/README.md), [high rates](../high_rate/README.md)).

## Rules

Written on 2026-12-29, before any of these computations.

* **Diagnosis**: the first drive through Nagoya only. It shows *what* goes wrong. Its results are not evidence for a solution.
* **Development**: settings are chosen with other data: the drives through Austin and Warsaw, and baselines of stations between 5 and 30 km.
* **Validation**, at the end: the drives 2 and 3 through Nagoya and the three through Tokyo. What was already seen of them: the results of the settings of 2026-12-28 and 2026-12-29, which are in the other studies, among them
  `iono_sigma_ppm=1`, which gave more integers with an IMU.
* Every row that is computed with the validation data is reported.
* **Chosen on 2026-12-29 with the development data, before the validation**: `error_correlation_time=5`, `zwd_sigma=None`, `iono_sigma_ppm="auto"` with `iono_auto_factor=2`, `iono_adaptive=True`
  ("zenith delay, measured x 2, learned"). In the trial runs it had the most fixed epochs and the fewest wrong ones in the horizontal position on the station baselines and was among the best on both drives. A factor of 1.5 and the version
  without learning were nearly the same.
* **Second round, 2026-12-29.** After the first validation, properties of RTKLIB-EX were switched off one by one on the diagnosis drive. That showed two more causes. The options for them were again chosen with the development data. The validation drives are used a
  second time for this, which makes them a little less independent: their first results were known, but nothing was changed because of single drives or epochs.
* **Chosen before the second validation**: in addition `smooth_motion=True` with `velocity_floor=0.5` and `hold_time=30`.

## Diagnosis: three causes, and two that are none

The first drive through Nagoya, five constellations, filtered forward. In RTKLIB-EX with the settings of its authors one property was changed at a time (`results/properties.txt`, there are more):

| RTKLIB-EX, first drive through Nagoya | epochs fixed |
|---|---:|
| settings of its authors, five epochs per second | 92 % |
| **ionosphere and troposphere estimated** instead of taken from models | **1 %** |
| **no motion model** | **48 %** |
| **one epoch per second** | **67 %** |
| integers not held | 81 % |
| two frequencies instead of four | 91 % |
| weak signals not left out | 91 % |

1. **The atmosphere.** pygnsslab estimates it, and allowed it more freedom than it has. RTKLIB-EX has the same problem as soon as it estimates it.
2. **The motion.** For pygnsslab the car could be anywhere at every epoch. RTKLIB-EX predicts the next position. This works best with five epochs per second: after 0.2 s the prediction is good to 3 cm, after 1 s to 70 cm
   ([theory book, section 18.11](../../theory/18-baselines.md)).
3. **The integers are held**: the filter goes on with them.

The third frequency, which looked like an obvious candidate, matters little here.

## What was changed

* `zwd_sigma=None`: the difference of the zenith delays starts with the size that it really has. The final troposphere of CODE at neighbouring stations on eight days (`results/troposphere.txt`) shows 5 to 8 mm (RMS) at 5 to 15 km. The former value was 10 cm.
* `iono_sigma_ppm="auto"`: the size of the ionosphere is measured with the phases of the base station before any integer is known. `iono_adaptive=True` reduces it when fixed epochs show that it is smaller.
* `smooth_motion=True`: motion model with position, velocity and acceleration. Doppler velocities help only if they are not trusted too much. With 0.05 m/s they made the result clearly worse, because reflections spoil some of them.
* `hold_time=30`: after 30 s with fixed ambiguities the filter goes on with the integers.

All are options and off by default.

## Development

**Baselines of stations**, 5 to 25 km, every epoch as if the rover moved, 108 sessions of one hour, one of the three days with a geomagnetic storm (`results/stations.txt`, `stations-2.txt`):

| | epochs fixed | wrong: more than 5 cm horizontal | more than 10 cm 3D | first fix (median) |
|---|---:|---:|---:|---:|
| as before | 74.0 % | 17 | 21 | 8.0 min |
| zenith delay | 79.1 % | 15 | 16 | 4.8 min |
| zenith delay, 0.5 ppm fixed | 79.9 % | **352** | **389** | 0.5 min |
| **zenith delay, ionosphere measured x 2, learned** | **80.0 %** | **6** | 38 | 3.8 min |
| the same, held after 30 s | 81.1 % | 7 | 26 | 3.8 min |

* The simplest way, a small fixed value for the ionosphere, looked best on the diagnosis drive. Here it produces twenty times as many wrong integers.
* The price of the chosen settings: more epochs with a wrong height, 38 instead of 21 of 12 960. Most are from one afternoon at the equator (Kourou, 25 km) and one session in Italy.

**Drives**, one epoch per second, GPS+GLONASS+Galileo, errors shared by 5 s ([high_rate](../high_rate/README.md)) (`results/drives.txt`, `drives-2.txt`):

| | Austin, below 10 cm / 50 cm / 1 m | fixed | fixed but > 20 cm wrong, of 496 | Warsaw, fixed |
|---|---:|---:|---:|---:|
| as before | 70 / 75 / 83 % | 71 % | 1 | 37 % |
| atmosphere | 71 / 77 / 84 % | 73 % | 3 | 71 % |
| atmosphere, held after 5 s | 70 / 76 / 78 % | 74 % | 16 | 81 % |
| atmosphere, held after 30 s | 75 / 80 / 86 % | 76 % | 3 | 80 % |
| **atmosphere, motion, held after 30 s** | **78 / 85 / 89 %** | **80 %** | 5 | **81 %** |

Warsaw has no reference. RTKLIB-EX with the settings of its authors was used to check the integers. Of the epochs that both fixed, 4.5 % differed by more than 5 cm horizontally before the integers were held. Of the epochs that holding added, it is 13 %.
**Held integers are less reliable than others.**

## Validation

The second round, forward, five constellations (`results/validation-2.txt`; the first round is in `validation.txt`). "Before" has the correlation time of 5 s already. The first drive through Nagoya was used for the diagnosis and does not count as evidence.

| | below 10 cm / 50 cm / 1 m | fixed | fixed but > 20 cm wrong | share of the way below 50 cm, single drives |
|---|---:|---:|---:|---:|
| **Tokyo 1 to 3**, one per second, before | 54 / 69 / 76 % | 56 % | 51 | 49, 80, 69 % |
| atmosphere | 66 / 73 / 78 % | 68 % | 49 | 50, 80, 76 % |
| atmosphere, motion, held | **70 / 77 / 83 %** | **73 %** | 71 | 56, 82, 82 % |
| five per second, before | 60 / 71 / 79 % | 63 % | 28 | 48, 81, 72 % |
| five per second, all | **72 / 79 / 82 %** | **73 %** | 35 | 56, 83, 84 % |
| one per second, smoothed, before | 61 / 74 / 81 % | 62 % | 21 | 54, 88, 79 % |
| one per second, smoothed, atmosphere | 72 / 79 / 86 % | 75 % | 40 | 62, 88, 82 % |
| one per second, smoothed, all | **78 / 87 / 91 %** | **82 %** | **164** | 71, 87, 88 % |
| **Nagoya 2 and 3**, one per second, before | 1 / 13 / 36 % | 1 % | 0 | 18, 11 % |
| atmosphere | 6 / 24 / 49 % | 8 % | 28 | 31, 15 % |
| atmosphere, motion, held | 9 / 24 / 42 % | 20 % | 27 | 28, **5** % |
| five per second, all | 11 / 24 / 45 % | 17 % | 26 | 30, 4 % |
| one per second, smoothed, before | 0 / 21 / 60 % | 1 % | 2 | 23, 24 % |
| one per second, smoothed, atmosphere | 7 / 37 / 59 % | 13 % | 27 | 44, 26 % |
| one per second, smoothed, all | 13 / 30 / 53 % | 28 % | 27 | 42, **3** % |
| *Nagoya 1 (diagnosis)*, one per second, before | 4 / 55 / 81 % | 9 % | 10 | 42 % |
| *all* | 49 / 87 / 91 % | 77 % | 7 | 70 % |

**Confirmed in part.**

* **Tokyo: confirmed.** More integers in every variant. Fixed epochs are typically right to 1 cm horizontally and to 1 to 2 cm in height.
* **More wrong integers when smoothed.** 164 instead of 21 in Tokyo. They come in few episodes, the longest of 61 s in the first drive: wrong integers that were held spread in both directions. Whoever needs reliable epochs should not combine holding and smoothing.
* **Nagoya 2: better, not solved.** 0.4 % of the epochs were fixed before and 29 % now. One episode of 27 s is wrong by 24 cm in all variants.
* **Nagoya 3: not solved.** 3 % fixed. The share of the way below 50 cm became smaller, from 11 to 5 % and smoothed from 24 to 3 %. Where no integers are found, the motion model carries the wrong positions of reflected codes along.

The measure of the competition, mean of the five drives that were not used for the diagnosis:

| | before | atmosphere | atmosphere, motion, held |
|---|---:|---:|---:|
| one per second | 46 % | **51 %** | 51 % |
| five per second | 43 % | 49 % | **51 %** |
| one per second, smoothed | 54 % | **60 %** | 58 % |

* **The atmosphere is what helps on independent drives.** The motion model and the held integers give more fixed epochs, but hardly more of the way below 50 cm, and smoothed even less. On the diagnosis drive they had looked much better (50 to 70 %), which is
  why such a drive must not count.
* With the diagnosis drive the means of all six are 54 % (one per second), 55 % (five) and 63 % (smoothed), before 45, 41 and 52 %. **RTKLIB-EX reaches 86 % in real time and 90 % smoothed.** The distance has become smaller, it is not closed.

**Recommendation**: the three options about the atmosphere (`zwd_sigma`, `iono_sigma_ppm`, `iono_adaptive`) for every baseline of more than 5 km. `smooth_motion` and `hold_time` for a car near the base station, with an eye on the integers, and not together with the smoother.

Not examined: why the third drive through Nagoya fails, and whether the code observations or the few satellites are the reason. That needs other data for the diagnosis, since this drive belongs to the validation.
