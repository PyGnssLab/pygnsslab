# The position from the code: wrong observations, satellite antennas, missing ionosphere coefficients

A user of pygnsslab asked three questions about `spp` and sent own measurements with them. All three were measured again here, with other stations, days and constellations.

| question | answer | what changed |
|---|---|---|
| The outlier test ignores the redundancy of the observations. Does this matter? | Yes, if there are few satellites. With six of them and an error of 60 m the test removes the right satellite in 42 % of the cases and a wrong one in 40 %; with the redundancy in 77 and 1 % | new test, `outlier_test="redundancy"`, the default since 0.9.0 |
| Precise orbits are used without the offsets of the satellite antennas. Does this matter? | Yes, more than the question assumed: 2.01 instead of 1.55 m (RMS, 3D) at 29 stations, so that precise products were worse than the broadcast message | new argument `antex=` |
| Without its coefficients the broadcast model of the ionosphere corrects nothing, and nobody notices. | True. The positions are those without any correction, 4 to 12 m wrong | a warning, and `info["signals"]` says `"none"` |

With `outlier_test="residual"` the positions are those of the versions before. The new test changes them only where a code is wrong.

```bash
python single_point.py errors check         # also: errors choice, days, antenna, orbits, ionosphere
python single_point.py drives --ppc DIR --austin DIR
```

## 1 A wrong code

**Rules.** Real observations of a station, one epoch every two hours. Out of the satellites above 11° a random group of *n* is taken. Then an error is added to all codes of one satellite, with a random sign, for every satellite of the group in turn. Only groups that give a position within 8 m without the error count.
*Right*: the position is that of the group without the bad satellite. The rule below was chosen with six stations and the drives through Tokyo and Nagoya (`errors_choice.txt`, `drives.txt`). The numbers here come from twelve other stations on three other days, and from the drive through Austin.

**The tests.**

* `"residual"` (all versions before 0.9.0): the satellite with the largest |v|/σ goes if this is above 5 and |v| above 8 m.
* `"redundancy"`: the satellite with the largest |v|/(σ√r) goes if this is above 5 and the estimated error |v|/r above 8 m. The *exception*: another satellite explains the misfit as well (the squares of the two values differ by less than 1) and the position without the one differs by more than 1 m from that without the other.
  Then all satellites stay and the epoch is marked. r is the redundancy number.

GPS, one bad satellite, in per cent of the cases; *hidden*: error above 10 m and above five times the standard deviation that the solution states:

| | satellites | `residual`: right | wrong | hidden | `redundancy`: right | wrong | marked | hidden |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ionosphere-free, 60 m | 5 | 17 | 39 | 51 | 0 | 1 | 72 | 13 |
| | 6 | 42 | 40 | 20 | 77 | 1 | 18 | 2 |
| | 7 | 68 | 24 | 11 | 98 | 1 | 1 | 1 |
| | 8 | 86 | 13 | 7 | 100 | 0 | 0 | 0 |
| | 9 | 93 | 6 | 4 | 100 | 0 | 0 | 0 |
| ionosphere-free, 30 m | 6 | 16 | 11 | 6 | 43 | 1 | 17 | 2 |
| | 8 | 47 | 5 | 1 | 79 | 1 | 0 | 0 |
| one frequency, 15 m | 6 | 10 | 13 | 7 | 66 | 1 | 19 | 3 |
| | 8 | 37 | 4 | 1 | 97 | 1 | 0 | 0 |
| ionosphere-free, **two** bad satellites, 60 m | 7 | 18 | 77 | 35 | 33 | 65 | 18 | 33 |
| | 8 | 44 | 55 | 23 | 68 | 30 | 4 | 19 |
| | 9 | 65 | 35 | 16 | 79 | 20 | 2 | 11 |
| four constellations, ionosphere-free, **two** bad satellites, 60 m | 10 | 9 | 71 | 18 | 21 | 67 | 9 | 18 |
| | 12 | 29 | 63 | 10 | 52 | 44 | 3 | 8 |
| | 16 | 64 | 35 | 4 | 80 | 19 | 1 | 2 |

GPS with Galileo and GLONASS alone behave in the same way ([`errors_check.txt`](results/errors_check.txt)).

* **Dividing by √r alone is not enough.** With the limit of 8 m still applied to the residual (the variant of the question), the right one of six satellites with an error of 30 m is found in 38 instead of 56 % of the cases, because a residual is only a part r of the error. The limit belongs to the error.
* **With five satellites nothing can be identified.** All |v|/(σ√r) are equal, whatever the error. The former test removes one nevertheless, the right one in 17 % of the cases, and then states a small standard deviation because four satellites always fit.
  With the new test all five stay, and the standard deviation shows that something is wrong.
* **Two bad satellites** are the limit of both tests. The new one is better, not good.
* **When the position does not depend on the answer.** If a constellation has two satellites and one of them is bad, nothing can tell which, because each constellation has a clock of its own. But the one that is left has no influence on the position, so either may go. A first version of the rule marked these epochs, too; with four constellations and two bad satellites it found
  68 instead of 80 % of them at 16 satellites. This is why the exception asks for the distance of the two positions.

**Real days** ([`days.txt`](results/days.txt)): 16 station-days without added errors. With the ionosphere-free combination (GPS, GLONASS, all four constellations) the two tests give identical positions; with one frequency 7 of 42 623 observations are judged differently.
The [accuracy table](../accuracy_matrix/README.md#compared-with-the-table-before) has 24 other station-days and every constellation: with two frequencies the new test changes 11 of 144 daily RMS values, all to the better, by at most 0.12 m; with one frequency 40 of 144, 16 to the better and 24 to the worse, by at most 0.43 m. The delay that the
broadcast model of the ionosphere leaves is sometimes taken for an outlier. With one frequency and no bad code the former test is therefore slightly better.

**Drives** ([`drives.txt`](results/drives.txt)), where several codes are bad at the same time. 3D error in metres:

| | | `residual`: median / RMS | divided by √r only | and the limit for the error | `redundancy` | marked |
|---|---|---:|---:|---:|---:|---:|
| Tokyo and Nagoya | GPS, ionosphere-free | 8.9 / 101 | 8.5 / **153** | 8.2 / **219** | 8.5 / 103 | 6.8 % |
| | GPS, one frequency | 4.6 / 101 | 4.6 / **152** | 3.8 / **148** | 3.9 / 101 | 10.1 % |
| | GPS, GLONASS, Galileo, ionosphere-free | 7.3 / 58 | 6.7 / 49 | 6.6 / 48 | 6.7 / 48 | 1.9 % |
| | the same, one frequency | 3.6 / 44 | 3.6 / 42 | 3.3 / 46 | 3.3 / 42 | 2.2 % |
| Austin | GPS, ionosphere-free | 3.8 / 26 | 3.8 / 25 | 3.8 / 27 | 3.8 / 25 | 1.3 % |
| | GPS, one frequency | 5.6 / 34 | 5.6 / **40** | 5.3 / **40** | 5.4 / 32 | 5.0 % |
| | GPS, GLONASS, Galileo, ionosphere-free | 3.0 / 58 | 2.9 / 53 | 2.9 / 54 | 2.9 / 53 | 1.0 % |
| | the same, one frequency | 5.6 / 22 | 5.6 / 20 | 5.4 / 20 | 5.4 / 20 | 1.3 % |

Without the exception the better test makes the worst epochs worse: it takes out one satellite after the other until four are left. This is the lesson of section 14.7 of the theory book. With the exception no RMS is more than 2 % larger than with the former test.
In Tokyo and Nagoya 9 to 40 % of the epochs with errors above 30 m are among the marked ones. Neither test makes a drive through a city good: one in five to one in seven epochs there is wrong by more than 30 m.

**Many wrong satellites** ([`beidou.txt`](results/beidou.txt)). Both tests assume that most satellites are right. On 2026-01-21 and 2026-04-08 this was not so for BeiDou with the products of Wuhan: the clocks of BeiDou-2 (C01 to C16) and BeiDou-3 differ by 81 to 84 m, on three days from July on by at most 1.4 m. `spp` uses one clock for both.
With BeiDou alone and these products both tests fail, the new one more often: at KIR0 half of the epochs are wrong by more than 67 m, with the former test by more than 2.4 m (95 % of the epochs: 367 and 221 m). With four constellations the median is the same, and 95 % of the errors are below 1.1 to 1.8 m (former test: 1.0 to 1.6 m). With broadcast ephemerides there is no such offset.

**Decision.** The default since version 0.9.0; the former test remains available. The other engines use `spp` for their start position only. They keep the former test there, because they take precise clocks without the code biases at this point and often have BeiDou-2 among the satellites. So their results do not change.

## 2 The antennas of the satellites

Precise orbits belong to the centre of mass, the signal starts at the antenna. The part of the offset that all satellites share goes into the receiver clock, the differences go into the position. What counts is the offset of the *combination*:

| GPS block | satellites | z offset on L1 | on L2 | ionosphere-free |
|---|---:|---:|---:|---:|
| IIR-B, IIR-M | 9 | 0.58 to 0.84 m | the same | 0.58 to 0.84 m |
| IIR-A | 2 | 0.94 and 1.39 m | the same | 0.94 and 1.39 m |
| IIF | 11 | 1.35 to 1.48 m | the same | 1.35 to 1.48 m |
| III | 10 | 1.12 to 1.20 m | 0.61 to 0.71 m | **1.90 to 1.99 m** |

With Block III the two frequencies have different offsets, and the combination multiplies them by 2.55 and −1.55. Whoever takes the offset of L1 corrects these ten satellites by 0.75 m too little.

Error of the position, RMS, 3D, in metres; ionosphere-free, one epoch every five minutes, compared with the daily solution of CODE ([`antenna.txt`](results/antenna.txt)):

| | stations | broadcast | precise, no offsets | offsets of L1 | **offsets (`antex=`)** | better than broadcast: without, with |
|---|---:|---:|---:|---:|---:|---:|
| GPS, CODE, 2026-10-13 | 29 | 1.87 | 2.01 | 1.84 | **1.55** | 6, 28 |
| GPS, CODE, 2026-12-09 | 10 | 1.91 | 2.05 | 1.92 | **1.66** | 3, 10 |
| GPS, GLONASS, Galileo, CODE, 2026-06-15 | 16 | 1.46 | 1.25 | 1.19 | **1.12** | 16, 16 |
| four constellations, Wuhan, 2026-10-13 | 8 | 1.05 | 0.96 | 0.91 | **0.84** | 5, 8 |
| Galileo, CODE, 2026-10-13 | 8 | 1.06 | 0.98 | 0.97 | **0.96** | 8, 8 |
| BeiDou, Wuhan, 2026-10-13 | 8 | 2.74 | 2.34 | 2.17 | **2.32** | 6, 5 |

Galileo gains little, because its satellites have nearly the same offsets (0.91 to 1.16 m). **BeiDou alone is the exception**: 7 of 8 stations are better with the offsets than without, but the gain is small, and the offsets of the first frequency would do better. The reason is not the antenna, see the next paragraph.

**Without a receiver** ([`orbits.txt`](results/orbits.txt)): distance computed from the precise products minus distance from the broadcast message, mean of a day for every satellite. For GPS the differences scatter by 0.55 m (standard deviation over the satellites), are grouped by block, and have a correlation of 0.95 with the offsets:

| GPS block | difference (CODE) | after subtracting the ionosphere-free offsets |
|---|---:|---:|
| IIR-B, IIR-M | −0.67, −0.70 m | +0.04, −0.02 m |
| IIR-A | −0.28 m | −0.04 m |
| IIF | −0.04 m | −0.07 m |
| III | +0.61 m | +0.09 m |

After subtracting the offsets 0.18 m remain. Broadcast orbits belong to the antenna, so the difference *is* the offset. (Residuals, observed minus computed, have the opposite sign.) For BeiDou 0.7 m remain, with differences of −1.2 to +0.9 m between satellites of the same type. They belong to the clocks and group delays of the message or to the biases of the products
and hide the effect of the antenna of BeiDou-3. The two satellites of BeiDou-2 with an offset of 4.9 m differ by 4.7 m, as expected.

**Decision.** An optional argument. Without it nothing changes. With broadcast ephemerides it has no effect. Only the offsets are applied, with the nominal attitude, not the variation with the direction (up to 3 cm).

## 3 The broadcast model without coefficients

GPS, L1, one epoch every five minutes, 16 stations ([`ionosphere.txt`](results/ionosphere.txt)): with the coefficients 1.3 to 5.4 m (RMS, 3D, median of the stations 2.5 m), without them 4.3 to 12.1 m (median 7.8 m), exactly the same positions as with `ionosphere="none"`. Files without coefficients exist: `BRDC00WRD_R_20191290000_01D_MN.rnx.gz` is one.
Of 28 daily files `BRDC00IGS` of 2024, taken at random, all had them.

**Decision.** A warning with the reason (no `nav`, or none in the file), and the name `"none"` in `info["signals"]`, for `"klobuchar"` and for `"auto"` with one frequency. An error would stop programs that run today; the positions are not useless, and with two constellations only one may be concerned. The other engines use `spp` for a start position only and do not show the warning.

## Not tested

Receivers in telephones, errors that last for many epochs, more than two bad satellites outside of the drives, other limits than 5 and 8 m.
