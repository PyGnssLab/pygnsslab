# More epochs, better positions?

A receiver in a car records five epochs per second, the base station one. pygnsslab used only the common epochs. RTKLIB-EX, which uses all, reached 86 instead of 54 % in the drives of the
[comparison](../other_software/README.md). What does pygnsslab gain, and does it gain at all?

## Rules

* **Development**: the drives through Austin (TEX-CUP) and Warsaw (Zenodo 19347614), one epoch per second, and two neighbouring stations with one epoch per second (GOPE, GOP7, 2025-11-16). Everything is chosen with them.
* **Validation**: the six drives through Tokyo and Nagoya (PPC-Dataset). No setting is chosen with them.
* Two of them were looked at before the end. They are named here so that the validation is not taken for untouched: the drives were computed with five epochs per second (a) with the settings of one per second and (b) with a smaller weight of the code alone.
  Both were **worse** than one epoch per second (39 and 36 % against 45 % of the way within 50 cm, five constellations). This started the search for the reason, which was then done with the development data only.
* **Chosen on 2026-12-29 with the development data, before the validation**: `error_correlation_time = 5` s for code and phase. Between 2 and 8 s the results differ little.

## Can the missing epochs of the base station be computed?

Yes. A base station with one epoch per second (GOP7, 2025-11-16, 8 to 10 h) was thinned, the missing observations were computed and compared with the real ones (`results/carry.txt`; RMS of the phase,
receiver clock removed):

| the base station records | interpolated, 10-20° / 20-40° / above 40° | last epoch kept |
|---|---:|---:|
| every 2 s | 2.5 / 1.6 / 1.0 mm | 3.6 / 2.4 / 1.5 mm |
| every 5 s | 2.7 / 1.7 / 1.1 mm | 6.3 / 4.5 / 2.7 mm |
| every 30 s | 4.0 / 4.2 / 4.5 mm | 29.8 / 22.4 / 12.2 mm |

Up to 5 s an interpolated phase is as good as a measured one. After 30 s it still is good enough for centimetres. The last epoch, which is all a rover has in real time, should not be older than some seconds.

## Development: do more epochs help?

Austin and Warsaw, one epoch per second at most, GPS+GLONASS+Galileo, filtered forward (`results/development.txt`; there are more rows; every tenth second is evaluated, so that all rows have the same epochs):

| rover every | correlation time | Austin, below 10 cm / 50 cm / 1 m | fixed | Warsaw, fixed |
|---|---|---:|---:|---:|
| 1 s | 0 | 59 / 67 / 77 % | 61 % | 33 % |
| 5 s | 0 | 66 / 70 / 74 % | 67 % | 39 % |
| 10 s | 0 | 61 / 66 / 73 % | 62 % | 33 % |
| 1 s | 2 s | 69 / 74 / 82 % | 71 % | 37 % |
| **1 s** | **5 s** | **70 / 75 / 83 %** | **71 %** | **37 %** |
| 1 s | 8 s | 68 / 74 / 82 % | 69 % | 37 % |
| 1 s | 15 s | 62 / 68 / 79 % | 62 % | 42 % |

* **With independent errors in every epoch, the filter became better when four of five epochs were thrown away.** The errors of the code in Austin are not independent: their correlation is 0.92 after 1 s and 0.62 after 5 s.
  The filter believed the same reflection five times.
* `error_correlation_time` lets the epochs of that time share the weight of one. All epochs are used then, and the result is better than with any thinning.

## Validation

Tokyo and Nagoya, no IMU, all five constellations, filtered forward (`results/validation.txt` has all rows; 3D error below 10 cm / 50 cm / 1 m, share of all seconds):

| | Tokyo | fixed | fixed but > 20 cm wrong | Nagoya | fixed | share of the way below 50 cm, mean of the six drives |
|---|---:|---:|---:|---:|---:|---:|
| one epoch per second, as before | 43 / 66 / 76 % | 49 % | 115 | 2 / 28 / 47 % | 2 % | **45 %** |
| one, correlation time 5 s | 54 / 69 / 76 % | 56 % | 51 | 2 / 27 / 51 % | 3 % | **45 %** |
| five, as before | 41 / 61 / 74 % | 49 % | 161 | 0 / 16 / 45 % | 0 % | 39 % |
| five, correlation time 5 s | **60 / 71 / 79 %** | **63 %** | **28** | 3 / 19 / 46 % | 5 % | 41 % |
| one, smoothed, as before | 49 / 73 / 80 % | 54 % | 146 | 6 / 43 / 71 % | 6 % | **55 %** |
| one, smoothed, correlation time 5 s | **61 / 74 / 81 %** | **62 %** | **21** | 5 / 32 / 71 % | 6 % | 52 % |

**Confirmed in part.**

* Where integers are found, as in Tokyo, the correlation time gives more of them and far fewer wrong ones, with and without the additional epochs. Five epochs per second are then better than one.
* Where they are not found, as in Nagoya, the positions become somewhat worse. They depend on the code there, and the phase, which smooths the code, has less weight now.
* The measure of the competition does not improve: 45 % before and after, 41 % with five epochs per second, 52 instead of 55 % smoothed. It counts errors below 50 cm, which needs few integers but good code.
* **The distance to RTKLIB-EX (86 %) remains, and the number of epochs is not its main reason.** RTKLIB-EX fixes 87 % of the epochs in Nagoya, pygnsslab 5 %. The reasons were found afterwards: [city_integers](../city_integers/README.md).

Both options are off by default.

