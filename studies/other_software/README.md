# Compared with other software

How accurate is pygnsslab compared with RTKLIB, the open-source program that most users of precise positioning know, and with the online service CSRS-PPP, with the same data?

## Summary

| | the most accurate |
|---|---|
| PPP, at rest or as if moving | **CSRS-PPP**, then pygnsslab, then RTKLIB |
| baselines of 15 m to 92 km at stations | pygnsslab and RTKLIB have the same typical error; pygnsslab fixes more epochs and has fewer large errors |
| code alone | no clear difference |
| drives through cities, no IMU | **RTKLIB-EX**, clearly, with the settings that its authors made for these drives |
| one drive through Austin | pygnsslab, but its IMU method was developed with this drive |

## Rules

Written on 2026-12-28, before the first result with the data of the comparison was computed.

* **Programs**: `rnx2rtkp` of RTKLIB 2.4.3 b34 (T. Takasu; the package of Ubuntu 24.04) and of RTKLIB-EX ("demo5", [rtklibexplorer](https://github.com/rtklibexplorer/RTKLIB): the development version, commit a30fb2f of
  2026-12-24, and the release 2.5.1 of 2026-06-22, see below), which its authors have improved for moving and low-cost receivers. pygnsslab as it is on this day.
* **Data**: the stations, days, sessions and baselines of the [accuracy table](../accuracy_matrix/README.md), which were chosen by rules before any result was known, and the seven drives with a reference trajectory of the
  [study with an IMU](../gnss_ins/README.md), here without the IMU.
* **The same input for all**: observations, broadcast ephemerides, orbits, clocks and code biases (CODE final), antenna calibrations, ocean loading, coordinates of the base station, elevation mask (7° in PPP, 10° otherwise). The same errors
  are computed in the same way, against the same reference.
* **The same task**: static with static, filtered forward with filtered forward, smoothed with forward-backward combined, the same constellations, two frequencies.
* **Settings of pygnsslab**: the defaults, except for what the row says.
* **Settings of RTKLIB**: chosen in its favour, on a day and with stations that are not part of the comparison (WTZR, WTZZ, 2024-04-09).
  * PPP: zenith delay and gradients estimated, phase wind-up, antenna calibrations, tides with ocean loading; P1-C1 biases of the satellites from the CODE product. Other options changed little there.
  * Baselines: all four combinations of two models (ionosphere from the broadcast model and standard troposphere; both estimated) and two ways to treat the integers (`continuous`, `fix-and-hold`) are computed.
    **For every row the best of the four counts**: the one with the smallest median error, chosen with the results, which pygnsslab is not allowed to do.
  * With GLONASS or BeiDou no ambiguity was fixed on the test day as long as the integers of GLONASS were wanted, and in 2.4.3 also those of BeiDou. These are switched off (`pos2-gloarmode=off`; `pos2-bdsarmode=off` in 2.4.3).
  * RTKLIB-EX: PPP with `l1+l2` and `combined-nophasereset`, which gave the smallest errors on the test day.
  * **Corrected on 2026-12-28, after the first results were known**: the biases P1-C1 were given to both versions as a file in the old format (`.DCB`). RTKLIB-EX uses the values of such a file with the opposite sign when it computes positions
    from the code (test day, two frequencies, GPS: median error 2.6 m with the file, 1.6 m without, 1.1 m with the bias file of CODE itself, `.BIA`). All solutions of RTKLIB-EX for PPP and for the code were therefore computed a second time with the
    `.BIA` file, and **the better of the two counts in every row**. In PPP the old file had no effect on the test day, and the new one was not always better.
  * **Added on 2026-12-29, after the first results were known**: at first only the development version of RTKLIB-EX was used. Single epochs of its baselines were wrong by kilometres. The release 2.5.1 has fewer of them, but not none, and its PPP is worse. A
    comparison with only one of them would have been unfair, so everything was computed with both, and **the better one counts in every row**; its name stands in the table.
  * **Also added on 2026-12-29**: the authors of RTKLIB-EX publish configuration files. `septentrio_urban.conf` was made for the drives in Japan and is used for all drives, with all five epochs per second and with one;
    `f9p_ppk.conf`, for post-processing under normal conditions, is used for the baselines.
  * With two frequencies, RTKLIB has the biases of CODE also for the positions from the code. pygnsslab uses only the broadcast message there.
* RTKLIB writes positions from the code alone where the baseline solution fails (quality 5). They count as epochs without a solution, not as errors.
* A run that fails is counted and not left out silently.
* RTKLIB cannot resolve the ambiguities in PPP. The rows with integers therefore have no counterpart; they stand below the others.
* **CSRS-PPP** (the online service of Natural Resources Canada) uses its own products and settings, so it is compared as a whole. Files: the first of the two days of every station of the accuracy table, 12 files, once
  static and once kinematic. Every result that comes back is used.

The rules for the evaluation of CSRS-PPP were completed on 2026-12-28 after its files had come back, but before any error was computed:

* CSRS-PPP uses GPS and Galileo with integer ambiguities, GLONASS without, a mask of 7.5° and its own final products (`EMR0MGBFIN`). **Its counterpart is pygnsslab with the same constellations (`GRE`), integers, and otherwise the
  defaults**, that is with the products of Wuhan University. The other rows (`GREC`; `GE` with the CODE products; RTKLIB) are shown next to it, whatever they give.
* Static: the final position (`FIX`, the same as `SCA`). Kinematic: all epochs (`FIN`), against the smoothed solutions of the other programs.
* **Reference: the combined daily solution of the IGS** (`IGS0OPSSNX … CRD`), to which many analysis centres contribute, CODE and NRCan among them. The daily solution of CODE, the reference of the other tables, would favour everything that is computed
  with CODE products; the numbers against it are given as well.
* Also computed: the difference between the programs, which needs no reference, and the size of the errors compared with the standard deviations that each program states (95 % values of CSRS-PPP divided by 1.96).
* Twelve station-days are few. A difference between two programs is only called a difference if it also shows in the comparison station by station.

## Result: RTKLIB

All rows are in `results/table.md`, every solution in `results/solutions.json`. 6228 solutions, none without a result. Median error, horizontal / up, in millimetres; for moving receivers of a typical epoch.

| | pygnsslab | RTKLIB 2.4.3 | RTKLIB-EX, better version |
|---|---:|---:|---:|
| **PPP**, GPS + Galileo, float, CODE products, 24 h at rest | 2.6 / 2.3 | 7.9 / 8.1 | 4.6 / 9.0 |
| 1 h at rest | 14.6 / 11.4 | 33.0 / 24.6 | 15.0 / 19.1 |
| as if moving, forward | 8.4 / 11.2 | 23.1 / 23.5 | 10.7 / 16.1 |
| as if moving, smoothed | 6.9 / 8.6 | 19.9 / 20.9 | 15.4 / 17.0 |
| with integers (pygnsslab only): 24 h, 1 h | 2.1 / 2.5, 3.6 / 7.9 | | |
| **Baselines**, four constellations, 24 h at rest | 2.4 / 3.7, 100 % fixed | 2.4 / 6.8, 57 % | 2.9 / 6.3, 57 % |
| 1 h at rest | 4.6 / 8.6, 93 % | 4.6 / 9.8, 71 % | 4.6 / 8.7, 57 % |
| as if moving, forward | 5.6 / 10.2, 98 % | 4.7 / 12.9, 65 % | 6.9 / 15.8, 63 % |
| as if moving, smoothed | 5.0 / 9.8, 100 % | 4.7 / 10.8, 56 % | 5.1 / 11.4, 35 % |
| **Code alone**, GPS + Galileo, two frequencies | 468 / 800 | 500 / 929 | 473 / 868 |

* **PPP**: pygnsslab is more accurate in every row. After one hour the horizontal error without integers is the same as that of RTKLIB-EX. RTKLIB 2.4.3 is weakest at the two stations in high latitudes (KIR0, ARHT), with up to 22 cm for a typical epoch. With integers, which RTKLIB cannot resolve in PPP,
  one hour gives 4 mm.
* **Baselines**: the typical errors are the same, horizontally RTKLIB is often better by up to 1 mm, vertically mostly pygnsslab by 1 to 6 mm. The difference is in the bad cases: one hour with GPS and Galileo has an RMS error of 4 / 4 / 16 mm (east / north / up)
  with pygnsslab, and of 16 / 9 / 34 and 13 / 10 / 39 mm with the two versions of RTKLIB. RTKLIB needs settings that estimate the ionosphere and the troposphere; with the simple models a typical position is off by 10 to 25 cm on the baselines of 25 and 92 km.
* **RTKLIB-EX, large errors in single epochs**: as if moving, 10 to 27 of its 42 solutions of a day have an RMS error above 1 m, with either version and all settings, also those of its authors. RTKLIB 2.4.3 has 0 to 6, pygnsslab none.
  The reason is not known. The program is made for receivers with one or more epochs per second; here there is one every 30 seconds.

### Drives, without an IMU

`results/drives.txt`. Seven drives, 11 746 seconds in Japan and 4957 in Austin; share of all seconds with a 3D error below 10 cm / 50 cm / 1 m. RTKLIB with the best of its settings.

| forward | pygnsslab, GRE (default) | pygnsslab, all five constellations | RTKLIB 2.4.3 | RTKLIB-EX, one epoch per second | RTKLIB-EX, five epochs per second |
|---|---:|---:|---:|---:|---:|
| Tokyo, base station at most 5.7 km away | 42 / 55 / 64 % | 43 / 66 / 76 % | 16 / 24 / 30 % | 53 / 68 / 74 % | **82 / 92 / 94 %** |
| Nagoya, 7 to 10 km | 1 / 15 / 30 % | 2 / 28 / 47 % | 15 / 22 / 24 % | 30 / 59 / 72 % | **46 / 81 / 90 %** |
| Austin, at most 3 km, one epoch per second | **59 / 67 / 77 %** | | 37 / 41 / 45 % | 32 / 36 / 39 % (general settings) | |
| the measure of the competition: share of the way below 50 cm, mean of the six drives in Japan | 34 % | 45 % | 16 % | 54 % | **86 %** |

* **In Tokyo and Nagoya RTKLIB-EX is clearly better.** Its authors report 88 % for the same measure; 86 % were found here, so the program was used as they intend. Smoothed, it is 90 % against 55 %. Even with an IMU and the best settings known, pygnsslab reaches 64 %
  forward and 80 % smoothed ([study with an IMU](../gnss_ins/README.md)).
* **The rate of the observations is one reason.** The base station records one epoch per second, the car five. pygnsslab forms differences only at the common epochs and so leaves out four of five; RTKLIB-EX uses the last epoch of the base station.
  With one epoch per second RTKLIB-EX falls from 86 to 54 %, which is still more than the 45 % of pygnsslab.
* **The integers are the other.** In Nagoya RTKLIB-EX fixes 87 % of the epochs (58 % with one per second), pygnsslab 1 to 2 %. RTKLIB-EX also uses L5 and L6 and leaves out weak signals.
* **Which of its properties matter was examined afterwards** ([city_integers](../city_integers/README.md)): not the additional frequencies nor the weak signals, but that it does not estimate the atmosphere, its motion model, the five epochs per second and the integers
  that it holds. The options that pygnsslab got from this raise its mean from 45 to 54 % (one epoch per second; 51 % without the drive with which the reasons were found). The table above shows the program as it was.
* The settings of RTKLIB-EX were validated by its authors with these drives. Those of pygnsslab were not adapted to them.
* With the general settings of the baselines RTKLIB-EX reaches at most 13 % in this measure, less than RTKLIB 2.4.3. Without the file of its authors this comparison would have said the opposite of the truth.
* In Austin pygnsslab is better. The method for the IMU was developed with this drive, so this is no independent result.

```bash
python compare.py run raw --jobs 4 --ex PATH/rnx2rtkp-ex --ex-release PATH/rnx2rtkp-2.5.1-ex          # hours; RTKLIB_EX_CONFIG=.../f9p_ppk.conf adds the settings of the authors
python compare.py table raw
python drives.py run --austin DIR --japan DIR --raw raw_drives --ex PATH --ex-release PATH --config .../septentrio_urban.conf
python drives.py table --austin DIR --japan DIR --raw raw_drives
```

## Result: CSRS-PPP

Twelve station-days, 24 hours each, processed by the service on 2026-12-28 (version 5.15.5). All 24 results are complete, with 2880 epochs each. Errors in millimetres against the combined daily solution of the IGS; medians over the
stations, horizontal / up. All rows, the second reference and the single stations are in `results/csrs.md`.

| | static | as if moving, RMS of the day | as if moving, half of the epochs below | closer than CSRS-PPP: static | as if moving |
|---|---:|---:|---:|---:|---:|
| **CSRS-PPP** | 1.3 / 2.0 | 4.9 / 9.7 | 3.7 / 6.7 | | |
| **pygnsslab, GRE, integers** | 2.2 / 2.0 | 7.2 / 13.0 | 5.6 / 8.5 | 1 / 4 of 12 | 0 / 1 of 12 |
| pygnsslab, GREC, integers | 2.0 / 2.4 | 6.8 / 11.9 | 5.3 / 8.0 | 2 / 6 | 0 / 1 |
| pygnsslab, GE, float, CODE products | 2.4 / 2.9 | 9.1 / 14.3 | 6.5 / 9.3 | 2 / 5 | 1 / 1 |
| RTKLIB 2.4.3, GE, float, CODE products | 7.5 / 6.1 | 26.0 / 34.8 | 21.3 / 20.9 | 2 / 1 | 0 / 0 |
| RTKLIB-EX, GE, float, CODE products | 3.8 / 10.1 | not useful, see below | 14.8 / 16.7 | 1 / 1 | 0 / 0 |

* **CSRS-PPP is the more accurate one.** With a new position for every epoch it is better at practically every station. For a station at rest the difference is about 1 mm, as large as the uncertainty of the reference: against the
  coordinates of CODE, pygnsslab is closer at 5 (horizontal) and 6 (up) of the 12 stations. The two references differ by 1.4 / 0.9 / 3.1 mm (RMS east / north / up).
* The static positions of the two programs agree to 1.3 / 1.3 / 3.0 mm (RMS east / north / up).
* At BBYS both are 8 to 9 mm away from the reference, in the same direction. This is a matter of the station or of its reference, not of the programs.
* **The standard deviations of pygnsslab for static positions are far too small**: the errors are 9 times as large, those of CSRS-PPP twice. The filter treats the errors of the epochs as independent, which they are not. As if moving, both
  state realistic values (0.8 and 0.7). Since then static positions have a second, realistic standard deviation ([static_sigma](../static_sigma/README.md)).
* RTKLIB-EX: single epochs of the smoothed solution are wrong by metres and more, with both versions. At the station that was looked at (ALIC), the forward and the backward solution of these epochs are both right, and some of their standard deviations are zero; the
  error arises when the two are combined. Both kinds of combination do this (tried at two stations). The program was built with its own makefile.

### Why is it better when the receiver is treated as moving?

Computed after the comparison, with the same twelve files; no setting was chosen with them.

* **The troposphere is a part of it.** CSRS-PPP estimates gradients in kinematic mode too and lets the zenith delay change more slowly. The same in pygnsslab gave 6.0 / 11.6 instead of 7.2 / 13.0 mm and was better at all twelve stations. This
  closes about half of the gap. With independent stations the gain was 8 %, and only for smoothed solutions of a whole day; on a short drive the setting did harm, so the defaults are unchanged ([study](../kinematic_troposphere/README.md)).
* **The orbits and clocks are not the reason, as far as this can be tested.** The products that the service used (`EMR0MGBFIN`) were not in the archive of NASA; the public final products of NRCan contain only GPS. With GPS alone, pygnsslab gave 10.2 / 18.7 mm
  with the products of NRCan, 9.6 / 18.6 with those of Wuhan and 10.7 / 18.1 with those of CODE.
* The rest is not explained. CSRS-PPP processes every signal by itself, up to four phases per GPS satellite, instead of one ionosphere-free combination. Whether that is the reason was not tested.

```bash
python csrs.py prepare files                          # upload them by hand, once static and once kinematic; unpack the results into service/static and service/kinematic
python csrs.py run service --raw raw_csrs --jobs 4 --ex PATH/rnx2rtkp-ex
python csrs.py table service --raw raw_csrs
```
