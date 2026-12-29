# Compared with other software

How accurate is pygnsslab compared with RTKLIB, the open-source program that most users of precise positioning know, with the same data?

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
  * **Added on 2026-12-29, after the first results were known**: at first only the development version of RTKLIB-EX was used. Single epochs of its baselines were wrong by kilometres. The release 2.5.1 does not do this, but its PPP is worse. A
    comparison with only one of them would have been unfair, so everything was computed with both, and **the better one counts in every row**; its name stands in the table.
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
  state realistic values (0.8 and 0.7).
* RTKLIB-EX: single epochs of the smoothed solution are wrong by metres and more. At the station that was looked at (ALIC), the forward and the backward solution of these epochs are both right, and some of their standard deviations are zero; the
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
