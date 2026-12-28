# Compared with other software

How accurate is pygnsslab compared with RTKLIB, the open-source program that most users of precise positioning know, with the same data?

## Rules

Written on 2026-12-28, before the first result with the data of the comparison was computed.

* **Programs**: `rnx2rtkp` of RTKLIB 2.4.3 b34 (T. Takasu; the package of Ubuntu 24.04) and of RTKLIB-EX 2.5.1 in development ("demo5", [rtklibexplorer](https://github.com/rtklibexplorer/RTKLIB), commit a30fb2f of
  2026-12-24), which its authors have improved for moving and low-cost receivers. pygnsslab as it is on this day.
* **Data**: the stations, days, sessions and baselines of the [accuracy table](../accuracy_matrix/README.md), which were chosen by rules before any result was known, and the seven drives with a reference trajectory of the
  [study with an IMU](../gnss_ins/README.md), here without the IMU.
* **The same input for all**: observations, broadcast ephemerides, orbits, clocks and code biases (CODE final), antenna calibrations, ocean loading, coordinates of the base station, elevation mask (7° in PPP, 10° otherwise). The same errors
  are computed in the same way, against the same reference.
* **The same task**: static with static, filtered forward with filtered forward, smoothed with forward-backward combined, the same constellations, two frequencies.
* **Settings of pygnsslab**: the defaults, except for what the row says.
* **Settings of RTKLIB**: chosen in its favour, on a day and with stations that are not part of the comparison (WTZR, WTZZ, 2024-04-09).
  * PPP: zenith delay and gradients estimated, phase wind-up, antenna calibrations, tides with ocean loading; P1-C1 biases of the satellites from the CODE product. Other options changed little there.
  * Baselines: all four combinations of two models (ionosphere from the broadcast model and standard troposphere; both estimated) and two ways to treat the integers (`continuous`, `fix-and-hold`) are computed.
    **For every row the best of the four counts**, chosen with the results, which pygnsslab is not allowed to do.
  * With GLONASS or BeiDou no ambiguity was fixed on the test day as long as the integers of GLONASS were wanted, and in 2.4.3 also those of BeiDou. These are switched off (`pos2-gloarmode=off`; `pos2-bdsarmode=off` in 2.4.3).
  * RTKLIB-EX: PPP with `l1+l2` and `combined-nophasereset`, which gave the smallest errors on the test day.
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
