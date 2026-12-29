# How should the troposphere be estimated while the receiver moves?

On twelve files the online service CSRS-PPP was more accurate than pygnsslab when a new position was computed for every epoch, above all in height ([comparison](../other_software/README.md)). Its
summary files name two settings that differ from the defaults of pygnsslab: it estimates the horizontal gradients of the troposphere also in kinematic mode (here only in static mode), and the zenith
delay may change half as fast (`5e-5` instead of `1e-4`; the files give no unit, m/√s is assumed). Is one of them the reason?

## Rules

Written on 2026-12-28 before the first solution was computed.

* The twelve files of the comparison and the data of the [accuracy table](../accuracy_matrix/README.md) are not used, neither here nor for a decision.
* **Development**: the 24 station-days of `../cycle_slips/positions.py` (KOUR, NKLG, PTVL, COCO, POTS, KIRU; 2023-10-15, 2024-04-15, 2025-03-15, 2026-07-15), which were used for other settings before. All combinations of
  `zwd_noise` = 1e-4 (default), 5e-5, 2.5e-5 m/√s and gradients not estimated (default), estimated with `gradient_noise` = 1e-5 (default) and 1.7e-6 m/√s (the value of CSRS-PPP).
* **Choice**: the combination with the smallest median, over the station-days, of the RMS error (3D) of the smoothed solution, if it is better than the default on at least two thirds of the station-days. Otherwise nothing is recommended.
* **Validation**, once, only the default and the chosen combination: Wednesdays 2024-01-17, 2024-07-17, 2025-01-15 and 2025-07-16; from the alphabetical list of the stations that are in the daily solutions of CODE on all four days, without all
  stations named in this file or in the accuracy table and without BRUX, WTZR, HARB, MGUE and REYK, every 24th, or the next one that recorded GPS and Galileo on all four days. Smoothed, only filtered forward, and static.
* PPP with GPS and Galileo, integers, 30 s, products of Wuhan University (of CODE on 2023-10-15 and 2026-07-15, for which the archive has none of Wuhan; the library does the same by itself), ocean loading, everything else as by default. Reference: the combined daily solution of the IGS, or that of CODE if the station is not in it.
* A better setting does not become the default by itself: a station at rest does not show what a receiver does that changes its height quickly.

**Chosen** after the development runs and before the validation: `zwd_noise` = 5e-5 with gradients, `gradient_noise` = 1e-5 (`results/development.txt`: median 16.8 instead of 19.6 mm, better on 21 of 24 station-days).

## Result

**It helps the smoothed solution of a whole day a little, and only that one.** Errors in millimetres; medians over the station-days.

| | station-days | default, H / U / 3D | chosen, H / U / 3D | better / worse |
|---|---:|---:|---:|---:|
| development, smoothed | 24 | 8.9 / 17.3 / 19.6 | 7.6 / 15.0 / 16.8 | 21 / 3 |
| **validation, smoothed** | 40 | 7.9 / 16.0 / 18.0 | 7.3 / 14.9 / 16.5 | 34 / 6 |
| validation, only filtered forward | 40 | 23.8 / 40.1 / 48.4 | 24.9 / 41.8 / 49.8 | 16 / 24 |
| validation, static | 40 | 2.0 / 2.2 / 3.5 | 2.0 / 2.2 / 3.6 | 19 / 21 |

* The gain is 8 % with the stations of the validation (3D), not the 14 % of the development data. That is why there is a validation.
* In the development data the gradients do more than the slower zenith delay: 19.6 → 17.5 mm with gradients alone, 19.6 → 18.9 mm with the smaller noise alone, 16.8 mm with both.
* Filtered forward, the solution becomes slightly worse: two more unknowns make the start of the day longer, and nothing smooths it.
* Static positions do not change. Gradients are estimated there anyway, and the noise of the zenith delay hardly matters.
* The stations of the validation were ABMF, CEDU, FRDN, INEG, MAS1, NTUS, RAEG, STR1, USUD and ZIM3 (MANA and NRMD had no file on one of the days). All epochs of the smoothed solutions have integer ambiguities.

The defaults are unchanged. Whoever smooths a kinematic PPP solution of many hours can use the setting:

```bash
pygnsslab ppp FILE --systems GE --mode kinematic --ar --gradients --set zwd_noise=5e-5
```

**It must not be used for short drives.** After the validation both settings were tried on a real drive: a car in Warsaw, 50 minutes, one epoch per second
([Zenodo 19347614](https://doi.org/10.5281/zenodo.19347614), the data of `examples/kinematic_zenodo.py`), smoothed PPP with GPS, Galileo and BeiDou and the acceptance rules `ARConfig.fast()`, against the fixed baseline solution. With the chosen
setting only 25.5 % of the epochs had integer ambiguities instead of 51.1 %, and the median horizontal error of the fixed epochs was 2.9 instead of 1.4 cm. Only the solution without integers became better (13.8 instead of 17.7 cm). In so short
a time the gradients cannot be separated from the other unknowns, and the integers are found later or not at all. It is one drive, but it is reason enough to leave the defaults as they are.

```bash
python troposphere.py run raw --set development --jobs 4
python troposphere.py run raw --set validation --chosen "zwd 5e-5, gradients 1e-5" --jobs 4
python troposphere.py table raw --set validation
```
