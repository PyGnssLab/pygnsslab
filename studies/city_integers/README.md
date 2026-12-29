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
