# How large is the error of a static position really?

Every position comes with a standard deviation. In the [comparison with other programs](../other_software/README.md) the errors of static PPP were about nine times as large as pygnsslab said, those of CSRS-PPP twice. The reason is
known ([theory book, section 4.8](../../theory/04-least-squares.md)): the filter takes the errors of all epochs as independent, but reflections, the troposphere, orbits and clocks change slowly. What is missing is a number that a user can rely on.

## Rules

Written on 2026-12-29, before any of these computations.

* **The positions must not change.** Only the standard deviation that is given with them is the subject.
* **Goal**: the errors divided by the standard deviation have an RMS near 1 in each component, for sessions of one hour to one day, with and without integer ambiguities. As a measure for the distribution: about 95 % of the errors within two standard
  deviations.
* **Development**: 26 stations on 2026-06-15 and 14 on 2025-01-15. Everything is chosen with them.
* **Validation**: 24 other stations on 2026-10-13 and 2026-11-20. No station is in both groups.
* The stations of the [accuracy table](../accuracy_matrix/README.md) are not used, because no setting may be chosen with them.
* **Reference**: the daily solution of CODE, for stations that are not in it the combined daily solution of the European network EPN. It has errors of some millimetres itself and shares the antenna and the surroundings of the station with the test. Its own uncertainty is part of the differences and matters for whole days.
* What does not work is reported as well.
* **Chosen on 2026-12-29 with the development data, before the validation** (`ErrorModel` in `positioning/realistic.py`): correlation time 150 s; slow errors of 2.1, 3.4 and 6.4 mm in east, north and up, which lose half of their variance in 11 hours; no further
  decrease after 24 hours, because longer sessions were not tested. The values were rounded before the sampling intervals of 120 and 300 s were looked at.
* The validation also contains settings with which nothing was chosen: GPS alone, four constellations with the products of Wuhan, and the uncombined engine.

**One correction after the validation was computed.** The first table had errors of 60 mm for ISTA on 2026-11-20, in all sessions the same: the station was in neither daily solution on that day, and the program silently took the coordinates of the reference
frame IGS20, extrapolated to the day. They are wrong. On 2026-10-13 the solutions of CODE and EPN agree within 2 mm, and IGS20 is 60 mm away from both; in April 2024 it was already 57 mm away from CODE. Our own position on 2026-11-20 agrees with CODE's of 2026-10-13 within 3 mm in every component. This
station-day has no daily solution and is left out, as the rule says. With it the ratios in the table below would be 5.7 / 2.4 / 0.7 instead of 0.95 / 0.74 / 0.72 (24 hours, integers). No other station-day had this problem, and the model was not changed.
`pipeline.reference_position` now warns when it uses the frame.

## Why the formal standard deviation is too small

At the 39 station-days of the development the errors of one hour are 2.5 to 3.5 times as large as the formal standard deviation, those of a day 4 to 9 times. The formal value falls with the square root of the number of epochs, the errors fall more slowly. The same shows the sampling interval:
with an epoch every 300 s instead of 30 s the errors of a day are nearly the same, but the formal north ratio falls from 9.0 to 2.7. So most of the epochs bring no new information.

Three models were compared (`fit.py`, [`results/models.txt`](results/models.txt)) with the likelihood of all sessions except the float solutions of one hour, whose errors are much larger and come from the ambiguities. Bayesian information criterion, smaller is better:

| model | parameters | criterion |
|---|---:|---:|
| formal variance times a factor + constant errors | 4 | 19868 |
| **formal variance times a factor + errors that become smaller with the length of the session** | 5 | **19832** |
| both | 8 | 19855 |

## Result

Realistic covariance = formal one × 150 s / interval of the epochs (at least 1) + slow errors squared / (1 + length / 11 h). Errors divided by the standard deviation, RMS, east / north / up:

| GPS and Galileo, CODE | development: formal | realistic | **validation: formal** | **realistic** | **within two realistic sigma** |
|---|---:|---:|---:|---:|---:|
| integers, 1 h | 2.8 / 3.5 / 2.5 | 0.98 / 1.00 / 0.99 | 2.6 / 2.8 / 2.4 | 0.91 / 0.80 / 0.91 | 96 / 98 / 97 % |
| integers, 2 h | 3.3 / 4.1 / 3.1 | 1.02 / 0.98 / 1.12 | 3.4 / 3.4 / 2.9 | 1.01 / 0.80 / 1.00 | 94 / 98 / 96 % |
| integers, 4 h | 4.0 / 5.5 / 3.3 | 1.02 / 1.01 / 1.03 | 4.0 / 3.9 / 3.2 | 1.01 / 0.72 / 0.94 | 94 / 99 / 96 % |
| integers, 8 h | 4.5 / 6.6 / 3.9 | 0.95 / 0.99 / 1.05 | 4.7 / 4.7 / 3.0 | 0.97 / 0.70 / 0.80 | 96 / 99 / 99 % |
| integers, 24 h | 3.9 / 9.0 / 4.3 | 0.69 / 1.06 / 1.03 | 5.6 / 6.3 / 3.2 | 0.95 / 0.74 / 0.72 | 98 / 98 / 96 % |
| float, 1 h | 1.4 / 1.5 / 1.6 | 0.64 / 0.65 / 0.69 | 1.7 / 1.5 / 1.6 | 0.77 / 0.64 / 0.71 | 98 / 99 / 98 % |
| float, 2 h | 2.0 / 2.5 / 2.6 | 0.90 / 0.89 / 1.04 | 2.2 / 2.4 / 2.1 | 0.95 / 0.89 / 0.83 | 96 / 97 / 97 % |
| float, 4 h | 2.4 / 3.9 / 2.8 | 0.99 / 0.96 / 0.97 | 2.4 / 3.1 / 2.5 | 1.01 / 0.75 / 0.84 | 94 / 98 / 97 % |
| float, 8 h | 3.2 / 5.9 / 3.4 | 1.19 / 1.04 / 1.04 | 2.9 / 3.8 / 2.7 | 1.05 / 0.67 / 0.80 | 95 / 99 / 96 % |
| float, 24 h | 3.4 / 8.2 / 3.7 | 1.09 / 1.08 / 0.99 | 3.7 / 5.4 / 3.0 | 1.17 / 0.70 / 0.73 | 89 / 98 / 98 % |

Other settings, validation only, 23 station-days of 2026-10-13:

| setting | 1 h | 4 h | 24 h | within two sigma, 24 h |
|---|---:|---:|---:|---:|
| GPS, integers | 0.82 / 0.81 / 0.46 | 1.11 / 0.73 / 0.71 | 1.01 / 0.77 / 0.75 | 91 / 96 / 96 % |
| GPS, float | 0.82 / 0.59 / 0.59 | 0.99 / 0.69 / 0.88 | 1.49 / 0.72 / 0.52 | 78 / 96 / 100 % |
| four constellations, Wuhan, integers | 1.01 / 0.77 / 0.93 | 1.24 / 0.67 / 0.92 | 1.56 / 0.70 / 1.07 | 74 / 100 / 96 % |
| four constellations, Wuhan, float | 0.62 / 0.52 / 0.78 | 1.11 / 0.73 / 0.91 | 1.62 / 0.68 / 0.93 | 74 / 100 / 96 % |
| uncombined engine, integers | 1.03 / 0.98 / 1.00 | **1.59 / 1.90 / 1.66** | **2.13 / 1.20 / 0.98** | 65 / 87 / 100 % |

* **The goal is reached for the setting of the development** (GPS and Galileo, CODE), with new stations and days. In north and up the value is somewhat too cautious: the errors of the validation are smaller than those of the development. The numbers were not adjusted afterwards.
* **Too cautious for float solutions of one hour** (0.6 to 0.8), in both groups. They were not used for the fit.
* **Too optimistic in east for whole days** with GPS alone without integers and with the products of Wuhan. With Wuhan a part of it is a common shift of -0.9 ± 0.4 mm against the reference of CODE.
* **Not usable for the uncombined engine.** Its errors of 4 hours are nearly twice as large as the model says, and whole days have a common shift of -2.1 ± 0.4 mm in east. It gives no realistic standard deviation, only the formal one.
* **The north error is not only random.** Static positions are on average 1.6 mm (development) and 0.6 mm (validation) too far north after a day. At twelve stations of the development (`second_order.py`, [`results/second_order.txt`](results/second_order.txt)) the correction of the
  second-order effect of the ionosphere (`--second-order`) reduced the mean north error from 2.8 to 1.2 mm and the RMS from 3.3 to 1.6 mm; east and height hardly changed. It is off by default, and the model contains this error.
* Not tested: sessions shorter than one hour or longer than a day, simple antennas, places with obstructions. There the errors can be larger.

All numbers: [`results/development.txt`](results/development.txt), [`results/validation.txt`](results/validation.txt).

```bash
python static_sigma.py measure validation --out raw    # needs an Earthdata login for the products of Wuhan
python static_sigma.py table validation --out raw
python fit.py --out raw                                # the models; needs "measure development"
python second_order.py
```
