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
* **Reference**: the daily solution of CODE. It has errors of some millimetres itself and shares the antenna and the surroundings of the station with the test. Its own uncertainty is part of the differences and matters for whole days.
* What does not work is reported as well.
* **Chosen on 2026-12-29 with the development data, before the validation** (`ErrorModel` in `positioning/realistic.py`): correlation time 150 s; slow errors of 2.1, 3.4 and 6.4 mm in east, north and up, which lose half of their variance in 11 hours; no further
  decrease after 24 hours, because longer sessions were not tested. The values were rounded before the sampling intervals of 120 and 300 s were looked at.
* The validation also contains settings with which nothing was chosen: GPS alone, four constellations with the products of Wuhan, and the uncombined engine.
