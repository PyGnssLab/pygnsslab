# GNSS with an inertial measurement unit

What does an IMU add to RTK and PPP on a vehicle, how much better is the tight than the loose coupling, and how far does it carry without satellites?

## Rules

Written on 2026-12-28, before any file of the validation data had been opened.

* **Development**: one drive through Austin, TEX-CUP (2019-05-09, Narula et al., 2020, [doi:10.1109/PLANS46316.2020.9109873](https://doi.org/10.1109/PLANS46316.2020.9109873)).
  All settings were chosen with it, so its numbers are optimistic.
* **Validation**: the six drives of the [Precise Positioning Challenge 2024](https://github.com/taroz/PPC-Dataset) in Tokyo and Nagoya (T. Suzuki, MIT licence).
  They are processed with the default settings of the software. The class of the IMU (ADIS16505-2: `industrial`) comes from its type, not from a test.
* Three things may be taken from the validation data before the results are computed, because the descriptions could be wrong: the layout of the files, the point and frame to which the
  reference belongs (a constant difference, from the fixed epochs of RTK), and the lever arm, estimated from the motion as with TEX-CUP, if the description contradicts itself.
* Every drive is reported, also a bad one. If a drive shows an error in the program, the error is corrected, all drives are computed again, and this page says so.
* Epochs without a position count as misses: the percentages refer to all epochs of the reference.
