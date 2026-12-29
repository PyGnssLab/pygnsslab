# More epochs, better positions?

A receiver in a car records five epochs per second, the base station one. pygnsslab used only the common epochs. RTKLIB-EX, which uses all, reached 86 instead of 54 % in the drives of the
[comparison](../other_software/README.md). What does pygnsslab gain, and does it gain at all?

## Rules

* **Development**: the drives through Austin (TEX-CUP) and Warsaw (Zenodo 19347614), one epoch per second, and two neighbouring stations with one epoch per second (GOPE, GOP7, 2025-11-16). Everything is chosen with them.
* **Validation**: the six drives through Tokyo and Nagoya (PPC-Dataset). No setting is chosen with them.
* Two of them were looked at before the end. They are named here so that the validation is not taken for untouched: the drives were computed with five epochs per second (a) with the settings of one per second and (b) with a smaller weight of the code alone.
  Both were **worse** than one epoch per second (39 and 36 % against 45 % of the way within 50 cm, five constellations). This started the search for the reason, which was then done with the development data only.
* **Chosen on 2026-12-29 with the development data, before the validation**: `error_correlation_time = 5` s for code and phase. Between 2 and 8 s the results differ little.
