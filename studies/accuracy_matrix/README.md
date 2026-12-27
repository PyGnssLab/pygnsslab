# How accurate is every engine, with every constellation and signal?

The other studies answer single questions, each with its own stations and days, so their numbers
cannot be compared with each other. Here every engine works on the same data. The table is made again
before every release and compared with the one before; a change that nobody intended shows up.

```bash
python matrix.py run --out raw --jobs 4                      # some hours; continues where it was stopped
python matrix.py table raw --json results/0.9.0.json         # the table, and the numbers of all solutions
python matrix.py compare results/0.8.0.json results/0.9.0.json
```

The Wuhan products come from the archive of NASA (Earthdata login).

## Rules

They were fixed before the first result was known.

* **No setting of the software is chosen with these data.** Otherwise the table would describe the
  data and no longer the software. Whoever wants to improve an engine works with the other studies and looks
  here at the end.
* **Days**: one Wednesday per season, 2026-01-21, 2026-04-08, 2026-07-29 and 2026-10-21. None of them was used before. For
  22 April and 22 July the archive has no Wuhan products, so the nearest Wednesdays with products were taken.
* **Stations**: the Earth is divided into twelve regions. From each comes the first station in alphabetical order that is in the
  daily solution of CODE and records all four constellations with all signals of the table, at least 95 % of the time, on all four days.
  Stations with which settings had been chosen earlier (BRUX, WTZR, KOUR, HARB, POTS, KIRU, NKLG, MGUE, REYK) are left out. Every station is
  used on two days, 24 station-days in total.
* **Baselines**: for lengths up to 1 km, 1 to 5, 5 to 20 and 20 to 100 km the first two pairs in alphabetical order whose receivers
  record all four constellations on all four days. Between 5 and 20 km there is only one.
* **Reference**: the coordinates of the daily solution of CODE. They come from the data of the same receivers, so an error that all
  programs share (the antenna, the surroundings of the station) is not visible here. The coordinates themselves are good to a few millimetres.
* **Settings**: the defaults, except for what the row says, with ocean loading, and with the same products (`WUM0MGXRAP`) in
  all rows of PPP except those marked with CODE. In the rows `ppp-uc … fixed` the option `fix_final` is on.
* **As if moving**: a new position at every epoch of 30 s although the antenna stands still. This shows the noise and the
  convergence, but not what a vehicle adds (obstructions, vibration); see `studies/moving_base` and `studies/po_valley_rtk_ppp`.
* A solution that fails or crashes is counted and never left out silently.
* **Statistics**: the median over the stations and days (a typical day) and the RMS over all of them (with the bad days). A station
  stays in the table even if it turns out to be a difficult one: BREW receives E5a, L5 and B2a from only four of ten satellites. For the
  kinematic solutions the table also gives the share of the epochs whose error is more than five times the standard deviation that the
  solution itself states. A weak solution that says so is acceptable, a wrong one that claims to be good is not.
* `ppp` smooths kinematic solutions by default, `ppp-uc` only filters forward. The row `ppp GE fixed, not smoothed` is the one to compare `ppp-uc` with.

Network RTK is not in the table yet.
