# PPP with integer ambiguities

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.positioning.ppp import PPPConfig

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
gpt_file = dl.gpt_grid()
snx = io.read_sinex(dl.sinex(day))                 # coordinates to compare with
```
:::

## Ambiguity resolution

With products whose clocks and satellite phase biases keep the ambiguities
integer, PPP can fix them like a baseline solution does. By default
`ppp_auto(..., ambiguity_resolution=True)` uses the all-frequency rapid
products of Wuhan University (`ac="WUM"`, campaign `MGX`, solution `RAP`,
from CDDIS): code and phase biases of all GPS, Galileo and BeiDou-3
signals, available about a day later. Without an Earthdata login, or for
days without these products, it falls back to the CODE final products
(GPS and Galileo phase biases) with a warning; `pipeline.resolve_products`
makes that choice and can be called directly. Pass `ac="COD"` to use CODE
anyway.

```python
fix = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE", ambiguity_resolution=True, downloader=dl)
print(fix.summary(snx.coordinates("WTZR")))
fix.info["ambiguity_resolution"]               # fixed epochs, fix rate, signal groups
fix.info["float_final_xyz"], fix.final_xyz     # float and fixed coordinates
fix.extra["fixed"]                             # per epoch: was the solution fixed?
```

`ppp_auto` then fetches two more files: the satellite attitude (ORBEX) and
the ANTEX version that was in use when the products were computed. The
second one matters more than it seems: the antenna offsets of satellites are
revised now and then, and an offset that differs from the one behind the
clock product shifts the ambiguity of that satellite by a fraction of a
cycle (27 mm, a quarter of a narrow-lane cycle, for G28 between April 2024
and today's file). With your own files:

```python
from pygnsslab.positioning.ambiguity import ARConfig

products, line = pipeline.resolve_products("2024-04-09", "GE", ambiguity_resolution=True, downloader=dl)
cfg = PPPConfig(systems="GE", mode="kinematic", ambiguity_resolution=True, ar=ARConfig(ratio=3.0))
kin_fix = pipeline.ppp_files(
    obs, products["sp3"], products["clk"], products["antex"], products["bias"], products["erp"],
    config=cfg, troposphere=gpt_file, attitude=products["attitude"], satellite_antex=products["satellite_antex"],
)
enu_fixed = kin_fix.enu(snx.coordinates("WTZR"))
float_xyz = kin_fix.info["float_xyz"]          # the float solution of the same run
```

How it works (module `positioning.ambiguity`):

1. *Wide lane.* For every arc the Melbourne-Wübbena combination is averaged
   (with the satellite biases and the antenna corrections applied). The
   values of all satellites share a receiver bias; what remains is the
   integer `N1 - N2`.
2. *Narrow lane.* The float ionosphere-free ambiguity of the filter and the
   wide lane give a float `N1` with a wavelength of 10.7 cm. Differences
   between satellites of one constellation and signal type are integers.
   Those that are well determined on their own are fixed one after the
   other; the rest by integer least squares (LAMBDA) with partial fixing and
   a ratio test. Integers that contradict the float solution (`max_misfit`)
   are searched again without fixing single ones first, or rejected.
3. *Fixed solution.* The float state of the epoch is conditioned on the
   integers. Nothing is fed back into the filter, so a wrong decision at one
   epoch cannot spoil the following ones.

In static mode the ambiguities of finished arcs stay in the filter, and
`final_xyz` comes from fixing all arcs of the session together. In kinematic
mode every epoch is fixed on its own, from the smoothed state if the
smoother is on. An epoch stays float (`extra["fixed"]` is False) when too few
ambiguities can be fixed: in the first minutes, after a loss of lock on all
satellites, or when a partial set would leave the position essentially
float.

| `ARConfig` field | default | meaning |
|---|---|---|
| `ratio` | 3.0 | acceptance threshold of the ratio test |
| `success_rate` | 0.99 | required bootstrapped success rate of the fixed set |
| `min_fixed` | 4 | smallest number of fixed ambiguities |
| `min_arc_time` | 600 | an arc is used after this many seconds |
| `wl_tolerance`, `wl_max_sigma`, `wl_margin` | 0.25, 0.10, 0 | wide lane: largest distance from an integer and largest sigma of the arc mean [cycles], number of sigmas it must stay away from 0.5 cycles |
| `mw_noise_floor`, `mw_correlation_time`, `mw_elevation_weighting` | 0.15, 30, False | model of that sigma: noise [cycles], correlation time [s] of the code errors, noise and weights by elevation |
| `max_sigma_factor` | None | partial fixes: largest loss of precision against fixing everything (None: 1.5 static, 1.1 kinematic) |
| `hold`, `hold_tolerance` | False, 0.35 | hold the integers of the last accepted fix; largest distance from the float values [cycles] |
| `max_misfit` | None | largest weighted square sum of the changes per integer; above it all ambiguities are searched together without rounding single ones first, and the fix is rejected if that does not help (None: 200 in the PPP engines, no limit in relative positioning) |
| `max_exclusions`, `exclusion_sigma` | 0, 3 | search again without up to this many ambiguities that contradict the others |
| `round_probability`, `round_max_fraction`, `round_sigma_scale` | 0.9999, 0.25, 3 | sequential rounding of well determined ambiguities |

**Earlier first fix (option).** `ARConfig.fast()` and `UCPPPConfig.fast()`, on the
command line `--fast-ar`, select other rules:

* the threshold of the ratio test depends on the number of ambiguities
  (`ratio="ffrt"`, fixed failure rate, Verhagen and Teunissen 2013): about 3 for
  8 of them, 2 for 15 and at least 1.5 (`ratio_success`, `ratio_floor`). Where the
  fixed position has a formal sigma above 3 cm a ratio of 3 is still required
  (`weak_sigma`, `weak_ratio`);
* the integers of the last accepted fix are held as long as their arcs continue
  and the float solution stays within 0.35 cycles of every one of them;
* wide lanes are accepted by the accuracy of the Melbourne-Wübbena mean, not
  after ten minutes.

```python
from pygnsslab.positioning.ambiguity import ARConfig

quick = PPPConfig(systems="GEC", mode="kinematic", ambiguity_resolution=True, ar=ARConfig.fast())
print(quick.ar.ratio, quick.ar.hold)           # ffrt True
```

| one-hour cold starts (192 per row) | first fix, median / 90 %: default | option | wrong epochs (sessions): default | option |
|---|---:|---:|---:|---:|
| ionosphere-free (`ppp`), static | 10.5 / 25.0 min | 7.0 / 10.0 min | 4 (2) | 5 (1) |
| ionosphere-free (`ppp`), kinematic | 10.0 / 17.0 min | 6.0 / 8.5 min | 5 (1) | 0 (0) |
| uncombined (`ppp_uc`), static | 13.0 / 28.0 min | 4.5 / 12.0 min | 0 (0) | 0 (0) |
| uncombined (`ppp_uc`), kinematic | 13.0 / 23.5 min | 4.5 / 7.0 min | 0 (0) | 0 (0) |

The default runs use GPS and Galileo, the option adds BeiDou-3. A fix counts as
wrong if it is more than 5 cm (horizontally) or 10 cm (height) from the smoothed
24-hour solution of the day. These rules are not the default: they were chosen with
four stations on one day and one car drive, and they rely on many satellites.
With GPS and Galileo only, the ionosphere-free engine had 37 wrong epochs with
them against 9 with the default rules. Use them with GPS, Galileo and BeiDou-3
together. Data, steps and limits:
[studies/ppp_ar_convergence](../../studies/ppp_ar_convergence/README.md).

What to expect is shown in the validation section of the README: the east
component gains most, short sessions gain most (30 minutes fixed are as good
as many hours float), heights hardly change.

**GLONASS in PPP-AR.** No analysis centre publishes GLONASS satellite phase
biases, so by default GLONASS ambiguities stay float in PPP (they still
contribute to the solution). pygnsslab can estimate the biases for a day
from a network of stations and then fix GLONASS as well:

```python
from pygnsslab import pipeline
from pygnsslab.positioning.ppp import PPPConfig

# 1. network: GLONASS satellite biases on top of the Wuhan rapid products
stations = ["WTZR", "WTZS", "ONSA", "GOP6", "KIRU", "SPT0", "BRUX", "EIJS"]   # better: 30-60 stations
gb = pipeline.glonass_biases(stations, "2026-10-13", jobs=4, output="GLO_20262860.BIA.gz")
print(gb.summary())

# 2. PPP with them (same day, same product line)
cfg = PPPConfig(systems="GER", mode="kinematic", ambiguity_resolution=True)
sol = pipeline.ppp_auto("VIS0", "2026-10-13", config=cfg, ac="WUM", campaign="MGX", solution="RAP",
                        glonass_biases="GLO_20262860.BIA.gz")
print(sol.info["glonass"])                        # receiver rates found
print(sol.extra["glonass_fixed"][sol.valid].mean())  # share of epochs with GLONASS integers
```

With the 8 stations above the network step takes about 3 minutes (4
processes, 24 h of 30 s data each) and VIS0, which is not part of it, has
GLONASS integers in 99 % of its epochs. The receiver's GLONASS wide-lane
and narrow-lane inter-frequency bias rates are estimated on the way (or given: `glonass_wl_rate`,
`glonass_ifb_rate`). In our validation GLONASS integers did not improve the
PPP solution over GLONASS float ambiguities, and Trimble and Topcon
receivers rarely fix; read
[GLONASS ambiguity resolution with network biases](../glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)
before relying on it. In relative positioning GLONASS ambiguities are fixed
without any of this ([baselines](baselines.md)).

## Signal matching: when the product lacks the tracked signal

A satellite bias (OSB) in a SINEX-BIAS file belongs to one RINEX
observation code, e.g. `L1C`, `L1W` or `C5Q`. The analysis centres do not
all publish the same set:

| product (examples) | GPS phase OSBs | GPS code OSBs | Galileo |
|---|---|---|---|
| CODE final (`COD0OPSFIN`) | every tracking mode of L1/L2 | `C1C`, `C1W`, `C2W`, `C2L`, ... | `C1C`/`C1X`, `C5Q`/`C5X`, ... |
| NRCan (`EMR0OPSFIN`) | `L1W`, `L2W` only | `C1W`, `C2W` (+ `C1C`) | – |
| JAXA (`JAX0MGXFIN`), GFZ (`GFZ0MGXRAP`) | a subset (`L1W`, ...) | a subset | `C1C`, `C5Q` only, no `X` |

A receiver reports whatever it tracks: many give `C1C`/`L1C` and `C2W`/`L2W`
for GPS, some only the combined data+pilot channels `C1X`/`C5X` for
Galileo. Up to version 0.3 the engines looked biases up by the exact
observation code; a missing one meant no bias for that satellite and band,
and so no integer ambiguity for it. With the NRCan products *no* GPS
satellite could be fixed at a receiver that tracks `L1C`.

`PPPConfig(osb_matching=...)` (and the same field of `UCPPPConfig`) chooses
the behaviour:

* `"lenient"` (default since 0.4) does three things:
  1. **Bias-aware signal choice.** When a receiver tracks several modes on a
     band, the modes the product has code OSBs for are preferred
     (`BiasData.signal_priority`, `observables.bias_priority`). With a JAXA
     product (`C1C` biases, no `C1W`) a receiver with both `C1C` and `C1W`
     then uses `C1C`; with CODE, which has both, nothing changes.
  2. **Phase OSB of another tracking mode of the same band.** All tracking
     modes of one carrier are phase-aligned (RINEX 3 quarter-cycle
     convention), and the analysis centres publish identical phase OSBs for
     them; the CODE file shows it (`L1C`, `L1W`, `L1L`, `L1X` agree to the
     last digit). So `L1C` may take the `L1W` value, Galileo `L1X` the `L1C`
     one, and so on. Other components of the same signal come first, then the
     remaining modes of the band (`io.bias.phase_substitutes`).
  3. **Code OSB of another component of the same signal only.** Data,
     pilot and combined channels of one signal share their code bias:
     Galileo E1 `B`/`C`/`X`, E5a/E5b `I`/`Q`/`X`, GPS L2C `S`/`L`/`X`, L5
     `I`/`Q`/`X`, the P(Y) code `P`/`W`/`Y`, BeiDou B1I `I`/`Q`/`X`, B1C/B2a
     `D`/`P`/`X`, ... (table `io.bias.CODE_EQUIVALENTS`). Different signals on
     one band are *never* mixed: GPS `C1C` (C/A) and `C1W` (P(Y)) differ by
     the P1-C1 bias, up to a few nanoseconds (metres), so a `C1C`
     observation without a `C1C` OSB stays uncorrected (and is not used for
     ambiguity resolution) even if `C1W` is there.
* `"strict"`: exact observation codes only, the behaviour of 0.3. Use it to
  reproduce old results or to check that a substitution is not the cause of
  a problem.

An exact match always wins; substitutes are only looked for when the exact
code is missing. Every substitution is reported:

```python
from pygnsslab.io.bias import code_substitutes, phase_substitutes

print(code_substitutes("E", "C1X"), code_substitutes("G", "C1C"))   # ['C1C', 'C1B'] []
print(phase_substitutes("G", "L1C")[:3])                             # ['L1W', 'L1P', 'L1Y']

b = io.read_bias(products["bias"])
value, used = b.find_phase_osb("G05", "L1P", matching="lenient")    # metres, and the code it came from
print(used, b.signal_priority("G", ["1", "2"]))

print(kin_fix.info["osb_matching"])           # "lenient"
print(kin_fix.info["bias_substitutions"])     # {system: [(observed, used, n_satellites), ...]}, {} = all exact
```

`summary()` prints them as well, e.g.
`bias substitutions (lenient matching): G L1C <- L1W (23 sat)`. From the
command line: `pygnsslab ppp ... --ar --osb-matching strict`.

What it changes (2026-10-12, WTZR, ALIC and UNB3, two 6 h kinematic
sessions each, forward filter only, 2-minute arcs; fixed epochs of the
second half of each session against the IGS daily SINEX solution; script
and logs in the project files under `pppar/lenient_validation/`):

| product | constellations | strict: fix rate | lenient: fix rate | sessions without any fix (strict → lenient) | fixed H / U RMS, lenient [cm] |
|---|---|---:|---:|---|---|
| CODE `COD0OPSFIN` | GE | 96.6 % | 96.6 % (identical) | 0 → 0 | 1.0 / 2.2 |
| NRCan `EMR0OPSFIN` | G | 0.0 % | 88.9 % | 6 → 0 | 1.2 / 2.5 |
| JAXA `JAX0MGXFIN` | GE | 61.2 % | 96.0 % | 2 → 0 | 1.1 / 2.4 |
| GFZ `GFZ0MGXRAP` | GE | 60.8 % | 91.0 % | 2 → 0 | 1.0 / 2.2 |

With CODE every bias matches exactly and the result is bit-for-bit the same.
The sessions without any fix were UNB3 (Galileo `C1X`/`C5X` only, which JAXA
and GFZ do not publish) and every NRCan session (`L1C` tracked, `L1W`
published). Where both modes fixed, the coordinates agree within the noise:
lenient matching only adds satellites, it does not move the solution.

## Attitude files (ORBEX) without a frame type

ORBEX files declare in `FRAME_TYPE` whether the quaternions are Earth-fixed
(`ECEF`) or inertial (`ECI`). The GFZ files (`GFZ0MGXRAP_..._ATT.OBX`)
leave that keyword empty and give only `COORD_SYSTEM IGc20`; version 0.3
rejected them ("only Earth-fixed attitude records are supported") and fell
back to the nominal attitude. `read_orbex` now infers the frame from
`COORD_SYSTEM` (a terrestrial frame such as IGS20, IGc20, IGb14 or ITRF2020,
or none at all, means Earth-fixed) and records that in the header:

```python
from pygnsslab.io.orbex import frame_type

print(frame_type({"FRAME_TYPE": "", "COORD_SYSTEM": "IGc20"}))   # ('ECEF', True): inferred
att = io.read_orbex(products["attitude"])
print(att.header["FRAME_TYPE"], att.header.get("FRAME_TYPE_INFERRED"))
print(att.nadir_misalignment(io.read_sp3(*products["sp3"])))    # degrees, ~0 for a correct reading
```

An inference can be wrong, so `pipeline.load_products` (and everything that
uses it: `ppp_files`, `ppp_auto`, the command line) checks every attitude
file against the orbit: the body +z axis of a GNSS satellite points to the
Earth's centre. If the median angle between the two exceeds 10° the file
is dropped with a warning, the nominal attitude is used, and
`Products.files["attitude_rejected"]` holds the angle
(`load_products(..., check_attitude=False)` turns this off). For the GFZ
file of 2026-10-12 the angle is 0.002°: the quaternions are Earth-fixed, as
for CODE. Files that really are inertial (`FRAME_TYPE ECI`, `J2000`,
`ICRF`, ...) are still refused with a clear message; rotating them to the
Earth-fixed frame is not implemented.
