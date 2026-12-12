# pygnsslab user guide

This guide walks through the library from the data files to PPP and baseline solutions.
All code blocks are run against real data when the documentation is checked
(`python docs/check_guide.py`), so they show working calls.

Contents

1. [Conventions](#1-conventions)
2. [Getting data](#2-getting-data)
3. [Reading files](#3-reading-files)
4. [Satellite orbits and clocks](#4-satellite-orbits-and-clocks)
5. [Single point positioning](#5-single-point-positioning)
6. [Precise point positioning](#6-precise-point-positioning)
7. [Relative positioning](#7-relative-positioning)
8. [Quality check, editing, plots](#8-quality-check-editing-plots)
9. [Extending the library](#9-extending-the-library)

## 1. Conventions

* **Time.** Epochs are `numpy.datetime64[ns]` values in **GPS time**. Readers
  convert other scales (GLONASS/UTC, BeiDou time) when loading.
  `pygnsslab.gtime` converts to and from GPS week / seconds of week, day of
  year, MJD and other time scales.
* **Satellites** are three-character strings: `"G05"`, `"E11"`, `"R07"`,
  `"C23"`.
* **Observation codes** follow RINEX 3 (`"C1C"`, `"L2W"`, ...), also for data
  read from RINEX 2 files.
* **Units** are SI: metres, seconds, radians. Phases are kept in cycles in
  `ObsData` (as in the file) and converted to metres by the engines.
* **Coordinates** are Earth-fixed (ECEF) in the frame of the orbit product.

```python
import numpy as np
from pygnsslab import gtime, coords

t = gtime.from_calendar(2024, 4, 9, 12, 0, 0.0)
week, sow = gtime.gps_week_sow(t)             # 2309, 216000.0
year, doy = gtime.year_doy(t)                 # 2024, 100
utc = gtime.convert(t, "GPS", "UTC")          # 18 s earlier

lat, lon, h = coords.ecef_to_geodetic([4075580.24, 931854.13, 4801568.32])
```

## 2. Getting data

`Downloader` fetches files into a cache directory (`~/.pygnsslab`, or
`$PYGNSSLAB_DATA`, or the path you pass) and returns their paths. Files that
are already there are not downloaded again.

```python
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs_file = dl.obs("WTZR", day)                 # daily 30 s observation file
nav_file = dl.nav(day)                         # merged multi-GNSS broadcast ephemerides
products = dl.ppp_products(day, ac="COD")      # dict: sp3 (list), clk, erp, bias, antex
ionex_file = dl.ionex(day)                     # CODE global ionosphere map
gpt_file = dl.gpt_grid()                       # GPT2w troposphere grid
```

Product lines are selected with `ac` (analysis centre, e.g. `"COD"`,
`"IGS"`), `campaign` (`"OPS"` or `"MGX"`) and `solution` (`"FIN"`, `"RAP"`,
`"ULT"`). CODE's operational solution covers GPS, GLONASS and Galileo; its
MGEX solution adds BeiDou and QZSS. Dates before GPS week 2238 use the
legacy file names automatically.

NASA CDDIS needs an Earthdata account; put the credentials for
`urs.earthdata.nasa.gov` into `~/.netrc` or into the environment variables
`EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD`. Products of analysis centres
other than CODE and the IGS (e.g. `ac="WUM"`) are then taken from CDDIS
automatically; `source="cddis"` forces it for the others.

## 3. Reading files

Every reader takes plain or compressed files (`.gz`, `.Z`, `.bz2`, `.xz`,
`.zip`). `pygnsslab.io.read(path)` detects the format.

### Observations

```python
from pygnsslab import io

obs = io.read_rinex_obs(obs_file)              # RINEX 2/3/4, Hatanaka handled
print(obs.summary())

obs.epochs                                     # datetime64 array
obs.header.antenna_type, obs.header.approx_position
obs.codes("G")                                 # observation codes of GPS
c1 = obs.grid("G", "C1C")                      # (n_epochs, n_sats), NaN = missing
l1 = obs.series("G05", "L1C")                  # one satellite, one code
part = obs.select(systems="GE", interval=300, start="2024-04-09T06:00:00")
io.write_rinex_obs(part, "/tmp/wtzr_part.rnx.gz")
```

Several files of one receiver (hourly or 15-minute files) are merged with
`io.read_rinex_obs(file1, file2, ...)` or `io.merge_obs([...])`.

### Navigation, products and auxiliary files

```python
nav = io.read_rinex_nav(nav_file)              # RINEX 2/3/4
gps = nav["G"]                                 # EphemerisTable: columns as arrays
row = gps.select("G05", np.datetime64("2024-04-09T12:10:00"))
gps.record(row)["sqrta"]

sp3 = io.read_sp3(*products["sp3"])            # several days are merged
clk = io.read_rinex_clk(products["clk"])
atx = io.read_antex(products["antex"])
ant = atx.receiver(obs.header.antenna_type)    # falls back to the NONE radome
ant.pco("G01"), ant.pcv("G01", np.radians(30.0), np.radians(120.0))
sat = atx.satellite("G05", "2024-04-09")

bias = io.read_bias(products["bias"])          # SINEX-BIAS (OSB/DSB) or CODE DCB
bias.code_osb("G01", "C1C", "2024-04-09")      # metres
erp = io.read_erp(products["erp"])
xp, yp, ut1_utc, lod = erp.at(np.datetime64("2024-04-09T12:00:00"))

gim = io.read_ionex(ionex_file)
gim.vtec(np.datetime64("2024-04-09T12:00:00"), np.radians(49.1), np.radians(12.9))   # TECU

snx = io.read_sinex(dl.sinex(day))             # daily station coordinates
snx.coordinates("WTZR")
```

Other readers: `read_rinex_met` (meteorological RINEX), `read_sinex_tro`
(troposphere estimates), `read_blq` (ocean loading), `read_leap_seconds`.

## 4. Satellite orbits and clocks

Both providers have the same method: `state(sats, t, dt=0.0, velocity=False)`
returns positions (ECEF, metres) and clock offsets (seconds) at `t + dt`;
satellites without data get NaN.

```python
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.orbits.precise import PreciseEphemeris

t = np.datetime64("2024-04-09T12:00:00")
brd = BroadcastEphemeris(nav)
pos_b, clk_b = brd.state(["G05", "E11", "R07", "C23"], t)

pre = PreciseEphemeris(sp3, clk)               # clocks from the 30 s file
pos_p, clk_p, vel_p = pre.state(["G05", "E11", "R07"], t, velocity=True)
```

Broadcast positions refer to the antenna phase centre, precise ones to the
centre of mass. Both clock values include the periodic relativistic term.

## 5. Single point positioning

```python
from pygnsslab.positioning.spp import spp, SPPConfig

sol = spp(obs.select(interval=300), brd, nav, SPPConfig(systems="GE"))
sol.xyz                                        # (n_epochs, 3)
sol.clock["G"]                                 # receiver clock [m]
print(sol.summary(reference=snx.coordinates("WTZR")))

single = spp(obs.select(interval=300), brd, nav,
             SPPConfig(systems="G", ionosphere="ionex"), ionex=gim)
```

`SPPConfig.ionosphere` is `"auto"` (ionosphere-free where two frequencies
exist, else Klobuchar), `"iono-free"`, `"klobuchar"`, `"ionex"` or `"none"`.
Other options: `elevation_mask`, `code_sigma`, `system_weight`, `max_pdop`,
`outlier_sigma`, `bands`.

`pipeline.spp_auto("WTZR", "2024-04-09")` downloads the files and runs this.

## 6. Precise point positioning

The shortest way:

```python
from pygnsslab import pipeline
from pygnsslab.positioning.ppp import PPPConfig

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE", downloader=dl)
sol.final_xyz, sol.final_cov                   # static estimate after the last epoch
```

With your own files, or to control each input:

```python
from pygnsslab.models.gpt import GPT2w
from pygnsslab.positioning.ppp import ppp

cfg = PPPConfig(systems="GE", mode="kinematic", elevation_mask=10.0)
kin = ppp(obs, pre, antex=atx, bias=bias, erp=erp, config=cfg, gpt=GPT2w.read(gpt_file))
enu = kin.enu(snx.coordinates("WTZR"))         # east, north, up per epoch [m]
kin.extra["ztd"]                               # zenith total delay per epoch [m]
kin.residuals["phase"]                         # (n_epochs, n_sats) post-fit residuals [m]
kin.write_csv("/tmp/wtzr_kinematic.csv")
```

### What is estimated

| parameter | static | kinematic |
|---|---|---|
| position | constant | new at every epoch (or random walk with `kinematic_noise`) |
| receiver clock | white noise | white noise |
| inter-system biases | random walk | random walk |
| zenith wet delay | random walk (`zwd_noise`) | random walk |
| troposphere gradients | yes (`estimate_gradients`) | no |
| ambiguities | one per satellite arc, float (integers resolved afterwards with `ambiguity_resolution`, see below) | same |

After the forward filter a Rauch-Tung-Striebel smoother can run backwards
(`smoothing`; default in kinematic mode). In static mode `final_xyz` is the
forward estimate after the last epoch; the per-epoch `xyz` series shows the
convergence unless smoothing is switched on.

### What is modelled

Precise orbits and clocks; satellite antenna offsets and variations with the
nominal yaw attitude (or the attitude quaternions of the product line, an
ORBEX file passed as `attitude`); receiver antenna offsets and variations (type-mean
ANTEX calibration) and the antenna height from the RINEX header; phase
wind-up; relativistic clock and Shapiro delays; the Sagnac effect;
hydrostatic troposphere from GPT2w with the VMF1 mapping function (Niell and
a standard atmosphere without the GPT2w grid); solid Earth tides; pole tide;
ocean tide loading; satellite code and phase biases.

Without an ANTEX file the solution is biased by decimetres; without ERP the
pole tide (up to about 2 cm) is skipped.

### Ocean tide loading

Loading coefficients cannot be downloaded automatically. Request a BLQ file
for your station from the free ocean tide loading provider of the Onsala
Space Observatory (http://holt.oso.chalmers.se/loading/) and pass it:

```
pygnsslab ppp WTZR --date 2024-04-09 --blq my_stations.blq
```

or `ppp_files(..., blq="my_stations.blq")`. The station is looked up by its
four-character id. The effect is largest at coastal and island sites and in
kinematic mode.

### Options

The fields of `PPPConfig` with their defaults:

| field | default | meaning |
|---|---|---|
| `systems` | `"G"` | constellations to use |
| `mode` | `"static"` | or `"kinematic"` |
| `elevation_mask` | 7.0 | degrees |
| `interval` | None | decimate the observations [s] |
| `bands` | {} | band pair per constellation, e.g. `{"E": ("1", "7")}` |
| `exclude_satellites` | () | satellites not to use, e.g. `("C05",)` |
| `beidou2` | False | also use BeiDou-2 (C01-C18); only BeiDou-3 by default |
| `code_sigma`, `phase_sigma` | 0.30, 0.003 | metres, per frequency at zenith |
| `code_factor`, `phase_factor` | R: 5 / 1.5, C: 1.5 / 1.5 | extra factors per constellation |
| `kinematic_noise` | None | position random walk [m/√s]; None = no dynamics |
| `zwd_noise` | 1e-4 | m/√s |
| `estimate_gradients` | None | None = in static mode |
| `smoothing` | None | None = in kinematic mode |
| `solid_tides`, `pole_tide`, `ocean_loading`, `windup`, `satellite_antenna`, `receiver_antenna` | True | model switches |
| `exclude_eclipsed` | False | drop satellites in the Earth's shadow |
| `repair_clock_jumps` | True | millisecond jumps on code or phase only |
| `slip` | `SlipConfig()` | cycle slip thresholds |
| `outlier_sigma`, `phase_floor`, `code_floor` | 4.0, 0.03, 3.0 | post-fit residual test |
| `ambiguity_resolution` | False | resolve the integer ambiguities (next section) |
| `ar` | `ARConfig()` | thresholds of the ambiguity resolution |

### Ambiguity resolution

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
    config=cfg, gpt=gpt_file, attitude=products["attitude"], satellite_antex=products["satellite_antex"],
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
   a ratio test.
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
| `wl_tolerance`, `wl_max_sigma` | 0.25, 0.10 | wide lane: distance from an integer and sigma of the arc mean [cycles] |
| `max_sigma_factor` | None | partial fixes: largest loss of precision against fixing everything (None: 1.5 static, 1.1 kinematic) |
| `round_probability`, `round_max_fraction`, `round_sigma_scale` | 0.9999, 0.25, 3 | sequential rounding of well determined ambiguities |

What to expect is shown in the validation section of the README: the east
component gains most, short sessions gain most (30 minutes fixed are as good
as many hours float), heights hardly change. GLONASS (FDMA) and BeiDou
ambiguities stay float; they still contribute to the solution.

### Signal matching: when the product lacks the tracked signal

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

### Attitude files (ORBEX) without a frame type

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

## 7. Relative positioning

Two receivers observing the same satellites: the differences of their
observations are free of the satellite clocks and biases and, on short
baselines, of orbit errors and the atmosphere. The position of the *rover*
is determined relative to the *base*, whose coordinates are held fixed.
Broadcast ephemerides are sufficient.

```python
base_xyz = snx.coordinates("WTZR")
rel = pipeline.relative_auto("WTZZ", "WTZR", day, systems="GE", base_position=base_xyz, downloader=dl)
print(rel.summary())
rel.info["baseline"], rel.info["baseline_length"]      # rover minus base [m]
rel.final_xyz                                          # rover coordinates = base + baseline
```

or with data already read (here kinematic: one position per epoch):

```python
from pygnsslab.positioning.relative import RelativeConfig, relative

rover = io.read_rinex_obs(dl.obs("WTZZ", day))
cfg = RelativeConfig(systems="GE", mode="kinematic")
kin_rel = relative(rover, obs, brd, base_position=base_xyz, antex=atx, config=cfg)
kin_rel.extra["fixed"].mean()                          # share of epochs with fixed ambiguities
kin_rel.enu(snx.coordinates("WTZZ")).std(axis=0)       # scatter of the epoch solutions [m]
```

How it works (module `positioning.relative`): the between-receiver
differences of code and phase on both frequencies enter a Kalman filter with
the rover position, a receiver clock difference per constellation and
frequency, and one ambiguity per satellite and frequency. Differences of
these ambiguities between satellites (double differences) are integers; they
are resolved at every epoch with the same machinery as in PPP and the float
state is conditioned on them. On short baselines this works from the first
epoch on, so every epoch of a kinematic solution is at the millimetre to
centimetre level.

| baseline | what the engine does |
|---|---|
| below 500 m | ionosphere neglected, troposphere from the model at both ends |
| longer | the between-receiver ionospheric delay of every satellite is estimated as a Gauss-Markov process (correlation time `iono_correlation_time`, 300 s) whose sigma is `iono_sigma_ppm` (3 ppm) of the *current* baseline length: tight on a few kilometres, loose on tens of kilometres, where the ambiguities then need some minutes to be fixed; a rover driving towards the base gets the tighter constraint as it approaches |
| above 5 km, or more than 200 m height difference | a relative zenith wet delay is estimated as well |

`estimate_ionosphere` and `estimate_troposphere` override these choices. In
quiet ionospheric conditions `iono_sigma_ppm=1` fixes baselines of 5 to 15 km
noticeably faster; the default of 3 ppm is the safer one near the solar
maximum.

The code observations are weighted with `code_sigma` = 0.3 m in static and
1 m in kinematic mode: the code errors of a moving antenna (multipath,
diffraction in a city) are large and correlated over many seconds, and with
0.3 m the float solution of a car drive became over-optimistic, so that wrong
integers passed the ratio test (see the README, "Moving receivers").

Other fields of `RelativeConfig`: `systems`, `mode`, `elevation_mask` (10°),
`interval`, `bands`, `phase_sigma`, `kinematic_noise`,
`ambiguity_resolution`, `ar` (an `ARConfig`), `slip`, `outlier_sigma`.

Things to keep in mind:

* The rover coordinates are only as good as the base coordinates: an error
  of the base shifts the rover by the same amount (the baseline itself
  hardly changes, about 1 mm per metre of error over 20 km). Without
  `base_position` the approximate position of the RINEX header is used;
  `relative_auto` looks for reference coordinates first.
* Give an ANTEX file when the antennas differ; the type calibrations are
  applied at both ends.
* The two receivers must have common epochs and track the same two
  frequency bands. Ambiguities are fixed between satellites that both
  receivers track with the same pair of signals; GLONASS stays float.
* Beyond some tens of kilometres use precise orbits
  (`relative_auto(..., orbits="precise")`) and expect a float-like
  convergence; very long baselines are better processed with PPP.

On the command line:

```
pygnsslab relative WTZZ WTZR --date 2024-04-09 --systems GE --compare
pygnsslab relative rover.rnx base.rnx --base-position 4075580.33 931853.98 4801568.33 --mode kinematic --out track.csv
```

### Positions at other times (cameras, sensors)

`sol.interpolate(times)` gives positions at arbitrary times, for example the
exposure times of a camera. Receivers that do not steer their
clock to GPS time (u-blox modules are often several milliseconds off) tag
the epochs in receiver time, while the estimated position belongs to the
true time of reception; `interpolate` corrects for the estimated receiver
clock (`reception_epochs()`), which at 20 m/s and 10 ms is 20 cm:

```python
times = kin.epochs[100:103] + np.timedelta64(250, "ms")
kin.interpolate(times)                         # (3, 3) ECEF positions [m]
kin.reception_epochs()[:2] - kin.epochs[:2]    # receiver clock offset per epoch
```

## 8. Quality check, editing, plots

```python
from pygnsslab.preprocess.quality import quality_check

report = quality_check(obs)
print(report.summary())
report.systems["G"].mp1_rms                    # code multipath on L1 [m]
```

```python
from pygnsslab import plot                     # needs matplotlib

plot.report(kin, snx.coordinates("WTZR"), "/tmp/wtzr_report.png")
plot.position_series(kin, snx.coordinates("WTZR"), "/tmp/wtzr_enu.png", theme="dark")
plot.skyplot(kin, "/tmp/wtzr_sky.png")
plot.residuals(kin, "phase", "/tmp/wtzr_res.png")
```

The same from the command line:

```
pygnsslab qc file.crx.gz --satellites
pygnsslab convert file.crx.gz -o part.rnx --systems GE --interval 300
pygnsslab ppp file.crx.gz --mode kinematic --plot report.png --out epochs.csv
```

## 9. Extending the library

The packages depend on each other in one direction only:

```
constants, gnss, gtime, coords
   └─ io            readers return plain data objects, no processing
   └─ download      knows archives and file names, nothing about formats
   └─ orbits        consume io objects, expose state(sats, t, dt)
   └─ models        pure functions of geometry and time
   └─ preprocess    work on observation grids
   └─ positioning   engines combining the above
   └─ pipeline, cli convenience layers
```

* **A new file format**: add a module in `pygnsslab/io` with a `read_*`
  function returning a small class or dataclass, export it in
  `io/__init__.py`, and add it to `detect_format` if it can be recognised.
* **A new orbit source**: any object with `has(sat)`, `state(sats, t, dt,
  velocity)`, `name` and `reference_point` can be passed to `spp` and `ppp`.
* **A new correction model**: write a function in `pygnsslab/models` and add
  its contribution where the engine builds the range corrections (the
  section "range corrections" in `positioning/ppp.py`), behind a
  `PPPConfig` switch.
* **A new archive**: add URL patterns in `download/manager.py`; the
  `_from_listing` and `_first_existing` helpers cover archives with and
  without directory listings.
* **A new engine** (for example ambiguity resolution or baselines) can build
  on `positioning.observables.select_signals`, the cycle slip detector, the
  orbit providers and the model functions without touching the readers.
