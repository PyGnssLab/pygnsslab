# pygnsslab user guide

This guide walks through the library from the data files to a PPP solution.
All code blocks are run against real data when the documentation is checked
(`python docs/check_guide.py`), so they show working calls.

Contents

1. [Conventions](#1-conventions)
2. [Getting data](#2-getting-data)
3. [Reading files](#3-reading-files)
4. [Satellite orbits and clocks](#4-satellite-orbits-and-clocks)
5. [Single point positioning](#5-single-point-positioning)
6. [Precise point positioning](#6-precise-point-positioning)
7. [Quality check, editing, plots](#7-quality-check-editing-plots)
8. [Extending the library](#8-extending-the-library)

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
`urs.earthdata.nasa.gov` into `~/.netrc` and pass `source="cddis"`. This
path has not been tested against the live archive.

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
| ambiguities | one per satellite arc, float | same |

After the forward filter a Rauch-Tung-Striebel smoother can run backwards
(`smoothing`; default in kinematic mode). In static mode `final_xyz` is the
forward estimate after the last epoch; the per-epoch `xyz` series shows the
convergence unless smoothing is switched on.

### What is modelled

Precise orbits and clocks; satellite antenna offsets and variations with the
nominal yaw attitude; receiver antenna offsets and variations (type-mean
ANTEX calibration) and the antenna height from the RINEX header; phase
wind-up; relativistic clock and Shapiro delays; the Sagnac effect;
hydrostatic troposphere from GPT2w with the VMF1 mapping function (Niell and
a standard atmosphere without the GPT2w grid); solid Earth tides; pole tide;
ocean tide loading; satellite code biases.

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

## 7. Quality check, editing, plots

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

## 8. Extending the library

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
