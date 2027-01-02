# pygnsslab user guide

This guide walks through the library from the data files to PPP, baseline
and network RTK solutions.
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
8. [Uncombined PPP](#8-uncombined-ppp)
9. [Network RTK](#9-network-rtk)
10. [GNSS with an IMU](#10-gnss-with-an-imu)
11. [Quality check, editing, plots](#11-quality-check-editing-plots)
12. [Reference frames and maps](#12-reference-frames-and-maps)
13. [Extending the library](#13-extending-the-library)

The publications behind every module are listed in [references.md](references.md). The theory behind it all, from the
beginning and with derivations, is in the textbook [GNSS from the ground up](../theory/README.md).

Which names and options stay as they are: [the public interface](interface.md).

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
gpt_file = dl.gpt_grid()                       # GPT2w troposphere grid (gpt_grid(5, "gpt3") for GPT3)
vmf3_files = dl.vmf3_grids(day)                # VMF3 + gradient grids of the day (00 UT .. next 00 UT)
epn_file = dl.euref_sinex(day)                 # EPN daily combined coordinates (European stations)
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
gim.vtec(np.datetime64("2024-04-09T12:00:00"), np.radians(49.1), np.radians(12.9))   # TECU; an error if the maps belong to another day

snx = io.read_sinex(dl.sinex(day))             # daily station coordinates
snx.coordinates("WTZR")
```

**Incomplete files.** A damaged or incomplete compressed file gives a `FormatError` with its name. A text file that was cut off is read as far as it goes, with a warning if the end mark of its format is missing
(SP3, ANTEX, SINEX, IONEX, ORBEX) or if a RINEX file ends in the middle of a line. RINEX has no end mark, so a file that was cut exactly between two lines is not noticed: look at the number of epochs. `Downloader` keeps complete files only.

**Antennas.** If the calibration file does not know the receiver antenna, or if the observation file names none, the engines warn and go on without the correction; the height can then be wrong by 10 cm and more.
`sol.info["receiver_antenna"]` (baselines: `sol.info["antennas"]`) says which calibration was used. A missing radome is replaced by `NONE` without a warning, as is usual in the IGS.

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
`outlier_sigma`, `outlier_floor`, `outlier_test`, `bands`.

The Klobuchar model needs the coefficients of the navigation file (`nav`). If it is not given, or if the file has none, the ionosphere is not corrected:
a warning says so, and `sol.info["signals"]` names the model `"none"`. The positions are then wrong by 4 to 12 m (RMS, 16 stations), mostly in height.

**A wrong code.** Every residual is compared with its own standard deviation, and the satellite that explains the misfit best is removed. If a second one explains it as well and the position without it is another one, none is removed, and
`sol.extra["unresolved_outlier"]` marks the epoch; its standard deviation is large. The versions before 0.9.0 compared the residual with the standard deviation of the observation, which often removes a good satellite if there are few.
`SPPConfig(outlier_test="residual")` is this former test. On days without bad satellites both give practically the same ([study](../studies/single_point/README.md); [theory](../theory/13-single-point-positioning.md#138-finding-a-bad-observation)).
Real observations of twelve stations with GPS, 60 m added to the code of one satellite:

| satellites | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|
| `"residual"`, before 0.9.0: right satellite removed / wrong one | 17 / 39 % | 42 / 40 % | 68 / 24 % | 86 / 13 % | 93 / 6 % |
| `"redundancy"`, default: right satellite removed / wrong one | 0 / 1 % | 77 / 1 % | 98 / 1 % | 100 / 0 % | 100 / 0 % |
| `"redundancy"`: none removed, epoch marked | 72 % | 18 % | 1 % | 0 % | 0 % |

`pipeline.spp_auto("WTZR", "2024-04-09")` downloads the files and runs this.

With precise orbits and clocks (`spp(obs, pre, ...)`) give the satellite code biases of the same products as well,
`spp(..., bias=bias)`. Without them a position from one frequency is two to three times worse, because the clocks refer to other
signals. With broadcast ephemerides the group delays of the message are applied automatically.

Precise orbits belong to the centre of mass of the satellites. With the antenna calibrations, `spp(..., bias=bias, antex=atx)`, the offsets of their antennas are applied.
At 29 stations the error (RMS, 3D, GPS, ionosphere-free) was 2.01 m without and 1.55 m with them; with broadcast ephemerides it was 1.87 m.
In some products of Wuhan the clocks of BeiDou-2 and BeiDou-3 differ by more than 80 m (2026-01-21 and 2026-04-08, not from July on). Do not use BeiDou alone with them.

**GPS L5, BeiDou B1C, B2a and B2b.** The group delays of these signals are not in the old navigation messages, so not in RINEX 3
files, only in the new messages in RINEX 4 files. `spp_auto` and `pygnsslab spp` load such a file by themselves if you ask for these signals
(`bands={"C": ("1", "5")}`); otherwise use `dl.nav(day, version=4)` or `--nav-version 4`. Without the delays a constellation is left out,
with a message; if there is no other one, the position is computed with delays of zero, also with a message.
Median 3D error of 144 epochs on 2026-06-15, with version 0.7.0 and since 0.8.0:

| signals | KIR8, 0.7.0 | 0.8.0 | WTZR, 0.7.0 | 0.8.0 |
|---|---:|---:|---:|---:|
| GPS L1, L5 | 8.4 m | 1.7 m | 10.0 m | 2.4 m |
| BeiDou B1C, B2a | 22.6 m | 1.2 m | 19.3 m | 1.6 m |
| BeiDou B1I, B2a | 4.8 m | 1.1 m | 8.2 m | 1.9 m |
| BeiDou B1I, B2b | 15.1 m | 1.2 m | | |
| for comparison: BeiDou B1I, B3I | 1.3 m | 1.3 m | 2.5 m | 2.5 m |

PPP and baselines do not depend on this: their clocks and biases come from the products, or drop out.

### Velocity from Doppler

Receivers also record the Doppler shift of the carriers (observation codes `D1C`, `D2W`, ...). It gives the
velocity of the receiver at every epoch, without a difference between epochs and without
ambiguities:

```python
from pygnsslab.positioning.velocity import VelocityConfig, doppler_velocity

doppler_velocity(obs.select(interval=300), brd, sol, VelocityConfig(systems="GE"))    # adds to any solution:
sol.extra["velocity_east"], sol.extra["velocity_north"], sol.extra["velocity_up"]     # [m/s]
sol.extra["speed"], sol.extra["course"]        # horizontal [m/s], clockwise from north [deg]
```

```
pygnsslab spp rover.rnx --velocity --out rover.csv
pygnsslab relative rover.rnx base.rnx --mode kinematic --velocity --out rover.csv
```

At the station JOZE, which does not move, 3000 epochs at 1 Hz (2025-11-27, broadcast orbits, GPS + Galileo +
BeiDou) have a scatter of 2.3, 2.7 and 6.0 mm/s (east, north, up) and a mean below 1 mm/s; with
GPS alone 4.7, 4.9 and 16.6 mm/s. In motion the noise of the Doppler loops and multipath are larger. A
position with an error of some metres is sufficient. The value belongs to the epoch or to the time
just before it, depending on how the receiver measures the Doppler shift.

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
kin = ppp(obs, pre, antex=atx, bias=bias, erp=erp, config=cfg, troposphere=GPT2w.read(gpt_file))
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
hydrostatic troposphere and mapping functions from the chosen troposphere
model (VMF3 with a priori gradients — the default —, GPT3, GPT2w with VMF1
or Niell with a standard atmosphere; see [Troposphere models](troposphere.md)
and the next section); solid Earth tides; pole tide;
ocean tide loading; satellite code and phase biases.

Without an ANTEX file the solution is biased by decimetres; without ERP the
pole tide (up to about 2 cm) is skipped.

### Troposphere model

`ppp_auto` (and `ppp_uc_auto`, `relative_auto`, `network_rtk_auto`) take
`troposphere="vmf3" | "vmf3-site" | "gpt3" | "gpt2w" | "niell"`; the
default is `"vmf3"` (GPT3 when the files of the day are not published yet;
`"gpt2w"` reproduces versions up to 0.3). VMF3 (Vienna Mapping Functions 3 with the GRAD a
priori gradients, from the ECMWF weather model every six hours) is the most
accurate choice for data older than about a day; GPT3 is its empirical
counterpart without daily files. `pipeline.troposphere_model` returns the
model object for the low-level engines (argument `troposphere`):

```python
sol_vmf3 = pipeline.ppp_auto("WTZR", day, systems="GE", troposphere="vmf3", downloader=dl)
sol_vmf3.info["troposphere"]                   # 'VMF3 grid 1x1 + GRAD gradients'
vmf3 = pipeline.troposphere_model("vmf3", day, dl)
d = vmf3.delay(np.datetime64("2024-04-09T12:00"), np.radians(49.14), np.radians(12.88), 666.0,
               np.radians([5.0, 30.0]), np.radians([0.0, 90.0]))
d.zhd, d.zwd, d.mh, d.gradient                 # zenith delays [m], mapping factors, a priori gradient delay [m]
```

On the command line: `--troposphere vmf3`, or `--vmf3 FILES` with your own
grid or site-wise files. Models, data sources, interpolation, options and
a validation on ~300 stations are described in
[docs/troposphere.md](troposphere.md).

### Ocean tide loading

The tides of the oceans load the crust; stations near the coast move by up to
several centimetres in height within hours. The displacement is computed from
coefficients of the station (BLQ format). Those of the about 1300 stations that CODE
processes (FES2014b) can be downloaded:

```
pygnsslab ppp BRST --date 2026-11-16 --mode kinematic --blq             # downloads the coefficients
pygnsslab ppp-uc WTZR --date 2024-04-09 --blq my_stations.blq            # your own file
```

In Python: `ppp_auto(..., blq=True)` or `blq="my_stations.blq"`, the same for
`ppp_uc_auto`. For other stations request a file from the free ocean tide loading
provider of the Onsala Space Observatory (http://holt.oso.chalmers.se/loading/).
The station is looked up by its four-character id; a warning tells if it is missing.
Without `blq` no ocean loading is applied (`info["ocean_loading"]`).

At BRST (Brest) the modelled height changes by 59 mm on 2026-11-16. The kinematic
height follows it with a factor of 1.03 without the correction and 0.03 with it
(`ppp`: 1.02 and 0.01). With the correction the static zenith delays of four coastal
stations are closer to those of CODE (8.8 to 5.0 mm RMS at BRST).

### Second-order effect of the ionosphere

The ionosphere-free combination removes the part of the ionospheric delay that is
proportional to 1/f², practically all of it. The magnetic field of the Earth adds a part
proportional to 1/f³, some millimetres to a centimetre on L1. It has opposite signs for
signals from the north and from the south, so that it moves the position instead of
disappearing in the clock: without a correction by 3 to 5 mm to the north close to the
equator, by about 1 mm in Europe, more when the Sun is active.

```
pygnsslab ppp KOUR --date 2024-10-15 --systems GE --ar --ac COD --second-order       # TEC maps of CODE, downloaded
pygnsslab ppp-uc KOUR --date 2024-10-15 --second-order maps.INX.gz                   # your own IONEX file
```

In Python `second_order=True` or the path of an IONEX file, for `ppp_auto`, `ppp_uc_auto`
and `coordinate_series` (`True` only); `info["second_order_ionosphere"]` tells whether it was
applied. The effect is computed from the slant TEC of the map and the magnetic field
(IGRF-14) where the signal passes the layer of the map
(`models.ionosphere.SecondOrderIonosphere`), and removed from code and phase.

At twelve stations with one day per month over four years (`studies/coordinate_series`)
the difference to the daily coordinates of CODE in north changed as follows:

| north minus CODE | without | with correction |
|---|---:|---:|
| Cocos Islands, Kourou, Libreville, Port Vila [mm] | 3.0, 3.3, 3.2, 4.7 | -0.1, 1.0, 0.7, 2.3 |
| eight other stations [mm] | 0.3 to 1.8 | -0.4 to 1.3 |
| RMS of the twelve stations [mm] | 2.3 | 0.9 |
| correlation with the TEC, Cocos Islands | 0.71 | 0.04 |

East and height hardly change.

It is off by default. Use it for coordinates of millimetre accuracy, above all at low
latitudes, and only with products that were computed with this correction: a part of it is
in the orbits and clocks. Those of CODE are (`CODE.ACN`); CODE also corrects the third-order
effect and the bending of the rays, which pygnsslab does not. The final TEC maps of CODE
are available some days after the observations. In relative positioning the effect cancels
over short baselines and is not corrected.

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
| `beidou2` | False | also use BeiDou-2; only BeiDou-3 by default (see [BeiDou-2 in PPP](beidou.md)) |
| `beidou2_isb` | True | with `beidou2`: own inter-system bias for BeiDou-2 (clock group `"C2"`) |
| `beidou2_code_correction` | True | with `beidou2`: Wanninger & Beer correction of the BeiDou-2 IGSO/MEO code |
| `beidou2_ar` | False | with `beidou2`: also fix the BeiDou-2 ambiguities |
| `exclude_geo` | False | leave out the geostationary satellites (BeiDou-2 and BeiDou-3) |
| `code_sigma`, `phase_sigma` | 0.30, 0.003 | metres, per frequency; multiplied by √(1 + 1/sin²E) for the elevation E |
| `code_factor`, `phase_factor` | R: 5 / 1.5, C: 1.5 / 1.5 | extra factors per constellation |
| `code_weighting` | `"elevation"` | relative code weights: `"elevation"`, `"signal"` (also the usual quality of each signal), `"snr"` or `"adaptive"` (also the code errors observed in the code-minus-carrier combination), see `positioning.weighting` |
| `kinematic_noise` | None | position random walk [m/√s]; None = no dynamics |
| `zwd_noise` | 1e-4 | m/√s |
| `estimate_gradients` | None | None = in static mode. For smoothed kinematic positions of whole days, gradients and `zwd_noise=5e-5` gave 8 % smaller errors; on a short drive they did harm ([study](../studies/kinematic_troposphere/README.md)) |
| `smoothing` | None | None = in kinematic mode |
| `solid_tides`, `pole_tide`, `ocean_loading`, `windup`, `satellite_antenna`, `receiver_antenna` | True | model switches |
| `exclude_eclipsed` | False | drop satellites in the Earth's shadow |
| `repair_clock_jumps` | True | millisecond jumps on code or phase only |
| `slip` | `SlipConfig()` | cycle slip thresholds. If a file has a short interval and you process only some of its epochs, slips are searched in these epochs only; `SlipConfig(full_rate=True)` (`--set slip.full_rate=true`) searches all epochs before the data are thinned ([study](../studies/cycle_slips/README.md#searching-before-thinning)). How slips are found: [below](#cycle-slips-in-a-disturbed-ionosphere) |
| `outlier_sigma`, `phase_floor`, `code_floor` | 4.0, 0.03, 3.0 | post-fit residual test |
| `ambiguity_resolution` | False | resolve the integer ambiguities (next section) |
| `ar` | `ARConfig()` | thresholds of the ambiguity resolution |

### How accurate is a static position?

The filter takes the errors of all epochs as independent. In reality reflections stay for minutes, and the errors of the troposphere, the orbits and the clocks for hours. Therefore
the formal standard deviation (`final_cov`) of a day is several times too small. Static solutions have a second, realistic value:

```python
sol.realistic_sigma()          # standard deviations in east, north and up [m]
sol.realistic_cov              # covariance matrix, Earth-fixed [m^2]
```

`summary()` prints both. The realistic covariance is that of the filter, multiplied by the number of epochs in 150 s, plus slow errors of 2.1, 3.4 and 6.4 mm (east, north, up) that lose half of
their variance in 11 hours (`positioning.realistic.ErrorModel`). With GPS and Galileo, at 45 station-days that were not used to find these numbers, the errors were:

| session | errors, RMS E / N / U [mm] | errors / formal sigma | errors / realistic sigma | within 2 realistic sigma |
|---|---:|---:|---:|---:|
| 1 h, integers | 3.0 / 3.5 / 12.1 | 2.6 / 2.8 / 2.4 | 0.91 / 0.80 / 0.91 | 96 / 98 / 97 % |
| 4 h, integers | 2.2 / 2.3 / 7.1 | 4.0 / 3.9 / 3.2 | 1.01 / 0.72 / 0.94 | 94 / 99 / 96 % |
| 24 h, integers | 1.2 / 1.5 / 3.0 | 5.6 / 6.3 / 3.2 | 0.95 / 0.74 / 0.72 | 98 / 98 / 96 % |
| 1 h, float | 22.2 / 8.7 / 20.6 | 1.7 / 1.5 / 1.6 | 0.77 / 0.64 / 0.71 | 98 / 99 / 98 % |
| 24 h, float | 1.9 / 1.4 / 3.1 | 3.7 / 5.4 / 3.0 | 1.17 / 0.70 / 0.73 | 89 / 98 / 98 % |

* The position is the same as before. Only the statement about its accuracy is new.
* The numbers hold for the engine `ppp` with precise products, sessions of 1 to 24 hours and permanent stations with good antennas. A simple antenna or a place between houses has larger errors.
* With four constellations and the products of Wuhan the east component of whole days is too optimistic: only 74 % of the errors are within two standard deviations.
* The uncombined engine gives no realistic value. The same model was tried and did not fit: the errors of 4 hours were 1.6 to 1.9 times as large as it said.
* A part of the north error is not random: static positions are on average 0.6 to 1.6 mm too far north. A good part of it is the second-order effect of the ionosphere, which is not corrected by default (`--second-order`, see above).

Study: [static_sigma](../studies/static_sigma/README.md). Theory: [section 4.8](../theory/04-least-squares.md).

### Cycle slips in a disturbed ionosphere

The difference of the two phases of a satellite shows a slip as long as the ionosphere is calmer than a cycle. During geomagnetic storms and in
the evenings near the equator it changes by decimetres in 30 seconds. Then small slips stay unseen, and the ionosphere itself is taken for slips.

PPP does better because it knows the orbits and the satellite clocks: it removes distance and clocks from the ionosphere-free phase, on which the
ionosphere has no effect (to the first order), and looks for jumps of what remains. This detector, `ionosphere-free`, needs no known position, works for moving receivers as well,
and is the default of both PPP engines (`SlipConfig(detector="auto")`). `sol.info["slip_detector"]` tells which one was used. The former one can still be chosen:

```python
from pygnsslab import pipeline
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.preprocess.cycle_slip import SlipConfig

config = PPPConfig(systems="E", mode="kinematic", ambiguity_resolution=True)
sol = pipeline.ppp_auto("KIRU", "2024-10-11", config=config, ac="COD")
config.slip = SlipConfig(detector="geometry-free")
former = pipeline.ppp_auto("KIRU", "2024-10-11", config=config, ac="COD")
```

```bash
pygnsslab ppp KIRU --date 2024-10-11 --systems E --mode kinematic --ar --ac COD --set slip.detector=geometry-free
```

On 26 station-days with geomagnetic storms or near the equator it found 597 of 602 slips with one false alarm. The detector `geometry-free` found 472 and took the ionosphere for a slip 11315 times
([study](../studies/cycle_slips/README.md#geomagnetic-storms)). What this means for the position depends on the number of satellites, because the filter notices many slips itself:

| as if moving, RMS up [mm] | geometry-free | ionosphere-free |
|---|---:|---:|
| GPS + Galileo | 23.5 | 20.7 |
| Galileo | 29.4 | 24.2 |
| GPS | 53.5 | 28.6 |
| uncombined, GPS + Galileo | 54.5 | 39.0 |
| uncombined, Galileo | 96.7 | 64.9 |

Daily static positions do not change, and in middle latitudes the kinematic ones differ by some tenths of a millimetre.

* It needs precise orbits and clocks. Baselines, the ROTI, the quality check and PPP with broadcast ephemerides use the detector `geometry-free`. Data with one frequency have a test of their own.
* The computation of a day with 30-second data takes about ten seconds longer than with the former detector.
* If you thin the data to some minutes, set `full_rate=True`, so that all epochs of the file are searched. With one epoch every five minutes the kinematic
  positions were then as good as with all epochs (24 mm RMS in the height).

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
[studies/ppp_ar_convergence](../studies/ppp_ar_convergence/README.md).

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
[GLONASS ambiguity resolution, section 10](glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)
before relying on it. In relative positioning GLONASS ambiguities are fixed
without any of this (section 7).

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

`estimate_ionosphere` and `estimate_troposphere` override these choices.

**More fixed epochs with a base station 5 to 25 km away.** How soon the integers are found depends on how large the atmosphere is assumed to be. The default values are cautious, in particular that of the
troposphere: its difference starts with 10 cm, while the models leave 5 to 8 mm between stations 5 to 15 km apart. Three options take the values from the data instead:

| option | default | what it does |
|---|---|---|
| `zwd_sigma=None` | 0.10 m | start value of the zenith delay difference from the distance and the height difference, 10 mm at 10 km |
| `iono_sigma_ppm="auto"` | 3 | size of the ionosphere measured with the phases of the base station, before any ambiguity is known: small on a quiet day, large in a storm. `iono_auto_factor` (2) times the measured value, not outside `iono_auto_range` (0.3 to 9) |
| `iono_adaptive=True` | `False` | the size is reduced further when the epochs with fixed ambiguities show that it is smaller |

```
pygnsslab relative rover.rnx base.rnx --mode kinematic --set zwd_sigma=none --set iono_sigma_ppm=auto --set iono_adaptive=true
```

`sol.info["ionosphere_ppm_start"]` and `["ionosphere_ppm"]` tell what was used. `pygnsslab.atmosphere.delay_gradient(obs, ephemeris)` gives the measured size for any station.
A small fixed value such as `iono_sigma_ppm=0.5` finds integers even sooner on a quiet day, but in the tests it gave twenty times as many wrong ones.

**Epochs of one second and less.** A reflection lasts for many seconds, and a filter that takes every epoch as new information trusts it too much. With `error_correlation_time=5` all epochs within 5 s
share the weight of one. On the drives through Austin, Warsaw and Tokyo this gave more fixed epochs and fewer wrong ones. If the rover records more often than the base station, `base_epochs="interpolate"` (or `"last"`, which
uses only earlier epochs, as in real time) computes the missing observations of the base station: 1 to 3 mm of error if it records every 5 s, 4 to 5 mm if every 30 s. By default only the common epochs are used.

**A car in a city.** Two more options help where buildings and bridges interrupt the signals:

* `smooth_motion=True`: the position is predicted from epoch to epoch, because the acceleration of a vehicle changes gradually (`RelativeConfig.motion`, a `MotionConfig`: 1.5 m/s² horizontal, 0.3 m/s² vertical, 3 s). The velocities from Doppler
  observations are used as well. The prediction is good to some centimetres after 0.2 s and to less than a metre after 1 s; with epochs more than `max_gap` (10 s) apart it is not used. Epochs with too few satellites still have no position: without a sensor the prediction alone is
  no result. `sol.extra["velocity"]` contains the velocities.
* `hold_time=30`: once all epochs of 30 s had fixed ambiguities, the filter goes on with the integers ("fix and hold"). Wrong integers survive as well then: with 5 s instead of 30 s there were five times as many on the drive through Austin.

All options together, with the command line:

```
pygnsslab relative rover.obs base.obs --nav base.nav --mode kinematic --systems GRECJ --set zwd_sigma=none iono_sigma_ppm=auto iono_adaptive=true error_correlation_time=5 smooth_motion=true hold_time=30 base_epochs=last
```

They are off by default. On five independent drives through Tokyo and Nagoya the options about the atmosphere brought most of the gain. The motion model and held integers gave more fixed epochs, but hardly more positions below 50 cm, and together with the smoother
clearly more wrong integers: do not combine `hold_time` with `--smooth`. What they do on drives with a known trajectory is in the studies [city_integers](../studies/city_integers/README.md) and [high_rate](../studies/high_rate/README.md).
With an IMU ([section 10](#10-gnss-with-an-imu)) the motion model and the holding are part of the tight coupling; the options about the atmosphere and the correlation time can be used there too.

The code observations are weighted with `code_sigma` = 0.3 m in static and
1 m in kinematic mode: the code errors of a moving antenna (multipath,
diffraction in a city) are large and correlated over many seconds, and with
0.3 m the float solution of a car drive became over-optimistic, so that wrong
integers passed the ratio test (see the README, "Moving receivers").

**Epochs of rover and base.** Only epochs that both files give with the same time are
processed. Many receivers, e.g. u-blox modules, do not steer their clock and give times like
10:00:00.996, while a base station gives full seconds. A warning tells if epochs are lost for
this reason:

```
warning: rover and base are not time-aligned: 3600 of 3600 epochs have no counterpart at the same time and are not used (difference up to 4 ms); RelativeConfig(align_epochs=True) or --align-epochs aligns them
```

```
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --align-epochs
```

The option moves the epochs of both files to full seconds (or multiples of the sampling
interval) and corrects code and phase for the same time, as `-TADJ` does in RTKLIB; nothing
is interpolated. `ObsData.align_epochs()` does this for one file. The results of the two programs can differ by up to 9 mm (0.05 cycles on L1), by the same amount for all
satellites of an epoch: RTKLIB calculates with the seconds of the week, which the computer stores in steps of 0.06 ns. This is a small change of the receiver clock and does not affect positions. Epochs more than 50 ms off
are not moved: such a receiver measured at other times than the base. The position of a moving rover still belongs to
the moment of the measurement, not to the new time tag: at 20 m/s, 4 ms are 8 cm along the track.

**Smoothing.** `RelativeConfig(smoothing=True)` (`--smooth`) runs backwards through the data after the filter,
so that every epoch of a kinematic baseline uses the observations before and after it, and resolves the ambiguities
from these states. An ambiguity that became known only minutes later then also helps the
epochs before. This is for post-processing and off by default. An epoch counts as fixed only
if its position is determined to better than `smoothing_fix_sigma` (10 cm): at the end of a tunnel
the ambiguities may be known although too few satellites are tracked for a position.

Four stations of known position, processed as if they moved, 23 to 71 km from the base, in 48 windows of two hours:

| | all epochs, RMS east / north / up | fixed epochs |
|---|---:|---:|
| filter | 25.5 / 20.6 / 57.3 mm | 87.8 % |
| smoothed | 4.2 / 5.7 / 13.6 mm | 100.0 % |

On the drive through a city of the README the share of fixed epochs rises from 34 to 46 %, but also the share
of fixed epochs that differ by more than 5 cm from RTKLIB (1.2 to 3.0 %). See the
[study](../studies/baselines/README.md).

Other fields of `RelativeConfig`: `moving_base` and `baseline_length` (see below), `systems`, `mode`, `elevation_mask` (10°),
`interval`, `frequencies`, `bands`, `phase_sigma`, `kinematic_noise`,
`ambiguity_resolution`, `ar` (an `ARConfig`), `slip`, `outlier_sigma`, and
for GLONASS `glonass_ar`, `glonass_ifb`, `glonass_ifb_rate`,
`glonass_calibration_sigma`, `glonass_consistency` (see below).

Things to keep in mind:

* The rover coordinates are only as good as the base coordinates: an error
  of the base shifts the rover by the same amount (the baseline itself
  hardly changes, about 1 mm per metre of error over 20 km). Without
  `base_position` the approximate position of the RINEX header is used;
  `relative_auto` looks for reference coordinates first.
* Give an ANTEX file when the antennas differ; the type calibrations are
  applied at both ends.
* The phase wind-up is not modelled. It is the same at both ends of a short baseline and small on a long one.
* The two receivers must track the same two frequency bands, or one with `frequencies=1`. Ambiguities are fixed between satellites that both
  receivers track with the same pair of signals; GLONASS is fixed as well
  (see below).
* Beyond some tens of kilometres use precise orbits
  (`relative_auto(..., orbits="precise")`) and expect a float-like
  convergence; very long baselines are better processed with PPP, and a
  rover inside a network of reference stations with network RTK
  (section 9).

On the command line:

```
pygnsslab relative WTZZ WTZR --date 2024-04-09 --systems GE --compare
pygnsslab relative rover.rnx base.rnx --base-position 4075580.33 931853.98 4801568.33 --mode kinematic --out track.csv
pygnsslab relative WTZS WTZ2 --date 2026-10-12 --systems GER --mode kinematic --glonass-ifb-rate -0.0242 -0.0250
```

### Baselines with one frequency

For receivers that observe L1 and E1 only, or one such receiver and a base station with two frequencies:

```
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --frequencies 1
pygnsslab relative IENG TORI --date 2025-11-27 --frequencies 1 --mode kinematic --compare
```

```python
one_rel = pipeline.relative_auto("WTZZ", "WTZR", day, systems="GE", frequencies=1, base_position=base_xyz, downloader=dl)
one_rel.info["frequencies"], one_rel.info["final_fixed"], one_rel.info["cycle_slips"]

cfg = RelativeConfig.single(mode="kinematic")          # the same with data already read
maps = io.read_ionex(dl.ionex(day))
kin_one = relative(rover, obs, brd, base_position=base_xyz, antex=atx, config=cfg, ionex=maps)
```

What is different:

* **GPS and Galileo together** are the default. With GPS alone it takes much longer until the ambiguities are fixed (3 to 10 km: 18 instead of
  88 % of the sessions within ten minutes).
* **The ionosphere** cannot be measured. Its difference between the stations is taken from the CODE map of the day
  (`--no-gim` or `ionosphere_map=False`: not; `--ionex FILE`: from this file), and what remains is estimated with a size of
  1.5 ppm of the length. If the map cannot be downloaded, a message says so and the baseline is computed without it.
* **Cycle slips** are found from the change of the phase differences between two epochs over all satellites. Slips of
  a whole cycle are found nearly always; half cycles, which some receivers produce after a loss of lock, are found in part only. They
  usually lead to a float solution, not to a wrong one.

Accuracy with 15 pairs of permanent stations on two days that were not used to choose the settings, L1 and E1 only, 224 sessions of two
hours, against the baselines of the whole day with two frequencies:

| length | static: fixed after 5 / 10 / 20 / 60 min [%] | static, RMS after 2 h, east / north / up [mm] | as if moving: epochs fixed | RMS of the fixed epochs [mm] |
|---|---:|---:|---:|---:|
| up to 3 km | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 98 % | 3 / 8 / 11 |
| 3 to 10 km | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 93 % | 6 / 7 / 17 |
| 11 km | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 86 % | 9 / 9 / 26 |
| 19 to 24 km | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 45 % | 13 / 24 / 48 |

Low-cost receivers with patch antennas (u-blox ZED-F9P, 4 to 8 km from the base, five receivers on two days): 2 to 9 mm horizontally and 5 to 39 mm in
height after two hours; as if moving, 54 to 85 % of the epochs are fixed. Two more receivers with an obstructed sky were fixed late or never.

With two frequencies the same sessions end at 2 / 2 / 7 mm (3 to 10 km) and 4 / 7 / 19 mm (19 to 24 km).

**Up to about 10 km the result is reliable. Beyond some 15 km a fixed solution can be wrong** by several
centimetres (one in ten sessions), and near the magnetic equator much earlier: the ionosphere is in the position, and neither the
ratio nor the formal standard deviation shows it. Without the map the errors are larger, because even a uniform ionosphere shortens
the baseline. Details in the [study](../studies/single_frequency_baselines/README.md).

The map can be used with two frequencies as well (`--gim`, `ionex=`); this was not examined. A rover with one frequency can also use the corrections of a reference
network, `rover_config(frequencies=1)` in section 9; that was tried with one hour of data only.

### Two antennas on one vehicle: heading

If the base moves as well, for example two antennas on a car, a ship or a machine, `moving_base=True` computes the vector between
them at every epoch, and from it heading and pitch:

```
pygnsslab relative front.rnx rear.rnx --moving-base --out heading.csv
pygnsslab relative front.rnx rear.rnx --moving-base --length 1.067 --frequencies 1 --out heading.csv
```

```python
cfg = RelativeConfig(systems="GE", mode="kinematic", moving_base=True)
att = relative(rover, obs, brd, antex=atx, config=cfg)     # no base position
fixed = att.extra["fixed"].astype(bool)
att.extra["heading"][fixed][:3], att.extra["heading_sigma"][fixed][:3]   # [deg], from north, clockwise
att.extra["pitch"][fixed][:3], att.extra["baseline_length"][fixed][:3]   # [deg] above the horizon, [m]
```

* The vector points from the base to the rover: with the base antenna behind and the rover antenna in front the heading is that
  of the vehicle. `extra["baseline"]` is the vector in the Earth-fixed frame, `baseline_east`, `baseline_north` and `baseline_up` are its components. The CSV file contains
  all of them.
* The position of the base comes from its code observations at every epoch; metres are sufficient for the vector. `xyz` is therefore good to
  metres only. If you need the track, give a solution of the base (PPP, or a baseline to a station at rest): `base_position=solution`.
* **`heading_sigma` tells how good an angle is.** With few satellites the ambiguities can be right and the angle still poor.
* **`baseline_length`** (`--length`), the measured distance of the antennas, with `baseline_length_sigma` (1 cm): with one frequency or few satellites the ambiguities
  are found much more often. If it does not agree with the observations, a message tells the distance that they give.
* The receivers measure when their own clocks show the time of the epoch. The way of the vehicle in between is taken off with its
  velocity (Doppler of the base or of the rover, or positions at most 5 s apart). `time_offset` is this difference [s].
* `align_epochs` is needed for receivers that do not steer their clocks, as for any baseline.
* The rotation about the vector itself (roll, if the antennas stand one behind the other) needs a third antenna.

Accuracy with geodetic antennas and a free view of the sky, two frequencies, 14 pairs on two days:

| pairs of permanent stations at rest, processed as if both moved | distance | heading, RMS | pitch, RMS |
|---|---:|---:|---:|
| the two shortest (used during the development) | 1.6 and 1.8 m | 0.05 - 0.06° | 0.13 - 0.16° |
| WTZA - WTZR | 3.1 m | 0.03° | 0.07° |
| GOP6 - GOPE | 4.1 m | 0.01° | 0.03° |
| DELF - DLF1 | 14.3 m | 0.004° | 0.009° |
| the worst of 14 pairs, WUH2 - WUHN | 3.9 m | 0.07° | 0.16° |

With one frequency, GPS only and six satellites the ambiguities are fixed at 70 % of the epochs, the first time after 11 minutes; with the known distance of the
antennas at 91 %, from the first epoch on.

In a simulated drive with bends (15 m/s, real observations moved onto two antennas 1 m apart) the heading is good to 0.07° and the pitch to 0.15°. If one receiver measures 4 ms
later than the other and the antennas stand side by side, the heading would be 3.4° wrong; with the correction it is good to 0.08°.

Real motion was tested with a car as moving base and a station at rest as rover, 50 minutes through a city: at all 1019 epochs with fixed ambiguities
the vector agrees with the ordinary baseline of the same data (median difference 0.04 mm, largest 8.5 mm). The station measured 0.84 ms after the car; without the
correction for this time the median difference would be 7 mm ([study](../studies/moving_base/README.md)).

### GLONASS

GLONASS ambiguities are fixed together with the others when `"R"` is in
`systems`. Two things make GLONASS special: every satellite has its own
wavelength (frequency division), and receivers of different makes have
different inter-frequency phase biases, a few centimetres per frequency
channel. The engine resolves the integers relative to a datum integer of
one satellite and determines the bias *rate* between the two receivers:
from the RINEX header records `GLONASS COD/PHS/BIS` once the data confirm
them, otherwise estimated from the data after GPS/Galileo are fixed
(`glonass_ifb="auto"`). The details, options and the validation on 12
mixed-receiver baselines are in [GLONASS ambiguity resolution](glonass.md).

```python
t0 = rover.epochs[0]
part = dict(start=t0, end=t0 + np.timedelta64(3, "h"))
cfg = RelativeConfig(systems="GER", mode="kinematic")
glo_rel = relative(rover.select(**part), obs.select(**part), brd, base_position=base_xyz, antex=atx, config=cfg)
glo_rel.extra["glonass_fixed"].mean()                  # share of epochs fixed with GLONASS
{name: g["rate"] for name, g in glo_rel.info["glonass"].items()}   # m per channel, rover minus base
```

A known rate (from an earlier session of the same receiver pair) is given
as `RelativeConfig(glonass_ifb_rate=-0.0245)` (or one value per band) and
fixes GLONASS from the first epoch on. `glonass_ar=False` keeps GLONASS
float as in earlier versions.

### Networks of baselines

Several baselines between the same stations control each other. `positioning.adjustment` computes the
coordinates that fit best to all of them, tests every baseline, and gives uncertainties that are
scaled with the real disagreement:

```
pygnsslab relative B.rnx A.rnx --save-baseline net.csv        # once per baseline and session, static
pygnsslab adjust net.csv --fix A 4467540.7301 897307.6837 4447975.4399 --remove-outliers --loops --out coordinates.csv
pygnsslab adjust net.csv --fix A 4467540.7301 897307.6837 4447975.4399 --out coordinates.snx --epoch 2024-04-09T12:00    # SINEX
```

```python
from pygnsslab.positioning.adjustment import Baseline, adjust_network, loop_misclosures

baselines = []
for start, end in (("2024-04-09T00:00", "2024-04-09T05:59:30"), ("2024-04-09T12:00", "2024-04-09T17:59:30")):
    window = dict(start=start, end=end)
    part = relative(rover.select(**window), obs.select(**window), brd, base_position=base_xyz, antex=atx,
                    config=RelativeConfig(systems="GE"))
    baselines.append(Baseline.from_solution(part, "WTZR", "WTZZ", start))
# or a vector with its covariance: Baseline("A", "B", [dx, dy, dz], cov)
net = adjust_network(baselines, fixed={"WTZR": base_xyz})
print(net.summary())
net.coordinates("WTZZ"), net.sigma("WTZZ"), net.ellipse("WTZZ")   # [m]; standard deviations east, north, up
loop_misclosures(baselines)                                       # of every triangle; none here
```

* `fixed` stations give the datum; without any the network is adjusted freely about the centre of
  `approximate` coordinates.
* The formal uncertainties of baselines are too small, because they know nothing of errors
  that last for hours. The *variance factor* tells by how much; the results are scaled with it.
* The *test* of a baseline is its largest standardised residual. With `remove_outliers=True` the worst
  one is left out as long as it exceeds `limit`, unless a station would lose its connection.
  `redundancy` tells how well a baseline is controlled by the others; near 0 an error in it stays unnoticed.
* If `n` stations observe at the same time, only `n - 1` of the baselines between them are independent. Use further
  sessions, not further baselines, for control.
* Short and long baselines together: give the errors that grow with the length by
  `relative_error=1e-7` (0.1 mm/km), constant ones by `constant_error`.

Test with six EPN stations in northern Italy, 30 baselines of four hours (23 to 103 km) in six
sessions, one station held fixed: single baselines differ from the EPN coordinates by 1.6 / 2.5 / 7.3 mm
(east / north / up, RMS), the adjusted coordinates by 0.9 / 0.6 / 3.9 mm. The ratio of these differences
to the standard deviations of the adjustment is 1.1. One baseline falsified by 5 cm is
found and left out ([study](../studies/baselines/README.md)).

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

## 8. Uncombined PPP

`positioning.ppp_uc` is a second PPP engine. Where `ppp` (section 6) forms
the ionosphere-free combination of two frequencies, `ppp_uc` processes the
code and phase observations of **two or three frequencies as they are**,
with the slant ionospheric delay of every satellite as a filter state. This
is what makes two things possible that the ionosphere-free engine cannot
do:

* a **third frequency** (GPS L5, Galileo E5b, BeiDou B2a): the integer
  ambiguities of each frequency are resolved together, the extra-wide lane
  of the third frequency almost at once;
* **external ionosphere information**: here a global ionosphere map
  (IONEX) constrains the slant delays when they are set up. Better
  ionosphere information (regional maps, the corrections of a network as in
  PPP-RTK) can enter the same way.

The shortest way, for two hours of WTZR with GPS and Galileo on three
frequencies, constrained by the CODE map:

```python
window = obs.select(start="2024-04-09T06:00:00", end="2024-04-09T07:59:30")
uc = pipeline.ppp_uc_auto("WTZR", day, systems="GE", mode="kinematic", obs=window,
                          ionosphere_map=True, downloader=dl)
print(uc.summary(snx.coordinates("WTZR")))
uc.info["frequencies"]                         # bands used per constellation, e.g. {"G": ("1", "2", "5"), ...}
uc.info["ambiguity_resolution"]["groups"]      # one ambiguity group per constellation and signal
uc.extra["fixed"].mean()                       # share of fixed epochs
uc.info["float_xyz"]                           # the float solution of the same run
```

`ppp_uc_auto` downloads the same products as PPP with ambiguity resolution
(`pipeline.resolve_products`: the Wuhan all-frequency rapid products with an
Earthdata login, else the CODE final ones), the observation file (unless
`obs` is given), the GPT2w grid and, with `ionosphere_map=True`, the CODE
final ionosphere map of the day (or pass the path of any IONEX file).
Products with observable-specific code biases of **all** frequencies used
are needed even for a float solution: the code of each frequency enters
the filter on its own, and its satellite bias does not cancel as in the
ionosphere-free combination. The Wuhan products have code and phase biases
of GPS L1/L2/L5, Galileo E1/E5a/E5b/E6 and BeiDou-3 B1I/B3I/B1C/B2a; the
CODE final products only of GPS L1/L2 and Galileo E1/E5a (a third frequency
then stays without code observations and with float ambiguities). A bias is
looked up by the exact signal name (`L5X` does not serve `L5P`); a signal
without a phase bias keeps float ambiguities.

With your own files (here the products of the ambiguity resolution example
of section 6):

```python
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

cfg = UCPPPConfig(systems="GE", mode="kinematic", frequencies=3)
uc_files = pipeline.ppp_uc_files(
    window, products["sp3"], products["clk"], products["antex"], products["bias"], products["erp"], cfg,
    troposphere=gpt_file, attitude=products["attitude"], satellite_antex=products["satellite_antex"], ionex=ionex_file,
)
```

`ppp_uc_files` restricts every band of a constellation to one signal for
all satellites (`uniform_signals=True`, see "Signals" below) and then calls
the engine itself, `ppp_uc(obs, ephemeris, antex, bias, erp, config,
initial_position, gpt, attitude=..., ionex=...)`, which takes loaded objects
like `ppp`.

### Model

For satellite `s` on frequency `f`, with `mu_f = (f_1 / f_f)^2`:

```
P_f = rho + dt + isb + T + mu_f * I + ifb_f + e
L_f = rho + dt + isb + T - mu_f * I + lambda_f * w + A_f + e
```

| parameter | model |
|---|---|
| position | constant (static); new at every epoch from the code, or random walk with `kinematic_noise` (kinematic) |
| receiver clock `dt` | white noise; defined by the ionosphere-free code of the first two frequencies |
| inter-system biases `isb` | random walk (`isb_noise`) |
| zenith wet delay (in `T`) | random walk (`zwd_noise`); a priori from the troposphere model (VMF3, GPT3 or GPT2w) |
| north and east tropospheric gradient, only with `estimate_gradients` | random walk (`gradient_noise`), on top of the a priori gradients; results in `extra["gradient_north"]`, `extra["gradient_east"]` [m] |
| slant ionospheric delay `I` per satellite, on the first frequency | random walk (`iono_noise`, 20 mm/√s); set up from the geometry-free code, and constrained by the map if one is given; set up again after a gap of 10 minutes |
| receiver code bias of the third frequency `ifb_3`, per constellation | constant |
| receiver bias absorbed by the mapped delays (a DCB), per constellation | constant, only with a map |
| ambiguity `A_f` per satellite and frequency [m] | constant per arc; includes the receiver phase bias |

The models are those of section 6 (satellite and receiver antenna offsets
and variations per frequency, attitude, phase wind-up, Shapiro, Sagnac,
VMF3/GPT3/GPT2w or Niell, solid Earth and pole tide, ocean loading with `blq`,
second-order ionosphere with `second_order`)
with two differences: tropospheric gradients are estimated only with
`estimate_gradients=True` (the a priori gradients of VMF3/GPT3 are always applied),
and there is no smoother.

**Ionosphere constraint.** When a slant delay is set up, the map gives a
pseudo-observation `I - dcb = K / f1^2 * VTEC(pierce point) * M(elevation)`
(single-layer mapping at the height of the map). Its standard deviation is
the vertical TEC sigma `map_sigma_tecu` (3 TECU), or the RMS map of the file
where that is larger (`use_map_rms`), times the same factors. With
`map_every_epoch=True` the constraint is applied at every epoch, which ties
the solution to the map more tightly than its accuracy deserves; the default
uses it only to start each delay.

**Ambiguity resolution.** The satellite phase biases (OSB) of the products
make the differences between satellites of one constellation and signal
integer. They are resolved at every epoch on the original frequencies with
the machinery of section 6 (LAMBDA with partial fixing, ratio test,
`ARConfig`; arcs are used from 2 minutes on instead of 10). As in the other
engines the fixed solution is derived from the float state without feedback
into the filter. `UCPPPConfig.fast()` (command line `--fast-ar`) gives an earlier
first fix, see "Earlier first fix" in section 6: the rules described there, GPS,
Galileo and BeiDou-3, and `fix_final=True`.

**L5 of the GPS Block IIF satellites.** The L5 phase of these satellites has
a bias against the L1/L2 clocks that changes with the illumination by the Sun
(inter-frequency clock bias, IFCB). At BRUX, KIRU and WTZR on 2026-10-13 it changed by 2 to 12 cm within
some hours, against at most 1 cm for the other GPS satellites
([measurement](../studies/ppp_ar_convergence/results/l5_bias.txt), given there for the ionosphere-free combination, 1.26 times as much). The Wuhan products
contain it as a phase bias every 15 minutes, which is applied epoch by epoch; at most 2 cm remain. Other
products give one value per day. With those, `ifcb="exclude"` leaves these observations out, and `ifcb="estimate"`
lets the bias vary (`ifcb_noise`) and does not fix the ambiguity.

### Options

The fields of `UCPPPConfig` with their defaults:

| field | default | meaning |
|---|---|---|
| `systems` | `"GE"` | constellations: G, E, C (BeiDou-3; BeiDou-2 with `beidou2=True`), J; GLONASS is not supported |
| `mode` | `"kinematic"` | or `"static"` (`ppp_uc_auto` and the command line default to static) |
| `elevation_mask`, `interval` | 7.0, None | degrees; decimation [s] |
| `frequencies` | 3 | 2 or 3 per constellation; 1: see below |
| `bands` | {} | bands per constellation, default G 1/2/5, E 1/5/7, C 2/6/5, J 1/2/5; the first two define the clock and must be present |
| `exclude_satellites` | () | satellites not to use |
| `code_sigma`, `phase_sigma` | 0.30, 0.003 | metres; multiplied by √(1 + 1/sin²E) for the elevation E |
| `code_factor`, `phase_factor` | C: 1.5 / 1.5 | extra factors per constellation |
| `kinematic_noise` | None | position random walk [m/√s]; None = new position at every epoch |
| `zwd_noise`, `isb_noise` | 1e-4, 1e-3 | m/√s |
| `estimate_gradients`, `gradient_sigma`, `gradient_noise` | False, 5e-4, 1e-5 | estimate horizontal troposphere gradients (command line `--gradients`); their initial sigma [m] and random walk [m/√s] |
| `iono_sigma`, `iono_noise` | 30.0, 2e-2 | initial sigma of a slant delay without a map [m], its random walk [m/√s] |
| `iono_noise_mapping` | False | scale that random walk with the mapping function of the ionosphere |
| `rcv_bias_sigma` | 30.0 | initial sigma of the receiver code biases [m] |
| `code_weighting` | `"elevation"` | relative code weights: `"elevation"`, `"signal"`, `"snr"` or `"adaptive"`, see `positioning.weighting` |
| `ifcb`, `ifcb_noise` | `"ignore"`, 3e-4 | L5 phase of GPS Block IIF (above); random walk of the bias [m/√s] |
| `map_sigma_tecu`, `use_map_rms`, `map_every_epoch` | 3.0, True, False | ionosphere constraint (above) |
| `solid_tides`, `pole_tide`, `ocean_loading`, `windup`, `satellite_antenna`, `receiver_antenna` | True | model switches (`ocean_loading` needs `blq`) |
| `ambiguity_resolution` | True | resolve the integer ambiguities |
| `ar` | `ARConfig(min_arc_time=120)` | thresholds of the ambiguity resolution |
| `fix_final` | False | static mode: resolve the ambiguities of all satellites together at the end, `final_xyz` is the fixed position |
| `repair_clock_jumps`, `slip`, `outlier_sigma`, `phase_floor`, `code_floor` | as in `PPPConfig` | quality control |

What the solution holds besides the usual fields: `info["frequencies"]`
(bands per constellation), `info["signals"]` (phase signals per
constellation), `info["ionosphere_map"]`, `info["ambiguity_resolution"]`
(fixed epochs, fix rate, ambiguity groups), `info["float_xyz"]`,
`info["float_sigma"]`, `extra["fixed"]`, `extra["n_fixed"]`,
`extra["ratio"]`, `extra["held"]`, `extra["misfit"]` (mean squared distance of
the float ambiguities from the integers in units of their variances),
`extra["ztd"]`, `residuals`.

### One frequency

Simple receivers observe L1 and E1 only. `frequencies=1` (class method `UCPPPConfig.single`, `--frequencies 1`)
processes them:

```python
one = pipeline.ppp_uc_auto("WTZR", day, systems="GE", frequencies=1, obs=obs.select(interval=300), downloader=dl)
one.info["frequencies"], one.info["ionosphere_map"]            # {"G": ("1",), "E": ("1",)}, True
```

```
pygnsslab ppp-uc rover.rnx --systems GE --frequencies 1 --mode static
```

The ionosphere cannot be eliminated. It is taken from the global map of the day (downloaded
automatically), and the difference to the map is estimated for every satellite (`map_correlation_time`)
together with an offset of the vertical electron content that they share (`map_offset_sigma`,
`map_offset_noise`): the delay has opposite signs in code and phase, so that the data correct the
map. Without a map (`ppp_uc_files(..., ionex=None)`) the same is done from code and phase alone.
Ambiguities are not resolved.

Accuracy against the coordinates of CODE, eight stations on two days that were not used to choose the settings,
L1 and E1 only (RMS, east / north / up [mm]):

| session | with the map | without | code alone, with the map |
|---|---:|---:|---:|
| static, 24 h | 24 / 25 / 61 | 24 / 26 / 94 | |
| static, 3 h | 41 / 31 / 66 | 45 / 33 / 106 | |
| static, 1 h | 134 / 60 / 107 | 111 / 58 / 97 | |
| moving, every epoch after one hour | 59 / 60 / 131 | 86 / 91 / 237 | 468 / 613 / 1501 |

Five low-cost receivers with patch antennas (u-blox ZED-F9P, GPS L1 only, two days): 74 / 76 / 138 mm after
24 hours, 168 / 111 / 222 mm after 3 hours, 264 / 279 / 479 mm as if moving, against 0.5 / 0.7 / 1.6 m with the code
alone.

For comparison: with two frequencies static days are good to some millimetres. Errors of the code that depend on
the direction do not average out and limit whole days to some centimetres
([study](../studies/single_frequency/README.md)).

### Signals

Ambiguities can be fixed only between satellites that share the receiver
biases, that is between satellites tracked with the same code and phase
signals. Receivers often track a band in several ways (GPS L2 with `W` for
every satellite and `L` or `S` for the modernised ones; Galileo E1 with `C`
or `X`); chosen per satellite, the satellites fall into several groups that
are each too small. `pipeline.ppp_uc_files` and `ppp_uc_auto` therefore keep
one signal per band and constellation, the one with the most observations
(`positioning.network.common_signals` and `restrict_signals`;
`uniform_signals=False` turns this off). The groups used are listed in
`info["ambiguity_resolution"]["groups"]`, e.g. `G:L1C G:L2W G:L5Q E:L1C E:L5Q
E:L7Q`.

### When to use which engine

The uncombined engine is the newer and slower one, and in our tests it does
not converge faster than the ionosphere-free one (study in
[studies/po_valley_rtk_ppp](../studies/po_valley_rtk_ppp/README.md), 36
two-hour kinematic cold starts of an EPN station, Wuhan products, measured with
`iono_noise=0.004`, the default of that time):

| solution | time to first fix, median | converged (5 cm H, 10 cm U), median / 90 % | H / U RMS after convergence |
|---|---|---|---|
| PPP-AR, ionosphere-free (`ppp`) | 8.8 min | 8.8 / 14.0 min | 0.7 / 1.7 cm |
| uncombined, 2 frequencies | 12.8 min | 13.5 / 17.8 min | 1.0 / 2.6 cm |
| uncombined, 3 frequencies | 15.3 min | 15.3 / 21.3 min | 1.0 / 2.5 cm |
| uncombined, 3 frequencies + GIM | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 cm |

The global map (2-5 TECU, i.e. 30-80 cm of delay on L1) is far too coarse
to help ambiguity resolution, and GPS L5 slowed the convergence. In the car
drive of the README (forward filter, 1 Hz, Wuhan products, GPS+Galileo+BeiDou-3)
the uncombined engine fixes 4 % of the epochs, the ionosphere-free one 13 %
without and 43 % with its smoother (`python examples/kinematic_zenodo.py
--no-ppp --uc`).

Use `ppp` for positions. Use `ppp_uc` to study the frequencies and the
ionosphere: it estimates the slant delays (`ppp_uc` keeps them in the
filter state), takes a third frequency, and is the starting point for
precise ionosphere corrections (PPP-RTK), which is where an uncombined
engine pays off.

### Command line

```
pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare                # static, 3 frequencies, Wuhan products
pygnsslab ppp-uc WTZR --date 2024-04-09 --mode kinematic --gim --start 2024-04-09T06:00:00 --end 2024-04-09T07:59:30 --compare
pygnsslab ppp-uc WTZR --date 2024-04-09 --frequencies 2 --bands G12 E15 --float
pygnsslab ppp-uc rover.rnx --mode kinematic --systems GEC --out uc.csv --plot uc.png
pygnsslab ppp-uc rover.rnx --sp3 a.sp3 --clk a.clk --bias a.bia --antex igs20.atx --ionex gim.inx
```

Options beyond those of `pygnsslab ppp`: `--frequencies 1|2|3`, `--bands`
(constellation letter followed by the band digits, e.g. `G125 E157 C265`),
`--float`, `--min-arc` (seconds before an arc is used for fixing), `--gim`
(CODE map of the day) or `--ionex FILE`, `--map-sigma` (TECU),
`--map-every-epoch`, `--any-signal` (no restriction to one signal per band),
`--start` / `--end` (a cold start inside a file). The output names the
products, bands, whether a map was used and the ambiguity groups:

```
products: WUM MGX RAP   constellations: GE   bands: G:125 E:157   ionosphere map: no
ambiguity groups: G:L1C G:L2W G:L5Q E:L1C E:L5Q E:L7Q
PPP-UC-STATIC solution: 2880 of 2880 epochs solved
  ...
  ambiguity resolution: 2843 epochs fixed (98.7 %), final position float
  difference to reference: E      2.4  N     -1.6  U      1.8 mm  (3D 3.4 mm)
```

Things to keep in mind:

* In static mode, unless `fix_final` is set, `final_xyz` is the **float** state after the last epoch
  (the ionosphere-free engine fixes all arcs of the session together; this
  one does not). The fixed positions are the epoch-wise ones in `xyz` where
  `extra["fixed"]` is True. The 24-hour static WTZR solution above is 3.5 mm
  off, against 1.4 mm with `ppp --ar`.
* There is no smoother, so a kinematic solution is a forward (real-time
  like) solution throughout.
* Tropospheric gradients are not estimated by default. For sessions of many hours
  `estimate_gradients=True` (`--gradients`) is worth it. Gradients and ocean loading
  together improved, at eight stations on 2026-11-16, the north component of the
  static epochs from 4.0 to 2.5 mm RMS and that of the final position from 2.3 to
  1.2 mm (both due to the gradients), and the kinematic height from 36 to 30 mm; the
  height of the final static position (6 mm) did not improve. In one-hour static
  sessions the first fix comes later with gradients (median 18 instead of 15
  minutes), so they are better left off there. (Measured with `iono_noise=0.004`.)
* `iono_noise` must allow the change of the slant delays between two epochs. If it is
  too small, the height is wrong: with 0.004 (the default of earlier versions) and one
  epoch every five minutes by 4 cm.
* GLONASS is not processed (frequency division: no common ambiguity
  groups); BeiDou-2 only with `beidou2=True`.
* A full day at 30 s with two constellations on three frequencies takes
  about a minute.

## 9. Network RTK

With a single base, relative positioning (section 7) degrades with the
distance to the base: the ionosphere, the troposphere and the orbit errors
no longer cancel, and beyond some tens of kilometres the ambiguities take
many minutes to fix. A **network** of reference stations with known
coordinates observes these errors. `positioning.network` computes them and
hands them to the rover in the three established ways:

| method | the rover receives | interpolation |
|---|---|---|
| **VRS** (virtual reference station) | observations of a station that does not exist, a few metres from the rover | linear combination model (Han & Rizos 1996): minimum-norm weights that sum to one and reproduce the rover's horizontal position, over the master and all auxiliary stations |
| **FKP** (Flächenkorrekturparameter, area correction parameters) | the master's observations plus east and north gradients of the errors of each satellite | a plane through the master, fitted to all auxiliary stations |
| **MAC** (master-auxiliary concept, RTCM 3 network messages) | the master's observations plus the corrections of the auxiliary stations | linear interpolation in the smallest triangle master - auxiliary - auxiliary that contains the rover |

In post-processing with one network solution the three differ only in the
interpolation and in which base the rover processes against (the virtual
station or the master).

### How the corrections are made

1. Every auxiliary station is processed against the master as a static
   baseline with both coordinates known (`relative` with
   `position_sigma=1e-4`, ionosphere and troposphere estimated, ambiguities
   fixed at every epoch, `record_ambiguities=True`).
2. *Holding the integers.* The epoch-wise fixes give the ambiguities of some
   satellites at some epochs. Their differences are integers and constant
   while the arcs continue, so once known they stay known: arcs are linked
   when the epoch-wise solution gave the same integer difference at 10
   epochs and never another one (a wrong integer of one frequency would put
   centimetres into the interpolated corrections). Only the past is used, as
   a network processor working in real time would.
3. The remaining phase differences, observed minus computed minus the held
   ambiguity, are the errors of the baseline master - auxiliary per epoch,
   satellite and frequency (`NetworkCorrections.values`).
4. *Pivot satellite.* Each station's values contain a receiver term (clock,
   float part of the reference ambiguity). They are referred to a pivot
   satellite that most stations have, so that the receiver terms vanish
   exactly before the values of different stations are combined.
5. The corrections are interpolated to the rover position, split into the
   dispersive part (ionosphere, opposite sign on code and phase) and the
   non-dispersive part, and added to the master observations (FKP, MAC) or
   to the master observations moved to the virtual position (VRS: the
   difference of the computed ranges, satellite clocks, troposphere model and
   solid Earth tides between the two points is added).
6. The rover processes an ordinary baseline against this corrected base,
   with `network.rover_config`: no relative zenith delay (the corrections
   contain the troposphere) and the between-receiver ionosphere estimated
   with a constant 2 cm standard deviation (what is left is the
   interpolation error, which does not depend on the distance to the base).

### In Python

The shortest way: a network of EPN stations in the Po Valley (Italy),
master BOLG with six auxiliary stations 23-136 km away, and the EPN station
MOPS as the rover, one hour of 2025-11-27:

```python
nday = "2025-11-27"
aux_names = ["CIMO", "MSEL", "PRAT", "VLFR", "ENZA", "GARI"]
nrtk = pipeline.network_rtk_auto("MOPS", "BOLG", aux_names, nday, method="fkp", downloader=dl,
                                 start="2025-11-27T00:00:00", end="2025-11-27T00:59:30")
print(nrtk.summary(pipeline.reference_position("MOPS", nday, dl)))
nrtk.info["network"]["baselines"]              # per auxiliary station: length, share fixed, position error
nrtk.extra["fixed"].mean()                     # share of fixed rover epochs
```

`network_rtk_auto` downloads the daily observation files (BKG), the
broadcast ephemerides (`orbits="precise"` for the CODE final ones), the
ANTEX file and the GPT2w grid, and takes the station coordinates from
`pipeline.station_coordinates`: the EPN daily combined solution of the day
(`Downloader.euref_sinex`), then the CODE daily solution, then the IGS20
frame; `coordinates=` overrides them with a dictionary or a SINEX file.
`rover_obs=` processes your own rover file (a moving receiver) against the
downloaded network.

Step by step, computing the network once and using it for all three methods:

```python
names = ["BOLG"] + aux_names
crd = pipeline.station_coordinates(names + ["MOPS"], nday, dl)
crd.sources                                    # where each coordinate came from, e.g. "EPN daily"
po_files = {s: dl.obs(s, nday) for s in names + ["MOPS"]}
po_nav, po_atx = dl.nav(nday), dl.antex(nday)
hour = dict(start="2025-11-27T00:00:00", end="2025-11-27T00:59:30")

net = pipeline.network_files(po_files["BOLG"], {s: po_files[s] for s in aux_names}, crd,
                             nav=po_nav, antex=po_atx, troposphere=gpt_file, **hour)
net.info["signals"]                            # signals used at each station
net.info["baselines"]["MSEL"]                  # length_km, fixed_fraction, position_error_m

for method in ("vrs", "fkp", "mac"):
    s = pipeline.network_rtk_files(po_files["MOPS"], po_files["BOLG"], None, crd, method, nav=po_nav,
                                   antex=po_atx, troposphere=gpt_file, corrections=net, **hour)
    print(method, f"{s.extra['fixed'].mean():.0%} fixed",
          np.round(s.statistics(crd["MOPS"])["rms"] * 100, 1), "cm RMS (E, N, U)")
```

The corrections themselves:

```python
mops = crd["MOPS"]
corr = net.at(mops, "vrs")                     # (epochs, satellites, 2) rover minus master [m], NaN = none
nondisp, iono = net.split(corr)                # non-dispersive part, ionosphere on the first frequency
code_corr = net.code_corrections(corr)         # matching code corrections
fkp = net.gradients()                          # FKP: (epochs, satellites, 2 bands, east/north) [m/m]
net.triangle(mops)                             # MAC cell: indices of the two auxiliary stations
net.offset(mops)                               # east, north, up of the rover from the master [m]
net.sats, net.epochs, net.stations, net.enu    # axes of the values and the station offsets
```

and the corrected bases, for a rover processed with `relative`:

```python
from pygnsslab.positioning.network import corrected_master, restrict_signals, rover_config, virtual_station
from pygnsslab.positioning.relative import relative

master_obs = net.info["master_observations"]   # the master as used by the network (window, signals)
brd_po = BroadcastEphemeris(io.read_rinex_nav(po_nav))
vrs = virtual_station(master_obs, net, mops + 5.0, brd_po, io.read_antex(po_atx), None)
fkp_base = corrected_master(master_obs, net, mops, "fkp")   # base position = the master
rover_obs = restrict_signals(io.read_rinex_obs(po_files["MOPS"]).select(**hour), net.info["signals"]["BOLG"])
fkp_sol = relative(rover_obs, fkp_base, brd_po, net.master_xyz, io.read_antex(po_atx),
                   rover_config(systems="GE", mode="kinematic"), None)
```

`io.write_rinex_obs(vrs, "vrs.rnx")` writes the virtual station as RINEX 3,
to process it with other software.

| `NetworkConfig` field | default | meaning |
|---|---|---|
| `systems` | `"GE"` | constellations of the network (not GLONASS) |
| `bands` | G 1/2, E 1/5 | band pair per constellation, the same at all stations |
| `elevation_mask` | 10.0 | degrees |
| `interval` | None | decimate the observations [s] |
| `baseline` | None | `RelativeConfig` of the baselines master - auxiliary (None: static, both ends known, ionosphere and troposphere estimated, `record_ambiguities`) |

`rover_config(systems, mode, elevation_mask, bands, iono_sigma=0.02,
**kwargs)` returns the `RelativeConfig` of the rover; further keywords go to
`RelativeConfig` (e.g. `ambiguity_resolution=False`, `ar=ARConfig(...)`).

**Signals.** The network needs one tracking mode per band at each station
(`pipeline.network_files(..., uniform_signals=True)`, the default). The same
attribute is taken at all stations where they have one in common; receivers
of other makers keep their own (in the Po Valley network the Topcon receiver
at GARI tracks Galileo as `X`, the Leica receivers as `C`). The phases of the
tracking modes of one band are aligned in RINEX 3, so the double differences
stay integer.

### Command line

```
pygnsslab nrtk MOPS --master BOLG --aux CIMO MSEL PRAT VLFR ENZA GARI --date 2025-11-27 \
    --method fkp --start 2025-11-27T00:00:00 --end 2025-11-27T01:59:30 --compare
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --method vrs --out track.csv
pygnsslab nrtk rover.rnx --master master.rnx --aux a1.rnx a2.rnx a3.rnx --coordinates network.snx --method mac
```

The rover and the stations are files or station ids (with `--date`); a
rover file can be combined with station ids. Further options: `--systems`,
`--bands` (e.g. `G12 E15`), `--mode`, `--elevation`, `--interval`,
`--coordinates` (SINEX file), `--rover-position X Y Z` (position for the
corrections), `--iono-sigma` (remaining ionosphere [m]), `--float`,
`--nav`, `--sp3`/`--clk` or `--precise`, `--antex`, `--troposphere`,
`--gpt`, and the output options of the other commands. The output describes
the network first:

```
network: master BOLG, auxiliaries CIMO MSEL PRAT VLFR ENZA GARI   method FKP   rover 35.4 km from the master
signals BOLG CIMO MSEL PRAT VLFR ENZA rover: G: C1C L1C C2W L2W  E: C1C L1C C5Q L5Q
signals GARI: G: C1C L1C C2W L2W  E: C1X L1X C5X L5X
  BOLG - CIMO:   62.5 km, ambiguities fixed  52.3 %, position error    0.0 mm
  BOLG - MSEL:   23.1 km, ambiguities fixed  84.4 %, position error    0.0 mm
  BOLG - PRAT:   71.3 km, ambiguities fixed  34.6 %, position error    0.0 mm
  BOLG - VLFR:  106.2 km, ambiguities fixed  63.0 %, position error    0.0 mm
  BOLG - ENZA:  136.1 km, ambiguities fixed  37.0 %, position error    0.0 mm
  BOLG - GARI:   73.6 km, ambiguities fixed  68.8 %, position error    0.0 mm
RELATIVE-KINEMATIC solution: 213 of 240 epochs solved
  position  X   4463918.9940  Y    863591.2721  Z   4458194.2036 m
            lat 44.629356834 deg  lon 10.949199818 deg  h 92.1522 m
  satellites per epoch: mean 10.3, min 6
  baseline from BOLG (FKP):  dX -3621.7361  dY -33716.4116  dZ 10218.7636 m
            east -32343.0598  north 14430.9332  up -105.6725 m   length 35416.6135 m
  ambiguity resolution: 201 epochs fixed (94.4 %)
  difference to reference: E      0.7  N     -2.0  U      5.3 mm  (3D 5.7 mm)
  epoch-wise RMS vs reference: E 0.017  N 0.014  U 0.166 m
```

The share of fixed network ambiguities is that of the epochs at which the
integers of a satellite were held (step 2 above); it is low on the long
baselines and in the first minutes. The position error of a network
baseline is only a check (both ends are held at their known coordinates).
Rover epochs without corrections (before the first integers are confirmed,
or with fewer than four corrected satellites) are not solved: 27 of 240
here. The solution is two hours of kinematic positions from a cold start;
the "difference to reference" is that of their mean.

### What to expect

From the Po Valley study (36 two-hour kinematic cold starts of MOPS,
network of seven EPN stations 23-136 km apart, broadcast orbits):

| solution | time to first fix, median | converged, median / 90 % | wrong fixes | H / U RMS after convergence |
|---|---|---|---|---|
| RTK to the nearest station (35 km) | 12.8 min | 12.0 / 15.0 min | 0 % | 0.8 / 1.6 cm |
| network RTK, VRS | 3.0 min | 21.5 min / not within 2 h in 8 % | 2.6 % | 1.0 / 2.0 cm |
| network RTK, FKP | **2.5 min** | **4.5 min** / not within 2 h in 8 % | 2.1 % | 1.0 / 1.9 cm |
| network RTK, MAC | 5.5 min | 9.0 min / not within 2 h in 3 % | 2.3 % | 1.0 / 2.0 cm |
| PPP-AR (ionosphere-free) | 8.8 min | 8.8 / 14.0 min | 0 % | 0.7 / 1.7 cm |

Network RTK is by far the fastest when the ionosphere is quiet (night and
evening: 1-3 minutes) and fails around midday (10-16 UTC), when the
interpolated ionosphere of this sparse network is off by about 5 cm (95 %).
The study's report discusses this in detail.

Things to keep in mind:

* The rover must lie **inside** the network: nothing is extrapolated, and
  `network_rtk_files` raises `ValueError` otherwise. VRS and FKP need at
  least two auxiliary stations that, with the master, surround the rover;
  MAC needs a triangle master - auxiliary - auxiliary containing it.
* The corrections are interpolated for **one** rover position per run (the
  mean single point position of the first five minutes, or
  `rover_position`). For a rover that moves a long way, split the run into
  pieces; a real network service would update the virtual station.
* Corrections exist only at the epochs of the master (30 s for daily
  files); a 1 Hz rover is processed at those epochs only.
* Dual-frequency only; GLONASS is not supported (frequency division).
* The network solution takes some seconds per baseline and hour of 30 s
  data; process a window (`start`, `end`) rather than a whole day when you
  try it out, and pass `corrections=` to reuse one network for several
  rovers or methods.
* The station spacing decides: with 23-136 km between the stations, the
  ionosphere of a disturbed afternoon is not interpolated well enough. The
  fixed share of each network baseline (`info["baselines"]`) is the first
  thing to look at.

## 10. GNSS with an IMU

An inertial measurement unit (IMU) carries the trajectory through interruptions, shows which observations are
wrong, and gives the attitude of the vehicle. What is behind it is explained from the beginning in
[chapter 25 of the theory book](../theory/25-inertial-sensors.md).

```
pygnsslab ins car.obs imu.csv base.obs --base-position X Y Z --imu-axes "y -x z" --imu-class industrial --lever-arm -0.13 -0.61 -0.12
pygnsslab ins car.obs imu.csv --imu-axes "y -x z" --lever-arm -0.13 -0.61 -0.12 --out track.csv      # without a base: PPP
```

With a base station the observations are processed as a baseline ([section 7](#7-relative-positioning)), without one as
PPP ([section 6](#6-precise-point-positioning)); the products are downloaded.

### What you have to know about your IMU

Three things cannot be found out by the program. Most failures come from them.

**1. The axes.** The program calculates with *forward, right, down*. `--imu-axes` names the axes of the IMU that point there:
`"y -x z"` means that forward is the y axis of the IMU, right is its negative x axis, and down is its z axis. Check at rest: the specific force must be
about (0, 0, −9.8) m/s². An axis that points up shows +9.8 at rest.

**2. The lever arm.** `--lever-arm F R D` is the GNSS antenna seen from the IMU, in metres forward, right and down. An antenna above the IMU has a negative
third number. Measure it to a centimetre.

**3. The time.** `--imu-time UTC` if the table has UTC. The time of the measurements should agree with GPS time to a few milliseconds.

`--imu-class` tells how good the sensor is: `consumer`, `industrial` (default), `tactical` or `navigation`. If you know more, give an
`ImuNoise` with your own numbers in Python; `allan_deviation` finds them from a record of some hours at rest.

### The table of the IMU

There is no standard format. `read_imu` reads any table with one row per measurement. If the first line names the columns and units, nothing else is needed:

```
time,ax [m/s2],ay [m/s2],az [m/s2],gx [deg/s],gy [deg/s],gz [deg/s]
2024-04-09T00:00:00.00,0.02,-0.05,-9.79,0.01,-0.02,0.00
```

Otherwise name them: `--imu-columns "week tow ax ay az gx gy gz" --accel-unit g --gyro-unit deg/s`.

### In Python

The following example needs no car: the observations are those of the station WTZZ, and the IMU is simulated for it.

```python
from pygnsslab.inertial import InsConfig, simulate_imu

part = rover.select(end=f"{day}T00:30:00")
times = np.datetime64(f"{day}T00:00:00", "ns") + np.arange(18001) * np.timedelta64(100, "ms")
at_rest = np.zeros(times.size)
imu = simulate_imu(times, np.tile(snx.coordinates("WTZZ"), (times.size, 1)), at_rest, at_rest, at_rest + 70.0, "industrial", seed=1)
io.write_imu(imu, "imu.csv")                                           # the format of read_imu

imu = io.read_imu("imu.csv")
print(imu.summary())
ins = InsConfig(noise="industrial", lever_arm=(0.0, 0.0, 0.0), heading=70.0)     # the simulated IMU is where the antenna is
track = pipeline.ins_files(part, imu, base=obs, nav=dl.nav(day), base_position=base_xyz, antex=dl.antex(day), ins=ins)
print(track.summary())
track.xyz, track.extra["heading"], track.extra["pitch"], track.extra["roll"], track.extra["velocity"]
```

`pipeline.ins_files(rover, imu, base=None, ...)` does everything from the files to the trajectory. The result is a `PositionSolution` with one position of the *antenna* per
epoch, also at the epochs without satellites and at those missing in the file; `extra` contains `velocity` (Earth-fixed), `roll`, `pitch`, `heading` and their standard deviations
`..._sigma`, `info` the estimated biases of the sensors. For data that you have already read: `gnss_ins(imu, solution, config)` (loose coupling with any solution), or
`relative(..., motion=InertialMotion(imu, first, config))` and `ppp(..., motion=...)` (tight coupling).

### Options

| `InsConfig` | command | meaning |
|---|---|---|
| `noise` | `--imu-class` | class of the IMU or an `ImuNoise` |
| `lever_arm` | `--lever-arm` | antenna seen from the IMU |
| `smoothing=True` | `--forward` switches it off | later epochs are used as well. Without it the result is that of a filter in real time |
| `vehicle=False`, `rear_axle` | `--vehicle`, `--rear-axle` | a car moves neither sideways nor upwards. Helps in interruptions. Only for cars, not on ice, not for boats |
| `heading` | `--heading` | heading at the beginning, if the vehicle does not accelerate enough to show it |
| `zero_velocity=True` | `--set zero_velocity=False` | a standing vehicle is recognised by the IMU. Switch it off for ships |
| `screen_sigma=4.5` | `--set screen_sigma=...` | tight coupling: observations further from the prediction than this are left out |
| `hold_time=10`, `hold_sigma=0.003` | `--set hold_time=...` | tight coupling: the filter goes on with the integers after they have been fixed for this time [s] |
| `output_rate` | `--output-rate` | loose coupling: positions per second, up to the rate of the IMU |

**Tight or loose?** The default is the *tight* coupling: the IMU is part of the filter that resolves the ambiguities. `coupling="loose"` (`--loose`) computes the positions first and then combines them with the IMU. It is faster and works with
positions of any program, but is clearly worse where the view of the sky is bad.

**The heading** follows from accelerations: the vehicle must start, brake or turn. If it does not, the program says so and asks for `heading`.

### What to expect

Two studies with real drives ([gnss_ins](../studies/gnss_ins/README.md)), one position per second, default settings, smoothed. The first drive was also used to develop the
method, the six others were not.

| share of all seconds with a 3D error below | 10 cm | 50 cm | 1 m |
|---|---:|---:|---:|
| Austin, base station at most 3 km away, 83 min: RTK without IMU | 64 % | 75 % | 82 % |
| with an industrial IMU, loose | 76 % | 90 % | 92 % |
| with an industrial IMU, tight | 92 % | 100 % | 100 % |
| with a consumer IMU, tight | 82 % | 94 % | 99 % |
| without base station: PPP without IMU | 11 % | 58 % | 72 % |
| PPP with an industrial IMU, tight | 41 % | 94 % | 100 % |
| **Tokyo**, base station at most 5.7 km away, three drives, 2 h: RTK without IMU | 45 % | 63 % | 72 % |
| with an industrial IMU, tight | 74 % | 92 % | 97 % |
| PPP with an industrial IMU, tight | 0 % | 42 % | 94 % |
| **Nagoya**, base station 7 to 10 km away, three drives, 1.2 h: RTK without IMU | 3 % | 28 % | 58 % |
| with an industrial IMU, tight | 6 % | 18 % | 65 % |

* **The IMU removes the gaps and the large errors.** The largest horizontal error of the six drives in Japan falls from 41 to 2.0 m.
* **It does not replace the integers.** Where the ambiguities are not fixed, the errors stay at some decimetres, and reflected signals make the height wrong by metres, as in Nagoya. The stated
  standard deviations are then too small. Look at `extra["fixed"]`.
* The attitude is good to 0.03° in roll and pitch and to 0.1 to 0.4° in heading (one standard deviation, about the constant angle between the sensor and the vehicle), 0.07° and 0.3° with the consumer IMU.
* Of the positions called fixed, 4 % were more than 20 cm wrong in Japan.
* 60 seconds without any satellite, 340 m of way: after smoothing the error is largest in the middle, 0.35 m (industrial) or 1.1 m (consumer) in the median, with `vehicle=True`. In real time it is 2 and 5 m at the end.
* The computation takes two to three minutes for one hour of data at one position per second.

**What to try in a city** (found after the test above, so these gains are not confirmed with other data):

* Use all constellations that both receivers observe: `--systems GRECJ` adds BeiDou and QZSS. In Tokyo 80 instead of 74 % of the positions were within 10 cm, in Nagoya 40 instead of 18 % within 50 cm.
* With a base station 5 to 15 km away and a quiet ionosphere: `--set iono_sigma_ppm=1`. Both together gave 87 % within 10 cm in Tokyo and 62 % within 50 cm in Nagoya.
* A base station nearby helps more than any setting.
* With a base station only the epochs that both receivers have are used. RTKLIB-EX, which uses all epochs of the receiver in the car, is clearly better on these drives ([comparison](../studies/other_software/README.md#drives-without-an-imu)).

## 11. Quality check, editing, plots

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
pygnsslab ppp-uc file.crx.gz --mode kinematic --plot report_uc.png
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --plot report_nrtk.png
```

`plot.report` and the other figures take the solutions of every engine
(SPP, PPP, uncombined PPP, baselines, network RTK).

**Atmosphere.** Water vapour, TEC and ROTI (`pygnsslab pwv`, `tec`, `roti`) are
described in [atmosphere.md](atmosphere.md):

```python
wv, wv_ppp = pipeline.water_vapour_auto("WTZR", "2024-04-09", downloader=dl)
print(wv.summary())
```

**Coordinate time series.** Velocity, seasonal motion and steps of a station from daily
positions over years (`pygnsslab series`) are described in [timeseries.md](timeseries.md).

## 12. Reference frames and maps

### Another reference frame, another epoch

Positions refer to the frame of the orbits (IGS20, which is ITRF2020, for products since
27 November 2022) and to the day of the observations. In this frame Europe moves by about
2.5 cm per year. Coordinates of national networks are therefore usually given in ETRS89,
which moves with the stable part of the Eurasian plate; they differ from the IGS20
coordinates by 0.92 m in April 2024 and by 0.99 m at the end of 2026 (Wettzell).

```python
from pygnsslab import frames

etrf, _ = frames.transform(rel.final_xyz, "IGS20", "ETRF2000", day)          # the same day
v = frames.plate_velocity(rel.final_xyz, "EURA")                            # motion of the plate [m/yr]
x2010, v2010 = frames.transform(rel.final_xyz, "IGS20", "IGS14", day, velocity=v, target_epoch=2010.0)
```

```
pygnsslab transform 4075580.2420 931854.1279 4801568.3264 --from IGS20 --to ETRF2000 --epoch 2024-04-09
pygnsslab transform 49.144201141 12.878915128 666.0219 --geodetic --from IGS20 --to ITRF2014 --epoch 2024-04-09 --to-epoch 2010.0 --plate EURA
```

Available are ITRF2020, 2014, 2008, 2005, 2000, 97, 96 and 94, ETRF2020, 2014 and 2000, and the IGS
realisations as other names of their ITRF. The parameters are those of the EPSG dataset;
all pairs agree with an independent evaluation of the parameters in PROJ to better than
0.001 mm. Two things to keep in mind:

* A transformation changes the frame, not the time: without a velocity the result refers to
  the same epoch. A velocity comes from a coordinate time series ([timeseries.md](timeseries.md)), from
  a SINEX file, or from the plate motion model (`plate=`). At six European stations the model
  agrees with the published horizontal velocities to 1 mm/yr. Near plate boundaries,
  in all of Turkey, Greece or Italy for example, and for heights it is wrong.
* National realisations of ETRS89 can differ from ETRF2000 by some centimetres; ask the
  national agency for the transformation to them.

### Map coordinates and heights above sea level

Every command that computes positions takes `--map` and `--geoid`, and adds easting, northing and the height above the
geoid to its output and to the CSV file:

```
pygnsslab ppp WTZR --date 2024-04-09 --ar --map utm --geoid
pygnsslab adjust baselines.csv --fix ZIMM X Y Z --map utm --geoid --out network.csv
pygnsslab coords 41.0151 28.9795 40 --geodetic --map tm30                 # convert single coordinates
pygnsslab coords 666445.639 4542320.616 40 --from-map utm35n --orthometric --geoid
```

```python
from pygnsslab.geoid import load_geoid
from pygnsslab.projection import get_projection, map_positions

zone = get_projection("utm32n")
east, north = zone.forward(46.8771, 7.4653)                       # degrees
convergence, scale = zone.factors(46.8771, 7.4653)
geoid = load_geoid("egm2008")                                      # downloaded once, 10 MB; or load_geoid("national.gtx")
print(geoid.height(46.8771, 7.4653), geoid.orthometric(46.8771, 7.4653, 956.35))
print("\n".join(map_positions(rel.final_xyz, "utm", geoid).lines()))
kin.write("/tmp/track.csv", projection="utm", geoid=geoid)
```

| `--map` | projection |
|---|---|
| `utm` | UTM zone of the position (with the exceptions in Norway and Svalbard) |
| `utm35n`, `utm23s` | a UTM zone |
| `tm` | 3-degree zone of the position: scale 1, 500 km added to the easting |
| `tm30` | the zone with the central meridian 30° E |
| `tm:9,0.9999,600000,0` | central meridian, scale, false easting, false northing |

* **The frame comes first.** Map coordinates are those of the frame of the solution, IGS20 today. For an official map
  transform the position to its frame and epoch, in the same command. Turkey uses ITRF96 at the epoch 2005.0 with
  3-degree zones ([regulation of 2005](https://www.resmigazete.gov.tr/eskiler/2005/07/20050715-5.htm)); the velocity must come from a velocity field or a time series:

  ```
  pygnsslab transform X Y Z --from IGS20 --to ITRF96 --epoch 2026-10-15 --to-epoch 2005.0 --velocity VX VY VZ --map tm30
  ```

* **Lengths on the map** differ from those on the ground: `scale` is that between ellipsoid and map; a point at the height
  `h` contributes another factor `6371 km / (6371 km + h)`.
* **Which geoid?** EGM2008 agrees with levelling to 5 to 10 cm where good gravity data exist (Pavlis et al. 2012), elsewhere it is worse, and
  national height systems have their own zero. Use the model of the country if you have it: GTX files (NOAA, PROJ), ISG files
  (International Service for the Geoid) and the PGM files of GeographicLib are read.

**Checked:** Transverse Mercator against 287 000 points computed with elliptic functions (test data of GeographicLib): errors of about
5 nm up to 1000 km from the central meridian, below 0.01 mm up to 5000 km; against PROJ in all UTM zones. Geoid heights against 500 000 values computed from the spherical harmonics:
RMS 4 mm with the 5' grid of EGM2008, 1 mm with EGM96. ISG and GTX files against GDAL.

### Google Earth, GPS programs, web maps

`sol.write(path)` chooses the format by the extension: `.kml`, `.gpx`, `.geojson`, `.snx` (next section) or `.csv`;
so does `--out` on the command line.

```python
kin.write("/tmp/track.kml")                    # Google Earth; one colour for fixed, one for float epochs
kin.write("/tmp/track.gpx")
kin.write("/tmp/track.geojson")                # QGIS, web maps; with ellipsoidal heights
```

pygnsslab computes heights above the ellipsoid. GeoJSON expects these. KML refers altitudes to
the geoid, and GPX elevations are usually taken as heights above sea level: with `geoid=` (`--geoid`)
both get heights above the geoid. Without it the KML track is drawn on the ground and the GPX track has no elevations.

### SINEX

SINEX is the format in which analysis centres exchange station coordinates with their covariance matrix. Static solutions and
adjusted networks can be written, so that other programs can combine them:

```python
from pygnsslab.io import read_sinex_covariance, write_sinex

fix.write("/tmp/wtzr.snx")                     # one static solution (PPP or baseline)
write_sinex(fix, "/tmp/wtzr.snx", agency="ABC", organization="my institute", contact="...")      # or a list of solutions
adjusted = adjust_network(baselines, fixed={"WTZR": base_xyz})                    # see "Network adjustment"
write_sinex(adjusted, "/tmp/network.snx", epoch=day, headers={"WTZR": obs.header}, antex=atx)     # with all correlations
parameters, cov = read_sinex_covariance("/tmp/network.snx")
```

```
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --out wtzr.snx
pygnsslab adjust baselines.csv --fix ZIMM X Y Z --out network.snx --epoch 2024-04-09T12:00 --observations *.rnx.gz --antex igs20.atx
```

* The files follow the description of SINEX 2.02 with all blocks that are mandatory for GNSS. The coordinates are those of the marker. Receiver, antenna, antenna height
  and DOMES number come from the header of the observation file. A network does not know these files: give them as `headers=` (`--observations`),
  otherwise the fields are filled with dashes and a comment names the stations.
* Several solutions in one file count as uncorrelated. Baselines from the same base are not; adjust them as a network first.
* Fixed stations have standard deviations of zero and constraint code 0. A free network has code 1 and the inner constraints of its datum as translations in SOLUTION/APRIORI.
* The epochs are in GPS time, as in the files of the IGS, although the format description says UTC.
* The covariance matrix is that of the solution, and the formal errors of GNSS solutions are too small: in the first example of the
  [README](../README.md) the position is 2.5 mm off, with a formal standard deviation of 1.2 mm (3D). Whoever combines the file with others
  should scale the matrix, or set `sol.final_cov = sol.realistic_cov` before writing a static PPP solution.
* Station names have four characters.

## 13. Extending the library

The packages depend on each other in one direction only:

```
constants, gnss, gtime, coords, extensions
   └─ io            readers return plain data objects, no processing
   └─ download      knows archives and file names, nothing about formats
   └─ orbits        consume io objects, expose state(sats, t, dt)
   └─ models        pure functions of geometry and time
   └─ preprocess    work on observation grids
   └─ positioning   engines combining the above
   └─ pipeline, cli convenience layers
```

Own models, file formats, data archives and methods are connected without changing pygnsslab: [extending.md](extending.md)
describes the extension points with an example for each, and how the same lists are used to add something to pygnsslab
itself. In short: wherever a name is accepted, an own object or function is accepted too; registered with
`extensions.<kind>.register(name, ...)` it works by name, and with `--plugin FILE` on the command line.

```
pygnsslab extensions                                     # what can be extended, and what is available
pygnsslab --plugin mine.py ppp WTZR --date 2024-04-09 --geoid mygeoid --set slip.detector=mydetector
```

A complete engine of your own can build on `positioning.observables.select_signals`, the cycle slip detector, the orbit providers
and the model functions without touching the readers.
