<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo-dark.svg">
  <img src="docs/images/logo.svg" alt="PyGNSSLab" width="520">
</picture>

# pygnsslab

[![tests](https://github.com/PyGnssLab/pygnsslab/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/PyGnssLab/pygnsslab/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/pygnsslab)](https://pypi.org/project/pygnsslab/)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)](pyproject.toml)
[![MIT licence](https://img.shields.io/badge/licence-MIT-green)](LICENSE)

A compact, modular GNSS toolkit in pure Python (NumPy only): it **downloads**
data and products from public archives, **reads** the common GNSS file
formats, and **computes positions** with single point positioning (SPP),
precise point positioning (PPP) with float or integer-fixed ambiguities
(PPP-AR) and relative (baseline) positioning with double-difference
ambiguity resolution, each static or kinematic, multi-GNSS. Network RTK
corrections (VRS, FKP, MAC) of a reference station network and an
uncombined multi-frequency PPP-AR engine with an optional ionosphere-map
constraint complete it. An **inertial measurement unit** (IMU) can be combined with RTK and
PPP: position, velocity and attitude of a vehicle, also under bridges. The estimated delays also give the **water vapour**
above a station and the **electron content** of the ionosphere.

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")   # downloads everything it needs
print(sol.summary())
```

```
PPP-STATIC solution: 2880 of 2880 epochs solved
  position  X   4075580.2389  Y    931854.1273  Z   4801568.3231 m
            lat 49.144201143 deg  lon 12.878915130 deg  h 666.0173 m
  formal sigma  0.0007 0.0006 0.0008 m
  realistic sigma  east 0.0017  north 0.0020  up 0.0042 m
  satellites per epoch: mean 17.0, min 13
```

That position is 2.5 mm (3D) from the CODE daily SINEX coordinates of the
station (1.7 mm in east, 1.4 in north, 1.3 in height). The realistic standard deviation knows that errors last
for minutes and hours; the formal one does not ([study](studies/static_sigma/README.md)). With `ambiguity_resolution=True` the integer ambiguities are
resolved, which brings a 30-minute session to the 5 mm level horizontally;
see [Validation](#validation).

New to GNSS? [**GNSS from the ground up**](theory/README.md) is a textbook that starts from zero, derives every
formula and ends with everything this software computes, with examples and exercises
([on the website](https://pygnsslab.github.io/theory/) as well). In Turkish: [Temelden GNSS](theory/tr/README.md)
([web sitesinde](https://pygnsslab.github.io/tr/theory/)).

The [references](docs/references.md) name the publication behind every method, and [the public interface](docs/interface.md) says what your programs can rely on.
The [user guide](docs/guide.md) goes through every part with runnable
examples; [uncombined PPP](docs/guide.md#8-uncombined-ppp) and
[network RTK](docs/guide.md#9-network-rtk) and [GNSS with an IMU](docs/guide.md#10-gnss-with-an-imu) have their own sections, water
vapour, TEC and ROTI [a page of their own](docs/atmosphere.md), as have
[coordinate time series](docs/timeseries.md). Changes
between versions are listed in the [changelog](CHANGELOG.md).

## Installation

```bash
pip install "pygnsslab[all]"     # with matplotlib and pandas
pip install pygnsslab            # needs only NumPy
```

The state of the development, before it is released:

```bash
pip install "pygnsslab[all] @ git+https://github.com/PyGnssLab/pygnsslab.git"
```

To work on the code:

```bash
git clone https://github.com/PyGnssLab/pygnsslab.git
cd pygnsslab
pip install -e .            # core: needs only numpy
pip install -e ".[dev]"     # plus pytest, pandas, matplotlib
```

Python 3.10 or newer. `pandas` is optional (only for the `to_dataframe()`
helpers).

## What it does

### File formats (`pygnsslab.io`)

| format | reader | notes |
|---|---|---|
| RINEX observation 2.x / 3.x / 4.x | `read_rinex_obs`, `write_rinex_obs` | Hatanaka (CRINEX 1 and 3) decompression built in; RINEX 2 types are mapped to RINEX 3 codes; writing as RINEX 3 |
| RINEX navigation 2.x / 3.x / 4.x | `read_rinex_nav` | GPS, GLONASS, Galileo, BeiDou, QZSS, NavIC, SBAS; RINEX 4 EPH/STO/EOP/ION records |
| RINEX meteorological | `read_rinex_met` | |
| RINEX clock 2.x – 3.04 | `read_rinex_clk` | satellite clocks, optional station clocks |
| SP3 a/b/c/d | `read_sp3` | several files can be merged |
| ANTEX 1.4 | `read_antex` | lazy block parsing, PCO/PCV interpolation, frequency fallback; `CombinedAntex` takes the satellites from another file version |
| ORBEX | `read_orbex` | satellite attitude quaternions |
| SINEX, SINEX_TRO | `read_sinex`, `read_sinex_tro`, `write_sinex` | coordinates, velocities, site metadata, covariances; streams large files; writes static solutions and adjusted networks |
| SINEX-BIAS, CODE DCB | `read_bias` | code and phase OSB, DSB |
| IONEX | `read_ionex` | TEC maps, interpolation, slant delays |
| IGS ERP, IERS finals / C04, leap seconds | `read_erp`, `read_leap_seconds` | |
| BLQ ocean loading | `read_blq` | |
| tables of IMU measurements | `read_imu`, `write_imu` | any columns, units and axes; the header is understood if it names them |

Every reader accepts gzip, Unix-compress (`.Z`), bzip2, xz and zip files; the
compression and — with `pygnsslab.io.read()` — the format itself are detected
from the content.

### Download (`pygnsslab.download`)

`Downloader` resolves file names (IGS long names since GPS week 2238, legacy
short names before), fetches the files into a local cache (`~/.pygnsslab` or
`$PYGNSSLAB_DATA`) and returns paths.

| archive | content | login |
|---|---|---|
| BKG GNSS Data Center | daily observations (IGS, EUREF, MGEX), merged broadcast navigation, IGS combined products, EPN daily combined coordinates (`euref_sinex`) | no |
| CODE (AIUB) | final / rapid orbits, clocks, code and phase biases, attitude, ERP, daily SINEX, IONEX, troposphere; operational and MGEX solutions | no |
| files.igs.org | ANTEX (current file and the archived versions), reference frame | no |
| IERS | Earth orientation series, leap seconds | no |
| TU Wien | VMF3 and GRAD troposphere products (grid- and site-wise), GPT2w and GPT3 model grids | no |
| Zenodo | files of published data sets (`Downloader.zenodo(record)`) | no |
| NASA CDDIS | products of the other analysis centres, e.g. the Wuhan all-frequency ones (Earthdata login in `~/.netrc` or `EARTHDATA_USERNAME` / `EARTHDATA_PASSWORD`) | yes |

```python
from pygnsslab.download import Downloader
dl = Downloader()
dl.obs("ISTA", "2024-04-09")                 # .../ISTA00TUR_R_20241000000_01D_30S_MO.crx.gz
dl.nav("2024-04-09")                         # merged multi-GNSS broadcast ephemerides
dl.ppp_products("2024-04-09", ac="COD")      # orbits (3 days), clocks, biases, ERP, ANTEX
dl.product("sp3", "2010-04-10", ac="IGS")    # legacy name: igs15786.sp3.Z
```

### Positioning (`pygnsslab.positioning`)

**SPP** — epoch-wise weighted least squares on pseudoranges, broadcast or
precise orbits (with the code biases and antenna offsets of the satellites); ionosphere-free, Klobuchar or a global ionosphere map (IONEX)
on one frequency; group delays of every signal, also of GPS L5 and BeiDou B1C, B2a, B2b (RINEX 4); Saastamoinen troposphere, one clock per constellation,
outlier rejection with the redundancy of every observation ([study](studies/single_point/README.md)), PDOP limit. **Velocity** of the receiver at every epoch from
the Doppler observations (`--velocity`).

**PPP** — extended Kalman filter on undifferenced ionosphere-free code and
phase observations:

* static (constant position) or kinematic (position re-estimated every epoch,
  or random walk)
* GPS, GLONASS, Galileo, BeiDou (BeiDou-3 only by default,
  `PPPConfig(beidou2=True)` adds BeiDou-2 with its own inter-system bias and
  the Wanninger & Beer code correction, see [BeiDou-2 in PPP](docs/beidou.md));
  receiver clock plus inter-system biases
* zenith wet delay as random walk, horizontal gradients (default in static mode)
* Rauch-Tung-Striebel smoother after the forward filter (default in kinematic
  mode), so every epoch benefits from the whole data set
* float ambiguities, re-initialised at cycle slips, which are found in the
  ionosphere-free phase with the known orbits and clocks, also in
  geomagnetic storms ([study](studies/cycle_slips/README.md#geomagnetic-storms)), in the Melbourne-Wübbena
  combination, by loss-of-lock flags, gaps, and a post-fit residual test;
  millisecond receiver clock jumps are repaired beforehand
* **integer ambiguity resolution** (optional, GPS, Galileo and BeiDou-3) with
  products that provide satellite phase biases: by default the all-frequency
  rapid products of Wuhan University (`WUM0MGXRAP`, from CDDIS), without an
  Earthdata login the CODE final ones (GPS and Galileo); wide
  lanes from the Melbourne-Wübbena combination, narrow lanes by sequential
  rounding and integer least squares (own LAMBDA implementation, partial
  fixing, ratio test); the fixed solution is derived from the float one at
  every epoch without feedback into the filter, and in static mode all arcs
  of the session are fixed together at the end; integers that contradict the
  float solution are rejected; `ARConfig.fast()` (`--fast-ar`) is an option with
  other acceptance rules for an earlier first fix
* **GLONASS ambiguity resolution** with satellite phase biases estimated
  from a network of stations (`pipeline.glonass_biases`, `pygnsslab
  glonass-biases`: wide-lane biases per day, narrow-lane biases as an hourly
  series, written as SINEX-BIAS); the receiver's channel-dependent
  wide-lane and narrow-lane biases are estimated on the fly. It works for
  Septentrio, Leica and Javad receivers but did not improve the positions
  over float GLONASS in our tests, see
  [GLONASS ambiguity resolution](docs/glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)
* models: SP3/clock interpolation, satellite and receiver antenna phase
  centre offsets and variations, nominal yaw attitude or the attitude
  quaternions of the product line (ORBEX), phase wind-up,
  relativistic clock and Shapiro corrections, Sagnac effect, troposphere
  from **VMF3** (default; Vienna Mapping Functions 3 from the ECMWF weather model,
  grid- or site-wise, with the GRAD a priori gradients), the empirical
  GPT3 or GPT2w models or a standard
  atmosphere with Niell mapping, see [Troposphere models](docs/troposphere.md); solid
  Earth tides, pole tide, ocean tide loading (`--blq`: coefficients of about
  1300 stations are downloaded, or from your own BLQ file), second-order
  effect of the ionosphere (`--second-order`), satellite code
  biases (OSB or DSB) and phase biases (OSB)
* **lenient signal matching** (default): when the bias product lacks the
  exact signal a receiver tracked, the phase bias of another tracking mode of
  the same band, or the code bias of another component of the same signal
  (data/pilot/combined), is used, and the tracking modes the product has
  biases for are preferred; every substitution is reported
  (`PPPConfig(osb_matching="strict")` restores exact matching, see the
  [guide](docs/guide.md#signal-matching-when-the-product-lacks-the-tracked-signal))

**Relative positioning** — baseline between a rover and a base station with
known coordinates, from the between-receiver differences of dual-frequency
code and phase observations:

* static or kinematic rover; broadcast orbits are sufficient (precise ones
  can be used)
* integer double-difference ambiguities at every epoch, on short baselines
  from the first epoch on; in static mode all arcs are fixed together for the
  final coordinates
* **GLONASS ambiguities fixed** as well (frequency division: per-satellite
  wavelengths with a datum integer; the inter-frequency phase bias rate
  between receivers of different makes taken from the RINEX header once the
  data confirm it, or estimated from the data), see
  [GLONASS ambiguity resolution](docs/glonass.md)
* one code path from metres to tens of kilometres: the between-receiver
  ionospheric delay of each satellite is estimated with a constraint
  proportional to the baseline length, a relative zenith delay on longer or
  steeper baselines
* **smoothing** of kinematic baselines on request (`--smooth`), so that the ambiguities
  found later also fix the epochs before
* **adjustment of a network of baselines** (`positioning.adjustment`, `pygnsslab adjust`) with outlier test,
  realistic uncertainties and error ellipses
* **receivers with one frequency** (`--frequencies 1`, also with a base that has two): L1 and E1, the difference of the
  ionosphere between the stations from the global map; millimetres to a centimetre up to about 10 km after some minutes
* **two antennas on one vehicle or ship** (`--moving-base`): both move, the result is the vector between them with heading and pitch; a
  known distance of the antennas (`--length`) helps with few satellites
* receiver antenna calibrations at both ends, troposphere model (VMF3,
  GPT3, GPT2w/VMF1 or standard atmosphere), solid Earth tides, cycle slip and outlier handling
  as in PPP

**Uncombined PPP** (`positioning.ppp_uc`, `pipeline.ppp_uc_auto`,
`pygnsslab ppp-uc`) — a second PPP engine on the undifferenced code and
phase observations of two or three frequencies, without forming the
ionosphere-free combination:

* the slant ionospheric delay of every satellite is a filter state; a
  global ionosphere map (IONEX) can constrain it
* GPS, Galileo, BeiDou-3, QZSS on up to three frequencies (GPS L1/L2/L5,
  Galileo E1/E5a/E5b, BeiDou B1I/B3I/B2a by default); receiver code bias of
  the third frequency estimated
* **receivers with one frequency** (`--frequencies 1`): the ionosphere from the global map, corrected by
  the data; centimetres to a decimetre in static, one to two decimetres in kinematic mode
* integer ambiguities of every frequency resolved at every epoch with the
  all-frequency phase biases of the Wuhan products (LAMBDA, partial
  fixing); one signal per band and constellation is chosen automatically
  so that the satellites share their receiver biases
* ocean tide loading and, optionally, estimated tropospheric gradients and
  the second-order effect of the ionosphere
* static or kinematic, forward filter; in our tests it converges more
  slowly than the ionosphere-free engine (see Validation), it is the basis
  for experiments with ionosphere corrections

**Network RTK** (`positioning.network`, `pipeline.network_rtk_auto`,
`pygnsslab nrtk`) — corrections of a network of reference stations with
known coordinates for a rover inside it:

* the ambiguities between the master and each auxiliary station are fixed
  and held over the arcs; the remaining phase errors (ionosphere,
  troposphere, orbits) per satellite are referred to a pivot satellite
* three ways of providing them: **VRS** (observations of a virtual
  reference station next to the rover, linear combination model),
  **FKP** (area correction parameters: gradients of a plane through the
  master) and **MAC** (master-auxiliary concept: interpolation in the
  enclosing triangle)
* the rover processes an ordinary baseline against the corrected base;
  station coordinates are taken from the EPN daily solution, CODE or IGS20,
  the signals are matched across receivers of different makers

### GNSS with an IMU (`pygnsslab.inertial`)

`pygnsslab ins`, `pipeline.ins_files`: position, velocity and attitude (roll, pitch, heading) of a vehicle from a GNSS receiver and an
inertial measurement unit, with a base station (RTK) or without (PPP):

* **tight coupling** (default): the IMU is part of the filter that resolves the ambiguities. Single satellites help, wrong observations are recognised by the
  prediction, and the integers are found again soon after an interruption
* **loose coupling**: positions of any engine are combined with the IMU, at up to its full rate
* the first attitude follows from the motion, without an assumption about the driving direction; standing is recognised by the IMU; motion constraint for cars; smoother
* four classes of sensors, or own noise values, which `allan_deviation` finds from a record at rest; `simulate_imu` for experiments

### Atmosphere (`pygnsslab.atmosphere`)

* **precipitable water vapour** from the zenith delays of static PPP
  (`pygnsslab pwv`): 2.1 mm RMS and no systematic difference against ERA5
* **total electron content** along the signal paths and above the station
  from uncombined PPP (`pygnsslab tec`), with the receiver biases calibrated
  by a global ionosphere map or by the data of the station alone
* **ROTI**, the rate of TEC index, from the phase observations (`pygnsslab
  roti`): shows ionospheric disturbances, which also explain when ambiguities
  are hard to fix

![Water vapour at Potsdam, TEC and ROTI at Libreville](docs/images/atmosphere.png)

Methods, accuracy and limits: [docs/atmosphere.md](docs/atmosphere.md).

### Coordinate time series (`pygnsslab.timeseries`)

* **daily positions of a station over years** (`pygnsslab series`), resumable, several
  days in parallel; one day per month is enough for velocities
* **motion model**: velocity, seasonal motion, steps at antenna changes and earthquakes,
  outliers; uncertainties that account for the correlation between the days
* suggests the date of a step that was forgotten
* velocities agree with those of CODE to 0.12, 0.24 and 0.61 mm/yr (east, north, up; 12 stations, four years)

![Motion of Port Vila with the earthquake of December 2024](docs/images/timeseries.png)

Methods, accuracy and limits: [docs/timeseries.md](docs/timeseries.md).

### Reference frames and maps

* `pygnsslab.frames` (`pygnsslab transform`) — coordinates and velocities between ITRF2020 ... ITRF94, their
  IGS realisations and ETRF2020, 2014, 2000 (ETRS89), and at another epoch with a velocity or the
  ITRF2020 plate motion model
* `pygnsslab.projection` (`pygnsslab coords`, option `--map` of all positioning commands) — easting and northing in
  UTM, 3-degree zones and any other Transverse Mercator zone, with scale and meridian convergence; agrees with PROJ to 0.01 µm
* `pygnsslab.geoid` (option `--geoid`) — heights above sea level with EGM2008, EGM96, EGM84 (downloaded) or
  a national geoid model from a file (`.gtx`, `.isg`, `.pgm`)
* `sol.write("track.kml")`, `.gpx`, `.geojson` — solutions for Google Earth, GPS programs, QGIS and web maps;
  `.snx` (SINEX) — static solutions and adjusted networks with their covariance matrix for combinations

### Open to your own models and methods (`pygnsslab.extensions`)

* wherever pygnsslab accepts the name of a model or a method, it accepts an own object or function: geoid models, projections,
  reference frames, file formats, archives, troposphere and ionosphere models, corrections, weights, cycle slip detectors,
  integer search, network RTK methods, noise models, whole engines and commands
* connected from a plugin file or package (`--plugin mine.py`), without changing pygnsslab; `pygnsslab extensions` lists what there is
* `ObsData.from_records` takes observations from any source, `--set NAME=VALUE` changes any setting on the command line,
  and `--archive FOLDER` takes the data from a folder

[docs/extending.md](docs/extending.md) has an example for each.

### Quality check, editing and plots

* `pygnsslab.preprocess.quality.quality_check` — data completeness, cycle
  slips, code multipath (MP1 / MP2) and signal strength per constellation and
  satellite; millisecond clock jumps
* `pygnsslab.io.write_rinex_obs` — write observations as RINEX 3; with
  `ObsData.select()` this decimates, cuts and filters files and converts
  RINEX 2 / Hatanaka input; `merge_obs` joins hourly or 15-minute files
* `pygnsslab.plot` (needs matplotlib) — position time series, residuals
  against elevation, sky plots, zenith delay and a one-page report:

![Kinematic PPP of WTZR, 2024-04-09, four constellations](docs/images/wtzr_kinematic_ppp.png)

## Command line

```bash
pygnsslab download obs 2024-04-09 --station WTZR ZIMM
pygnsslab download products 2024-04-09 --ac COD --systems GE
pygnsslab info WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz
pygnsslab qc WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz --satellites
pygnsslab crx2rnx file.crx.gz
pygnsslab convert file.crx.gz -o file_5min_GE.rnx --interval 300 --systems GE
pygnsslab spp WTZR --date 2024-04-09
pygnsslab spp WTZR --date 2024-04-09 --systems G --ionosphere ionex
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --compare --out wtzr.csv --plot wtzr.png
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --ar --compare    # integer ambiguities
pygnsslab relative WTZZ WTZR --date 2024-04-09 --systems GE --compare   # baseline rover - base
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --out track.csv
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --smooth --velocity --out track.kml
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --frequencies 1   # receiver with L1 / E1 only
pygnsslab relative front.rnx rear.rnx --moving-base --length 1.067 --out heading.csv   # two antennas on one vehicle
pygnsslab ins car.obs imu.csv base.obs --imu-axes "y -x z" --lever-arm -0.13 -0.61 -0.12 --out track.csv   # with an IMU
pygnsslab ins car.obs imu.csv --lever-arm 0.31 0 -0.55 --imu-class consumer --vehicle   # without a base station: PPP
pygnsslab relative B.rnx A.rnx --save-baseline net.csv     # collect static baselines ...
pygnsslab adjust net.csv --fix A X Y Z --remove-outliers    # ... and adjust the network
pygnsslab relative WTZS WTZ2 --date 2026-10-12 --systems GER --mode kinematic   # GLONASS ambiguities fixed too
pygnsslab glonass-biases 2026-10-13 --station-file epn.txt -o GLO.BIA.gz --jobs 4   # GLONASS biases for PPP-AR
pygnsslab ppp VIS0 --date 2026-10-13 --systems GER --ar --ac WUM --campaign MGX --solution RAP --glonass-biases GLO.BIA.gz
pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare           # uncombined, three frequencies
pygnsslab ppp-uc rover.rnx --systems GE --frequencies 1                  # single-frequency receiver
pygnsslab transform X Y Z --from IGS20 --to ETRF2000 --epoch 2024-04-09
pygnsslab ppp-uc WTZR --date 2024-04-09 --mode kinematic --gim --start 2024-04-09T06:00:00 --end 2024-04-09T07:59:30
pygnsslab pwv POTS --date 2026-10-13 --average 30 --plot pwv.png          # water vapour
pygnsslab tec NKLG --date 2026-10-13 --out tec.csv --plot tec.png         # electron content
pygnsslab roti NKLG --date 2026-10-13 --plot roti.png                     # ionospheric disturbances
pygnsslab series MATE --start 2022-12-15 --end 2026-11-15 --every month --dir series --jobs 4 --plot mate.png   # velocity
pygnsslab nrtk MOPS --master BOLG --aux CIMO MSEL PRAT VLFR ENZA GARI --date 2025-11-27 \
    --method fkp --start 2025-11-27T00:00:00 --end 2025-11-27T01:59:30 --compare   # network RTK
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --method vrs --out track.csv
pygnsslab ppp myfile.rnx --mode kinematic            # products are downloaded for the file's date
pygnsslab ppp myfile.rnx --mode kinematic --no-smoothing --troposphere niell
pygnsslab ppp WTZR --date 2025-11-27 --troposphere gpt2w --compare   # troposphere of versions <= 0.3 (default: VMF3)
pygnsslab ppp myfile.rnx --sp3 a.sp3 --clk a.clk --antex igs20.atx   # or use your own files
```

`--compare` prints the difference to the station's coordinates in the CODE
daily SINEX solution (or the EPN daily solution, or the IGS20 frame), where
available. `pygnsslab <command> --help` lists all options. With `--ar`:

```
products: COD OPS FIN   constellations: GE   troposphere: VMF3 grid 1x1 + GRAD gradients
satellite attitude: product quaternions
PPP-STATIC solution: 2880 of 2880 epochs solved
  position  X   4075580.2399  Y    931854.1260  Z   4801568.3240 m
            lat 49.144201143 deg  lon 12.878915110 deg  h 666.0184 m
  formal sigma  0.0006 0.0002 0.0007 m
  realistic sigma  east 0.0013  north 0.0020  up 0.0041 m
  satellites per epoch: mean 17.0, min 13
  ambiguity resolution: 2852 epochs fixed (99.0 %), final position fixed
  difference to reference: E      0.3  N      1.4  U     -0.2 mm  (3D 1.4 mm)
  epoch-wise RMS vs reference: E 0.007  N 0.011  U 0.023 m
```

## Using the building blocks

```python
import numpy as np
from pygnsslab import io
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.orbits.precise import PreciseEphemeris
from pygnsslab.positioning.ppp import ppp, PPPConfig

obs = io.read_rinex_obs("WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz")
print(obs.summary())
c1 = obs.grid("G", "C1C")                 # (epochs, satellites) array, NaN = missing
df = obs.to_dataframe("E")                # needs pandas

nav = io.read_rinex_nav("BRDC00IGS_R_20241000000_01D_MN.rnx.gz")
pos, clk = BroadcastEphemeris(nav).state(["G05", "E11", "R07"], np.datetime64("2024-04-09T12:00:00"))

eph = PreciseEphemeris(io.read_sp3("yesterday.sp3", "today.sp3", "tomorrow.sp3"), io.read_rinex_clk("today.clk"))
sol = ppp(obs, eph, antex=io.read_antex("igs20.atx"), bias=io.read_bias("today.bia"),
          erp=io.read_erp("today.erp"), config=PPPConfig(systems="GE", mode="kinematic"))
enu = sol.enu()                            # east, north, up per epoch
sol.write_csv("wtzr_kinematic.csv")

# integer ambiguities: CODE biases, the attitude file and the ANTEX version of the time
atx = io.CombinedAntex(io.read_antex("igs20.atx"), io.read_antex("igs20_2309.atx"))
fix = ppp(obs, eph, antex=atx, bias=io.read_bias("COD0OPSFIN_20241000000_01D_01D_OSB.BIA.gz"),
          erp=io.read_erp("today.erp"), attitude=io.read_orbex("COD0OPSFIN_20241000000_01D_30S_ATT.OBX.gz"),
          config=PPPConfig(systems="GE", mode="kinematic", ambiguity_resolution=True))
fix.extra["fixed"], fix.info["float_xyz"]  # which epochs are fixed; the float solution of the same run
```

## Validation

**All engines on the same data.** Twelve stations all over the world on four days of 2026, seven baselines; median error, horizontal / up, in millimetres
([the complete table](studies/accuracy_matrix/README.md) has every constellation and signal, the RMS and the weak spots; it is computed again before every release):

| | 24 h at rest | 1 h at rest | as if moving, every 30 s |
|---|---:|---:|---:|
| PPP, GPS | 2.1 / 3.0 | 5.2 / 12.7 | 9.2 / 19.4 |
| PPP, GPS + Galileo | 1.8 / 2.5 | 4.6 / 8.0 | 8.1 / 15.3 |
| PPP, four constellations | 2.3 / 2.6 | 4.3 / 6.6 | 7.2 / 13.3 |
| uncombined PPP, GPS + Galileo + BeiDou, three frequencies (not smoothed) | 3.1 / 2.5 | 4.2 / 6.9 | 27.3 / 38.4 |
| PPP with one frequency, GPS + Galileo (not smoothed) | 26 / 19 | 86 / 55 | 123 / 157 |
| baselines of 15 m to 92 km, four constellations | 2.4 / 3.7 | 4.6 / 8.6 | 9.2 / 17.3 |
| code alone, two frequencies, GPS + Galileo | | | 541 / 1153 |

**Compared with other software.** The same observations and the same reference; median error, horizontal / up, in millimetres. For every row RTKLIB counts with the version (2.4.3 b34, RTKLIB-EX 2.5.1 or its development
version) and the settings that did best, chosen with the results. All rows, the rules and what went wrong: [studies/other_software](studies/other_software/README.md).

| | pygnsslab | RTKLIB | CSRS-PPP |
|---|---:|---:|---:|
| PPP, one day at rest, 12 stations | 2.2 / 2.0 | 3.4 / 10.3 | **1.3 / 2.0** |
| PPP, as if moving, typical epoch of the same days | 5.6 / 8.5 | 14.8 / 16.7 | **3.7 / 6.7** |
| PPP, one hour at rest, GPS + Galileo, 72 sessions | **3.6 / 7.9** | 15.0 / 19.1 | |
| the same without integers, which RTKLIB cannot resolve in PPP | 14.6 / 11.4 | 15.0 / 19.1 | |
| baselines of 15 m to 92 km, as if moving, four constellations, typical epoch | 5.6 / 10.2 (98 % fixed) | 4.7 / 12.9 (65 % fixed) | |
| code alone, two frequencies, GPS + Galileo, typical epoch | 468 / 800 | 473 / 868 | |
| six drives through Tokyo and Nagoya, forward, no IMU: share of the way with a 3D error below 50 cm | 45 % | **86 %** | |

**In cities RTKLIB-EX is clearly better**, with the settings that its authors made for these drives. It uses all five epochs per second of the receiver in the car, pygnsslab only those that the base station has too, one per second; with one
epoch per second it reaches 54 %. pygnsslab has 34 % with its default constellations, and 64 % with an IMU and the best settings known. The online service CSRS-PPP is the most accurate in PPP.

The following results come from separate studies with other stations and days.

Results of `examples/validate_ppp.py` for 2024-04-09 (30 s data, 24 h, CODE
final products, default settings), compared with the station coordinates of
the CODE daily SINEX solution of the same day.

**Single tests.** The tables from here on were made when the method in question was added, some with version 0.4.0; they show the effect of the method. With the present version daily static
positions differ from those of 0.8.0 by 0.2 mm (median; 95 % of them by less than 2 mm), and kinematic ones are somewhat better. The accuracy of the present version is in the first table.

**Static PPP, final estimate minus reference [mm]**

| station | GPS: E | N | U | 3D | GPS+Galileo: E | N | U | 3D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZR | 0.6 | 1.4 | 4.9 | 5.1 | 1.7 | 1.3 | 3.5 | 4.1 |
| ZIMM | 0.6 | 1.7 | -0.7 | 1.9 | – | – | – | – |
| MATE | 0.0 | 1.0 | 4.0 | 4.2 | 1.8 | 0.7 | 2.7 | 3.3 |
| POTS | 0.3 | 0.9 | 7.8 | 7.9 | 0.1 | 0.7 | 6.1 | 6.1 |
| GOPE | -0.1 | 1.8 | 9.1 | 9.3 | 0.5 | 1.3 | 8.7 | 8.8 |
| BRUX | -2.2 | 2.0 | 1.4 | 3.3 | -1.6 | 1.4 | -0.2 | 2.1 |
| ISTA | 2.3 | 0.0 | -0.4 | 2.3 | 1.4 | 0.2 | -3.0 | 3.3 |
| ABMF | -10.7 | 1.5 | -7.5 | 13.2 | -4.0 | 3.2 | -1.8 | 5.4 |
| **RMS** | **4.0** | **1.4** | **5.5** | | **2.0** | **1.5** | **4.5** | |

The ZIMM file of that day contains GPS only. ABMF (Guadeloupe) is the
outlier: its GPS-only east component is off by 11 mm while a Galileo-only
solution agrees to 1 mm. The cause is not established; no ocean loading
correction was applied (no BLQ file), which is a candidate for an island
site.

**Kinematic PPP (station treated as moving, position re-estimated at every
epoch), epoch-wise RMS over the whole day [mm]**

| station | GPS: E | N | U | GPS+Galileo: E | N | U |
|---|---:|---:|---:|---:|---:|---:|
| WTZR | 6.4 | 8.0 | 17.5 | 4.1 | 5.9 | 14.3 |
| ZIMM | 7.4 | 5.9 | 14.3 | – | – | – |
| MATE | 6.9 | 6.4 | 18.3 | 5.4 | 4.3 | 13.0 |
| POTS | 6.5 | 7.6 | 16.9 | 4.5 | 5.1 | 15.8 |
| GOPE | 6.4 | 6.7 | 18.2 | 5.7 | 5.8 | 15.9 |
| BRUX | 8.0 | 6.7 | 10.0 | 8.1 | 5.9 | 13.5 |
| ABMF | 12.7 | 11.3 | 26.2 | 7.9 | 8.8 | 23.3 |
| ISTA | 39.8 | 13.1 | 29.9 | 44.8 | 23.1 | 38.7 |

These are smoothed solutions (the default in kinematic mode). With the
forward filter alone the same GPS runs give 65 / 43 / 88 mm, dominated by
the convergence at the start of the day and after losses of lock. ISTA lost
lock on all satellites 17 times that day, which still shows after smoothing.

A full day at 30 s takes 15–30 s per station on one core.

**Ambiguity resolution.** Same day and stations (ZIMM tracks GPS only),
CODE final products with their phase biases and attitude files, ANTEX
version `igs20_2309`. Static sessions of different length, cut out of the
day one after the other; RMS of the final position of each session against
the CODE coordinates [mm]:

| session | systems | sessions | fixed | float: E | N | U | fixed: E | N | U |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 min | GPS | 384 | 88 % | 58.6 | 21.1 | 44.7 | 4.9 | 5.3 | 17.9 |
| 30 min | GPS+Galileo | 384 | 96 % | 29.4 | 13.6 | 31.7 | 3.5 | 4.0 | 14.8 |
| 1 h | GPS | 192 | 100 % | 27.2 | 10.0 | 25.5 | 3.6 | 4.2 | 14.2 |
| 1 h | GPS+Galileo | 192 | 100 % | 17.3 | 7.1 | 19.3 | 3.1 | 3.4 | 13.0 |
| 2 h | GPS | 96 | 100 % | 14.0 | 5.3 | 15.0 | 3.1 | 3.3 | 11.8 |
| 2 h | GPS+Galileo | 96 | 100 % | 8.3 | 4.5 | 13.2 | 2.7 | 2.9 | 11.1 |
| 24 h | GPS | 8 | 100 % | 4.0 | 1.5 | 5.5 | 0.6 | 1.5 | 6.6 |
| 24 h | GPS+Galileo | 8 | 100 % | 1.9 | 1.6 | 4.2 | 0.7 | 1.8 | 4.8 |

The float and fixed columns refer to the same (fixed) sessions; such a table
is produced by `python examples/validate_ppp.py 2024-04-09 WTZR POTS ...
--systems GE --ar --session 1`. Among the
30-minute sessions one fixed GPS-only solution is off by more than 3 cm
horizontally (4.5 cm); none of the others. The 11 mm east offset of the
GPS-only float solution at ABMF becomes 0.7 mm.

Kinematic, forward filter restarted every hour (192 one-hour sessions), which
shows how fast a fixed solution is available:

| | GPS | GPS+Galileo |
|---|---:|---:|
| time to the first fixed epoch, median / 90 % | 23 / 40 min | 10 / 23 min |
| fixed epochs, all / after the first 30 minutes | 55 % / 88 % | 76 % / 98 % |
| horizontal RMS of the fixed epochs | 8.9 mm | 7.5 mm |
| horizontal RMS of the float solution at these epochs | 80 mm | 56 mm |
| fixed epochs off by more than 5 cm horizontally | 7 of 12 739 | 10 of 17 540 |

The largest of these errors is 15.8 cm with GPS and 5.8 cm with GPS+Galileo.

Kinematic over the whole day: the smoothed solutions are fixed at 100 % of
the epochs (96–99 % at ISTA with its 17 losses of lock), the forward filter
at 100 % after the first hour (77–87 % at ISTA). The fixed epochs have an
RMS of 4–8 mm in east and north (9 mm at ABMF) and 12–26 mm in height;
no fixed epoch is off by more than 5 cm horizontally. Compared with the
smoothed float solution the gain is modest (e.g. ZIMM east 7.4 → 4.7 mm),
compared with the forward float solution it is large (POTS after the first hour, east 25 → 5 mm).

![Kinematic PPP of POTS with and without ambiguity resolution](docs/images/pots_kinematic_ar.png)

*POTS, GPS only, forward filter without smoothing
(`pygnsslab ppp POTS --date 2024-04-09 --mode kinematic --no-smoothing --ar --plot ...`):
the float solution needs hours to settle in the east component, the fixed
one is at the centimetre level 20 minutes after the start.*

The same one-hour static sessions with the Wuhan all-frequency rapid
products (now the default for ambiguity resolution) give practically the
same result as CODE on these open-sky stations: all 192 sessions fixed,
RMS 3.2 / 3.2 / 13.8 mm (east / north / up) for GPS+Galileo against
3.1 / 3.4 / 13.0 mm with CODE, and 3.2 / 3.3 / 13.9 mm with BeiDou-3 added.
The benefit of the Wuhan products shows where the CODE Galileo biases fail
or BeiDou helps, as in the car drive below.

Three things turned out to be necessary for reliable fixing, and are done
automatically by `ppp_auto(..., ambiguity_resolution=True)`: the antenna
corrections also on the Melbourne-Wübbena combination; the satellite antenna
offsets of the ANTEX version the products were computed with (the offsets of
G28 were changed by 27 mm in the meantime, a quarter of a narrow-lane cycle);
and rejecting partial fixes that leave the position essentially float.

**Products with incomplete biases (lenient signal matching).** Many
analysis centres publish phase biases for a subset of the tracking modes
(NRCan GPS `L1W`/`L2W` only; JAXA and GFZ no Galileo `C1X`/`C5X`), so with
exact matching their products fix nothing at receivers that track other
modes. 2026-10-12, WTZR, ALIC, UNB3, two 6 h kinematic sessions each,
forward filter, 2-minute arcs:

| product | constellations | fix rate, strict | fix rate, lenient | fixed H / U RMS [cm] |
|---|---|---:|---:|---|
| CODE `COD0OPSFIN` | GE | 96.6 % | 96.6 % (identical) | 1.0 / 2.2 |
| NRCan `EMR0OPSFIN` | G | 0.0 % | 88.9 % | 1.2 / 2.5 |
| JAXA `JAX0MGXFIN` | GE | 61.2 % | 96.0 % | 1.1 / 2.4 |
| GFZ `GFZ0MGXRAP` | GE | 60.8 % | 91.0 % | 1.0 / 2.2 |

The GFZ attitude files (ORBEX with an empty `FRAME_TYPE`) were rejected
before; they are now read as Earth-fixed and checked against the orbit
(details in the [guide](docs/guide.md#attitude-files-orbex-without-a-frame-type)).

**Baselines.** Pairs of stations with coordinates in the CODE solution of
2024-04-09, 24 hours at 30 s, broadcast ephemerides
(`pygnsslab relative ROVER BASE --date 2024-04-09 --systems GE --compare`).
Static: estimated minus published baseline. Kinematic: RMS of the epoch
solutions with fixed ambiguities, which are all epochs unless noted.

| rover - base | length | static: E | N | U [mm] | kinematic RMS: E | N | U [mm] | fixed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZZ - WTZR | 1.6 m | 0.4 | 1.0 | -1.5 | 1.3 | 1.8 | 3.3 | 100 % |
| MAT1 - MATE | 10.7 m | -2.2 | -1.7 | 0.0 | 2.7 | 2.5 | 4.1 | 100 % |
| ZIM2 - ZIMM (GPS) | 18.8 m | 0.2 | 0.5 | 1.5 | 1.7 | 2.2 | 4.2 | 100 % |
| JOZ2 - JOZE | 84 m | -1.9 | -1.1 | -7.9 | 2.1 | 2.2 | 8.8 | 100 % |
| SUTM - SUTH | 142 m | 2.8 | 2.5 | 1.5 | 3.1 | 2.8 | 3.2 | 100 % |
| HARB - HRAO | 2.1 km | 4.2 | 1.8 | -6.2 | 8.6 | 6.0 | 18.2 | 100 % |
| KIR0 - KIRU | 4.5 km | -1.3 | -0.6 | -1.8 | 4.9 | 6.4 | 15.1 | 99.7 % |
| TID1 - STR2 | 9.6 km | -0.2 | -1.0 | -6.1 | 5.0 | 5.7 | 14.5 | 99.7 % |
| BOGO - JOZE (GPS) | 42.1 km | -1.5 | 1.9 | -0.9 | 6.6 | 10.6 | 21.4 | 97 % |

The kinematic RMS includes the offset seen in the static column (the 8 mm
height difference of JOZ2 - JOZE with its two different antenna types, for
instance). The largest horizontal error of a fixed kinematic epoch is 7 to
11 mm on the baselines up to 142 m and 29 to 42 mm on the longer ones.
Zero baseline (ZIM3 and ZIM2 share an antenna): 0.1 / 0.1 / 0.2 mm static,
0.1 / 0.1 / 0.3 mm epoch scatter. Without the ionospheric parameters the
two longest baselines came out 19 and 62 mm (2 and 1.5 ppm) too short on
this day near the solar maximum.

**Baselines with one frequency.** 15 pairs of permanent stations on two days that were not used to choose the settings, L1 and E1 only,
224 sessions of two hours that start without any information
(`studies/single_frequency_baselines/validate.py`, [study](studies/single_frequency_baselines/README.md)):

| length | static: fixed after 5 / 10 / 20 / 60 min [%] | static, RMS after 2 h, E / N / U [mm] | as if moving: epochs fixed | RMS of the fixed epochs, E / N / U [mm] |
|---|---:|---:|---:|---:|
| up to 3 km | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 98 % | 3 / 8 / 11 |
| 3 to 10 km | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 93 % | 6 / 7 / 17 |
| 11 km | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 86 % | 9 / 9 / 26 |
| 19 to 24 km | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 45 % | 13 / 24 / 48 |

Five low-cost receivers with patch antennas 4 to 8 km from the base reach 2 to 9 mm horizontally after two hours; two more with an obstructed
sky are fixed late or never. With two frequencies the same sessions end at 2 / 2 / 7 mm (3 to 10 km) and 4 / 7 / 19 mm (19 to 24 km). Beyond some 15 km one in ten fixed sessions is more than 3 cm off, and near the
magnetic equator the errors begin at a few kilometres: with one frequency the ionosphere stays in the position.

**Two antennas, heading and pitch.** Geodetic antennas with a free view of the sky, two frequencies, about 20 000 epochs
(`studies/moving_base`, [study](studies/moving_base/README.md)):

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

Real motion: a car as moving base and a station at rest as rover, 50 minutes through a city: at all 1019 epochs with fixed ambiguities
the vector agrees with the ordinary baseline of the same data (median difference 0.04 mm, largest 8.5 mm). The station measured 0.84 ms after the car; without the
correction for this time the median difference would be 7 mm.

**GLONASS ambiguities in baselines.** 12 zero and short baselines (up to
59 m) between Septentrio, Leica, Javad and Trimble receivers of the EPN,
2026-10-12, four 6-hour windows each in kinematic mode
(`python examples/glonass_rtk_validation.py`). The GLONASS inter-frequency
bias rate between the receivers (up to 30 mm per frequency channel) is
confirmed from the RINEX header or estimated from the data; GLONASS is then
fixed in 97-100 % of the epochs. With an obstructed sky (30° elevation
mask), fixed epochs and fixed epochs more than 5 cm wrong over all 12
baselines:

| constellations | fixed | wrong fixes |
|---|---:|---:|
| GPS | 97.6 % | 588 (1.7 %) |
| GPS + GLONASS | 99.6 % | 33 (0.1 %) |
| GPS + Galileo | 99.9 % | 36 |
| GPS + Galileo + GLONASS | 100.0 % | 0 |

At 10° there is no wrong fix with any combination. The estimated rates of
different sites close within 0.3 mm per channel; the header records of the
Trimble receivers are 6 mm per channel off and are therefore only used
once the data confirm them. Details: [GLONASS ambiguity
resolution](docs/glonass.md).

**Moving receivers (open data from Zenodo).** The tests above use antennas
that do not move. A public car drive was processed as well
([Zenodo 19347614](https://doi.org/10.5281/zenodo.19347614), CC BY 4.0):
Septentrio PolaRx5S with a choke-ring antenna (the record only says "kinematic receiver"; the route
along streets at up to 60 km/h is that of a car), 1 Hz, 50 minutes on
2025-11-27, driving from the city centre to the EPN station
JOZE (base, PolaRx5) with stops at traffic lights; the baseline shrinks from
14 km to 0.4 km. No reference trajectory is included, so the same data were
also processed with RTKLIB 2.4.3 (`rnx2rtkp`, kinematic, combined
forward/backward, GPS+Galileo).

![Route of the car drive on OpenStreetMap, coloured by the ambiguity status of each epoch](docs/images/car_drive_route.png)

*The kinematic baseline solution of the car drive (rover WUT0 relative to
JOZE, GPS+Galileo, broadcast orbits), drawn with
`python examples/kinematic_zenodo.py --no-ppp --map route.png`. Far from the
base the ambiguities stay float; within about 2 km they are fixed at most
epochs. Map tiles © OpenStreetMap contributors.*

Fixed epochs and their agreement with the fixed RTKLIB epochs (horizontal
median and 95 %, number of epochs more than 5 cm apart, height median):

| | fixed: all | first 30 min (14-3 km) | last 20 min (2-0.4 km) | both fixed | horizontal | > 5 cm | height |
|---|---:|---:|---:|---:|---:|---:|---:|
| pygnsslab, GPS+Galileo | 34 % | 3 % | 80 % | 623 | 6.4 / 15 mm | 4 | 19 mm |
| pygnsslab, GPS+Galileo, `iono_sigma_ppm=1` | 48 % | 20 % | 91 % | 689 | 3.1 / 16 mm | 4 | 12 mm |
| pygnsslab, GPS only | 43 % | 17 % | 81 % | 615 | 6.6 / 23 mm | 2 | 48 mm |
| RTKLIB, broadcast ionosphere | 38 % | 21 % | 66 % | | | | |
| RTKLIB, ionosphere estimated | 25 % | 0 % | 63 % | | | | |

At half of the epochs that differ by more than 5 cm the two RTKLIB variants
also differ from each other by several centimetres. The height differences
include the different antenna and ionosphere modelling of the programs.
Kinematic PPP-AR of the car (smoothed, 1 Hz) against the fixed baseline
solution, at the epochs where both are fixed, median [cm]:

| products, constellations | PPP epochs fixed | both fixed | east | north | up | horizontal median / 95 % |
|---|---:|---:|---:|---:|---:|---:|
| Wuhan all-frequency rapid, GPS+Galileo+BeiDou-3 (default) | 43 % | 901 | 0.0 | 0.3 | −1.3 | 1.3 / 2.5 |
| Wuhan all-frequency rapid, GPS+Galileo | 38 % | 804 | 0.0 | 0.4 | −0.9 | 1.3 / 2.2 |
| Wuhan all-frequency rapid, GPS | 5 % | 140 | −0.2 | 0.0 | −6.8 | 0.9 / 1.6 |
| CODE final, GPS | 0 % | 2 | | | | |
| CODE final, GPS+Galileo | 0 % | 0 | | | | |

The float solution of the same run (Wuhan, three constellations) is
−5.0 / −16.9 / 6.8 cm (east / north / up, median) from the baseline
solution. The arcs are short in the city (median 76 s between signal
blockages), so a narrow-lane integer is rarely well enough determined; with
GPS alone the ambiguities are fixed only in two minutes near the base. Two
settings were needed for any fix at all: the same signals for all
satellites of a constellation (GPS C1C/L1C and C2W/L2W, Galileo C1C/L1C and
C5Q/L5Q, BeiDou C2I/L2I and C6I/L6I; chosen per satellite, the GPS
satellites fell into four groups with different receiver biases, each too
small) and arcs from 2 minutes on instead of 10. With the CODE products
practically no epoch is fixed; with the Wuhan products the base JOZE, computed
as if moving, is fixed at 95 % of the epochs of the forward filter, first fix after 152 s,
height RMS 0.7 cm. Sharing one receiver clock with BeiDou-3, the BeiDou-2
satellites spoil the float solution by decimetres (the Wuhan BeiDou-2 clocks
are 15 m off in the code datum); with their own inter-system bias they
improve it slightly, but fewer epochs are fixed, so they are not used by
default ([BeiDou-2 in PPP](docs/beidou.md)). Not every fix is right:
the fixed stretch between minutes 5 and 8, where the baseline solution is
float, drifts to 20 cm north of the float solution.

![Kinematic PPP minus the fixed baseline solution, float and fixed epochs](docs/images/car_drive_ppp_ar.png)

*`python examples/kinematic_zenodo.py --ppp-plot ppp.png` (Wuhan products,
GPS+Galileo+BeiDou-3); shaded: epochs where the baseline solution is fixed.*
The run is reproduced by `python examples/kinematic_zenodo.py`;
`--ppp-ac COD --ppp-systems G` gives the CODE run.

This data set exposed two weaknesses that are corrected now: the code was
weighted too optimistically for a moving antenna (0.3 m), which made the
float solution over-confident and let wrong integers pass the ratio test
(91 of 600 epochs in a 10-minute window, and 47 of 315 commonly fixed
epochs of the GPS-only drive; with 1 m: 4 and 2), and the ionospheric
constraint was computed once from the mean baseline length instead of the
current one. Before these changes 11 % of the epochs were fixed.

**GNSS with an IMU (open data of drives through cities).** Seven drives with a reference trajectory of a much better inertial system
([studies/gnss_ins](studies/gnss_ins/README.md)): one through Austin (TEX-CUP), with which the method was developed, and six through Tokyo and Nagoya
([PPC-Dataset](https://github.com/taroz/PPC-Dataset), MIT licence), processed afterwards with unchanged settings. One position per second, GPS, GLONASS and Galileo, smoothed; seconds without a
position count as misses:

| 3D error below 10 cm / 50 cm / 1 m | RTK without IMU | RTK + IMU, loose | RTK + IMU, tight | PPP without IMU | PPP + IMU, tight |
|---|---:|---:|---:|---:|---:|
| Austin, 83 min, base station at most 3 km away | 64 / 75 / 82 % | 76 / 90 / 92 % | **92 / 100 / 100 %** | 11 / 58 / 72 % | 41 / 94 / 100 % |
| Tokyo, three drives, 2 h, at most 5.7 km | 45 / 63 / 72 % | 56 / 76 / 84 % | **74 / 92 / 97 %** | 0 / 30 / 65 % | 0 / 42 / 94 % |
| Nagoya, three drives, 1.2 h, 7 to 10 km | 3 / 28 / 58 % | 1 / 19 / 36 % | 6 / 18 / 65 % | 0 / 0 / 23 % | 0 / 13 / 30 % |

The IMU closes the gaps and removes the large errors, but where the ambiguities are not fixed, as in Nagoya, reflected signals still make the position wrong by decimetres and the height by metres.
In the competition for which the Japanese data were made, the best three programs reached 78 to 86 % of the way within 50 cm in real time; pygnsslab reaches 49 % in this way (without smoothing) with its default settings,
and 64 % with BeiDou, QZSS and `iono_sigma_ppm=1`, which was tried after the results were known.

**A second day, worldwide.** 2025-07-15, 14 stations on all continents
(ALIC, BAKO, DGAR, HRAO, ISTA, KIRU, KOUR, MAS1, MCM4, MKEA, REYK, SUTH, THTG,
TSKB), GPS+Galileo where the file has both:

| | E | N | U | mean 3D |
|---|---:|---:|---:|---:|
| static, final minus reference, RMS over stations [mm] | 2.0 | 2.1 | 5.6 | 5.7 |
| kinematic, epoch-wise RMS over the whole day [mm] | 10.4 | 8.9 | 24.4 | 26.9 |

The largest static differences are 11 mm (height at MCM4 and SUTH). On six of
these stations, single-constellation static solutions differ from the
reference by 4.0 mm (Galileo), 9.2 mm (GLONASS) and 11.1 mm (BeiDou) in the
mean, and the four-constellation solution by 4.5 mm.

With ambiguity resolution (13 of these stations, everything downloaded
automatically, 56 to 382 ambiguities fixed per station): static 24 h RMS
1.6 / 1.9 / 7.7 mm in E / N / U against 2.0 / 2.2 / 5.7 mm float. The
horizontal components improve, the height does not; it is 2 mm worse in the
RMS, with the largest change at the island station DGAR (-4 → -14 mm). Ocean
tide loading was not corrected in these runs, and a fixed solution has no
float ambiguities left that could absorb such errors.

The first and last minutes of a day can be degraded by a few centimetres
with the IGS combined products: their orbits end at 23:45 and are continued
with the next day's solution, and the combined clocks are not consistent
with that blend (seen as a 1 cm clock step for G06 in the last minute of the
test day). The CODE products do not show it.

Other checks made during development: the Hatanaka decompression reproduces
the output of the reference `CRX2RNX` tool on ten daily files; broadcast and
precise orbits agree to 0.9–2.8 m (median, per constellation); the SP3
interpolation reproduces withheld 5-minute nodes from 15-minute data to
0.6 mm (median); the GPT2w and GPT3 implementations reproduce the published
verification series of TU Wien, and the VMF3 mapping functions agree with
the reference code to 1e-14.

**Troposphere models.** The a priori zenith total delay of VMF3 differs
from the CODE final estimates by 12-15 mm RMS (about 300 stations, one week
in November and one in July 2025), against 40-42 mm for GPT3/GPT2w; details,
the effect on static and kinematic PPP and a figure in
[docs/troposphere.md](docs/troposphere.md#8-validation).

**Earlier first fix (option).** `ARConfig.fast()` and `UCPPPConfig.fast()`
(`--fast-ar`) select a ratio test threshold by the number of ambiguities, hold
accepted integers while they agree with the float solution, and accept wide
lanes by their measured accuracy. One-hour cold starts of POTS, KIRU, NKLG and
MGUE on 2026-10-13 and 2026-11-20 (30 s, Wuhan rapid products, forward filter),
which were not used to choose the settings:

| one-hour cold starts (192 per row) | first fix, median / 90 %: default | option | wrong epochs (sessions): default | option |
|---|---:|---:|---:|---:|
| ionosphere-free (`ppp`), static | 10.5 / 25.0 min | 7.0 / 10.0 min | 4 (2) | 5 (1) |
| ionosphere-free (`ppp`), kinematic | 10.0 / 17.0 min | 6.0 / 8.5 min | 5 (1) | 0 (0) |
| uncombined (`ppp_uc`), static | 13.0 / 28.0 min | 4.5 / 12.0 min | 0 (0) | 0 (0) |
| uncombined (`ppp_uc`), kinematic | 13.0 / 23.5 min | 4.5 / 7.0 min | 0 (0) | 0 (0) |

The default runs use GPS and Galileo, the option adds BeiDou-3. A fix counts as
wrong if it is more than 5 cm (horizontally) or 10 cm (height) from the smoothed
24-hour solution of the day. It is not the default because it was tuned with little data (four
stations on one day and one car drive) and needs many satellites: with GPS and
Galileo only, the ionosphere-free engine had 37 wrong epochs against 9 with the
default rules. Details, and what was tried without success:
[studies/ppp_ar_convergence](studies/ppp_ar_convergence/README.md).

**Uncombined PPP and network RTK.** Both were compared with the other
methods in a study of 36 two-hour kinematic cold starts of the EPN station
MOPS (Modena) in a network of seven EPN stations 23-136 km apart, 25-27
November 2025 (report, scripts and data:
[studies/po_valley_rtk_ppp](studies/po_valley_rtk_ppp/README.md)):

| solution | time to first fix, median | converged (5 cm H, 10 cm U), median / 90 % | H / U RMS after convergence [cm] |
|---|---|---|---|
| RTK to the nearest station (35 km) | 12.8 min | 12.0 / 15.0 min | 0.8 / 1.6 |
| network RTK, FKP (best of VRS, FKP, MAC) | **2.5 min** | 4.5 min / not within 2 h in 8 % | 1.0 / 1.9 |
| PPP-AR, ionosphere-free | 8.8 min | **8.8 / 14.0 min** | 0.7 / 1.7 |
| uncombined PPP-AR, 3 frequencies + GIM | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 |

Network RTK is the fastest in quiet hours and fails around midday, when the
interpolated ionosphere of this sparse network is off by about 5 cm; the
ionosphere-free PPP-AR is the most robust. The third frequency and the
global ionosphere map did not shorten the convergence of the uncombined
engine. A 24-hour static uncombined solution of WTZR (2024-04-09, GPS and
Galileo on three frequencies, Wuhan products,
`pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare`) fixes
99 % of the epochs and its final (float) position is 2.4 / -1.8 / 1.8 mm
(E / N / U) from the CODE coordinates, against 0.7 / -1.1 / 0.6 mm with the
ionosphere-free engine (`ppp --ar`). In the car drive the uncombined engine fixes 4 % of
the epochs (forward filter, GPS+Galileo+BeiDou-3), the ionosphere-free one
13 % forward and 43 % smoothed
(`python examples/kinematic_zenodo.py --no-ppp --uc`).

## Known limitations

* Ambiguity resolution needs satellite phase biases that are consistent
  with the clocks (tested with the CODE final products, operational and
  MGEX, and the Wuhan all-frequency rapid products) and works for GPS,
  Galileo and, with the Wuhan products, BeiDou-3. GLONASS needs satellite
  phase biases that no analysis centre publishes; pygnsslab can estimate
  them from a network (`pygnsslab glonass-biases`), but GLONASS integers
  did not improve PPP over float GLONASS in our validation, and Trimble and
  Topcon receivers rarely fix
  ([details](docs/glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)).
  The ionosphere-free engine uses two frequencies per constellation;
  three frequencies need the uncombined engine. Ambiguity resolution
  improves the horizontal components, in particular of short sessions; the
  height of a 24 h solution is not improved (see Validation).
* Uncombined PPP (`ppp_uc`) has no smoother, and in static mode its final position is the float
  state of the last epoch unless `fix_final` is set (the epoch-wise series is fixed). With `fix_final` the positions of 23 stations on one day were on average 2 mm too far west
  ([study](studies/static_sigma/README.md)); the cause is not known. In kinematic mode it converges
  more slowly than the ionosphere-free engine in our tests; the global
  ionosphere map is too coarse to help. GLONASS is not processed. Code
  biases of all frequencies used are needed, so a third frequency without
  biases in the products stays float.
* PPP with one frequency is limited by errors of the code that do not average out: some centimetres
  even after a day ([study](studies/single_frequency/README.md)). Its ambiguities are not resolved.
* Transformations between reference frames need a velocity for another epoch; the plate motion model is
  not valid near plate boundaries.
* Map coordinates are Transverse Mercator only (UTM, 3-degree zones); Lambert and other projections can be
  [connected](docs/extending.md#coordinates-and-heights), for example from PROJ. Heights are ellipsoidal unless a geoid model is given, and the height above the geoid is only as
  good as the model: EGM2008 is good to a decimetre at best and does not know the zero of national height systems.
* Network RTK interpolates the corrections for one rover position per run
  and does not extrapolate (the rover must be inside the network);
  dual-frequency GPS, Galileo (BeiDou with `--bands`), no GLONASS;
  corrections exist at the master's epochs only. It has been tested with
  one network of EPN stations 23-136 km apart, where it is unreliable when
  the ionosphere is active (around midday); the network processing is a
  post-processing of daily files, not a real-time service, and the
  corrections are not written as RTCM messages.
* The formal standard deviations of static PPP positions are too small, because the filter treats the errors of the epochs as independent: over 24 hours the errors are three to
  nine times as large. `realistic_sigma()` gives values that fit ([study](studies/static_sigma/README.md)), but only for the engine `ppp` with two frequencies, final or rapid products and a good antenna at rest. For the
  uncombined engine and for static baselines there is only the formal value.
* With a base station only the epochs that both receivers have are used by default. `base_epochs="last"` or `"interpolate"` uses the others as well, together with
  `error_correlation_time` ([study](studies/high_rate/README.md)).
* In a city few ambiguities are resolved if the base station is several kilometres away. Options for the atmosphere, the motion of the car and held integers raise
  the fixed share in Tokyo from 56 to 73 %, but two of three drives through Nagoya remain poor, and RTKLIB-EX is still clearly better there ([study](studies/city_integers/README.md)).
* In static mode the epoch-wise fixed series uses the current arcs only; the
  final position uses all arcs of the session.
* The smoother keeps the filter states of all epochs in memory (about 20 MB
  for a day of 30 s GPS data, more with four constellations); it is skipped
  above a configurable limit, e.g. for a full day of 1 Hz data.
* Troposphere: VMF3 needs the operational files of TU Wien, which appear
  about one day after the observations (GPT3 is used meanwhile); VMF1
  grids and ray-traced slant delays are not used. VMF3 is the default since
  0.4.0 (GPT2w + VMF1 before; `--troposphere gpt2w` reproduces it).
* The standard deviations of positions from the code with one frequency are
  too optimistic: the broadcast model leaves half of the ionospheric delay,
  an error that all satellites share.
* In baselines GLONASS is fixed only together with another constellation.
* In baselines, the ROTI and the quality check a slip of one cycle can stay unseen if the
  ionosphere changes by decimetres from epoch to epoch; PPP has a detector without this
  problem ([study](studies/cycle_slips/README.md#geomagnetic-storms)).
* Ocean loading uses the 11 main constituents without nodal corrections, and
  only stations in the BLQ file of CODE can be looked up automatically.
* Of the higher-order effects of the ionosphere only the second order is
  corrected, on request (`--second-order`); the third order and the bending of
  the rays are not modelled.
* Without an attitude file the nominal yaw attitude is used (no eclipse /
  noon-turn models); GLONASS code observations are down-weighted instead of
  estimating inter-frequency biases.
* Relative positioning uses the original frequencies of a dual-frequency
  pair; it is validated up to 103 km (static, four hours). There is no ionosphere-free
  long-baseline mode. Heading and pitch from two antennas were tested with stations at rest, with a simulated drive (real observations) and with a car against a
  station at rest, not with two antennas on a real vehicle ([study](studies/moving_base/README.md)); roll needs a third antenna and is not computed. With one frequency baselines beyond some 15 km are not reliable, near the
  equator already at some kilometres ([study](studies/single_frequency_baselines/README.md)). The adjustment of a network combines
  finished baselines; correlations between baselines of the same session are not taken into
  account. GLONASS double
  differences are fixed (validated on baselines up to 59 m, static
  receivers processed kinematically); network RTK leaves GLONASS out.
  Baselines of more than a few kilometres in
  a city, with frequent signal blockages, are fixed only now and then.
* Without an IMU moving receivers were developed with one public data set (the car drive above, see
  Validation) that has no independent reference trajectory, only an RTKLIB
  solution of the same data; seven others with a reference were used for the tests with an IMU. In the car data the cycle slip detector
  starts many more Galileo arcs than the receiver's loss-of-lock flags and
  the data gaps explain; whether these are real slips is open.
* With an IMU: where the ambiguities are not fixed, the stated standard deviations of position and velocity are several times too small in a city; 4 % of the fixed epochs of the drives in Japan were more than
  20 cm wrong. The uncombined engine and network RTK cannot use an IMU. Wheel sensors, cameras and several antennas are not supported, and the scale factors of the sensors are not estimated.
  Base stations 7 to 10 km away gave few fixed epochs in a city with the default settings ([study](studies/gnss_ins/README.md)).
* PPP ambiguity resolution needs long arcs (10 minutes by default); in the
  city drive, with 2-minute arcs, it fixed 43 % of the epochs with the Wuhan
  products (GPS+Galileo+BeiDou-3) and none with those of CODE.
* Lenient signal matching assumes, as the analysis centres' conventions
  do, that all tracking modes of a band share the phase bias and that the
  data, pilot and combined channels of a signal share the code bias; a
  product that breaks this would make the substituted satellites fix wrongly
  or not at all (`osb_matching="strict"` to check). A code observation
  of a signal the product has no OSB for (e.g. GPS `C1C` with `C1W` biases
  only) is never corrected with another signal's bias. ORBEX files with
  inertial (ECI) quaternions are not supported.
* NOAA/UNAVCO/other regional archives are not included.

## Tests

```bash
pytest                 # 547 tests, a few minutes, no network needed
pytest -m network      # additionally: live download + PPP against the archives
```

The suite uses small excerpts of real files in `tests/data` (see the README
there for their origin). With every change it runs on Linux, Windows and macOS, with Python 3.10 and 3.13.

## Project layout

```
src/pygnsslab/
  constants.py  gnss.py  gtime.py  coords.py   physical constants, signals, time scales, coordinates
  frames.py      ITRF and ETRF realisations, plate motion
  io/            file readers (one module per format), Hatanaka, compression; KML, GPX, GeoJSON, SINEX
  download/      archive access and file-name resolution
  orbits/        broadcast and precise ephemerides, Sun and Moon
  models/        troposphere, ionosphere, tides, satellite and antenna models
  preprocess/    cycle slip and clock jump detection, quality check
  positioning/   observable selection, SPP, PPP (ionosphere-free and uncombined), relative positioning,
                 network RTK corrections, ambiguity resolution (LAMBDA), GLONASS FDMA handling
                 and network GLONASS satellite biases for PPP, velocity from Doppler,
                 adjustment of baseline networks, solution container
  inertial/      strapdown navigation, sensor models, alignment, loose and tight coupling with GNSS, simulation
  atmosphere/    water vapour, total electron content, rate of TEC index
  timeseries.py  velocity, seasonal motion and steps of a station over the years
  pipeline.py    high-level "download and process" functions
  plot.py        figures of the results (optional, matplotlib)
  cli.py         the pygnsslab command
examples/        validation scripts (stations, sessions, a car drive from Zenodo)
studies/         comparison studies with their scripts, results and reports
docs/            user guide (its code blocks are run by docs/check_guide.py), atmosphere,
                 coordinate time series, troposphere models, BeiDou-2 and GLONASS ambiguity resolution notes,
                 references (publications behind every module), extensions, the public interface
theory/          GNSS from the ground up, a textbook of the theory (its examples are run by theory/check_examples.py);
                 theory/tr is the Turkish edition
tests/           pytest suite and sample data
```

## Data and acknowledgements

The software relies on the freely available data and products of the
International GNSS Service (IGS), the BKG GNSS Data Center, the Center for
Orbit Determination in Europe (CODE, AIUB), the Chinese Academy of Sciences
(DCB product) and the IERS. Please follow their citation guidelines when you
publish results.

The test with a moving receiver used a data set published under CC BY 4.0
(it is not redistributed here): D. Borio, K. Węzka, M. Susi (2026):
Multi-constellation, multi-frequency GNSS observations from a kinematic
receiver and a static reference station. Zenodo, doi:10.5281/zenodo.19347614.
The map background of its figure is © OpenStreetMap contributors (data under
the Open Database Licence, tiles from the OpenStreetMap Foundation's tile
server).

## License

MIT — see `LICENSE`.
