# Features

## File formats (`pygnsslab.io`)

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

## Download (`pygnsslab.download`)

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

## Positioning (`pygnsslab.positioning`)

**SPP** — epoch-wise weighted least squares on pseudoranges, broadcast or
precise orbits (with the code biases and antenna offsets of the satellites); ionosphere-free, Klobuchar or a global ionosphere map (IONEX)
on one frequency; group delays of every signal, also of GPS L5 and BeiDou B1C, B2a, B2b (RINEX 4); Saastamoinen troposphere, one clock per constellation,
outlier rejection with the redundancy of every observation ([study](../studies/single_point/README.md)), PDOP limit. **Velocity** of the receiver at every epoch from
the Doppler observations (`--velocity`).

**PPP** — extended Kalman filter on undifferenced ionosphere-free code and
phase observations:

* static (constant position) or kinematic (position re-estimated every epoch,
  or random walk)
* GPS, GLONASS, Galileo, BeiDou (BeiDou-3 only by default,
  `PPPConfig(beidou2=True)` adds BeiDou-2 with its own inter-system bias and
  the Wanninger & Beer code correction, see [BeiDou-2 in PPP](beidou.md));
  receiver clock plus inter-system biases
* zenith wet delay as random walk, horizontal gradients (default in static mode)
* Rauch-Tung-Striebel smoother after the forward filter (default in kinematic
  mode), so every epoch benefits from the whole data set
* float ambiguities, re-initialised at cycle slips, which are found in the
  ionosphere-free phase with the known orbits and clocks, also in
  geomagnetic storms ([study](../studies/cycle_slips/README.md#geomagnetic-storms)), in the Melbourne-Wübbena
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
  [GLONASS ambiguity resolution](glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)
* models: SP3/clock interpolation, satellite and receiver antenna phase
  centre offsets and variations, nominal yaw attitude or the attitude
  quaternions of the product line (ORBEX), phase wind-up,
  relativistic clock and Shapiro corrections, Sagnac effect, troposphere
  from **VMF3** (default; Vienna Mapping Functions 3 from the ECMWF weather model,
  grid- or site-wise, with the GRAD a priori gradients), the empirical
  GPT3 or GPT2w models or a standard
  atmosphere with Niell mapping, see [Troposphere models](troposphere.md); solid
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
  [guide](guide/ppp-ambiguities.md#signal-matching-when-the-product-lacks-the-tracked-signal))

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
  [GLONASS ambiguity resolution](glonass.md)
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
  slowly than the ionosphere-free engine (see [Accuracy](accuracy.md)), it is the basis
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

## GNSS with an IMU (`pygnsslab.inertial`)

`pygnsslab ins`, `pipeline.ins_files`: position, velocity and attitude (roll, pitch, heading) of a vehicle from a GNSS receiver and an
inertial measurement unit, with a base station (RTK) or without (PPP):

* **tight coupling** (default): the IMU is part of the filter that resolves the ambiguities. Single satellites help, wrong observations are recognised by the
  prediction, and the integers are found again soon after an interruption
* **loose coupling**: positions of any engine are combined with the IMU, at up to its full rate
* the first attitude follows from the motion, without an assumption about the driving direction; standing is recognised by the IMU; motion constraint for cars; smoother
* four classes of sensors, or own noise values, which `allan_deviation` finds from a record at rest; `simulate_imu` for experiments

## Atmosphere (`pygnsslab.atmosphere`)

* **precipitable water vapour** from the zenith delays of static PPP
  (`pygnsslab pwv`): 2.1 mm RMS and no systematic difference against ERA5
* **total electron content** along the signal paths and above the station
  from uncombined PPP (`pygnsslab tec`), with the receiver biases calibrated
  by a global ionosphere map or by the data of the station alone
* **ROTI**, the rate of TEC index, from the phase observations (`pygnsslab
  roti`): shows ionospheric disturbances, which also explain when ambiguities
  are hard to fix

![Water vapour at Potsdam, TEC and ROTI at Libreville](images/atmosphere.png)

Methods, accuracy and limits: [docs/atmosphere.md](atmosphere.md).

## Coordinate time series (`pygnsslab.timeseries`)

* **daily positions of a station over years** (`pygnsslab series`), resumable, several
  days in parallel; one day per month is enough for velocities
* **motion model**: velocity, seasonal motion, steps at antenna changes and earthquakes,
  outliers; uncertainties that account for the correlation between the days
* suggests the date of a step that was forgotten
* velocities agree with those of CODE to 0.12, 0.24 and 0.61 mm/yr (east, north, up; 12 stations, four years)

![Motion of Port Vila with the earthquake of December 2024](images/timeseries.png)

Methods, accuracy and limits: [docs/timeseries.md](timeseries.md).

## Reference frames and maps

* `pygnsslab.frames` (`pygnsslab transform`) — coordinates and velocities between ITRF2020 ... ITRF94, their
  IGS realisations and ETRF2020, 2014, 2000 (ETRS89), and at another epoch with a velocity or the
  ITRF2020 plate motion model
* `pygnsslab.projection` (`pygnsslab coords`, option `--map` of all positioning commands) — easting and northing in
  UTM, 3-degree zones and any other Transverse Mercator zone, with scale and meridian convergence; agrees with PROJ to 0.01 µm
* `pygnsslab.geoid` (option `--geoid`) — heights above sea level with EGM2008, EGM96, EGM84 (downloaded) or
  a national geoid model from a file (`.gtx`, `.isg`, `.pgm`)
* `sol.write("track.kml")`, `.gpx`, `.geojson` — solutions for Google Earth, GPS programs, QGIS and web maps;
  `.snx` (SINEX) — static solutions and adjusted networks with their covariance matrix for combinations

## Open to your own models and methods (`pygnsslab.extensions`)

* wherever pygnsslab accepts the name of a model or a method, it accepts an own object or function: geoid models, projections,
  reference frames, file formats, archives, troposphere and ionosphere models, corrections, weights, cycle slip detectors,
  integer search, network RTK methods, noise models, whole engines and commands
* connected from a plugin file or package (`--plugin mine.py`), without changing pygnsslab; `pygnsslab extensions` lists what there is
* `ObsData.from_records` takes observations from any source, `--set NAME=VALUE` changes any setting on the command line,
  and `--archive FOLDER` takes the data from a folder

[docs/extending.md](extending.md) has an example for each.

## Quality check, editing and plots

* `pygnsslab.preprocess.quality.quality_check` — data completeness, cycle
  slips, code multipath (MP1 / MP2) and signal strength per constellation and
  satellite; millisecond clock jumps
* `pygnsslab.io.write_rinex_obs` — write observations as RINEX 3; with
  `ObsData.select()` this decimates, cuts and filters files and converts
  RINEX 2 / Hatanaka input; `merge_obs` joins hourly or 15-minute files
* `pygnsslab.plot` (needs matplotlib) — position time series, residuals
  against elevation, sky plots, zenith delay and a one-page report:

![Kinematic PPP of WTZR, 2024-04-09, four constellations](images/wtzr_kinematic_ppp.png)
