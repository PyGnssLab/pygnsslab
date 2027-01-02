# Changelog

All notable changes of pygnsslab. Versions follow
[semantic versioning](https://semver.org/) (0.x: the interface may still
change between minor versions).

## Not released yet

- **A server that does not answer is no longer reported as a missing file.** pygnsslab said "no observation file found" although the archive had only closed the connection. It now asks four times and then names the server
  (`ServerUnavailable`, a kind of `DownloadError`). The failed listing is not remembered, so that the next try can succeed.
- If a server was silent, PPP could go on without clocks, biases or antenna calibrations, or with products of second choice. That is now an error; baselines without antenna calibrations and the search for reference
  coordinates go on with a warning. Files that do not exist are treated as before.

## 0.9.2 (2027-01-02)

The page on PyPI leads to the documentation on the website. The code and its results are those of 0.9.1.

- **The documentation is on the website**: https://pygnsslab.github.io/pygnsslab/, with a search, one page per topic, a page for every command and a reference of all public functions and settings.
  It is made from `docs/` and published by itself after every change (`.github/workflows/docs.yml`). The README is short now; its long parts are the pages Features, Accuracy and Limitations.
- Every page of the guide can be read and run on its own; `docs/check_guide.py` does that.
- The docstring of `ppp_auto` named `"gpt2w"` as the default troposphere model; it has been `"vmf3"` since 0.4.0.

## 0.9.1 (2027-01-02)

The first version on PyPI: `pip install pygnsslab`. The results of 0.9.0 do not change.

- A release on GitHub is sent to PyPI by itself (`.github/workflows/publish.yml`), after the package was built and used in an empty environment.
- Two figures (ROTI, electron content) needed matplotlib 3.6, although 3.5 is allowed. The tests now also run with the oldest allowed versions of NumPy, pandas and matplotlib, and with Python 3.14.
- The page on PyPI is this README with addresses that work there (`setup.py`).

## 0.9.0 (2027-01-02)

**The public interface is fixed with this version** ([docs/interface.md](docs/interface.md)): what stays, what may change, and how long an old name works. `tests/interface.json` holds all names, arguments and default
values, and a test fails if one of them changes. Until 1.0.0 only corrections are planned.

### Renamed

The old names still work, with a `FutureWarning`, until version 2.0. No default value has changed; `spp` has a new test for outliers (below).

| old | new |
|---|---|
| argument `gpt=` of the engines (`ppp`, `ppp_uc`, `relative`, network RTK) and of the `*_files` functions | `troposphere=`, as in the `*_auto` functions. The `*_files` functions also accept the name of a model, `troposphere="vmf3"` |
| `RelativeConfig.troposphere` (on or off) | `correct_troposphere` |
| `PPPConfig.beidou2_ambiguity_resolution` | `beidou2_ar`, like `glonass_ar` |
| `write_baselines(path, baselines)` | `write_baselines(baselines, path)`, like the other writers |
| `pipeline.glonass_biases(date, stations)` | `glonass_biases(stations, date)`, like the other functions |

- `info["apriori"]` (position and standard deviation) is now `info["a_priori"]` and `info["a_priori_sigma"]`; here the old name is gone.
- Command line: options have to be written in full (`--systems`, not `--sys`), because every new option could change the meaning of an abbreviation. `-o`, `--out` and `--output` name the output file in every command, `--ar` and
  `--float` switch the integer ambiguities in every command that resolves them, and `--smoothing` and `--no-smoothing` work in `ppp`, `relative` and `ins` (`--smooth` and `--forward` remain).

### Added

- **GNSS with an inertial measurement unit (IMU)**: position, velocity and attitude of a vehicle, also while no satellite is visible. `pygnsslab ins ROVER IMU [BASE]`, `pipeline.ins_files`, module
  `pygnsslab.inertial`. In the tight coupling (default) the IMU is part of the filter that resolves the ambiguities, with a base station (RTK) or without (PPP); the loose coupling combines the
  positions of any engine with the IMU. `io.read_imu` reads tables with any columns, units and axes. First attitude from the motion, zero velocity updates, motion constraint for cars, smoother, four classes of
  sensors, `allan_deviation`, `simulate_imu`. `relative()` and `ppp()` have the new argument `motion=`; without it their results do not change.
  Study: `studies/gnss_ins`; theory: chapter 25; guide: section 10 (the later sections have new numbers).
- `ObsData.with_epochs` adds epochs without observations.
- PPP says which constellation was asked for but not used, and why (no orbits or clocks, no frequency channels of GLONASS).
- **More fixed ambiguities with a base station 5 to 25 km away** (options, off by default). The atmosphere was given more freedom than it has. `zwd_sigma=None` takes the start value of the zenith delay difference from the distance (measured with the
  troposphere of CODE; 10 mm at 10 km instead of 10 cm), `iono_sigma_ppm="auto"` measures the size of the ionosphere with the phases of the base station before any ambiguity is known, `iono_adaptive=True` learns it from fixed epochs. In 108 sessions at
  stations 80 instead of 74 % of the epochs are fixed, the first ones after 3.8 instead of 8 minutes, with 6 instead of 17 wrong positions but 38 instead of 21 wrong heights. New: `pygnsslab.atmosphere.delay_gradient`.
- **Drives through cities** (options, off by default): `smooth_motion=True`, a motion model with position, velocity and acceleration, and `hold_time`, after which the filter goes on with the integers. With all options 73 instead of 49 % of the epochs in Tokyo are
  fixed; Nagoya is better but not solved. Held integers give more wrong ones together with the smoother. Studies: `studies/city_integers`, `studies/high_rate`; theory: sections 18.9 to 18.11; guide: section 7.
- **A rover with more epochs than the base station**: `base_epochs="interpolate"` or `"last"` computes the missing observations of the base station (1 to 3 mm of error if it records every 5 s). `error_correlation_time` tells the filter how long errors last; with 5 s the
  drives through Austin, Warsaw and Tokyo have more fixed epochs and fewer wrong ones. Without the options nothing changes.
- **Realistic standard deviation of static PPP positions**: `sol.realistic_sigma()` (east, north, up), `sol.realistic_cov`, and a line in `summary()`. The filter takes the errors of all epochs as independent, so that the errors of whole
  days are three to nine times as large as the formal standard deviation. The realistic one adds errors that last for minutes and hours. At 45 station-days that were not used to find it, the errors are 0.6 to 1.2 times as large as it says (RMS), and
  89 to 99 % are within two standard deviations. Positions and `final_cov` do not change. Not for the uncombined engine, where the model did not fit. Study: `studies/static_sigma`; guide: section 6; theory: section 4.8.
- **Comparison with RTKLIB and CSRS-PPP** on the same observations (`studies/other_software`): PPP is more accurate than with RTKLIB and less accurate than CSRS-PPP, baselines have about the same typical error as with RTKLIB and more
  fixed epochs, and on drives through cities RTKLIB-EX is clearly better with the settings that its authors made for them. The study names the reasons that were found.
- Study of the troposphere in kinematic PPP (`studies/kinematic_troposphere`): with gradients and a slower zenith delay the smoothed positions of whole days are 8 % better, on a short drive they are worse. The defaults are unchanged.
- **Accuracy table**: every engine with every constellation and signal, at rest and as if moving, on the same 24 station-days and 7 baselines
  (`studies/accuracy_matrix`). It is made again before every release and compared with the one before.
- `spp(..., antex=)`: offsets of the satellite antennas with precise orbits. At 29 stations the error (GPS, ionosphere-free, RMS, 3D) falls from 2.01 to 1.55 m; with broadcast ephemerides it is 1.87 m (`studies/single_point`).
- Automatic tests on Windows and macOS.
- `CITATION.cff`: how to cite the software.
- The uncombined engine says in `summary()` and `info["final_fixed"]` that the final position of a static solution is the float one, unless `fix_final` is set.
- `station_coordinates` (network RTK) warns like `reference_position` if coordinates are extrapolated with the frame IGS20.

### Changed

- **Position from the code (`spp`): a better test for wrong observations.** The residuals are divided by their own standard deviations (Baarda's test) instead of those of the observations. With 60 m added to the code of one of six satellites the right one is removed in 77 instead of 42 % of the cases,
  a wrong one in 1 instead of 40 %. If two satellites explain the misfit equally well and lead to different positions, as with five satellites and one clock, none is removed and `extra["unresolved_outlier"]` marks the epoch. On days without wrong observations the positions stay nearly the same.
  PPP, baselines and network RTK do not change. With BeiDou alone and products of Wuhan in which the clocks of BeiDou-2 are off by 80 m the new test fails more often than the former one, which fails too.
  In the accuracy table no row of `spp` changes by more than 1 % (RMS); single days with one frequency by up to 0.43 m, because the ionosphere that the broadcast model leaves can look like an outlier. The former test: `SPPConfig(outlier_test="residual")`. Study: `studies/single_point`; theory: section 13.8.
- `pipeline.reference_position`, `--compare` and `relative_auto` warn if a station is in no daily solution and its coordinates are extrapolated with the reference frame IGS20. For ISTA these are wrong by 6 cm.
- **PPP finds cycle slips with a new method, which also works in a disturbed ionosphere. Results of PPP change.** So far the difference of the two phases was tested, as in the other engines. It contains the ionosphere:
  in geomagnetic storms small slips stayed unseen, and the ionosphere was taken for slips. The new detector `ionosphere-free` looks for jumps of the ionosphere-free phase after the orbits and clocks of PPP
  have removed the distance. On 26 station-days with storms or near the equator it found 597 of 602 slips with one false alarm; the former one found 472 with 11315 false alarms.
  Kinematic positions improve most with one constellation (GPS: height from 53.5 to 28.6 mm RMS) and with the uncombined engine (GPS and Galileo: from 54.5 to 39.0 mm), little with PPP and two constellations.
  Daily static positions change by 0.2 mm (median of the accuracy table), 95 % of them by less than 2 mm, and at most by 5.6 mm. The uncombined engine, which has no smoother, can need longer to converge at the beginning of a disturbed day:
  on two of 24 station-days the errors of the first hour grew clearly (`studies/accuracy_matrix`). A day takes about ten seconds longer. The former behaviour: `SlipConfig(detector="geometry-free")`, `--set slip.detector=geometry-free`.
  Baselines, network RTK, the ROTI, the quality check and PPP with broadcast ephemerides are not affected (`studies/cycle_slips`, chapter 14 of the theory book). `sol.info["slip_detector"]` tells which
  detector was used. Own detectors with the attribute `needs_levels` get the same phases.
- **Solid Earth tide after the complete model of the IERS Conventions (2010).** So far only the largest frequency-dependent correction was applied (K1, with an older
  coefficient), and three small parts were missing. The height of a station changes by 0.5 to 1.3 mm (RMS) and at most 3.4 mm in 2026; over the 18.6 years of the
  lunar node it is 1.8 mm (RMS) and at most 5 mm at the latitude 45°. The horizontal components change less. The new model agrees with
  the test examples of the IERS programme to 0.06 mm and with an independent program (pyTMD) during a year to 0.2 mm. Kinematic PPP of 404 station-days (2022 to 2026) confirms it:
  the positions computed with the old model contain 0.88 ± 0.09 (east), 0.92 ± 0.10 (north) and 0.77 ± 0.17 (up) of the difference between the two models. **Results of PPP change by up to a few millimetres at single epochs and in short sessions, daily positions by less than 0.5 mm.** `solid_earth_tide` needs the epoch
  for this (`t=`); without it only the K1 term is applied, now with 12.00 instead of 12.65 mm.

### Fixed

- The broadcast model of the ionosphere without coefficients (no `nav`, or a file without them) corrected nothing and said nothing; `info["signals"]` still named it `"klobuchar"`. Now there is a warning, and the name is `"none"`. This also holds for `ionosphere="auto"` with one frequency.
  The positions are the same as before, 4 to 12 m wrong (RMS at 16 stations).
- `--set NAME=false` on the command line switched an option **on**, because the word was taken for a text. `true`, `false` and `none` may now be written with small or capital letters.
- **Downloads that broke off were kept as if they were complete**, and were not loaded again. Now the length is compared with the one that the server announces; the download is repeated, and after the last attempt there is an error.
- Damaged or incomplete files: a message with the name of the file instead of an error from inside Python. Text files that were cut off were read without a word; now there is a warning if the end mark of the format is missing (SP3, ANTEX, SINEX, IONEX, ORBEX)
  or a RINEX file ends in the middle of a line. A file that is short but complete is not affected.
- PPP, `ppp-uc` and baselines warn if the calibration file does not contain the antenna of the receiver, if the observation file names none, or if satellites are missing. Before, only `sol.info` said it. With a short baseline the height was wrong by 10 cm in our test.
- **Kinematic positions could be wrong by up to kilometres for some epochs if the satellites were in a singular geometry**, for example four satellites with a PDOP of several
  hundred, which happens with one constellation. Every epoch starts from a position computed with the code; the filter took it as known to 100 m
  (`position_sigma`) although it was not, and the error also spoiled the troposphere and the ambiguities for the following quarter of an hour. Epochs whose
  geometry does not give this position are left out now, like epochs with too few satellites. This concerns PPP, uncombined PPP and baselines. Results of all other
  epochs do not change. Found with the new accuracy table.
- PPP with one frequency stopped with an `IndexError` if the orbit of an observed satellite was missing at an epoch. `Ionex.vtec` returns NaN for such a satellite now.
- The uncombined engine left out GLONASS without a word, and both PPP engines returned an empty solution if no constellation could be used. They warn now.

- `write_rinex_obs` wrote 0.00000 into the header records `SYS / PHASE SHIFT` that were blank in the original file. By the RINEX standard this is not the same. Loss-of-lock flags of phases
  without a value were left out; they are written now (both found with a file of szymon2024, #13).

### Documentation

- Study with an IMU: the reference trajectory of the drives through Nagoya is off by some centimetres. The offset is removed now, and all numbers for Nagoya were computed again from the same solutions (within 10 cm: 6 instead of 2 %, within 1 m: 65 instead of 70 %).
- **Theory book in Turkish** (`theory/tr`, [on the website](https://pygnsslab.github.io/tr/theory/)): all chapters, appendices and figures. Programs, formulas and numbers come from the English chapters, and a test
  fails if an English paragraph changes and its translation does not (`theory/translation.py`).
- **Theory book: citations in the text.** Methods, formulas and numbers that the book does not derive or measure name their source where they are used,
  and every citation leads to the bibliography, which lists the sections that use each work. 46 sources were added. `theory/citations.py`
  makes the links, a test checks them.
- Corrections in the theory book: the accuracy of a heading improves with the distance of the antennas (summary of chapter 18), the periodic relativistic clock
  term reaches 15 m (table in chapter 15), the cause of the frequency-dependent phase errors of GLONASS (chapter 6), the rule of the RINEX format for the record
  `GLONASS COD/PHS/BIS` (chapter 20), the coefficient of the K1 tide and the size of the other corrections (chapter 12), and some smaller ones.
  Found while translating: the factor b/ρ in solution 18.1 (2.4e-4, not 2.4e-7), the number of observations before (8.36) (2n), the variance of a random walk after k steps (section 24.6),
  the size of the delay that a tropospheric gradient causes at 7° (5.5 cm, section 9.10), and measured values of chapters 10, 19 and 24 that were older than the result files.

## 0.8.0 (2026-12-27)

### Added

- **SINEX output**: static solutions and adjusted networks with their covariance matrix (`sol.write("x.snx")`, `io.write_sinex`,
  `--out x.snx`, `adjust --out x.snx --epoch ...`). `io.read_sinex_covariance` reads the matrix of such files.
- **Cycle slips searched before the data are thinned** (`SlipConfig(full_rate=True)`, `--set slip.full_rate=true`), for PPP, uncombined PPP and
  baselines. It helps moving receivers with several minutes between the epochs; with two minutes and for static positions the results are the same.
  Off by default (`studies/cycle_slips`).
- `spp_auto(..., nav_version=)`, `pygnsslab spp --nav-version`.

### Fixed

- **Point positioning with broadcast ephemerides and GPS L5 or BeiDou B1C, B2a or B2b was wrong by 5 to 23 m (median, 3D).** Their group delays were taken as zero (BeiDou) or as those
  of L1 and L2 (GPS). They are used now if the navigation file has them (RINEX 4, loaded automatically if `bands` asks for these signals).
  If it has not, the constellation is left out with a message, or used with a message if it is the only one. The default signals
  (GPS L1/L2, Galileo E1/E5a, BeiDou B1I/B3I) with RINEX 3 files give the same results as before; with RINEX 4 files the
  corrections for L1 C/A and L2C are applied as well (some decimetres). PPP and baselines are not concerned.
- **Ionosphere maps outside their time span** were extrapolated without limit: a map of the wrong day gave numbers without
  meaning. Now the first or last map is used for at most one interval between maps, farther away there is an error message.
- `Ionex(...)` built from epochs that are not in nanoseconds gave wrong times.

## 0.7.0 (2026-12-27)

### Added

- **Baselines with one frequency** (`RelativeConfig.single()`, `relative --frequencies 1`): for receivers that observe L1 and E1
  only, also with a base station that has two. 4 / 5 / 11 mm (east / north / up) after two hours at 3 to 10 km; not reliable beyond some
  15 km (`studies/single_frequency_baselines`).
- **Two antennas on one vehicle or ship** (`RelativeConfig(moving_base=True)`, `relative --moving-base`): the vector between them, heading and pitch with
  their uncertainties at every epoch. The position of the base is computed from its own data. The time between the measurements of the
  two receivers is taken into account, and a known distance (`baseline_length`, `--length`) helps to find the ambiguities.
  Heading good to 0.05 to 0.06° at 1.7 m, 0.004° at 14 m (geodetic antennas, `studies/moving_base`).
- `relative(..., ionex=...)`, `--gim`, `--ionex`: the difference of the ionosphere between the stations from a map. Used
  automatically with one frequency only.
- A message if rover and base have only one frequency in common; before, the solution was empty without an explanation.

### Fixed

- **Kinematic baselines of fast receivers**: the approximate position of an epoch was not good enough if the receiver had moved far since the last
  one. The height was wrong by about 15 mm for every 100 m between two epochs. One epoch per second in a car: 1 mm (RMS); one
  epoch every 30 seconds in the same car: 16 mm (RMS), up to 56 mm. Receivers at rest that are processed as if they moved, as in most tests, are not
  concerned (0.1 mm).

## 0.6.0 (2026-12-27)

Contains the changes of 0.5.1, which was not released separately.

### Added

- **Map coordinates** (`pygnsslab.projection`, option `--map`): UTM, 3-degree zones and other Transverse Mercator zones, with
  scale and meridian convergence, for all solutions, networks and CSV files.
- **Heights above sea level** (`pygnsslab.geoid`, option `--geoid`): EGM2008, EGM96 and EGM84, or a national model from a
  GTX, ISG or PGM file. KML and GPX files get true heights.
- Command `coords`: converts single coordinates between Earth-fixed, geographic and map coordinates.
- Reference frames ITRF96 and ITRF94; `transform` takes `--map` and `--geoid`.
- **Extension points** (`pygnsslab.extensions`, `docs/extending.md`): own models, file formats, archives, weights, methods and
  engines are used wherever a built-in one is, as an object or by name, from a plugin file or package (`--plugin`). The
  built-in ones are in the same lists. Command `extensions`.
- `corrections` and `displacements` of the configurations: own corrections of code and phase, and own movements of the station.
- `ObsData.from_records`: observations from any source. The functions of `pipeline` accept loaded objects instead of files.
- `--set NAME=VALUE` changes any setting on the command line; `--archive` chooses the archive or a folder with data.
- `Downloader(archive=...)`; files in a folder of this computer are used where they are.

### Changed

- `SPPConfig.troposphere` refuses unknown names; before, they switched the troposphere off without a message.

## 0.5.1 (2026-12-27, not released separately)

### Fixed

- **Data with a long sampling interval and an active ionosphere**: the cycle slip detection took changes of the
  ionosphere for slips and rejected good satellites. In data with more than 45 seconds between the epochs a jump of the
  geometry-free phase is now a slip only if it also disagrees with the next step (`SlipConfig.gf_look_ahead`; infinite:
  as before). Observations lost with one epoch every 2 and 5 minutes: 0.7 and 3.4 instead of 4.8 and 17 %.
  Kinematic PPP at six stations on four days, one epoch every 2 minutes: 8 / 8 / 25 instead of 12 / 21 / 43 mm
  (east / north / up); the RMS of static solutions changes by less than 1 mm.
  Slips of one cycle are missed more often (`studies/cycle_slips`). Data with shorter intervals give the same results as before.
- **Uncertainties of velocities from time series** (`timeseries.fit_component`) were too small, because the model let
  the flicker noise begin with the first position. At 13 stations with one day per month over four years
  the stated values grow by 4 to 10 %, and the velocities change by 0.05 mm/yr (median) and at most 0.3 mm/yr, half of
  the uncertainty of that velocity.
- The validation of the time series was repeated with this version: 612 daily positions of 13 stations. Scatter against
  CODE 1.1 / 1.1 / 3.7 instead of 1.1 / 1.2 / 3.8 mm; velocities against CODE 0.12 / 0.24 / 0.61 instead of 0.14 / 0.23 / 0.51 mm/yr.
- The examples of the theory book are compared without regard to spaces, which depend on the processor.

## 0.5.0 (2026-12-27)

### Added

- **Single-frequency PPP** (`UCPPPConfig.single()`, `ppp-uc --frequencies 1`): L1 and E1 only, with
  the ionosphere from the global map (downloaded automatically) and an estimated difference to it,
  or from code and phase alone. Eight stations on two days: 24 / 25 / 61 mm (east / north / up)
  after 24 hours, 41 / 31 / 66 mm after 3 hours, 59 / 60 / 131 mm as if moving
  (`studies/single_frequency`).
- **Velocity from Doppler observations** (`positioning.velocity`, `--velocity` of `spp` and
  `relative`): 2.3 / 2.7 / 6.0 mm/s scatter at a station that does not move.
- `spp(..., bias=...)` applies the satellite code biases that belong to precise clocks. Off by default; with one frequency
  and an ionosphere map the epoch-wise position improves from 1.1 / 1.2 / 2.8 m to 0.5 / 0.6 / 1.5 m (eight stations).
- **Smoothing of kinematic baselines** (`RelativeConfig(smoothing=True)`, `--smooth`), off by
  default: four stations processed as if they moved are fixed at 100 instead of 88 % of the epochs.
- **Adjustment of a network of baselines** (`positioning.adjustment`, command `adjust`,
  `relative --save-baseline`) with outlier test, error ellipses and uncertainties scaled with the
  disagreement of the baselines.
- **GNSS from the ground up** (`theory/`, https://pygnsslab.github.io/theory/): a textbook in 24 chapters on the theory
  behind everything that pygnsslab computes, from zero, with derivations, runnable examples, exercises and
  solutions.
- **References** (`docs/references.md`): the publication, standard or data set behind every module,
  each looked up at its publisher; the modules name their sources.
- **Reference frames** (`pygnsslab.frames`, command `transform`): coordinates and velocities
  between ITRF2020 ... ITRF97, their IGS realisations and ETRF2020, ETRF2014, ETRF2000, and
  at another epoch with a given velocity or the ITRF2020 plate motion model.
- **KML, GPX and GeoJSON** (`sol.write("track.kml")`, `--out track.kml`) for Google Earth,
  GPS programs, QGIS and web maps; fixed and float parts of a track in different colours.

### Fixed

- **`ppp` with L1/L5 (`bands={"G": ("1", "5")}`)**: phase biases that change during the day are applied at every epoch, as
  `ppp_uc` has done before; until now `ppp` used the value of the first epoch. With the Wuhan products the kinematic
  solutions of BRUX and WTZR (GPS, 2026-10-13) improve from 42 / 44 / 62 to 13 / 11 / 26 mm (east / north / up, float), and
  98 instead of 66 to 76 % of the epochs are fixed. L1/L2 is not affected.
- Phase biases that a SINEX_BIAS file gives in cycles are converted to metres; before, the number
  was taken as metres. No product used by pygnsslab gives them in cycles.
- The guide said that the bias products contain one value per day for L5 of GPS Block IIF. The Wuhan
  products contain one every 15 minutes, and `ppp_uc` has always applied them.
- Two wrong citations in the documentation: the DOI of Banville et al. (2013) belonged to another
  paper, the title of Marini (1972) was misquoted.

## 0.4.1 (2026-12-27)

### Added

- **Rover and base with different epoch times** (#13). `relative` and network RTK warn if
  epochs are lost because the times of the two files differ (10:00:00.996 and 10:00:01), or if
  the files do not overlap; before, these epochs were left out without a message.
  `--align-epochs`, `RelativeConfig(align_epochs=True)` and `ObsData.align_epochs()` move the
  epochs to full seconds and correct code and phase accordingly.

### Changed

- The command line prints warnings as `warning: ...`, without the path of the source file.
- The licence in the package metadata is an SPDX expression. setuptools announces that it
  stops accepting the old form on 2027-02-18, so that installing 0.4.0 from its source may fail
  after that date.

## 0.4.0 (2026-12-27)

### Added

- **Second-order effect of the ionosphere** (`--second-order`, `second_order=True` or an
  IONEX file) for `ppp`, `ppp_uc` and coordinate series, from the TEC maps and the
  magnetic field IGRF-14 (`models.geomagnetic.MagneticField`,
  `models.ionosphere.SecondOrderIonosphere`). Without it positions close to the equator
  are 3 to 5 mm too far north. Off by default, the results without it are unchanged.
- **Coordinate time series** (`pygnsslab.timeseries`, `pipeline.coordinate_series`,
  command `series`, `plot.coordinate_series`, `docs/timeseries.md`). Daily static
  positions of stations over years, stored in CSV files, so that a run can be
  interrupted and extended; motion model with velocity, annual and semi-annual
  oscillation, steps at antenna changes or given dates and outliers. The uncertainties
  account for flicker noise, a second velocity comes from the robust MIDAS estimator, and
  a missing step (earthquake) is pointed out. Validated with one day per month over four
  years (`studies/coordinate_series`).
- **Uncombined PPP: ocean tide loading and tropospheric gradients.** `ppp_uc`
  applies ocean loading if coefficients are given (`blq`, `--blq`) and estimates
  horizontal gradients on top of the a priori ones with
  `UCPPPConfig.estimate_gradients` (`--gradients`; also `gradient_sigma`,
  `gradient_noise`). Both are off by default and the results without them are unchanged.
- **Ocean loading coefficients are downloaded** (`Downloader.ocean_loading`) with
  `blq=True` or `--blq` without a file, for `ppp`, `ppp-uc` and `pwv`: FES2014b for the
  about 1300 stations of CODE. A warning tells if a BLQ file lacks the station;
  `info["ocean_loading"]` whether loading was applied.
- **Water vapour, TEC and ROTI** (`pygnsslab.atmosphere`, `docs/atmosphere.md`;
  commands `pwv`, `tec` and `roti`; `pipeline.water_vapour_auto`,
  `pipeline.ionosphere_auto`). Precipitable water vapour from the zenith delays of
  PPP, with the pressure of the weather model behind VMF3 or of a barometer; slant and
  vertical TEC from uncombined PPP, with the receiver biases calibrated by a global
  ionosphere map or by the station's own data; rate of TEC index from the phase
  observations. New: `Downloader.met`, `Ionex.receiver_bias` and
  `Ionex.satellite_bias`, figures `plot.water_vapour`, `plot.electron_content` and
  `plot.roti`. The solutions of `ppp_uc` contain the slant delays
  (`residuals["ionosphere"]`, `["ionosphere_sigma"]`) and the azimuths.
- **PPP-AR rejects integers that contradict the float solution**
  (`ARConfig.max_misfit`, default 200 in both PPP engines, no limit in relative
  positioning). Rounding single ambiguities before the search could produce wrong
  integers in filters that had run for hours, which the ratio test did not
  notice: up to 19 cm in height for most of an hour in 24-hour uncombined
  solutions. All ambiguities are then searched together, and the epoch stays
  float if that does not help. In the tests only the wrong epochs changed.
- **Option for an earlier first fix in PPP-AR**: `ARConfig.fast()`,
  `UCPPPConfig.fast()`, `pygnsslab ppp --fast-ar`, `pygnsslab ppp-uc --fast-ar`.
  Apart from the test above the default rules are unchanged. The option uses a
  threshold of the ratio test that depends on the number of ambiguities (fixed
  failure rate, `lambda_ar.fixed_failure_ratio`), holds accepted integers while
  they agree with the float solution (`extra["held"]`), accepts wide lanes by the
  measured accuracy of the Melbourne-Wübbena means, and adds BeiDou-3; for the
  uncombined engine also more process noise of the slant delays and a fixed final
  static position. In 384 one-hour cold starts the first fix came about twice
  (ionosphere-free) and three times (uncombined) as early. It was tuned with
  little data and needs BeiDou-3 to be as reliable as the default. New `ARConfig`
  fields `ratio_success`, `ratio_floor`, `weak_sigma`, `weak_ratio`, `hold`,
  `hold_tolerance`, `max_exclusions`, `exclusion_sigma`, `sigma_scale`,
  `wl_margin`, `mw_elevation_weighting`, and `UCPPPConfig` fields `fix_final`,
  `iono_noise_mapping`.
- **Variable L5 phase bias of the GPS Block IIF satellites** in uncombined PPP:
  leave the observations out or estimate the bias (`UCPPPConfig.ifcb`, off by
  default).
- **Code weights** (`positioning.weighting`, `code_weighting` in both PPP
  engines): optionally by signal, signal strength or observed code errors.
- **Benchmark of PPP-AR convergence** (`studies/ppp_ar_convergence`).
- **GLONASS ambiguity resolution in relative positioning** (`relative`,
  `pygnsslab relative`, see `docs/glonass.md`). GLONASS double differences
  are fixed together with those of the other constellations: the
  integers of each GLONASS group are resolved relative to a datum integer
  of its reference satellite (frequency division: every satellite has its
  own wavelength), and the inter-frequency phase bias rate between the two
  receivers [m per channel number] is taken into account. New module
  `positioning.glonass` (channel numbers, rate from the RINEX
  `GLONASS COD/PHS/BIS` records, `IFBCalibrator` that estimates the rate
  from the GLONASS ambiguities conditioned on the fixed GPS/Galileo/BeiDou
  ones). New `RelativeConfig` fields `glonass_ar` (default on),
  `glonass_ifb` (`"auto"` default: header records once the data confirm
  them, then the estimate; `"estimate"`, `"header"`, `"zero"`),
  `glonass_ifb_rate` (known rate), `glonass_calibration_sigma`,
  `glonass_consistency` (a solution with GLONASS integers must agree with
  the one without). Results: `info["glonass"]` (rate, source, estimate
  statistics per group), `info["glonass_rejected_epochs"]`,
  `extra["glonass_fixed"]`. Command line: `--glonass-ifb`,
  `--glonass-ifb-rate`, `--no-glonass-ar`; the rates used are printed.
  `Resolver.fix_direct(..., fdma=...)` and `FixResult.cov()` support it.
  Validated on 12 zero and short baselines between Septentrio, Leica,
  Javad and Trimble receivers (`examples/glonass_rtk_validation.py`).
- **GLONASS ambiguity resolution in PPP** with GLONASS satellite phase
  biases estimated from a network of stations (no analysis centre
  publishes them; see `docs/glonass.md`, section 10). New module
  `positioning.glonass_bias`: `station_arcs` (GLONASS arcs of a static
  PPP solution), `estimate_glonass_biases` (satellite wide-lane biases
  constant over the day, narrow-lane biases piecewise linear with hourly
  knots because the products' GLONASS clocks drift against integer clocks;
  receiver offsets and channel rates per station; datum: median rate of
  the Septentrio receivers) and `GlonassBiases` (evaluation, summary,
  SINEX-BIAS phase OSBs of L1C/L1P/L2C/L2P in 5-minute windows).
  `pipeline.glonass_biases(date, stations, jobs=...)` and the command
  `pygnsslab glonass-biases` process a network (static 24 h PPP per
  station, GPS and Galileo fixed) and write the file;
  `pipeline.ppp_auto(..., glonass_biases=...)` and `pygnsslab ppp
  --glonass-biases` use it. `ppp()` then fixes GLONASS after GPS, Galileo
  and BeiDou: the receiver's wide-lane bias `offset + rate * k` is
  estimated from the Melbourne-Wuebbena means (`glonass.widelane_rate`),
  the narrow-lane rate by the `IFBCalibrator`, and the joint solution must
  agree with the CDMA one. New `PPPConfig` fields `glonass_ar` (default
  on; only acts with GLONASS phase biases), `glonass_wl_rate`,
  `glonass_ifb_rate` (known receiver rates: GLONASS fixed from the first
  epochs), `glonass_calibration_sigma`, `glonass_consistency`,
  `record_arcs`; results `info["glonass"]`, `extra["glonass_fixed"]`,
  `info["glonass_rejected_epochs"]`; command-line options
  `--glonass-biases`, `--glonass-wl-rate`, `--glonass-ifb-rate`,
  `--no-glonass-ar`, `--nav`. Validated on 14 EPN stations that were not
  part of the network, two days: Septentrio, Leica and Javad fix GLONASS
  in 92-99 % of the epochs (static 24 h), Trimble and Topcon mostly not
  (wide lane not linear in the channel number); in kinematic 3 h sessions
  the GLONASS integers bring no change of fix rate, time to first fix or
  accuracy compared with float GLONASS, and no additional wrong fixes.
- `BiasData.phase_osb_series`: phase OSBs that change during the day,
  evaluated per epoch; `ppp()` uses it for GLONASS.
- `Resolver.fix(..., fdma=...)`: GLONASS ambiguities in PPP (wide-lane
  integers given, datum integer and narrow-lane rate per candidate);
  `glonass.consistent`, `glonass.widelane_rate`, `glonass.WidelaneRate`;
  `WidelaneArcs.times` (first and last epoch of every arc).
- GLONASS channel numbers of the relative engine are merged from both
  observation headers and the broadcast navigation data
  (`positioning.glonass.channel_table`); headers often list only some
  satellites, which were dropped before.

- **Network RTK** (`positioning.network`): corrections of a reference
  station network with the integer ambiguities held over the arcs, provided
  as VRS (virtual reference station), FKP (area correction parameters) or
  MAC (master-auxiliary concept); and the **uncombined multi-frequency
  PPP-AR engine** (`positioning.ppp_uc`) with an optional constraint by a
  global ionosphere map. Both came with the Po Valley comparison study
  (`studies/po_valley_rtk_ppp`) of RTK, network RTK and PPP.
- **Uncombined PPP from the pipeline and the command line.**
  `pipeline.ppp_uc_files` and `pipeline.ppp_uc_auto` run the uncombined
  engine with products given as files or downloaded (Wuhan all-frequency
  products with an Earthdata login, else CODE), optionally constrained by
  a global ionosphere map. New command `pygnsslab ppp-uc` with `--frequencies`,
  `--bands`, `--gim` / `--ionex`, `--float`, `--start` / `--end` and the
  usual product and output options.
- **Network RTK from the pipeline and the command line.**
  `pipeline.network_files` (corrections of a reference network from
  observation files), `pipeline.network_rtk_files` and
  `pipeline.network_rtk_auto` (VRS, FKP or MAC solution of a rover, with
  all data downloaded) and the command `pygnsslab nrtk`. The rover must be
  inside the network; a clear error is raised otherwise.
- `pipeline.station_coordinates`: known coordinates of network stations
  from a given SINEX file, the EPN daily combined solution, the CODE daily
  solution or the IGS20 frame (the source of each is recorded).
- `Downloader.euref_sinex(date)`: EPN daily combined coordinate solution
  from BKG (all naming generations since 2020).
- `positioning.network.common_signals`: one tracking mode per band and
  receiver, the same at all receivers where they have one in common (the
  basis of ambiguity groups across receivers of different makers).
  `positioning.network.rover_config`: baseline options of a rover that
  uses network corrections.
- `examples/kinematic_zenodo.py --uc`: uncombined PPP-AR of the car drive,
  compared with the baseline solution.
- User guide: new sections "Uncombined PPP" (model, options, signals, when
  to use which engine, command line) and "Network RTK" (methods, how the
  corrections are made, Python and command line use, what to expect);
  README: both engines in the overview, the command line, the validation
  and the known limitations.
- **BeiDou-2 in PPP** (`ppp` and `ppp_uc`, see `docs/beidou.md`): with
  `beidou2=True` BeiDou-2 gets its own inter-system bias (`beidou2_isb`,
  clock group `"C2"`; absorbs the ~15 m code-datum offset of the Wuhan
  BeiDou-2 clocks) and the Wanninger & Beer correction of the
  satellite-induced code variations of its IGSO/MEO satellites
  (`beidou2_code_correction`); `exclude_geo` leaves out the BeiDou GEO
  satellites; `beidou2_ambiguity_resolution` (PPP). New module
  `models.beidou` classifies BeiDou satellites by their ANTEX type.
  `examples/beidou2_comparison.py` reproduces the validation. BeiDou-2
  stays off by default.

- **VMF3 troposphere** (`models.vmf3`): Vienna Mapping Functions 3 with
  the GRAD a priori horizontal gradients of TU Wien, grid-wise
  (`VMF3Grid`, 1° or 5°, any receiver including moving ones, interpolated
  in time and space with the height reduction of Kouba 2008) and site-wise
  (`VMF3Sites`, the stations of `gnss.ell`, with a fallback model for
  other receivers); readers for the grid, site-wise, orography and station
  files. The a priori gradients are applied in all engines (as a priori
  values; static PPP still estimates corrections to them).
- **GPT3** (`models.gpt.GPT3`): the empirical model with VMF3 mapping and
  empirical gradients; `GPT2w.read` recognises GPT3 grids.
- A common troposphere interface (`models.troposphere.TroposphereDelay`,
  `model_delay`, `NiellModel`): every model has
  `delay(t, lat, lon, h, elevation, azimuth)`, and the PPP, uncombined PPP,
  relative and network engines accept any such model as their `gpt`
  argument. `info["troposphere"]` names the model in all engines.
- `pipeline.troposphere_model` and `troposphere="vmf3" | "vmf3-site" |
  "gpt3" | "gpt2w" | "niell"` in `ppp_auto`, `ppp_uc_auto`, `relative_auto`
  and `network_rtk_auto`, with a fallback to the next simpler model when
  files are missing. Command line: `--troposphere` with the new choices,
  `--vmf3 FILES`, `--orography`, `--vmf3-stations`, `--no-tropo-gradients`
  for `ppp`, `ppp-uc`, `relative` and `nrtk`.
- `Downloader.vmf3_grid`, `vmf3_grids`, `vmf3_sites`, `vmf3_orography`,
  `vmf3_stations`, and `gpt_grid(resolution, model="gpt3")`.
- Documentation of the troposphere models with a validation against the
  CODE troposphere products and static/kinematic PPP:
  [docs/troposphere.md](docs/troposphere.md);
  `examples/kinematic_zenodo.py --troposphere`.

### Changed

- **`ppp_uc`: more process noise of the slant ionospheric delays**, `iono_noise` 0.02 instead
  of 0.004 m/√s. The old value forced a part of the change of the ionosphere into height
  and troposphere: the height of 24-hour static solutions improves from 6.4 to 4.7 mm RMS,
  from 11.9 to 6.6 mm on a day of high solar activity. In 384 one-hour cold starts the
  first fix comes 1.5 to 2 minutes earlier and the 55 wrong epochs disappear.
  `UCPPPConfig(iono_noise=0.004)` reproduces earlier results.
- `relative` with GLONASS among the constellations now fixes the GLONASS
  ambiguities by default; `RelativeConfig(glonass_ar=False)` (command line
  `--no-glonass-ar`) keeps them float as before.
- `ppp_auto` with GLONASS completes the channel numbers of the observation
  header from the broadcast navigation file of the day (headers often list
  only some satellites, which were dropped before), and accepts several
  bias files.
- `glonass.IFBCalibrator` keeps the earliest and latest epoch it was fed
  (the PPP smoother feeds epochs backwards).
- **The default troposphere model is VMF3** (grid, with the GRAD a priori
  gradients) in `ppp_auto`, `ppp_uc_auto`, `relative_auto`,
  `network_rtk_auto`, `pipeline.troposphere_model` and on the command line;
  GPT3 is used when the files of the day are not published yet. It was
  GPT2w + VMF1; `troposphere="gpt2w"` / `--troposphere gpt2w` reproduces
  earlier results. In the validation the static PPP height error dropped
  from 5.3 to 3.9 mm RMS (3° mask), see `docs/troposphere.md`. With
  product files given on the command line (`--sp3`), `relative` and
  `nrtk` now also use the `--troposphere` model (before: the Niell
  model unless `--gpt` was given).
- PPP ambiguity resolution uses the Wuhan University all-frequency rapid
  products (`WUM0MGXRAP`, CDDIS) by default and falls back to the CODE
  final products without an Earthdata login (`pipeline.resolve_products`).
- Relative positioning of moving receivers: code weighted with 1 m in
  kinematic mode and the ionosphere constraint computed from the current
  baseline length (found with the car drive from Zenodo 19347614, which is
  now part of the validation and of `examples/kinematic_zenodo.py`, with a
  map of the route and the kinematic PPP-AR comparison).
- `pipeline.reference_position` (used by `--compare`) also looks in the EPN
  daily solution before falling back to the IGS20 frame.
- The command line help lists `relative`, `ppp-uc` and `nrtk`.

## 0.3.0 and earlier

See the git history.
