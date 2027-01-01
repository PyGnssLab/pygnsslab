# The public interface

What programs that use pygnsslab can rely on, and what may change. The list below is the interface of version 0.9; until version 1.0 only
corrections are planned.

## What stays

* **Names of the table below**: functions, classes, their arguments and settings, and the default values. The first arguments (up to the first one with a default value) keep their
  order. Give all others by name, `ppp(obs, ephemeris, antex=atx)`: their order may change.
* **Commands** of `pygnsslab`, their options and default values. Options have to be written in full.
* **Results** (`PositionSolution`): the attributes, the columns of the files, and the entries of `info` and `extra` that are [listed below](#what-a-solution-contains).
* **Extension points** ([extending.md](extending.md)): the names of the lists, of the entries in them, and what an entry must look like.

A name can get a better one. Then the old name still works until version 2.0 and says with a `FutureWarning` what it is called now.

## What may change

* **Numbers.** Corrections and better models change results by millimetres, sometimes more. Every such change is in the [changelog](../CHANGELOG.md), and the
  [accuracy table](../studies/accuracy_matrix/README.md) is computed again before every release. A default value changes only in a version with a new second number (1.1, 1.2), never in a correction (1.0.1).
* **New** arguments, settings, options, columns, and entries of `info` can be added at any time. Read the columns of a file by their names.
* **Everything that is not in the table**: other modules and functions, names that begin with an underscore, the text of messages and of `summary()`. They can be used, but they may change without notice.

## Python

| module | names |
|---|---|
| `pipeline` | `spp_auto`, `ppp_auto`, `ppp_uc_auto`, `relative_auto`, `network_rtk_auto`, `spp_files`, `ppp_files`, `ppp_uc_files`, `relative_files`, `ins_files`, `network_files`, `network_rtk_files`, `water_vapour_auto`, `ionosphere_auto`, `coordinate_series`, `series_dates`, `glonass_biases`, `load_products`, `resolve_products`, `troposphere_model`, `reference_position`, `station_coordinates` |
| `positioning.spp` | `spp`, `SPPConfig` |
| `positioning.ppp` | `ppp`, `PPPConfig` |
| `positioning.ppp_uc` | `ppp_uc`, `UCPPPConfig` |
| `positioning.relative` | `relative`, `RelativeConfig` |
| `positioning.network` | `network_corrections`, `corrected_master`, `virtual_station`, `restrict_signals`, `rover_config`, `NetworkConfig` |
| `positioning.solution` | `PositionSolution` |
| `positioning.ambiguity` | `ARConfig` |
| `positioning.lambda_ar` | `lambda_search` |
| `positioning.motion` | `MotionConfig` |
| `positioning.velocity` | `doppler_velocity`, `VelocityConfig` |
| `positioning.realistic` | `realistic_covariance`, `ErrorModel` |
| `positioning.adjustment` | `adjust_network`, `loop_misclosures`, `read_baselines`, `write_baselines`, `Baseline`, `NetworkAdjustment` |
| `positioning.glonass_bias` | `estimate_glonass_biases`, `GlonassBiases` |
| `preprocess.cycle_slip` | `SlipConfig`, `geometry_free_detector` |
| `preprocess.quality` | `quality_check` |
| `inertial` | `gnss_ins`, `InsConfig`, `InertialMotion`, `ImuNoise`, `allan_deviation`, `simulate_imu` |
| `atmosphere` | `water_vapour`, `total_electron_content`, `roti`, `delay_gradient` |
| `timeseries` | `CoordinateSeries`, `fit_component`, `robust_velocity` |
| `io` | `read`, `read_as`, `detect_format`, `read_rinex_obs`, `write_rinex_obs`, `merge_obs`, `read_rinex_nav`, `read_rinex_clk`, `read_rinex_met`, `read_sp3`, `read_antex`, `read_bias`, `read_blq`, `read_erp`, `read_ionex`, `read_orbex`, `read_sinex`, `read_sinex_covariance`, `read_sinex_tro`, `write_sinex`, `read_imu`, `write_imu`, `crx_to_rnx`, `ObsData`, `NavData`, `SP3`, `Antex`, `CombinedAntex`, `BiasData`, `ERP`, `Ionex`, `Orbex`, `SinexSolution`, `ImuData` |
| `io.bias` | `code_substitutes`, `phase_substitutes` |
| `io.orbex` | `frame_type` |
| `io.geo` | `write_kml`, `write_gpx`, `write_geojson` |
| `download` | `Downloader`, `Archive`, `DownloadError`, `default_cache_dir` |
| `orbits.broadcast` | `BroadcastEphemeris` |
| `orbits.precise` | `PreciseEphemeris` |
| `models.troposphere` | `model_delay`, `TroposphereDelay` |
| `models.beidou` | `classify` |
| `models.gpt` | `GPT2w`, `GPT3` |
| `models.vmf3` | `VMF3Grid`, `VMF3Sites` |
| `coords` | `geodetic_to_ecef`, `ecef_to_geodetic`, `ecef_to_enu`, `enu_to_ecef`, `enu_rotation`, `azimuth_elevation` |
| `frames` | `transform`, `Similarity`, `plate_velocity`, `decimal_year` |
| `projection` | `utm`, `tm`, `utm_zone`, `get_projection`, `map_positions`, `TransverseMercator` |
| `geoid` | `load_geoid`, `read_geoid`, `geoid_height`, `Geoid` |
| `gtime` | `to_datetime64`, `from_calendar`, `from_gps_week`, `from_year_doy`, `from_mjd`, `gps_week_sow`, `calendar`, `year_doy`, `mjd`, `gpst_to_utc`, `utc_to_gpst`, `convert` |
| `gnss` | `frequency`, `wavelength`, `add_system`, `add_band` |
| `plot` | `position_series`, `residuals`, `skyplot`, `troposphere`, `water_vapour`, `electron_content`, `roti`, `coordinate_series`, `report` |
| `extensions` | `Registry`, `Format`, `load`, `apply_settings`, `describe`, and the lists of [extending.md](extending.md) |
| `cli` | `main` |

## What a solution contains

`final_xyz` is the position of a static solution. With `ppp` and `relative` it has integer ambiguities if they could be resolved. With `ppp_uc` it is the float position unless `fix_final=True` is set.
`info["final_fixed"]` says which one it is.

| entry | content |
|---|---|
| `info["station"]`, `info["systems"]`, `info["signals"]` | station, constellations, and the signals that were used |
| `info["troposphere"]` | name of the troposphere model |
| `info["ambiguity_resolution"]` | statistics of the integer ambiguities (if they are resolved) |
| `info["final_fixed"]` | static solutions with ambiguity resolution: `final_xyz` has integer ambiguities |
| `info["float_final_xyz"]`, `info["float_final_cov"]` | `ppp`: the float position and its covariance |
| `info["a_priori"]`, `info["a_priori_sigma"]` | position at the start and its standard deviation |
| `info["rejected_observations"]`, `info["ambiguity_resets"]` | how many |
| `extra["fixed"]` | per epoch: integer ambiguities |
| `extra["ztd"]` | per epoch: zenith total delay [m], PPP only |
| `extra["unresolved_outlier"]` | per epoch: a wrong observation was noticed but not identified; only `spp` with `outlier_test="redundancy"` |

## Settings that differ between the engines

The same name means the same thing in all engines, but the default values were chosen for each engine and are not the same everywhere:

| setting | `SPPConfig` | `PPPConfig` | `UCPPPConfig` | `RelativeConfig` |
|---|---|---|---|---|
| `mode` | | `"static"` | `"kinematic"` | `"static"` |
| `ambiguity_resolution` | | `False` | `True` | `True` |
| `systems` | `"GREC"` | `"G"` | `"GE"` | `"G"` |
| `elevation_mask` [°] | 10 | 7 | 7 | 10 |

The exception is `troposphere`: in `SPPConfig` it is the model; the other engines get the model as an argument with the same name. `ppp_uc_auto` and the command `ppp-uc` solve static by default, unlike `UCPPPConfig()`.

## How the interface is checked

`tests/interface.json` contains all names, arguments and default values of this page. `tests/test_interface.py` fails if one of them changes. After an intended change
`python tests/test_interface.py --write` writes the file again; the change belongs into the changelog, and a name that disappears needs an entry in `pygnsslab/_renamed.py`.
