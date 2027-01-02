# Relative positioning

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.orbits.broadcast import BroadcastEphemeris

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))       # the base station
brd = BroadcastEphemeris(io.read_rinex_nav(dl.nav(day)))
atx = io.read_antex(dl.antex(day))
snx = io.read_sinex(dl.sinex(day))                 # coordinates of the stations
```
:::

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
clearly more wrong integers: do not combine `hold_time` with `--smooth`. What they do on drives with a known trajectory is in the studies [city_integers](../../studies/city_integers/README.md) and [high_rate](../../studies/high_rate/README.md).
[With an IMU](imu.md) the motion model and the holding are part of the tight coupling; the options about the atmosphere and the correlation time can be used there too.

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
[study](../../studies/baselines/README.md).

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
  ([network RTK](network-rtk.md)).

On the command line:

```
pygnsslab relative WTZZ WTZR --date 2024-04-09 --systems GE --compare
pygnsslab relative rover.rnx base.rnx --base-position 4075580.33 931853.98 4801568.33 --mode kinematic --out track.csv
pygnsslab relative WTZS WTZ2 --date 2026-10-12 --systems GER --mode kinematic --glonass-ifb-rate -0.0242 -0.0250
```

## Baselines with one frequency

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
the baseline. Details in the [study](../../studies/single_frequency_baselines/README.md).

The map can be used with two frequencies as well (`--gim`, `ionex=`); this was not examined. A rover with one frequency can also use the corrections of a reference
network, `rover_config(frequencies=1)` in [network RTK](network-rtk.md); that was tried with one hour of data only.

## Two antennas on one vehicle: heading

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
correction for this time the median difference would be 7 mm ([study](../../studies/moving_base/README.md)).

## GLONASS

GLONASS ambiguities are fixed together with the others when `"R"` is in
`systems`. Two things make GLONASS special: every satellite has its own
wavelength (frequency division), and receivers of different makes have
different inter-frequency phase biases, a few centimetres per frequency
channel. The engine resolves the integers relative to a datum integer of
one satellite and determines the bias *rate* between the two receivers:
from the RINEX header records `GLONASS COD/PHS/BIS` once the data confirm
them, otherwise estimated from the data after GPS/Galileo are fixed
(`glonass_ifb="auto"`). The details, options and the validation on 12
mixed-receiver baselines are in [GLONASS ambiguity resolution](../glonass.md).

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

## Networks of baselines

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
found and left out ([study](../../studies/baselines/README.md)).

## Positions at other times (cameras, sensors)

`sol.interpolate(times)` gives positions at arbitrary times, for example the
exposure times of a camera. Receivers that do not steer their
clock to GPS time (u-blox modules are often several milliseconds off) tag
the epochs in receiver time, while the estimated position belongs to the
true time of reception; `interpolate` corrects for the estimated receiver
clock (`reception_epochs()`), which at 20 m/s and 10 ms is 20 cm:

```python
times = kin_rel.epochs[100:103] + np.timedelta64(250, "ms")
kin_rel.interpolate(times)                      # (3, 3) ECEF positions [m]
kin_rel.reception_epochs()[:2] - kin_rel.epochs[:2]    # receiver clock offset per epoch
```
