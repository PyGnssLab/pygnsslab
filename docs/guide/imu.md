# GNSS with an IMU

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))       # the base station
rover = io.read_rinex_obs(dl.obs("WTZZ", day))
snx = io.read_sinex(dl.sinex(day))
base_xyz = snx.coordinates("WTZR")
```
:::

An inertial measurement unit (IMU) carries the trajectory through interruptions, shows which observations are
wrong, and gives the attitude of the vehicle. What is behind it is explained from the beginning in
[chapter 25 of the theory book](../../theory/25-inertial-sensors.md).

```
pygnsslab ins car.obs imu.csv base.obs --base-position X Y Z --imu-axes "y -x z" --imu-class industrial --lever-arm -0.13 -0.61 -0.12
pygnsslab ins car.obs imu.csv --imu-axes "y -x z" --lever-arm -0.13 -0.61 -0.12 --out track.csv      # without a base: PPP
```

With a base station the observations are processed as a [baseline](baselines.md), without one as
[PPP](ppp.md); the products are downloaded.

## What you have to know about your IMU

Three things cannot be found out by the program. Most failures come from them.

**1. The axes.** The program calculates with *forward, right, down*. `--imu-axes` names the axes of the IMU that point there:
`"y -x z"` means that forward is the y axis of the IMU, right is its negative x axis, and down is its z axis. Check at rest: the specific force must be
about (0, 0, −9.8) m/s². An axis that points up shows +9.8 at rest.

**2. The lever arm.** `--lever-arm F R D` is the GNSS antenna seen from the IMU, in metres forward, right and down. An antenna above the IMU has a negative
third number. Measure it to a centimetre.

**3. The time.** `--imu-time UTC` if the table has UTC. The time of the measurements should agree with GPS time to a few milliseconds.

`--imu-class` tells how good the sensor is: `consumer`, `industrial` (default), `tactical` or `navigation`. If you know more, give an
`ImuNoise` with your own numbers in Python; `allan_deviation` finds them from a record of some hours at rest.

## The table of the IMU

There is no standard format. `read_imu` reads any table with one row per measurement. If the first line names the columns and units, nothing else is needed:

```
time,ax [m/s2],ay [m/s2],az [m/s2],gx [deg/s],gy [deg/s],gz [deg/s]
2024-04-09T00:00:00.00,0.02,-0.05,-9.79,0.01,-0.02,0.00
```

Otherwise name them: `--imu-columns "week tow ax ay az gx gy gz" --accel-unit g --gyro-unit deg/s`.

## In Python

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

## Options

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

## What to expect

Two studies with real drives ([gnss_ins](../../studies/gnss_ins/README.md)), one position per second, default settings, smoothed. The first drive was also used to develop the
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
* With a base station only the epochs that both receivers have are used. RTKLIB-EX, which uses all epochs of the receiver in the car, is clearly better on these drives ([comparison](../../studies/other_software/README.md#drives-without-an-imu)).
