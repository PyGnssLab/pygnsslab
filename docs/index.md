# PyGNSSLab documentation

PyGNSSLab is a Python library for precise positioning with GPS, GLONASS, Galileo and BeiDou. It downloads the data of a station or takes your own
files, computes the position, and can also measure the water vapour, the ionosphere and the motion of the ground.

```bash
pip install "pygnsslab[all]"
```

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")   # downloads everything it needs
print(sol.summary())
```

This position of one day is 2.5 mm from the published coordinates of the station. [Your first position](first-position.md) explains the result line by line.

## Which method for what

The errors are the median of horizontal / up in the [accuracy table](accuracy.md): twelve stations all over the world, seven baselines, four days.

| You have | Use | Error, one day at rest | Error, every 30 s |
|---|---|---:|---:|
| one receiver with two frequencies, and time | [PPP](guide/ppp.md) | 2 / 3 mm | 8 / 15 mm |
| one receiver and a base station, up to about 100 km | [a baseline](guide/baselines.md) | 2 / 4 mm | 9 / 17 mm |
| one receiver inside a network of stations | [network RTK](guide/network-rtk.md) | | |
| a vehicle with an inertial sensor | [GNSS with an IMU](guide/imu.md) | | |
| a simple receiver with one frequency | [uncombined PPP](guide/ppp-uncombined.md#one-frequency) | 26 / 19 mm | 12 / 16 cm |
| only the code, or a position at once | [single point positioning](guide/spp.md) | | 0.5 / 1.2 m |

## Beyond the position

- [Atmosphere](atmosphere.md): water vapour, electron content of the ionosphere, disturbances
- [Coordinate time series](timeseries.md): velocity, seasons and earthquakes from years of daily positions
- [Reference frames and maps](guide/frames.md): ITRF and ETRF, UTM, heights above sea level, Google Earth
- [Your own models and methods](extending.md): every model, format and method can be exchanged without changing the library

## The theory

[GNSS from the ground up](https://pygnsslab.github.io/theory/) is the textbook of the library. It starts from zero, derives every formula and
ends with everything that this software computes ([in Turkish](https://pygnsslab.github.io/tr/theory/)).

```{toctree}
:hidden:
:caption: Start

installation
first-position
features
```

```{toctree}
:hidden:
:caption: User guide

guide/conventions
guide/data
guide/reading
guide/orbits
guide/spp
guide/ppp
guide/ppp-corrections
guide/ppp-ambiguities
guide/ppp-uncombined
guide/baselines
guide/network-rtk
guide/imu
guide/plots
guide/frames
```

```{toctree}
:hidden:
:caption: Topics

Atmosphere <atmosphere>
Coordinate time series <timeseries>
Troposphere models <troposphere>
BeiDou-2 <beidou>
GLONASS ambiguities <glonass>
Own models and methods <extending>
```

```{toctree}
:hidden:
:caption: Reference

Command line <cli/index>
Python <api/index>
Public interface <interface>
Publications <references>
```

```{toctree}
:hidden:
:caption: Quality

accuracy
limitations
changelog
```
