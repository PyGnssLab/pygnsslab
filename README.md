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

That position is 2.5 mm (3D) from the coordinates that the analysis centre CODE published for this day.

**[Documentation](https://pygnsslab.github.io/pygnsslab/)** · [first position](https://pygnsslab.github.io/pygnsslab/first-position/) · [user guide](https://pygnsslab.github.io/pygnsslab/guide/ppp/) · [commands](https://pygnsslab.github.io/pygnsslab/cli/) ·
[Python reference](https://pygnsslab.github.io/pygnsslab/api/) · [limitations](https://pygnsslab.github.io/pygnsslab/limitations/)

New to GNSS? [**GNSS from the ground up**](https://pygnsslab.github.io/theory/) is a textbook that starts from zero, derives every formula and ends with
everything this software computes, with examples and exercises. In Turkish: [Temelden GNSS](https://pygnsslab.github.io/tr/theory/).

## Installation

```bash
pip install "pygnsslab[all]"     # with matplotlib and pandas
pip install pygnsslab            # needs only NumPy
```

Python 3.10 or newer, on Linux, Windows and macOS. [More about the installation](https://pygnsslab.github.io/pygnsslab/installation/)

## What it does

- **Precise point positioning (PPP)**, static and kinematic, float or with integer ambiguities, with GPS, GLONASS, Galileo and BeiDou; a second engine without the
  ionosphere-free combination for three frequencies, or one ([PPP](https://pygnsslab.github.io/pygnsslab/guide/ppp/), [integer ambiguities](https://pygnsslab.github.io/pygnsslab/guide/ppp-ambiguities/), [uncombined](https://pygnsslab.github.io/pygnsslab/guide/ppp-uncombined/))
- **Baselines** with integer ambiguities from metres to some tens of kilometres, networks of baselines, heading from two antennas ([guide](https://pygnsslab.github.io/pygnsslab/guide/baselines/))
- **Network RTK** corrections: VRS, FKP and MAC ([guide](https://pygnsslab.github.io/pygnsslab/guide/network-rtk/))
- **GNSS with an IMU**: position, velocity and attitude of a vehicle, tightly or loosely coupled ([guide](https://pygnsslab.github.io/pygnsslab/guide/imu/))
- **Single point positioning** and velocity from Doppler ([guide](https://pygnsslab.github.io/pygnsslab/guide/spp/))
- **Atmosphere**: water vapour above a station, electron content and disturbances of the ionosphere ([page](https://pygnsslab.github.io/pygnsslab/atmosphere/))
- **Coordinate time series**: velocity, seasonal motion, earthquakes ([page](https://pygnsslab.github.io/pygnsslab/timeseries/))
- **Files and data**: readers for RINEX 2 to 4, Hatanaka, SP3, clocks, ANTEX, SINEX, IONEX, ORBEX and biases; download from the public archives ([files](https://pygnsslab.github.io/pygnsslab/guide/reading/), [data](https://pygnsslab.github.io/pygnsslab/guide/data/))
- **Reference frames and maps**: ITRF and ETRF at any epoch, UTM, heights above sea level, KML, GPX, GeoJSON ([guide](https://pygnsslab.github.io/pygnsslab/guide/frames/))
- **Your own** models, formats and methods in place of the built-in ones, without changing the library ([page](https://pygnsslab.github.io/pygnsslab/extending/))

The same from the command line:

```bash
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --ar --compare             # PPP with integer ambiguities, compared with published coordinates
pygnsslab ppp myfile.rnx --mode kinematic --out track.csv --plot track.png   # your own file; products are downloaded for its date
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --out track.kml
pygnsslab pwv POTS --date 2026-10-13 --average 30 --plot pwv.png             # water vapour
```

## Accuracy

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

[More results](https://pygnsslab.github.io/pygnsslab/accuracy/) from separate studies, and what does not work well: [limitations](https://pygnsslab.github.io/pygnsslab/limitations/).

## Development

```bash
git clone https://github.com/PyGnssLab/pygnsslab.git
cd pygnsslab
pip install -e ".[dev]"
pytest                 # 547 tests, a few minutes, no network needed
```

| folder | content |
|---|---|
| `src/pygnsslab` | the library ([how the parts depend on each other](https://pygnsslab.github.io/pygnsslab/extending/#how-the-parts-depend-on-each-other)) |
| `tests` | tests with small excerpts of real files ([origin](tests/data/README.md)); they run on Linux, Windows and macOS with every change |
| `docs` | sources of the documentation; the website is built from them after every change |
| `theory` | sources of the textbook in English and Turkish |
| `studies`, `examples` | the [studies](studies) behind the numbers, with scripts and results |

[Contributing](CONTRIBUTING.md) explains how to add something. Names and options that your programs can rely on are in [the public interface](https://pygnsslab.github.io/pygnsslab/interface/), the publications behind
every method in the [references](https://pygnsslab.github.io/pygnsslab/references/), and the changes between versions in the [changelog](https://pygnsslab.github.io/pygnsslab/changelog/).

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
