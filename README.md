<img src="pygnsslab_logo.png" alt="PyGNSSLab Logo" width="300">

# pygnsslab

A compact, modular GNSS toolkit in pure Python (NumPy only): it **downloads**
data and products from public archives, **reads** the common GNSS file
formats, and **computes positions** with single point positioning (SPP) and
float-ambiguity precise point positioning (PPP), static or kinematic,
multi-GNSS.

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")   # downloads everything it needs
print(sol.summary())
```

```
PPP-STATIC solution: 2880 of 2880 epochs solved
  position  X   4075580.2423  Y    931854.1262  Z   4801568.3270 m
            lat 49.144201145 deg  lon 12.878915105 deg  h 666.0223 m
  formal sigma  0.0007 0.0005 0.0007 m
  satellites per epoch: mean 17.0, min 13
```

That position is 4.0 mm (3D) from the CODE daily SINEX coordinates of the
station; see [Validation](#validation).

## Installation

```bash
git clone https://github.com/PyGNSSLab/pygnsslab.git
cd pygnsslab
pip install -e .            # core: needs only numpy
pip install -e ".[dev]"     # plus pytest, pandas, matplotlib
```

Python 3.9 or newer. `pandas` is optional (only for the `to_dataframe()`
helpers).

## What it does

### File formats (`pygnsslab.io`)

| format | reader | notes |
|---|---|---|
| RINEX observation 2.x / 3.x / 4.x | `read_rinex_obs` | Hatanaka (CRINEX 1 and 3) decompression built in; RINEX 2 types are mapped to RINEX 3 codes |
| RINEX navigation 2.x / 3.x / 4.x | `read_rinex_nav` | GPS, GLONASS, Galileo, BeiDou, QZSS, NavIC, SBAS; RINEX 4 EPH/STO/EOP/ION records |
| RINEX meteorological | `read_rinex_met` | |
| RINEX clock 2.x – 3.04 | `read_rinex_clk` | satellite clocks, optional station clocks |
| SP3 a/b/c/d | `read_sp3` | several files can be merged |
| ANTEX 1.4 | `read_antex` | lazy block parsing, PCO/PCV interpolation, frequency fallback |
| SINEX, SINEX_TRO | `read_sinex`, `read_sinex_tro` | coordinates, velocities, site metadata; streams large files |
| SINEX-BIAS, CODE DCB | `read_bias` | OSB and DSB |
| IONEX | `read_ionex` | TEC maps, interpolation, slant delays |
| IGS ERP, IERS finals / C04, leap seconds | `read_erp`, `read_leap_seconds` | |
| BLQ ocean loading | `read_blq` | |

Every reader accepts gzip, Unix-compress (`.Z`), bzip2, xz and zip files; the
compression and — with `pygnsslab.io.read()` — the format itself are detected
from the content.

### Download (`pygnsslab.download`)

`Downloader` resolves file names (IGS long names since GPS week 2238, legacy
short names before), fetches the files into a local cache (`~/.pygnsslab` or
`$PYGNSSLAB_DATA`) and returns paths.

| archive | content | login |
|---|---|---|
| BKG GNSS Data Center | daily observations (IGS, EUREF, MGEX), merged broadcast navigation, IGS combined products | no |
| CODE (AIUB) | final / rapid orbits, clocks, biases, ERP, daily SINEX, IONEX, troposphere; operational and MGEX solutions | no |
| files.igs.org | ANTEX, reference frame | no |
| IERS | Earth orientation series, leap seconds | no |
| NASA CDDIS | implemented, **not tested live** (needs an Earthdata login in `~/.netrc`) | yes |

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
precise orbits, ionosphere-free or Klobuchar, Saastamoinen troposphere,
one clock per constellation, outlier rejection.

**PPP** — extended Kalman filter on undifferenced ionosphere-free code and
phase observations:

* static (constant position) or kinematic (position re-estimated every epoch,
  or random walk)
* GPS, GLONASS, Galileo, BeiDou; receiver clock plus inter-system biases
* zenith wet delay as random walk, optional horizontal gradients
* float ambiguities, re-initialised at cycle slips (geometry-free,
  Melbourne-Wübbena, loss-of-lock flags, gaps, and a post-fit residual test)
* models: SP3/clock interpolation, satellite and receiver antenna phase
  centre offsets and variations, nominal yaw attitude, phase wind-up,
  relativistic clock and Shapiro corrections, Sagnac effect, Saastamoinen
  hydrostatic delay with Niell mapping, solid Earth tides, pole tide, ocean
  tide loading (from a BLQ file), satellite code biases (OSB or DSB)

## Command line

```bash
pygnsslab download obs 2024-04-09 --station WTZR ZIMM
pygnsslab download products 2024-04-09 --ac COD --systems GE
pygnsslab info WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz
pygnsslab crx2rnx file.crx.gz
pygnsslab spp WTZR --date 2024-04-09
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --compare --out wtzr.csv
pygnsslab ppp myfile.rnx --mode kinematic            # products are downloaded for the file's date
pygnsslab ppp myfile.rnx --sp3 a.sp3 --clk a.clk --antex igs20.atx   # or use your own files
```

`--compare` prints the difference to the station's coordinates in the CODE
daily SINEX solution (or the IGS20 frame), where available.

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
```

## Validation

Results of `examples/validate_ppp.py` for 2024-04-09 (30 s data, 24 h, CODE
final products, elevation mask 7°), compared with the station coordinates of
the CODE daily SINEX solution of the same day.

**Static PPP, final estimate minus reference [mm]**

| station | GPS: E | N | U | 3D | GPS+Galileo: E | N | U | 3D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZR | -1.2 | 1.3 | 5.4 | 5.7 | -0.2 | 1.6 | 3.7 | 4.0 |
| ZIMM | -0.9 | 2.6 | -0.4 | 2.8 | – | – | – | – |
| MATE | 2.4 | 2.1 | 5.1 | 6.1 | 3.3 | 2.0 | 1.8 | 4.3 |
| POTS | -0.5 | 1.5 | 9.0 | 9.2 | -0.6 | 2.0 | 6.8 | 7.1 |
| GOPE | -0.2 | 2.5 | 9.1 | 9.4 | 0.6 | 2.6 | 7.8 | 8.2 |
| BRUX | -4.8 | 3.2 | 1.7 | 6.0 | -4.5 | 2.7 | 0.1 | 5.2 |
| ISTA | -0.8 | 4.0 | -2.8 | 4.9 | -1.4 | 3.0 | -5.1 | 6.1 |
| ABMF | -7.2 | -0.1 | -4.6 | 8.5 | 0.1 | 1.2 | 0.6 | 1.3 |
| **RMS** | **3.2** | **2.4** | **5.6** | | **2.2** | **2.3** | **4.6** | |

(The ZIMM file of that day contains GPS only.)

**Kinematic PPP (station treated as moving, forward filter only), epoch-wise
RMS after the first two hours [mm]**

| | E | N | U |
|---|---:|---:|---:|
| GPS, 6 stations | 10.2 | 8.5 | 23.1 |
| GPS+Galileo, 5 stations | 7.6 | 6.9 | 18.6 |

A full day at 30 s takes about 10 s per station on one core. Kinematic
results degrade to decimetres for a while after a complete loss of lock (all
ambiguities restart); ISTA had 17 such receiver outages on that day and is
therefore not in the kinematic table.

Other checks made during development: the Hatanaka decompression reproduces
the output of the reference `CRX2RNX` tool on ten daily files; broadcast and
precise orbits agree to 0.9–2.8 m (median, per constellation); the SP3
interpolation reproduces withheld 5-minute nodes from 15-minute data to
0.6 mm (median).

## Known limitations

* Ambiguities are float; integer ambiguity resolution (PPP-AR) is not yet
  implemented.
* Forward filter only — no backward smoothing yet, so kinematic solutions
  show the initial convergence.
* Troposphere: Niell mapping with a standard-atmosphere a priori; no VMF/GPT.
* Solid Earth tides use the IERS step-1 model plus the K1 term (the omitted
  terms are at the 1–2 mm level). Ocean loading uses the 11 main constituents
  without nodal corrections, and needs a BLQ file from the user.
* Nominal yaw attitude only (no eclipse / noon-turn models); GLONASS code
  observations are down-weighted instead of estimating inter-frequency biases.
* No receiver clock millisecond-jump repair, no relative (baseline)
  positioning yet.
* CDDIS access is untested; NOAA/UNAVCO/other regional archives are not
  included.

## Tests

```bash
pytest                 # 68 tests, about 10 s, no network needed
pytest -m network      # additionally: live download + PPP against the archives
```

The suite uses small excerpts of real files in `tests/data` (see the README
there for their origin).

## Project layout

```
src/pygnsslab/
  constants.py  gnss.py  gtime.py  coords.py   physical constants, signals, time scales, frames
  io/            file readers (one module per format), Hatanaka, compression
  download/      archive access and file-name resolution
  orbits/        broadcast and precise ephemerides, Sun and Moon
  models/        troposphere, ionosphere, tides, satellite and antenna models
  preprocess/    cycle slip detection
  positioning/   observable selection, SPP, PPP, solution container
  pipeline.py    high-level "download and process" functions
  cli.py         the pygnsslab command
examples/        validation script
tests/           pytest suite and sample data
```

## Data and acknowledgements

The software relies on the freely available data and products of the
International GNSS Service (IGS), the BKG GNSS Data Center, the Center for
Orbit Determination in Europe (CODE, AIUB), the Chinese Academy of Sciences
(DCB product) and the IERS. Please follow their citation guidelines when you
publish results.

## License

MIT — see `LICENSE`.
