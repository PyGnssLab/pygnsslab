# Reading files

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs_file = dl.obs("WTZR", day)
nav_file = dl.nav(day)
products = dl.ppp_products(day, ac="COD")
ionex_file = dl.ionex(day)
```
:::

Every reader takes plain or compressed files (`.gz`, `.Z`, `.bz2`, `.xz`,
`.zip`). `pygnsslab.io.read(path)` detects the format.

## Observations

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

## Navigation, products and auxiliary files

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
