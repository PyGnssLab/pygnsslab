# Conventions

* **Time.** Epochs are `numpy.datetime64[ns]` values in **GPS time**. Readers
  convert other scales (GLONASS/UTC, BeiDou time) when loading.
  `pygnsslab.gtime` converts to and from GPS week / seconds of week, day of
  year, MJD and other time scales.
* **Satellites** are three-character strings: `"G05"`, `"E11"`, `"R07"`,
  `"C23"`.
* **Observation codes** follow RINEX 3 (`"C1C"`, `"L2W"`, ...), also for data
  read from RINEX 2 files.
* **Units** are SI: metres, seconds, radians. Phases are kept in cycles in
  `ObsData` (as in the file) and converted to metres by the engines.
* **Coordinates** are Earth-fixed (ECEF) in the frame of the orbit product.

```python
import numpy as np
from pygnsslab import gtime, coords

t = gtime.from_calendar(2024, 4, 9, 12, 0, 0.0)
week, sow = gtime.gps_week_sow(t)             # 2309, 216000.0
year, doy = gtime.year_doy(t)                 # 2024, 100
utc = gtime.convert(t, "GPS", "UTC")          # 18 s earlier

lat, lon, h = coords.ecef_to_geodetic([4075580.24, 931854.13, 4801568.32])
```
