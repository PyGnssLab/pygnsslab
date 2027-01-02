# Satellite orbits and clocks

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab import io
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
products = dl.ppp_products(day, ac="COD")
nav = io.read_rinex_nav(dl.nav(day))
sp3 = io.read_sp3(*products["sp3"])
clk = io.read_rinex_clk(products["clk"])
```
:::

Both providers have the same method: `state(sats, t, dt=0.0, velocity=False)`
returns positions (ECEF, metres) and clock offsets (seconds) at `t + dt`;
satellites without data get NaN.

```python
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.orbits.precise import PreciseEphemeris

t = np.datetime64("2024-04-09T12:00:00")
brd = BroadcastEphemeris(nav)
pos_b, clk_b = brd.state(["G05", "E11", "R07", "C23"], t)

pre = PreciseEphemeris(sp3, clk)               # clocks from the 30 s file
pos_p, clk_p, vel_p = pre.state(["G05", "E11", "R07"], t, velocity=True)
```

Broadcast positions refer to the antenna phase centre, precise ones to the
centre of mass. Both clock values include the periodic relativistic term.
