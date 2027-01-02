# Single point positioning

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io
from pygnsslab.download import Downloader
from pygnsslab.orbits.broadcast import BroadcastEphemeris

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
nav = io.read_rinex_nav(dl.nav(day))
brd = BroadcastEphemeris(nav)
gim = io.read_ionex(dl.ionex(day))                 # ionosphere map
snx = io.read_sinex(dl.sinex(day))                 # coordinates to compare with
```
:::

```python
from pygnsslab.positioning.spp import spp, SPPConfig

sol = spp(obs.select(interval=300), brd, nav, SPPConfig(systems="GE"))
sol.xyz                                        # (n_epochs, 3)
sol.clock["G"]                                 # receiver clock [m]
print(sol.summary(reference=snx.coordinates("WTZR")))

single = spp(obs.select(interval=300), brd, nav,
             SPPConfig(systems="G", ionosphere="ionex"), ionex=gim)
```

`SPPConfig.ionosphere` is `"auto"` (ionosphere-free where two frequencies
exist, else Klobuchar), `"iono-free"`, `"klobuchar"`, `"ionex"` or `"none"`.
Other options: `elevation_mask`, `code_sigma`, `system_weight`, `max_pdop`,
`outlier_sigma`, `outlier_floor`, `outlier_test`, `bands`.

The Klobuchar model needs the coefficients of the navigation file (`nav`). If it is not given, or if the file has none, the ionosphere is not corrected:
a warning says so, and `sol.info["signals"]` names the model `"none"`. The positions are then wrong by 4 to 12 m (RMS, 16 stations), mostly in height.

**A wrong code.** Every residual is compared with its own standard deviation, and the satellite that explains the misfit best is removed. If a second one explains it as well and the position without it is another one, none is removed, and
`sol.extra["unresolved_outlier"]` marks the epoch; its standard deviation is large. The versions before 0.9.0 compared the residual with the standard deviation of the observation, which often removes a good satellite if there are few.
`SPPConfig(outlier_test="residual")` is this former test. On days without bad satellites both give practically the same ([study](../../studies/single_point/README.md); [theory](../../theory/13-single-point-positioning.md#138-finding-a-bad-observation)).
Real observations of twelve stations with GPS, 60 m added to the code of one satellite:

| satellites | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|
| `"residual"`, before 0.9.0: right satellite removed / wrong one | 17 / 39 % | 42 / 40 % | 68 / 24 % | 86 / 13 % | 93 / 6 % |
| `"redundancy"`, default: right satellite removed / wrong one | 0 / 1 % | 77 / 1 % | 98 / 1 % | 100 / 0 % | 100 / 0 % |
| `"redundancy"`: none removed, epoch marked | 72 % | 18 % | 1 % | 0 % | 0 % |

`pipeline.spp_auto("WTZR", "2024-04-09")` downloads the files and runs this.

With precise orbits and clocks (`spp(obs, pre, ...)`) give the satellite code biases of the same products as well,
`spp(..., bias=bias)`. Without them a position from one frequency is two to three times worse, because the clocks refer to other
signals. With broadcast ephemerides the group delays of the message are applied automatically.

Precise orbits belong to the centre of mass of the satellites. With the antenna calibrations, `spp(..., bias=bias, antex=atx)`, the offsets of their antennas are applied.
At 29 stations the error (RMS, 3D, GPS, ionosphere-free) was 2.01 m without and 1.55 m with them; with broadcast ephemerides it was 1.87 m.
In some products of Wuhan the clocks of BeiDou-2 and BeiDou-3 differ by more than 80 m (2026-01-21 and 2026-04-08, not from July on). Do not use BeiDou alone with them.

**GPS L5, BeiDou B1C, B2a and B2b.** The group delays of these signals are not in the old navigation messages, so not in RINEX 3
files, only in the new messages in RINEX 4 files. `spp_auto` and `pygnsslab spp` load such a file by themselves if you ask for these signals
(`bands={"C": ("1", "5")}`); otherwise use `dl.nav(day, version=4)` or `--nav-version 4`. Without the delays a constellation is left out,
with a message; if there is no other one, the position is computed with delays of zero, also with a message.
Median 3D error of 144 epochs on 2026-06-15, with version 0.7.0 and since 0.8.0:

| signals | KIR8, 0.7.0 | 0.8.0 | WTZR, 0.7.0 | 0.8.0 |
|---|---:|---:|---:|---:|
| GPS L1, L5 | 8.4 m | 1.7 m | 10.0 m | 2.4 m |
| BeiDou B1C, B2a | 22.6 m | 1.2 m | 19.3 m | 1.6 m |
| BeiDou B1I, B2a | 4.8 m | 1.1 m | 8.2 m | 1.9 m |
| BeiDou B1I, B2b | 15.1 m | 1.2 m | | |
| for comparison: BeiDou B1I, B3I | 1.3 m | 1.3 m | 2.5 m | 2.5 m |

PPP and baselines do not depend on this: their clocks and biases come from the products, or drop out.

## Velocity from Doppler

Receivers also record the Doppler shift of the carriers (observation codes `D1C`, `D2W`, ...). It gives the
velocity of the receiver at every epoch, without a difference between epochs and without
ambiguities:

```python
from pygnsslab.positioning.velocity import VelocityConfig, doppler_velocity

doppler_velocity(obs.select(interval=300), brd, sol, VelocityConfig(systems="GE"))    # adds to any solution:
sol.extra["velocity_east"], sol.extra["velocity_north"], sol.extra["velocity_up"]     # [m/s]
sol.extra["speed"], sol.extra["course"]        # horizontal [m/s], clockwise from north [deg]
```

```
pygnsslab spp rover.rnx --velocity --out rover.csv
pygnsslab relative rover.rnx base.rnx --mode kinematic --velocity --out rover.csv
```

At the station JOZE, which does not move, 3000 epochs at 1 Hz (2025-11-27, broadcast orbits, GPS + Galileo +
BeiDou) have a scatter of 2.3, 2.7 and 6.0 mm/s (east, north, up) and a mean below 1 mm/s; with
GPS alone 4.7, 4.9 and 16.6 mm/s. In motion the noise of the Doppler loops and multipath are larger. A
position with an error of some metres is sufficient. The value belongs to the epoch or to the time
just before it, depending on how the receiver measures the Doppler shift.
