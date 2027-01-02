# Your first position

The station WTZR in Wettzell, Germany, records GPS and Galileo all day. Two lines download its data of 9 April 2024 together with precise orbits,
clocks and antenna calibrations, and compute where its antenna is:

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE")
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

What the lines say:

- **2880 of 2880 epochs solved**: the file has one measurement every 30 seconds, and all of them were used.
- **position**: Earth-centred coordinates, then latitude, longitude and height above the ellipsoid.
- **formal sigma**: what the filter believes. It takes all errors as independent and is too optimistic.
- **realistic sigma**: knows that errors last for minutes and hours. The true error is within twice this value in about 95 % of the cases.

The position is 2.5 mm from the coordinates that the analysis centre CODE published for this day: 1.7 mm in east, 1.4 in north, 1.3 in height.

## The same on the command line

```
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --compare --out wtzr.csv --plot wtzr.png
```

`--compare` prints the difference to published coordinates, `--out` writes every epoch to a file, `--plot` draws a report.

## Your own file

Give the file instead of the station name. The products for its date are downloaded:

```
pygnsslab ppp myfile.rnx                               # the receiver was at rest
pygnsslab ppp myfile.rnx --mode kinematic              # it moved
```

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("ROVR", "2024-04-09", systems="GE", mode="kinematic", obs="myfile.rnx")
```

## Integer ambiguities

With `--ar` (`ambiguity_resolution=True`) the number of whole wavelengths to every satellite is determined. That helps above all with short
sessions: 30 minutes are enough for about 5 mm horizontally. [PPP with integer ambiguities](guide/ppp-ambiguities.md) has the details.

```
products: COD OPS FIN   constellations: GE   troposphere: VMF3 grid 1x1 + GRAD gradients
satellite attitude: product quaternions
PPP-STATIC solution: 2880 of 2880 epochs solved
  position  X   4075580.2399  Y    931854.1260  Z   4801568.3240 m
            lat 49.144201143 deg  lon 12.878915110 deg  h 666.0184 m
  formal sigma  0.0006 0.0002 0.0007 m
  realistic sigma  east 0.0013  north 0.0020  up 0.0041 m
  satellites per epoch: mean 17.0, min 13
  ambiguity resolution: 2852 epochs fixed (99.0 %), final position fixed
  difference to reference: E      0.3  N      1.4  U     -0.2 mm  (3D 1.4 mm)
  epoch-wise RMS vs reference: E 0.007  N 0.011  U 0.023 m
```

## Every step on its own

`ppp_auto` only connects parts that you can use alone: readers, orbits, engines.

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

# integer ambiguities: CODE biases, the attitude file and the ANTEX version of the time
atx = io.CombinedAntex(io.read_antex("igs20.atx"), io.read_antex("igs20_2309.atx"))
fix = ppp(obs, eph, antex=atx, bias=io.read_bias("COD0OPSFIN_20241000000_01D_01D_OSB.BIA.gz"),
          erp=io.read_erp("today.erp"), attitude=io.read_orbex("COD0OPSFIN_20241000000_01D_30S_ATT.OBX.gz"),
          config=PPPConfig(systems="GE", mode="kinematic", ambiguity_resolution=True))
fix.extra["fixed"], fix.info["float_xyz"]  # which epochs are fixed; the float solution of the same run
```

[Reading files](guide/reading.md) and [PPP](guide/ppp.md) go through these steps with files that are downloaded for you.
