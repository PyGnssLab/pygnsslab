# Corrections for the last millimetres

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab import pipeline
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
```
:::

## Troposphere model

`ppp_auto` (and `ppp_uc_auto`, `relative_auto`, `network_rtk_auto`) take
`troposphere="vmf3" | "vmf3-site" | "gpt3" | "gpt2w" | "niell"`; the
default is `"vmf3"` (GPT3 when the files of the day are not published yet;
`"gpt2w"` reproduces versions up to 0.3). VMF3 (Vienna Mapping Functions 3 with the GRAD a
priori gradients, from the ECMWF weather model every six hours) is the most
accurate choice for data older than about a day; GPT3 is its empirical
counterpart without daily files. `pipeline.troposphere_model` returns the
model object for the low-level engines (argument `troposphere`):

```python
sol_vmf3 = pipeline.ppp_auto("WTZR", day, systems="GE", troposphere="vmf3", downloader=dl)
sol_vmf3.info["troposphere"]                   # 'VMF3 grid 1x1 + GRAD gradients'
vmf3 = pipeline.troposphere_model("vmf3", day, dl)
d = vmf3.delay(np.datetime64("2024-04-09T12:00"), np.radians(49.14), np.radians(12.88), 666.0,
               np.radians([5.0, 30.0]), np.radians([0.0, 90.0]))
d.zhd, d.zwd, d.mh, d.gradient                 # zenith delays [m], mapping factors, a priori gradient delay [m]
```

On the command line: `--troposphere vmf3`, or `--vmf3 FILES` with your own
grid or site-wise files. Models, data sources, interpolation, options and
a validation on ~300 stations are described in
[docs/troposphere.md](../troposphere.md).

## Ocean tide loading

The tides of the oceans load the crust; stations near the coast move by up to
several centimetres in height within hours. The displacement is computed from
coefficients of the station (BLQ format). Those of the about 1300 stations that CODE
processes (FES2014b) can be downloaded:

```
pygnsslab ppp BRST --date 2026-11-16 --mode kinematic --blq             # downloads the coefficients
pygnsslab ppp-uc WTZR --date 2024-04-09 --blq my_stations.blq            # your own file
```

In Python: `ppp_auto(..., blq=True)` or `blq="my_stations.blq"`, the same for
`ppp_uc_auto`. For other stations request a file from the free ocean tide loading
provider of the Onsala Space Observatory (http://holt.oso.chalmers.se/loading/).
The station is looked up by its four-character id; a warning tells if it is missing.
Without `blq` no ocean loading is applied (`info["ocean_loading"]`).

At BRST (Brest) the modelled height changes by 59 mm on 2026-11-16. The kinematic
height follows it with a factor of 1.03 without the correction and 0.03 with it
(`ppp`: 1.02 and 0.01). With the correction the static zenith delays of four coastal
stations are closer to those of CODE (8.8 to 5.0 mm RMS at BRST).

## Second-order effect of the ionosphere

The ionosphere-free combination removes the part of the ionospheric delay that is
proportional to 1/f², practically all of it. The magnetic field of the Earth adds a part
proportional to 1/f³, some millimetres to a centimetre on L1. It has opposite signs for
signals from the north and from the south, so that it moves the position instead of
disappearing in the clock: without a correction by 3 to 5 mm to the north close to the
equator, by about 1 mm in Europe, more when the Sun is active.

```
pygnsslab ppp KOUR --date 2024-10-15 --systems GE --ar --ac COD --second-order       # TEC maps of CODE, downloaded
pygnsslab ppp-uc KOUR --date 2024-10-15 --second-order maps.INX.gz                   # your own IONEX file
```

In Python `second_order=True` or the path of an IONEX file, for `ppp_auto`, `ppp_uc_auto`
and `coordinate_series` (`True` only); `info["second_order_ionosphere"]` tells whether it was
applied. The effect is computed from the slant TEC of the map and the magnetic field
(IGRF-14) where the signal passes the layer of the map
(`models.ionosphere.SecondOrderIonosphere`), and removed from code and phase.

At twelve stations with one day per month over four years (`studies/coordinate_series`)
the difference to the daily coordinates of CODE in north changed as follows:

| north minus CODE | without | with correction |
|---|---:|---:|
| Cocos Islands, Kourou, Libreville, Port Vila [mm] | 3.0, 3.3, 3.2, 4.7 | -0.1, 1.0, 0.7, 2.3 |
| eight other stations [mm] | 0.3 to 1.8 | -0.4 to 1.3 |
| RMS of the twelve stations [mm] | 2.3 | 0.9 |
| correlation with the TEC, Cocos Islands | 0.71 | 0.04 |

East and height hardly change.

It is off by default. Use it for coordinates of millimetre accuracy, above all at low
latitudes, and only with products that were computed with this correction: a part of it is
in the orbits and clocks. Those of CODE are (`CODE.ACN`); CODE also corrects the third-order
effect and the bending of the rays, which pygnsslab does not. The final TEC maps of CODE
are available some days after the observations. In relative positioning the effect cancels
over short baselines and is not corrected.
