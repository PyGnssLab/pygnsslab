# Network RTK

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
import numpy as np
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.orbits.broadcast import BroadcastEphemeris

dl = Downloader()
gpt_file = dl.gpt_grid()
```
:::

With a single base, [relative positioning](baselines.md) degrades with the
distance to the base: the ionosphere, the troposphere and the orbit errors
no longer cancel, and beyond some tens of kilometres the ambiguities take
many minutes to fix. A **network** of reference stations with known
coordinates observes these errors. `positioning.network` computes them and
hands them to the rover in the three established ways:

| method | the rover receives | interpolation |
|---|---|---|
| **VRS** (virtual reference station) | observations of a station that does not exist, a few metres from the rover | linear combination model (Han & Rizos 1996): minimum-norm weights that sum to one and reproduce the rover's horizontal position, over the master and all auxiliary stations |
| **FKP** (Flächenkorrekturparameter, area correction parameters) | the master's observations plus east and north gradients of the errors of each satellite | a plane through the master, fitted to all auxiliary stations |
| **MAC** (master-auxiliary concept, RTCM 3 network messages) | the master's observations plus the corrections of the auxiliary stations | linear interpolation in the smallest triangle master - auxiliary - auxiliary that contains the rover |

In post-processing with one network solution the three differ only in the
interpolation and in which base the rover processes against (the virtual
station or the master).

## How the corrections are made

1. Every auxiliary station is processed against the master as a static
   baseline with both coordinates known (`relative` with
   `position_sigma=1e-4`, ionosphere and troposphere estimated, ambiguities
   fixed at every epoch, `record_ambiguities=True`).
2. *Holding the integers.* The epoch-wise fixes give the ambiguities of some
   satellites at some epochs. Their differences are integers and constant
   while the arcs continue, so once known they stay known: arcs are linked
   when the epoch-wise solution gave the same integer difference at 10
   epochs and never another one (a wrong integer of one frequency would put
   centimetres into the interpolated corrections). Only the past is used, as
   a network processor working in real time would.
3. The remaining phase differences, observed minus computed minus the held
   ambiguity, are the errors of the baseline master - auxiliary per epoch,
   satellite and frequency (`NetworkCorrections.values`).
4. *Pivot satellite.* Each station's values contain a receiver term (clock,
   float part of the reference ambiguity). They are referred to a pivot
   satellite that most stations have, so that the receiver terms vanish
   exactly before the values of different stations are combined.
5. The corrections are interpolated to the rover position, split into the
   dispersive part (ionosphere, opposite sign on code and phase) and the
   non-dispersive part, and added to the master observations (FKP, MAC) or
   to the master observations moved to the virtual position (VRS: the
   difference of the computed ranges, satellite clocks, troposphere model and
   solid Earth tides between the two points is added).
6. The rover processes an ordinary baseline against this corrected base,
   with `network.rover_config`: no relative zenith delay (the corrections
   contain the troposphere) and the between-receiver ionosphere estimated
   with a constant 2 cm standard deviation (what is left is the
   interpolation error, which does not depend on the distance to the base).

## In Python

The shortest way: a network of EPN stations in the Po Valley (Italy),
master BOLG with six auxiliary stations 23-136 km away, and the EPN station
MOPS as the rover, one hour of 2025-11-27:

```python
nday = "2025-11-27"
aux_names = ["CIMO", "MSEL", "PRAT", "VLFR", "ENZA", "GARI"]
nrtk = pipeline.network_rtk_auto("MOPS", "BOLG", aux_names, nday, method="fkp", downloader=dl,
                                 start="2025-11-27T00:00:00", end="2025-11-27T00:59:30")
print(nrtk.summary(pipeline.reference_position("MOPS", nday, dl)))
nrtk.info["network"]["baselines"]              # per auxiliary station: length, share fixed, position error
nrtk.extra["fixed"].mean()                     # share of fixed rover epochs
```

`network_rtk_auto` downloads the daily observation files (BKG), the
broadcast ephemerides (`orbits="precise"` for the CODE final ones), the
ANTEX file and the GPT2w grid, and takes the station coordinates from
`pipeline.station_coordinates`: the EPN daily combined solution of the day
(`Downloader.euref_sinex`), then the CODE daily solution, then the IGS20
frame; `coordinates=` overrides them with a dictionary or a SINEX file.
`rover_obs=` processes your own rover file (a moving receiver) against the
downloaded network.

Step by step, computing the network once and using it for all three methods:

```python
names = ["BOLG"] + aux_names
crd = pipeline.station_coordinates(names + ["MOPS"], nday, dl)
crd.sources                                    # where each coordinate came from, e.g. "EPN daily"
po_files = {s: dl.obs(s, nday) for s in names + ["MOPS"]}
po_nav, po_atx = dl.nav(nday), dl.antex(nday)
hour = dict(start="2025-11-27T00:00:00", end="2025-11-27T00:59:30")

net = pipeline.network_files(po_files["BOLG"], {s: po_files[s] for s in aux_names}, crd,
                             nav=po_nav, antex=po_atx, troposphere=gpt_file, **hour)
net.info["signals"]                            # signals used at each station
net.info["baselines"]["MSEL"]                  # length_km, fixed_fraction, position_error_m

for method in ("vrs", "fkp", "mac"):
    s = pipeline.network_rtk_files(po_files["MOPS"], po_files["BOLG"], None, crd, method, nav=po_nav,
                                   antex=po_atx, troposphere=gpt_file, corrections=net, **hour)
    print(method, f"{s.extra['fixed'].mean():.0%} fixed",
          np.round(s.statistics(crd["MOPS"])["rms"] * 100, 1), "cm RMS (E, N, U)")
```

The corrections themselves:

```python
mops = crd["MOPS"]
corr = net.at(mops, "vrs")                     # (epochs, satellites, 2) rover minus master [m], NaN = none
nondisp, iono = net.split(corr)                # non-dispersive part, ionosphere on the first frequency
code_corr = net.code_corrections(corr)         # matching code corrections
fkp = net.gradients()                          # FKP: (epochs, satellites, 2 bands, east/north) [m/m]
net.triangle(mops)                             # MAC cell: indices of the two auxiliary stations
net.offset(mops)                               # east, north, up of the rover from the master [m]
net.sats, net.epochs, net.stations, net.enu    # axes of the values and the station offsets
```

and the corrected bases, for a rover processed with `relative`:

```python
from pygnsslab.positioning.network import corrected_master, restrict_signals, rover_config, virtual_station
from pygnsslab.positioning.relative import relative

master_obs = net.info["master_observations"]   # the master as used by the network (window, signals)
brd_po = BroadcastEphemeris(io.read_rinex_nav(po_nav))
vrs = virtual_station(master_obs, net, mops + 5.0, brd_po, io.read_antex(po_atx), None)
fkp_base = corrected_master(master_obs, net, mops, "fkp")   # base position = the master
rover_obs = restrict_signals(io.read_rinex_obs(po_files["MOPS"]).select(**hour), net.info["signals"]["BOLG"])
fkp_sol = relative(rover_obs, fkp_base, brd_po, net.master_xyz, io.read_antex(po_atx),
                   rover_config(systems="GE", mode="kinematic"), None)
```

`io.write_rinex_obs(vrs, "vrs.rnx")` writes the virtual station as RINEX 3,
to process it with other software.

| `NetworkConfig` field | default | meaning |
|---|---|---|
| `systems` | `"GE"` | constellations of the network (not GLONASS) |
| `bands` | G 1/2, E 1/5 | band pair per constellation, the same at all stations |
| `elevation_mask` | 10.0 | degrees |
| `interval` | None | decimate the observations [s] |
| `baseline` | None | `RelativeConfig` of the baselines master - auxiliary (None: static, both ends known, ionosphere and troposphere estimated, `record_ambiguities`) |

`rover_config(systems, mode, elevation_mask, bands, iono_sigma=0.02,
**kwargs)` returns the `RelativeConfig` of the rover; further keywords go to
`RelativeConfig` (e.g. `ambiguity_resolution=False`, `ar=ARConfig(...)`).

**Signals.** The network needs one tracking mode per band at each station
(`pipeline.network_files(..., uniform_signals=True)`, the default). The same
attribute is taken at all stations where they have one in common; receivers
of other makers keep their own (in the Po Valley network the Topcon receiver
at GARI tracks Galileo as `X`, the Leica receivers as `C`). The phases of the
tracking modes of one band are aligned in RINEX 3, so the double differences
stay integer.

## Command line

```
pygnsslab nrtk MOPS --master BOLG --aux CIMO MSEL PRAT VLFR ENZA GARI --date 2025-11-27 \
    --method fkp --start 2025-11-27T00:00:00 --end 2025-11-27T01:59:30 --compare
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --method vrs --out track.csv
pygnsslab nrtk rover.rnx --master master.rnx --aux a1.rnx a2.rnx a3.rnx --coordinates network.snx --method mac
```

The rover and the stations are files or station ids (with `--date`); a
rover file can be combined with station ids. Further options: `--systems`,
`--bands` (e.g. `G12 E15`), `--mode`, `--elevation`, `--interval`,
`--coordinates` (SINEX file), `--rover-position X Y Z` (position for the
corrections), `--iono-sigma` (remaining ionosphere [m]), `--float`,
`--nav`, `--sp3`/`--clk` or `--precise`, `--antex`, `--troposphere`,
`--gpt`, and the output options of the other commands. The output describes
the network first:

```
network: master BOLG, auxiliaries CIMO MSEL PRAT VLFR ENZA GARI   method FKP   rover 35.4 km from the master
signals BOLG CIMO MSEL PRAT VLFR ENZA rover: G: C1C L1C C2W L2W  E: C1C L1C C5Q L5Q
signals GARI: G: C1C L1C C2W L2W  E: C1X L1X C5X L5X
  BOLG - CIMO:   62.5 km, ambiguities fixed  52.3 %, position error    0.0 mm
  BOLG - MSEL:   23.1 km, ambiguities fixed  84.4 %, position error    0.0 mm
  BOLG - PRAT:   71.3 km, ambiguities fixed  34.6 %, position error    0.0 mm
  BOLG - VLFR:  106.2 km, ambiguities fixed  63.0 %, position error    0.0 mm
  BOLG - ENZA:  136.1 km, ambiguities fixed  37.0 %, position error    0.0 mm
  BOLG - GARI:   73.6 km, ambiguities fixed  68.8 %, position error    0.0 mm
RELATIVE-KINEMATIC solution: 213 of 240 epochs solved
  position  X   4463918.9940  Y    863591.2721  Z   4458194.2036 m
            lat 44.629356834 deg  lon 10.949199818 deg  h 92.1522 m
  satellites per epoch: mean 10.3, min 6
  baseline from BOLG (FKP):  dX -3621.7361  dY -33716.4116  dZ 10218.7636 m
            east -32343.0598  north 14430.9332  up -105.6725 m   length 35416.6135 m
  ambiguity resolution: 201 epochs fixed (94.4 %)
  difference to reference: E      0.7  N     -2.0  U      5.3 mm  (3D 5.7 mm)
  epoch-wise RMS vs reference: E 0.017  N 0.014  U 0.166 m
```

The share of fixed network ambiguities is that of the epochs at which the
integers of a satellite were held (step 2 above); it is low on the long
baselines and in the first minutes. The position error of a network
baseline is only a check (both ends are held at their known coordinates).
Rover epochs without corrections (before the first integers are confirmed,
or with fewer than four corrected satellites) are not solved: 27 of 240
here. The solution is two hours of kinematic positions from a cold start;
the "difference to reference" is that of their mean.

## What to expect

From the Po Valley study (36 two-hour kinematic cold starts of MOPS,
network of seven EPN stations 23-136 km apart, broadcast orbits):

| solution | time to first fix, median | converged, median / 90 % | wrong fixes | H / U RMS after convergence |
|---|---|---|---|---|
| RTK to the nearest station (35 km) | 12.8 min | 12.0 / 15.0 min | 0 % | 0.8 / 1.6 cm |
| network RTK, VRS | 3.0 min | 21.5 min / not within 2 h in 8 % | 2.6 % | 1.0 / 2.0 cm |
| network RTK, FKP | **2.5 min** | **4.5 min** / not within 2 h in 8 % | 2.1 % | 1.0 / 1.9 cm |
| network RTK, MAC | 5.5 min | 9.0 min / not within 2 h in 3 % | 2.3 % | 1.0 / 2.0 cm |
| PPP-AR (ionosphere-free) | 8.8 min | 8.8 / 14.0 min | 0 % | 0.7 / 1.7 cm |

Network RTK is by far the fastest when the ionosphere is quiet (night and
evening: 1-3 minutes) and fails around midday (10-16 UTC), when the
interpolated ionosphere of this sparse network is off by about 5 cm (95 %).
The study's report discusses this in detail.

Things to keep in mind:

* The rover must lie **inside** the network: nothing is extrapolated, and
  `network_rtk_files` raises `ValueError` otherwise. VRS and FKP need at
  least two auxiliary stations that, with the master, surround the rover;
  MAC needs a triangle master - auxiliary - auxiliary containing it.
* The corrections are interpolated for **one** rover position per run (the
  mean single point position of the first five minutes, or
  `rover_position`). For a rover that moves a long way, split the run into
  pieces; a real network service would update the virtual station.
* Corrections exist only at the epochs of the master (30 s for daily
  files); a 1 Hz rover is processed at those epochs only.
* Dual-frequency only; GLONASS is not supported (frequency division).
* The network solution takes some seconds per baseline and hour of 30 s
  data; process a window (`start`, `end`) rather than a whole day when you
  try it out, and pass `corrections=` to reuse one network for several
  rovers or methods.
* The station spacing decides: with 23-136 km between the stations, the
  ionosphere of a disturbed afternoon is not interpolated well enough. The
  fixed share of each network baseline (`info["baselines"]`) is the first
  thing to look at.
