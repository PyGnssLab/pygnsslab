# Uncombined PPP

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
products, line = pipeline.resolve_products(day, "GE", ambiguity_resolution=True, downloader=dl)
ionex_file, gpt_file = dl.ionex(day), dl.gpt_grid()
snx = io.read_sinex(dl.sinex(day))                 # coordinates to compare with
```
:::

`positioning.ppp_uc` is a second PPP engine. Where [`ppp`](ppp.md) forms
the ionosphere-free combination of two frequencies, `ppp_uc` processes the
code and phase observations of **two or three frequencies as they are**,
with the slant ionospheric delay of every satellite as a filter state. This
is what makes two things possible that the ionosphere-free engine cannot
do:

* a **third frequency** (GPS L5, Galileo E5b, BeiDou B2a): the integer
  ambiguities of each frequency are resolved together, the extra-wide lane
  of the third frequency almost at once;
* **external ionosphere information**: here a global ionosphere map
  (IONEX) constrains the slant delays when they are set up. Better
  ionosphere information (regional maps, the corrections of a network as in
  PPP-RTK) can enter the same way.

The shortest way, for two hours of WTZR with GPS and Galileo on three
frequencies, constrained by the CODE map:

```python
window = obs.select(start="2024-04-09T06:00:00", end="2024-04-09T07:59:30")
uc = pipeline.ppp_uc_auto("WTZR", day, systems="GE", mode="kinematic", obs=window,
                          ionosphere_map=True, downloader=dl)
print(uc.summary(snx.coordinates("WTZR")))
uc.info["frequencies"]                         # bands used per constellation, e.g. {"G": ("1", "2", "5"), ...}
uc.info["ambiguity_resolution"]["groups"]      # one ambiguity group per constellation and signal
uc.extra["fixed"].mean()                       # share of fixed epochs
uc.info["float_xyz"]                           # the float solution of the same run
```

`ppp_uc_auto` downloads the same products as PPP with ambiguity resolution
(`pipeline.resolve_products`: the Wuhan all-frequency rapid products with an
Earthdata login, else the CODE final ones), the observation file (unless
`obs` is given), the GPT2w grid and, with `ionosphere_map=True`, the CODE
final ionosphere map of the day (or pass the path of any IONEX file).
Products with observable-specific code biases of **all** frequencies used
are needed even for a float solution: the code of each frequency enters
the filter on its own, and its satellite bias does not cancel as in the
ionosphere-free combination. The Wuhan products have code and phase biases
of GPS L1/L2/L5, Galileo E1/E5a/E5b/E6 and BeiDou-3 B1I/B3I/B1C/B2a; the
CODE final products only of GPS L1/L2 and Galileo E1/E5a (a third frequency
then stays without code observations and with float ambiguities). A bias is
looked up by the exact signal name (`L5X` does not serve `L5P`); a signal
without a phase bias keeps float ambiguities.

With your own files (here the products of the ambiguity resolution example
of [the other engine](ppp.md)):

```python
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

cfg = UCPPPConfig(systems="GE", mode="kinematic", frequencies=3)
uc_files = pipeline.ppp_uc_files(
    window, products["sp3"], products["clk"], products["antex"], products["bias"], products["erp"], cfg,
    troposphere=gpt_file, attitude=products["attitude"], satellite_antex=products["satellite_antex"], ionex=ionex_file,
)
```

`ppp_uc_files` restricts every band of a constellation to one signal for
all satellites (`uniform_signals=True`, see "Signals" below) and then calls
the engine itself, `ppp_uc(obs, ephemeris, antex, bias, erp, config,
initial_position, gpt, attitude=..., ionex=...)`, which takes loaded objects
like `ppp`.

## Model

For satellite `s` on frequency `f`, with `mu_f = (f_1 / f_f)^2`:

```
P_f = rho + dt + isb + T + mu_f * I + ifb_f + e
L_f = rho + dt + isb + T - mu_f * I + lambda_f * w + A_f + e
```

| parameter | model |
|---|---|
| position | constant (static); new at every epoch from the code, or random walk with `kinematic_noise` (kinematic) |
| receiver clock `dt` | white noise; defined by the ionosphere-free code of the first two frequencies |
| inter-system biases `isb` | random walk (`isb_noise`) |
| zenith wet delay (in `T`) | random walk (`zwd_noise`); a priori from the troposphere model (VMF3, GPT3 or GPT2w) |
| north and east tropospheric gradient, only with `estimate_gradients` | random walk (`gradient_noise`), on top of the a priori gradients; results in `extra["gradient_north"]`, `extra["gradient_east"]` [m] |
| slant ionospheric delay `I` per satellite, on the first frequency | random walk (`iono_noise`, 20 mm/√s); set up from the geometry-free code, and constrained by the map if one is given; set up again after a gap of 10 minutes |
| receiver code bias of the third frequency `ifb_3`, per constellation | constant |
| receiver bias absorbed by the mapped delays (a DCB), per constellation | constant, only with a map |
| ambiguity `A_f` per satellite and frequency [m] | constant per arc; includes the receiver phase bias |

The models are those of [`ppp`](ppp.md) (satellite and receiver antenna offsets
and variations per frequency, attitude, phase wind-up, Shapiro, Sagnac,
VMF3/GPT3/GPT2w or Niell, solid Earth and pole tide, ocean loading with `blq`,
second-order ionosphere with `second_order`)
with two differences: tropospheric gradients are estimated only with
`estimate_gradients=True` (the a priori gradients of VMF3/GPT3 are always applied),
and there is no smoother.

**Ionosphere constraint.** When a slant delay is set up, the map gives a
pseudo-observation `I - dcb = K / f1^2 * VTEC(pierce point) * M(elevation)`
(single-layer mapping at the height of the map). Its standard deviation is
the vertical TEC sigma `map_sigma_tecu` (3 TECU), or the RMS map of the file
where that is larger (`use_map_rms`), times the same factors. With
`map_every_epoch=True` the constraint is applied at every epoch, which ties
the solution to the map more tightly than its accuracy deserves; the default
uses it only to start each delay.

**Ambiguity resolution.** The satellite phase biases (OSB) of the products
make the differences between satellites of one constellation and signal
integer. They are resolved at every epoch on the original frequencies with
the machinery of [`ppp`](ppp-ambiguities.md) (LAMBDA with partial fixing, ratio test,
`ARConfig`; arcs are used from 2 minutes on instead of 10). As in the other
engines the fixed solution is derived from the float state without feedback
into the filter. `UCPPPConfig.fast()` (command line `--fast-ar`) gives an earlier
first fix, see "Earlier first fix" in [PPP with integer ambiguities](ppp-ambiguities.md): the rules described there, GPS,
Galileo and BeiDou-3, and `fix_final=True`.

**L5 of the GPS Block IIF satellites.** The L5 phase of these satellites has
a bias against the L1/L2 clocks that changes with the illumination by the Sun
(inter-frequency clock bias, IFCB). At BRUX, KIRU and WTZR on 2026-10-13 it changed by 2 to 12 cm within
some hours, against at most 1 cm for the other GPS satellites
([measurement](../../studies/ppp_ar_convergence/results/l5_bias.txt), given there for the ionosphere-free combination, 1.26 times as much). The Wuhan products
contain it as a phase bias every 15 minutes, which is applied epoch by epoch; at most 2 cm remain. Other
products give one value per day. With those, `ifcb="exclude"` leaves these observations out, and `ifcb="estimate"`
lets the bias vary (`ifcb_noise`) and does not fix the ambiguity.

## Options

The fields of `UCPPPConfig` with their defaults:

| field | default | meaning |
|---|---|---|
| `systems` | `"GE"` | constellations: G, E, C (BeiDou-3; BeiDou-2 with `beidou2=True`), J; GLONASS is not supported |
| `mode` | `"kinematic"` | or `"static"` (`ppp_uc_auto` and the command line default to static) |
| `elevation_mask`, `interval` | 7.0, None | degrees; decimation [s] |
| `frequencies` | 3 | 2 or 3 per constellation; 1: see below |
| `bands` | {} | bands per constellation, default G 1/2/5, E 1/5/7, C 2/6/5, J 1/2/5; the first two define the clock and must be present |
| `exclude_satellites` | () | satellites not to use |
| `code_sigma`, `phase_sigma` | 0.30, 0.003 | metres; multiplied by √(1 + 1/sin²E) for the elevation E |
| `code_factor`, `phase_factor` | C: 1.5 / 1.5 | extra factors per constellation |
| `kinematic_noise` | None | position random walk [m/√s]; None = new position at every epoch |
| `zwd_noise`, `isb_noise` | 1e-4, 1e-3 | m/√s |
| `estimate_gradients`, `gradient_sigma`, `gradient_noise` | False, 5e-4, 1e-5 | estimate horizontal troposphere gradients (command line `--gradients`); their initial sigma [m] and random walk [m/√s] |
| `iono_sigma`, `iono_noise` | 30.0, 2e-2 | initial sigma of a slant delay without a map [m], its random walk [m/√s] |
| `iono_noise_mapping` | False | scale that random walk with the mapping function of the ionosphere |
| `rcv_bias_sigma` | 30.0 | initial sigma of the receiver code biases [m] |
| `code_weighting` | `"elevation"` | relative code weights: `"elevation"`, `"signal"`, `"snr"` or `"adaptive"`, see `positioning.weighting` |
| `ifcb`, `ifcb_noise` | `"ignore"`, 3e-4 | L5 phase of GPS Block IIF (above); random walk of the bias [m/√s] |
| `map_sigma_tecu`, `use_map_rms`, `map_every_epoch` | 3.0, True, False | ionosphere constraint (above) |
| `solid_tides`, `pole_tide`, `ocean_loading`, `windup`, `satellite_antenna`, `receiver_antenna` | True | model switches (`ocean_loading` needs `blq`) |
| `ambiguity_resolution` | True | resolve the integer ambiguities |
| `ar` | `ARConfig(min_arc_time=120)` | thresholds of the ambiguity resolution |
| `fix_final` | False | static mode: resolve the ambiguities of all satellites together at the end, `final_xyz` is the fixed position |
| `repair_clock_jumps`, `slip`, `outlier_sigma`, `phase_floor`, `code_floor` | as in `PPPConfig` | quality control |

What the solution holds besides the usual fields: `info["frequencies"]`
(bands per constellation), `info["signals"]` (phase signals per
constellation), `info["ionosphere_map"]`, `info["ambiguity_resolution"]`
(fixed epochs, fix rate, ambiguity groups), `info["float_xyz"]`,
`info["float_sigma"]`, `extra["fixed"]`, `extra["n_fixed"]`,
`extra["ratio"]`, `extra["held"]`, `extra["misfit"]` (mean squared distance of
the float ambiguities from the integers in units of their variances),
`extra["ztd"]`, `residuals`.

## One frequency

Simple receivers observe L1 and E1 only. `frequencies=1` (class method `UCPPPConfig.single`, `--frequencies 1`)
processes them:

```python
one = pipeline.ppp_uc_auto("WTZR", day, systems="GE", frequencies=1, obs=obs.select(interval=300), downloader=dl)
one.info["frequencies"], one.info["ionosphere_map"]            # {"G": ("1",), "E": ("1",)}, True
```

```
pygnsslab ppp-uc rover.rnx --systems GE --frequencies 1 --mode static
```

The ionosphere cannot be eliminated. It is taken from the global map of the day (downloaded
automatically), and the difference to the map is estimated for every satellite (`map_correlation_time`)
together with an offset of the vertical electron content that they share (`map_offset_sigma`,
`map_offset_noise`): the delay has opposite signs in code and phase, so that the data correct the
map. Without a map (`ppp_uc_files(..., ionex=None)`) the same is done from code and phase alone.
Ambiguities are not resolved.

Accuracy against the coordinates of CODE, eight stations on two days that were not used to choose the settings,
L1 and E1 only (RMS, east / north / up [mm]):

| session | with the map | without | code alone, with the map |
|---|---:|---:|---:|
| static, 24 h | 24 / 25 / 61 | 24 / 26 / 94 | |
| static, 3 h | 41 / 31 / 66 | 45 / 33 / 106 | |
| static, 1 h | 134 / 60 / 107 | 111 / 58 / 97 | |
| moving, every epoch after one hour | 59 / 60 / 131 | 86 / 91 / 237 | 468 / 613 / 1501 |

Five low-cost receivers with patch antennas (u-blox ZED-F9P, GPS L1 only, two days): 74 / 76 / 138 mm after
24 hours, 168 / 111 / 222 mm after 3 hours, 264 / 279 / 479 mm as if moving, against 0.5 / 0.7 / 1.6 m with the code
alone.

For comparison: with two frequencies static days are good to some millimetres. Errors of the code that depend on
the direction do not average out and limit whole days to some centimetres
([study](../../studies/single_frequency/README.md)).

## Signals

Ambiguities can be fixed only between satellites that share the receiver
biases, that is between satellites tracked with the same code and phase
signals. Receivers often track a band in several ways (GPS L2 with `W` for
every satellite and `L` or `S` for the modernised ones; Galileo E1 with `C`
or `X`); chosen per satellite, the satellites fall into several groups that
are each too small. `pipeline.ppp_uc_files` and `ppp_uc_auto` therefore keep
one signal per band and constellation, the one with the most observations
(`positioning.network.common_signals` and `restrict_signals`;
`uniform_signals=False` turns this off). The groups used are listed in
`info["ambiguity_resolution"]["groups"]`, e.g. `G:L1C G:L2W G:L5Q E:L1C E:L5Q
E:L7Q`.

## When to use which engine

The uncombined engine is the newer and slower one, and in our tests it does
not converge faster than the ionosphere-free one (study in
[studies/po_valley_rtk_ppp](../../studies/po_valley_rtk_ppp/README.md), 36
two-hour kinematic cold starts of an EPN station, Wuhan products, measured with
`iono_noise=0.004`, the default of that time):

| solution | time to first fix, median | converged (5 cm H, 10 cm U), median / 90 % | H / U RMS after convergence |
|---|---|---|---|
| PPP-AR, ionosphere-free (`ppp`) | 8.8 min | 8.8 / 14.0 min | 0.7 / 1.7 cm |
| uncombined, 2 frequencies | 12.8 min | 13.5 / 17.8 min | 1.0 / 2.6 cm |
| uncombined, 3 frequencies | 15.3 min | 15.3 / 21.3 min | 1.0 / 2.5 cm |
| uncombined, 3 frequencies + GIM | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 cm |

The global map (2-5 TECU, i.e. 30-80 cm of delay on L1) is far too coarse
to help ambiguity resolution, and GPS L5 slowed the convergence. In the car
drive of the README (forward filter, 1 Hz, Wuhan products, GPS+Galileo+BeiDou-3)
the uncombined engine fixes 4 % of the epochs, the ionosphere-free one 13 %
without and 43 % with its smoother (`python examples/kinematic_zenodo.py
--no-ppp --uc`).

Use `ppp` for positions. Use `ppp_uc` to study the frequencies and the
ionosphere: it estimates the slant delays (`ppp_uc` keeps them in the
filter state), takes a third frequency, and is the starting point for
precise ionosphere corrections (PPP-RTK), which is where an uncombined
engine pays off.

## Command line

```
pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare                # static, 3 frequencies, Wuhan products
pygnsslab ppp-uc WTZR --date 2024-04-09 --mode kinematic --gim --start 2024-04-09T06:00:00 --end 2024-04-09T07:59:30 --compare
pygnsslab ppp-uc WTZR --date 2024-04-09 --frequencies 2 --bands G12 E15 --float
pygnsslab ppp-uc rover.rnx --mode kinematic --systems GEC --out uc.csv --plot uc.png
pygnsslab ppp-uc rover.rnx --sp3 a.sp3 --clk a.clk --bias a.bia --antex igs20.atx --ionex gim.inx
```

Options beyond those of `pygnsslab ppp`: `--frequencies 1|2|3`, `--bands`
(constellation letter followed by the band digits, e.g. `G125 E157 C265`),
`--float`, `--min-arc` (seconds before an arc is used for fixing), `--gim`
(CODE map of the day) or `--ionex FILE`, `--map-sigma` (TECU),
`--map-every-epoch`, `--any-signal` (no restriction to one signal per band),
`--start` / `--end` (a cold start inside a file). The output names the
products, bands, whether a map was used and the ambiguity groups:

```
products: WUM MGX RAP   constellations: GE   bands: G:125 E:157   ionosphere map: no
ambiguity groups: G:L1C G:L2W G:L5Q E:L1C E:L5Q E:L7Q
PPP-UC-STATIC solution: 2880 of 2880 epochs solved
  ...
  ambiguity resolution: 2843 epochs fixed (98.7 %), final position float
  difference to reference: E      2.4  N     -1.6  U      1.8 mm  (3D 3.4 mm)
```

Things to keep in mind:

* In static mode, unless `fix_final` is set, `final_xyz` is the **float** state after the last epoch
  (the ionosphere-free engine fixes all arcs of the session together; this
  one does not). The fixed positions are the epoch-wise ones in `xyz` where
  `extra["fixed"]` is True. The 24-hour static WTZR solution above is 3.5 mm
  off, against 1.4 mm with `ppp --ar`.
* There is no smoother, so a kinematic solution is a forward (real-time
  like) solution throughout.
* Tropospheric gradients are not estimated by default. For sessions of many hours
  `estimate_gradients=True` (`--gradients`) is worth it. Gradients and ocean loading
  together improved, at eight stations on 2026-11-16, the north component of the
  static epochs from 4.0 to 2.5 mm RMS and that of the final position from 2.3 to
  1.2 mm (both due to the gradients), and the kinematic height from 36 to 30 mm; the
  height of the final static position (6 mm) did not improve. In one-hour static
  sessions the first fix comes later with gradients (median 18 instead of 15
  minutes), so they are better left off there. (Measured with `iono_noise=0.004`.)
* `iono_noise` must allow the change of the slant delays between two epochs. If it is
  too small, the height is wrong: with 0.004 (the default of earlier versions) and one
  epoch every five minutes by 4 cm.
* GLONASS is not processed (frequency division: no common ambiguity
  groups); BeiDou-2 only with `beidou2=True`.
* A full day at 30 s with two constellations on three frequencies takes
  about a minute.
