# Precise point positioning

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io
from pygnsslab.download import Downloader
from pygnsslab.orbits.precise import PreciseEphemeris

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
products = dl.ppp_products(day, ac="COD")
pre = PreciseEphemeris(io.read_sp3(*products["sp3"]), io.read_rinex_clk(products["clk"]))
atx, bias, erp = io.read_antex(products["antex"]), io.read_bias(products["bias"]), io.read_erp(products["erp"])
gpt_file = dl.gpt_grid()
snx = io.read_sinex(dl.sinex(day))                 # coordinates to compare with
```
:::

The shortest way:

```python
from pygnsslab import pipeline
from pygnsslab.positioning.ppp import PPPConfig

sol = pipeline.ppp_auto("WTZR", "2024-04-09", systems="GE", downloader=dl)
sol.final_xyz, sol.final_cov                   # static estimate after the last epoch
```

With your own files, or to control each input:

```python
from pygnsslab.models.gpt import GPT2w
from pygnsslab.positioning.ppp import ppp

cfg = PPPConfig(systems="GE", mode="kinematic", elevation_mask=10.0)
kin = ppp(obs, pre, antex=atx, bias=bias, erp=erp, config=cfg, troposphere=GPT2w.read(gpt_file))
enu = kin.enu(snx.coordinates("WTZR"))         # east, north, up per epoch [m]
kin.extra["ztd"]                               # zenith total delay per epoch [m]
kin.residuals["phase"]                         # (n_epochs, n_sats) post-fit residuals [m]
kin.write_csv("/tmp/wtzr_kinematic.csv")
```

## What is estimated

| parameter | static | kinematic |
|---|---|---|
| position | constant | new at every epoch (or random walk with `kinematic_noise`) |
| receiver clock | white noise | white noise |
| inter-system biases | random walk | random walk |
| zenith wet delay | random walk (`zwd_noise`) | random walk |
| troposphere gradients | yes (`estimate_gradients`) | no |
| ambiguities | one per satellite arc, float (integers resolved afterwards with `ambiguity_resolution`, see [integer ambiguities](ppp-ambiguities.md)) | same |

After the forward filter a Rauch-Tung-Striebel smoother can run backwards
(`smoothing`; default in kinematic mode). In static mode `final_xyz` is the
forward estimate after the last epoch; the per-epoch `xyz` series shows the
convergence unless smoothing is switched on.

## What is modelled

Precise orbits and clocks; satellite antenna offsets and variations with the
nominal yaw attitude (or the attitude quaternions of the product line, an
ORBEX file passed as `attitude`); receiver antenna offsets and variations (type-mean
ANTEX calibration) and the antenna height from the RINEX header; phase
wind-up; relativistic clock and Shapiro delays; the Sagnac effect;
hydrostatic troposphere and mapping functions from the chosen troposphere
model (VMF3 with a priori gradients — the default —, GPT3, GPT2w with VMF1
or Niell with a standard atmosphere; see [Troposphere models](../troposphere.md)
and [Corrections](ppp-corrections.md)); solid Earth tides; pole tide;
ocean tide loading; satellite code and phase biases.

Without an ANTEX file the solution is biased by decimetres; without ERP the
pole tide (up to about 2 cm) is skipped.

## Options

The fields of `PPPConfig` with their defaults:

| field | default | meaning |
|---|---|---|
| `systems` | `"G"` | constellations to use |
| `mode` | `"static"` | or `"kinematic"` |
| `elevation_mask` | 7.0 | degrees |
| `interval` | None | decimate the observations [s] |
| `bands` | {} | band pair per constellation, e.g. `{"E": ("1", "7")}` |
| `exclude_satellites` | () | satellites not to use, e.g. `("C05",)` |
| `beidou2` | False | also use BeiDou-2; only BeiDou-3 by default (see [BeiDou-2 in PPP](../beidou.md)) |
| `beidou2_isb` | True | with `beidou2`: own inter-system bias for BeiDou-2 (clock group `"C2"`) |
| `beidou2_code_correction` | True | with `beidou2`: Wanninger & Beer correction of the BeiDou-2 IGSO/MEO code |
| `beidou2_ar` | False | with `beidou2`: also fix the BeiDou-2 ambiguities |
| `exclude_geo` | False | leave out the geostationary satellites (BeiDou-2 and BeiDou-3) |
| `code_sigma`, `phase_sigma` | 0.30, 0.003 | metres, per frequency; multiplied by √(1 + 1/sin²E) for the elevation E |
| `code_factor`, `phase_factor` | R: 5 / 1.5, C: 1.5 / 1.5 | extra factors per constellation |
| `code_weighting` | `"elevation"` | relative code weights: `"elevation"`, `"signal"` (also the usual quality of each signal), `"snr"` or `"adaptive"` (also the code errors observed in the code-minus-carrier combination), see `positioning.weighting` |
| `kinematic_noise` | None | position random walk [m/√s]; None = no dynamics |
| `zwd_noise` | 1e-4 | m/√s |
| `estimate_gradients` | None | None = in static mode. For smoothed kinematic positions of whole days, gradients and `zwd_noise=5e-5` gave 8 % smaller errors; on a short drive they did harm ([study](../../studies/kinematic_troposphere/README.md)) |
| `smoothing` | None | None = in kinematic mode |
| `solid_tides`, `pole_tide`, `ocean_loading`, `windup`, `satellite_antenna`, `receiver_antenna` | True | model switches |
| `exclude_eclipsed` | False | drop satellites in the Earth's shadow |
| `repair_clock_jumps` | True | millisecond jumps on code or phase only |
| `slip` | `SlipConfig()` | cycle slip thresholds. If a file has a short interval and you process only some of its epochs, slips are searched in these epochs only; `SlipConfig(full_rate=True)` (`--set slip.full_rate=true`) searches all epochs before the data are thinned ([study](../../studies/cycle_slips/README.md#searching-before-thinning)). How slips are found: [below](#cycle-slips-in-a-disturbed-ionosphere) |
| `outlier_sigma`, `phase_floor`, `code_floor` | 4.0, 0.03, 3.0 | post-fit residual test |
| `ambiguity_resolution` | False | resolve the integer ambiguities ([PPP with integer ambiguities](ppp-ambiguities.md)) |
| `ar` | `ARConfig()` | thresholds of the ambiguity resolution |

## How accurate is a static position?

The filter takes the errors of all epochs as independent. In reality reflections stay for minutes, and the errors of the troposphere, the orbits and the clocks for hours. Therefore
the formal standard deviation (`final_cov`) of a day is several times too small. Static solutions have a second, realistic value:

```python
sol.realistic_sigma()          # standard deviations in east, north and up [m]
sol.realistic_cov              # covariance matrix, Earth-fixed [m^2]
```

`summary()` prints both. The realistic covariance is that of the filter, multiplied by the number of epochs in 150 s, plus slow errors of 2.1, 3.4 and 6.4 mm (east, north, up) that lose half of
their variance in 11 hours (`positioning.realistic.ErrorModel`). With GPS and Galileo, at 45 station-days that were not used to find these numbers, the errors were:

| session | errors, RMS E / N / U [mm] | errors / formal sigma | errors / realistic sigma | within 2 realistic sigma |
|---|---:|---:|---:|---:|
| 1 h, integers | 3.0 / 3.5 / 12.1 | 2.6 / 2.8 / 2.4 | 0.91 / 0.80 / 0.91 | 96 / 98 / 97 % |
| 4 h, integers | 2.2 / 2.3 / 7.1 | 4.0 / 3.9 / 3.2 | 1.01 / 0.72 / 0.94 | 94 / 99 / 96 % |
| 24 h, integers | 1.2 / 1.5 / 3.0 | 5.6 / 6.3 / 3.2 | 0.95 / 0.74 / 0.72 | 98 / 98 / 96 % |
| 1 h, float | 22.2 / 8.7 / 20.6 | 1.7 / 1.5 / 1.6 | 0.77 / 0.64 / 0.71 | 98 / 99 / 98 % |
| 24 h, float | 1.9 / 1.4 / 3.1 | 3.7 / 5.4 / 3.0 | 1.17 / 0.70 / 0.73 | 89 / 98 / 98 % |

* The position is the same as before. Only the statement about its accuracy is new.
* The numbers hold for the engine `ppp` with precise products, sessions of 1 to 24 hours and permanent stations with good antennas. A simple antenna or a place between houses has larger errors.
* With four constellations and the products of Wuhan the east component of whole days is too optimistic: only 74 % of the errors are within two standard deviations.
* The uncombined engine gives no realistic value. The same model was tried and did not fit: the errors of 4 hours were 1.6 to 1.9 times as large as it said.
* A part of the north error is not random: static positions are on average 0.6 to 1.6 mm too far north. A good part of it is the second-order effect of the ionosphere, which is not corrected by default (`--second-order`, see above).

Study: [static_sigma](../../studies/static_sigma/README.md). Theory: [section 4.8](../../theory/04-least-squares.md).

## Cycle slips in a disturbed ionosphere

The difference of the two phases of a satellite shows a slip as long as the ionosphere is calmer than a cycle. During geomagnetic storms and in
the evenings near the equator it changes by decimetres in 30 seconds. Then small slips stay unseen, and the ionosphere itself is taken for slips.

PPP does better because it knows the orbits and the satellite clocks: it removes distance and clocks from the ionosphere-free phase, on which the
ionosphere has no effect (to the first order), and looks for jumps of what remains. This detector, `ionosphere-free`, needs no known position, works for moving receivers as well,
and is the default of both PPP engines (`SlipConfig(detector="auto")`). `sol.info["slip_detector"]` tells which one was used. The former one can still be chosen:

```python
from pygnsslab import pipeline
from pygnsslab.positioning.ppp import PPPConfig
from pygnsslab.preprocess.cycle_slip import SlipConfig

config = PPPConfig(systems="E", mode="kinematic", ambiguity_resolution=True)
sol = pipeline.ppp_auto("KIRU", "2024-10-11", config=config, ac="COD")
config.slip = SlipConfig(detector="geometry-free")
former = pipeline.ppp_auto("KIRU", "2024-10-11", config=config, ac="COD")
```

```bash
pygnsslab ppp KIRU --date 2024-10-11 --systems E --mode kinematic --ar --ac COD --set slip.detector=geometry-free
```

On 26 station-days with geomagnetic storms or near the equator it found 597 of 602 slips with one false alarm. The detector `geometry-free` found 472 and took the ionosphere for a slip 11315 times
([study](../../studies/cycle_slips/README.md#geomagnetic-storms)). What this means for the position depends on the number of satellites, because the filter notices many slips itself:

| as if moving, RMS up [mm] | geometry-free | ionosphere-free |
|---|---:|---:|
| GPS + Galileo | 23.5 | 20.7 |
| Galileo | 29.4 | 24.2 |
| GPS | 53.5 | 28.6 |
| uncombined, GPS + Galileo | 54.5 | 39.0 |
| uncombined, Galileo | 96.7 | 64.9 |

Daily static positions do not change, and in middle latitudes the kinematic ones differ by some tenths of a millimetre.

* It needs precise orbits and clocks. Baselines, the ROTI, the quality check and PPP with broadcast ephemerides use the detector `geometry-free`. Data with one frequency have a test of their own.
* The computation of a day with 30-second data takes about ten seconds longer than with the former detector.
* If you thin the data to some minutes, set `full_rate=True`, so that all epochs of the file are searched. With one epoch every five minutes the kinematic
  positions were then as good as with all epochs (24 mm RMS in the height).
