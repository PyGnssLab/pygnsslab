# Troposphere models: VMF3, GRAD, GPT3, GPT2w, Niell

This page explains how pygnsslab models the tropospheric delay, what each
of the five available models is, where their data come from, how they are
interpolated, how to choose one, and how much the choice matters on real
data. It applies to all engines that use a troposphere model: PPP
(`positioning.ppp`), uncombined PPP (`positioning.ppp_uc`), relative
positioning (`positioning.relative`) and network RTK
(`positioning.network`). Single point positioning keeps its simple
Saastamoinen model.

Contents

1. [Summary](#1-summary)
2. [The delay model](#2-the-delay-model)
3. [The five models](#3-the-five-models)
4. [VMF3 products of TU Wien](#4-vmf3-products-of-tu-wien)
5. [How the models are evaluated](#5-how-the-models-are-evaluated)
6. [Using the models](#6-using-the-models)
7. [Which model to use](#7-which-model-to-use)
8. [Validation](#8-validation)
9. [Limitations](#9-limitations)
10. [References](#10-references)

## 1. Summary

* New models: **VMF3** (Vienna Mapping Functions 3, from the ECMWF numerical
  weather model, every 6 hours) with the **GRAD** a priori horizontal
  gradients, grid-wise (any receiver) or site-wise (the station list of TU
  Wien), and the empirical **GPT3** (VMF3 mapping and empirical gradients,
  no daily files). GPT2w + VMF1 and the standard atmosphere + Niell remain.
* One switch everywhere: `troposphere="vmf3" | "vmf3-site" | "gpt3" |
  "gpt2w" | "niell"` in `ppp_auto`, `ppp_uc_auto`, `relative_auto`,
  `network_rtk_auto` and `--troposphere` on the command line;
  `pipeline.troposphere_model(...)` returns the model object for the
  lower-level functions (their `gpt` argument).
* **The default is now `"vmf3"`** (it was GPT2w + VMF1 up to version 0.3;
  pass `troposphere="gpt2w"` to reproduce earlier results). VMF3 needs the
  files of the day, which TU Wien publishes on the evening of the
  following day; when they are missing (data of today or yesterday, no
  network) GPT3 is used with a warning, and the solution's
  `info["troposphere"]` says which model was used.
* What it brings (section 8): the a priori zenith total delay of VMF3 is
  **12-15 mm** RMS from the CODE final estimates at ~300 stations, against
  **40-42 mm** for GPT3/GPT2w and **100-130 mm** for the standard
  atmosphere. In daily static PPP (158 station-days) the **height** error
  drops from **5.3 to 3.9 mm** RMS with a 3° elevation mask and from 4.6 to
  3.8 mm with 7°, and the estimated zenith delay agrees better with CODE
  (6.5 instead of 10.0 mm RMS). Horizontal static positions do not change.
  In kinematic PPP the gain is about 1 mm, mostly from the a priori
  gradients; on the 50-minute car drive it is below 2 mm.

## 2. The delay model

The slant tropospheric delay of a satellite at elevation `e` and azimuth
`a` is modelled as

```
T(e, a) = mh(e) · ZHD + mw(e) · ZWD
        + mgh(e) · (Gn_h cos a + Ge_h sin a)          a priori gradients (VMF3/GPT3)
        + mgw(e) · (Gn_w cos a + Ge_w sin a)
```

* `ZHD`, `ZWD`: zenith hydrostatic and wet delays at the receiver;
* `mh`, `mw`: hydrostatic and wet mapping functions (continued fractions
  of Marini 1972 with coefficients `a`, `b`, `c`; VMF1, VMF3, Niell);
* `mgh`, `mgw`: gradient mapping function of Chen & Herring (1997),
  `1 / (sin e · tan e + C)` with `C = 0.0031` (hydrostatic) and
  `C = 0.0007` (wet), the values the GRAD and GPT3 gradients are made for;
* `Gn`, `Ge`: north and east horizontal gradients.

The engines take `mh · ZHD` and the a priori gradient term as known and
estimate the wet part on top of it:

| engine | estimated | a priori used |
|---|---|---|
| `ppp` static | ZWD (random walk) + two gradients (random walk, `C = 0.0032`) | `mh·ZHD`, gradients, ZWD as start value |
| `ppp` kinematic | ZWD (gradients only with `estimate_gradients=True`) | same |
| `ppp_uc` | ZWD (gradients only with `estimate_gradients=True`) | same |
| `relative` | rover-minus-base ZWD for long baselines, else nothing | the full model `mh·ZHD + mw·ZWD + gradients` at both ends |
| `network` | between-station ZWD | full model at the stations and the virtual station |

The estimated gradients of static PPP are therefore corrections to the
a priori gradients; `extra["ztd"]` is always `ZHD + ZWD` of the solution
(without gradients), as in the SINEX_TRO products.

All models are objects with the same method

```
model.delay(t, lat, lon, h_ell, elevation, azimuth=None) -> TroposphereDelay(zhd, zwd, mh, mw, gradient)
```

(`models.troposphere.model_delay(model, ...)` also accepts `None` for the
Niell model). Any object with this method can be given to the engines, e.g.
a model of your own built from a local numerical weather model.

## 3. The five models

| name | ZHD | ZWD (start value) | mapping functions | gradients | needs |
|---|---|---|---|---|---|
| `vmf3` | ray-traced ECMWF (grid), moved to the receiver height | ECMWF (grid) | VMF3: `a` from ECMWF every 6 h, empirical `b`, `c` | GRAD (ECMWF, every 6 h) | 4-5 grid files per day (5.5 MB each at 1°), orography file |
| `vmf3-site` | ECMWF at the station | ECMWF at the station | VMF3 at the station | GRAD at the station | one daily file (0.3 MB), `gnss.ell`; grid for other receivers |
| `gpt3` | Saastamoinen with GPT3 pressure | Askne & Nordius with GPT3 humidity | VMF3 with empirical `a` (GPT3) | GPT3 (empirical, seasonal) | `gpt3_5.grd` (1 MB, once) |
| `gpt2w` | Saastamoinen with GPT2w pressure | Askne & Nordius with GPT2w humidity | VMF1 with empirical `a` (GPT2w) | none | `gpt2_5w.grd` (0.8 MB, once) |
| `niell` | Saastamoinen, standard atmosphere | not used (engine default 0.10 m) | Niell (1996) | none | nothing |

"Empirical" means mean values plus annual and semi-annual terms fitted to
ten years of weather model data: the model knows the climate of a place,
not the weather of the day. VMF3 knows the weather of the day.

**VMF3 compared with VMF1.** Both have the same form. In VMF1 only the
`a` coefficients come from the weather model and `b`, `c` are fixed
(`bh = 0.0029`, `ch` depending on latitude and season); VMF3 uses `b`, `c`
from a spherical harmonic expansion (degree 12) with seasonal terms, fitted
to ray-traced delays at many elevations, and its `a` are determined from
ray-traces in eight azimuths at 3° elevation. The improvement matters below
about 10° elevation (Landskron & Böhm 2018).

**GPT3 compared with GPT2w.** GPT3 is GPT2w with the `a` coefficients
belonging to VMF3 instead of VMF1 and with empirical gradients added. Note
a difference in the time argument: GPT3 uses the day of the year
(`doy/365.25`), GPT2w the days since J2000; both follow the reference codes.

## 4. VMF3 products of TU Wien

The VMF Data Server of TU Wien (<https://vmf.geo.tuwien.ac.at>) publishes,
free of charge (operational products under CC BY 4.0; cite the server and
acknowledge the ECMWF, see its terms of use):

| product | file | content | `Downloader` |
|---|---|---|---|
| grid VMF3 + GRAD | `trop_products/GRID/1x1/V3GR/V3GR_OP/YYYY/V3GR_YYYYMMDD.Hhh` | `lat lon ah aw zhd zwd Gn_h Ge_h Gn_w Ge_w` (gradients in mm) | `vmf3_grid(epoch)`, `vmf3_grids(start, end)` |
| grid VMF3 | `.../VMF3/VMF3_OP/...` | `lat lon ah aw zhd zwd` | `vmf3_grid(..., product="VMF3")` |
| grid GRAD | `.../GRAD/GRAD_OP/...` | `lat lon Gn_h Ge_h Gn_w Ge_w` | `vmf3_grid(..., product="GRAD")` |
| site-wise VMF3 + GRAD | `trop_products/GNSS/V3GR/V3GR_OP/daily/YYYY/YYYYDDD.v3gr_g` | `name mjd ah aw zhd zwd p T e Gn_h Ge_h Gn_w Ge_w` | `vmf3_sites(date)` |
| site-wise VMF3 | `.../VMF3/VMF3_OP/daily/YYYY/YYYYDDD.vmf3_g` | the same without gradients | `vmf3_sites(date, product="VMF3")` |
| grid heights | `station_coord_files/orography_ell_1x1` (`_5x5`) | ellipsoidal heights of the grid points | `vmf3_orography(1)` |
| station list | `station_coord_files/gnss.ell` | `name lat lon h_ell` of the site-wise stations (about 620) | `vmf3_stations()` |
| GPT3 grid | `codes/gpt3_5.grd`, `codes/gpt3_1.grd` (29 MB) | empirical model | `gpt_grid(5, "gpt3")` |

Epochs are 00, 06, 12 and 18 UT. The grids exist at 1°x1° and 5°x5°
(`resolution=5`); the 1° grid is the default because the zenith delays vary
on that scale near mountains and coasts.

Versions: `OP` (operational ECMWF analysis, from 2008, available at about
18 UT for the previous day; the default), `EI` (ERA-Interim reanalysis,
from 1980, published in blocks with a delay) and `FC` (forecast, real time;
recent forecast files are password protected and are not downloaded here).

The grid zenith delays refer to the height of the grid points, the grid
`a` coefficients to zero height; the site-wise values are valid at the
station coordinates of `gnss.ell`.

## 5. How the models are evaluated

**Grid (`VMF3Grid`)** follows `vmf3_grid.m` and `grad_grid.m` of TU Wien:

1. the four grid points around the receiver are found (nearest point and
   its neighbours towards the receiver, longitude wrapping at 0°/360°);
2. `ah`, `aw`, `zhd`, `zwd` (and the gradients) of each point are
   interpolated linearly in time between the two six-hourly files around
   the epoch;
3. the zenith delays of each point are moved from the grid height `H` to
   the receiver height `h` (Kouba 2008): the ZHD through the pressure,
   `p = ZHD / 0.0022768 · (1 − 0.00266 cos 2φ − 0.28e-6 H)`, lifted with
   `p · (1 − 2.26e-5 (h − H))^5.225` and converted back to a ZHD at `h`;
   the ZWD with `exp(−(h − H) / 2000 m)`;
4. the mapping factors are computed at each grid point (`b`, `c` of the
   grid point, the Niell height correction for the receiver height because
   the grid `a` refer to zero height);
5. zenith delays, mapping factors and gradients are interpolated bilinearly
   to the receiver.

Moving receivers are handled naturally (each epoch finds its own grid
points). Regional extracts of the grids (any rectangle) can be read as
well. An epoch outside the loaded files raises an error naming the files
needed: load the file at or before the first epoch and the one at or after
the last epoch (`Downloader.vmf3_grids(start, end)` does this; a full day
needs the 00 UT file of the next day).

**Site-wise (`VMF3Sites`)**: the receiver is matched with the nearest
station of `gnss.ell` within `max_distance` (2 km). Its values are
interpolated in time, moved to the receiver height in the same way if the
heights differ, and the VMF3 mapping is computed with the station's `a`
coefficients without a height correction (`vmf3.m`). Receivers without a
station nearby, such as the rover of a kinematic survey, use the
`fallback` model (the grid in `troposphere="vmf3-site"`); `model.used`
counts the epochs per station and for the fallback.

**GPT3 (`GPT3`)** follows `gpt3_5.m` / `gpt3_1.m`: bilinear interpolation
of the seasonal model at the four surrounding grid points, pressure and
temperature reduced to the receiver height; `delay()` adds Saastamoinen
ZHD, Askne & Nordius ZWD, VMF3 with height correction and the empirical
gradients. `GPT2w.read()` recognises a GPT3 grid by its 64 columns and
returns a `GPT3` model.

**Checks of the implementation.** The empirical `b`, `c` coefficients
(91 x 5 values for each of `bh`, `bw`, `ch`, `cw`, cosine and sine terms)
were transcribed from `vmf3.m`; the mapping functions agree with a literal
transcription of `vmf3.m` to 2e-14 for 200 random places, times and
elevations. GPT3 reproduces the published verification series of TU Wien
(`codes/Verification/gpt3_5_fast_series.txt`, station GRAZ, 41 epochs) to
the printed digits for all 13 quantities; GPT2w still reproduces its own
series. Grid- and site-wise VMF3 agree to 1-4 mm in ZHD and a few mm in
ZWD at stations in moderate terrain (more on isolated mountains such as Mauna
Kea, where the 1° grid cannot represent the terrain); `tests/test_vmf3.py`
checks these properties on regional extracts of real files.

## 6. Using the models

### With downloads

```python
from pygnsslab import pipeline

sol = pipeline.ppp_auto("WTZR", "2025-11-27", systems="GE", troposphere="vmf3")
sol.info["troposphere"]          # 'VMF3 grid 1x1 + GRAD gradients'

sol = pipeline.ppp_auto("WTZR", "2025-11-27", troposphere="vmf3-site")
sol.info["troposphere"]          # 'VMF3 site-wise + GRAD gradients (fallback: VMF3 grid 1x1 + GRAD gradients)'

rel = pipeline.relative_auto("JOZE", "BOGO", "2025-11-27", troposphere="vmf3")
```

`pipeline.troposphere_model` gives the model object, e.g. to reuse it or
to pass it to the low-level engines:

```python
from pygnsslab.positioning.ppp import ppp

tropo = pipeline.troposphere_model("vmf3", "2025-11-27")             # whole day + next 00 UT
tropo = pipeline.troposphere_model("vmf3", start="2025-11-27T08:00", end="2025-11-27T09:00")
tropo = pipeline.troposphere_model("vmf3", "2025-11-27", resolution=5, gradients=False)
tropo = pipeline.troposphere_model("gpt3")
kin = ppp(obs, eph, antex, bias, erp, config=cfg, troposphere=tropo)
```

The model objects may also be given as `troposphere=` to the `*_auto`
functions.

### With your own files

```python
from pygnsslab.models.vmf3 import VMF3Grid, VMF3Sites
from pygnsslab.models.gpt import GPT3

grid = VMF3Grid.read(["V3GR_20251127.H00", "V3GR_20251127.H06", "V3GR_20251127.H12",
                      "V3GR_20251127.H18", "V3GR_20251128.H00"], "orography_ell_1x1")
# VMF3 files and separate GRAD files can be combined:
grid = VMF3Grid.read(vmf3_files, "orography_ell_1x1", gradient_paths=grad_files)
sites = VMF3Sites.read(["2025331.v3gr_g", "2025332.v3gr_g"], "gnss.ell", fallback=grid)
gpt3 = GPT3.read("gpt3_5.grd")

d = grid.delay(t, lat, lon, h_ell, elevations, azimuths)   # radians, metres
d.zhd, d.zwd, d.mh, d.mw, d.gradient, d.total
```

Readers for single files: `read_vmf3_grid`, `read_vmf3_sites`,
`read_orography`, `read_station_ell` (all in `pygnsslab.models.vmf3`,
gzip-compressed files are accepted).

### Command line

```
pygnsslab ppp WTZR --date 2025-11-27 --troposphere vmf3 --compare
pygnsslab ppp WTZR --date 2025-11-27 --troposphere vmf3-site --compare
pygnsslab ppp rover.rnx --mode kinematic --troposphere gpt3 --no-tropo-gradients
pygnsslab ppp rover.rnx --sp3 a.sp3 --clk a.clk --antex igs20.atx \
    --vmf3 V3GR_20251127.H06 V3GR_20251127.H12 --orography orography_ell_1x1
pygnsslab relative rover.rnx base.rnx --troposphere vmf3 --mode kinematic
pygnsslab ppp-uc WTZR --date 2025-11-27 --troposphere vmf3
pygnsslab nrtk MOPS --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --troposphere vmf3
```

Options (same for `ppp`, `ppp-uc`, `relative`, `nrtk`):

| option | meaning |
|---|---|
| `--troposphere vmf3\|vmf3-site\|gpt3\|gpt2w\|niell` | model to download and use (default `vmf3`, GPT3 when the files of the day are not published yet) |
| `--vmf3 FILE ...` | use these VMF3 files: grid files (`V3GR_*`, `VMF3_*`, `GRAD_*`) and/or site-wise files (`*.v3gr_g`, `*.vmf3_g`) |
| `--orography FILE` | grid heights for `--vmf3` grids (downloaded if omitted) |
| `--vmf3-stations FILE` | `gnss.ell` for site-wise files (downloaded if omitted) |
| `--gpt FILE` | a GPT2w or GPT3 grid file |
| `--no-tropo-gradients` | do not apply the a priori gradients of VMF3/GPT3 |

The first output line names the model in use (`troposphere: ...`).

## 7. Which model to use

* **Post-processing of data older than about one day: `vmf3` (the default).** It is the
  best a priori model for every receiver, static or moving, and costs a few
  seconds of download per day.
* **`vmf3-site`** for stations of the TU Wien list: its a priori zenith
  delays are slightly closer to the GNSS estimates than the grid's, but in
  the static PPP test the heights were not better (section 8.2); other
  receivers fall back to the grid automatically. Use it mainly for
  consistency with other software that uses the site-wise files.
* **Real time or today's data: `gpt3`** (no daily files). It is as good as
  GPT2w in the zenith and adds VMF3 mapping and empirical gradients.
* **`gpt2w`** reproduces the results of earlier versions (it was the
  default up to 0.3).
* **`niell`** only when no file at all can be obtained.

The choice matters most for **low elevation masks** (3-5°), for
**kinematic** solutions (the height absorbs a priori errors that a static
solution averages out) and for **short sessions**, where the estimated
wet delay has not yet converged. For long static sessions with the default
7° mask the differences are at the millimetre level.

## 8. Validation

Three experiments with real data of 2025, one week in November and one in
July (humid northern summer). Scripts and CSV tables:
[studies/troposphere_vmf3](../studies/troposphere_vmf3/README.md).

![Troposphere models against CODE](images/troposphere_validation.png)

### 8.1 A priori zenith delays and gradients (no positioning)

At every station of the CODE final troposphere file (`COD0OPSFIN_*_TRO`,
hourly zenith total delays and gradients estimated from GNSS) that is also
in the TU Wien station list, the a priori ZTD = ZHD + ZWD of each model was
compared with the CODE estimate every hour. The station coordinates are
those of `gnss.ell`.

| model | November: RMS [mm] | July: RMS [mm] | November: bias [mm] | July: bias [mm] |
|---|---|---|---|---|
| VMF3 grid | **12.3** | **15.3** | +1.2 | +1.2 |
| VMF3 site-wise | **10.8** | **12.8** | +2.2 | +1.5 |
| GPT3 | 40.3 | 41.9 | +3.0 | −7.8 |
| GPT2w | 40.3 | 42.0 | +3.1 | −7.9 |
| standard atmosphere | 103.4 | 129.1 | −41.9 | −92.7 |

(320 stations / 51 592 epochs in November, 301 / 50 156 in July; the
95th percentile of |difference| is 25 mm for VMF3 and 78-86 mm for GPT3 and
GPT2w.) The numerical weather model reduces the a priori error by a factor
of three. GPT3 and GPT2w are the same in the zenith: they differ only in
the mapping functions and the gradients. The empirical models are biased in
July by −8 mm (the summer is wetter than their climatology); VMF3 is not.

Gradients (hydrostatic + wet north and east components against the CODE
estimates, all epochs and stations):

| model | correlation Nov / Jul | RMS difference [mm] Nov / Jul |
|---|---|---|
| GRAD (VMF3) | 0.69 / 0.66 | 0.45 / 0.52 |
| GPT3 (empirical) | 0.44 / 0.30 | 0.56 / 0.65 |
| zero (GPT2w, Niell) | — | 0.62 / 0.68 (the CODE gradients themselves) |

The ray-traced gradients capture two thirds of the gradient signal; the
empirical ones mostly the permanent north-south component.

### 8.2 Static PPP

Daily static PPP of 12 globally distributed IGS stations (WTZR, JOZE, GRAZ,
ZIMM, UNB3, URUM, ALIC, NKLG, MKEA, CHPI, TSK2, SUTM) on the 14 days, GPS +
Galileo, CODE final products, float ambiguities, 5-minute sampling,
estimated zenith wet delay and gradients; reference coordinates from the
CODE daily solution (else EPN/IGS20, `pipeline.reference_position`). 158
station-days have a reference and all ten solutions.

| model | height RMS 3° mask [mm] | height RMS 7° mask [mm] | ZTD − CODE RMS 3° [mm] | ZTD − CODE RMS 7° [mm] |
|---|---|---|---|---|
| VMF3 grid | **3.9** | **3.8** | 6.5 | 6.4 |
| VMF3 site-wise | 4.2 | 4.1 | 6.4 | 6.2 |
| GPT3 | 5.3 | 4.5 | 10.0 | 9.9 |
| GPT2w (default up to 0.3) | 5.3 | 4.6 | 10.0 | 9.9 |
| standard atmosphere + Niell | 5.0 | 4.4 | 19.8 | 19.9 |

East and north do not change (3 mm and 2 mm RMS for all models: the
estimated gradients absorb the azimuthal part). Per station, VMF3 is better
than or equal to GPT2w in height at every one of the 12 stations:

| station | days | VMF3 3° | GPT2w 3° | VMF3 7° | GPT2w 7° |
|---|---|---|---|---|---|
| ALIC | 14 | 3.7 | 3.9 | 4.2 | 4.3 |
| CHPI | 14 | 4.3 | 6.3 | 3.0 | 3.7 |
| GRAZ | 14 | 2.0 | 4.6 | 2.1 | 3.2 |
| JOZE | 14 | 2.3 | 3.4 | 2.6 | 3.5 |
| MKEA | 14 | 3.4 | 4.9 | 3.5 | 4.6 |
| NKLG | 14 | 3.8 | 3.8 | 3.5 | 3.6 |
| SUTM | 14 | 4.4 | 5.2 | 3.5 | 4.2 |
| TSK2 | 5 | 6.0 | 6.6 | 5.5 | 6.0 |
| UNB3 | 14 | 1.9 | 5.8 | 1.9 | 3.4 |
| URUM | 14 | 5.2 | 5.9 | 5.3 | 5.6 |
| WTZR | 13 | 5.3 | 7.1 | 5.8 | 6.8 |
| ZIMM | 14 | 3.7 | 6.0 | 4.2 | 6.1 |

(height minus reference, RMS over the days, mm.) Day by day VMF3 is
closer in height than GPT2w in 65 % (3°) and 70 % (7°) of the sessions.
The estimated zenith delays agree better with CODE because the filter
starts from, and is pulled towards, a better a priori value.

Observations:

* With the empirical models the 3° mask is *worse* than 7° (5.3 vs 4.6 mm):
  their mapping errors at low elevation do more harm than the extra
  observations help. With VMF3 the low observations no longer hurt (3.9 vs
  3.8 mm).
* GPT3 is not better than GPT2w in static PPP: the gain comes from the
  weather of the day (zenith delays and "a" coefficients), not from the
  form of the mapping function.
* Site-wise VMF3 is closer to the CODE delays a priori (section 8.1) but
  slightly worse in height than the grid (4.1-4.2 vs 3.8-3.9 mm). The
  difference is small (1 mm RMS session to session) and may come from the
  site-wise "a" coefficients referring to the `gnss.ell` coordinates; it
  was not investigated further. Both are clearly better than GPT2w.
* The standard atmosphere is far off in the zenith but its height results
  are close to GPT2w: in a 24-hour static solution the estimated wet delay
  absorbs almost any zenith error; what remains is the mapping error.

### 8.3 Kinematic PPP

Daily kinematic PPP (30 s, positions new at every epoch, forward filter
only, GPS + Galileo, CODE final, float) of the same stations on 2025-11-27
and 2025-07-16 (7° mask, 21 station-days) and 2025-11-27 (3° mask, 11),
RMS of the epoch-wise positions after the first hour:

| model | E / N / U [mm], 7° | E / N / U [mm], 3° |
|---|---|---|
| VMF3 grid + GRAD | **14.7 / 10.1 / 28.6** | **12.6 / 9.1 / 23.5** |
| VMF3 grid, gradients off | 15.0 / 10.4 / 29.5 | 13.6 / 9.8 / 24.5 |
| GPT3 (empirical gradients) | 14.8 / 10.4 / 29.4 | 13.1 / 9.6 / 24.2 |
| GPT2w | 15.0 / 10.4 / 29.6 | 13.6 / 9.8 / 24.5 |
| standard atmosphere + Niell | 15.0 / 10.4 / 29.5 | 13.6 / 9.8 / 24.6 |

The improvement is about 1 mm (3-7 %) and comes almost entirely from the
**a priori gradients**: kinematic PPP does not estimate gradients, so a
good a priori value is the only gradient information it has. VMF3 without
gradients equals GPT2w. The zenith part matters little here because the
wet delay is estimated continuously.

**Car drive** (`examples/kinematic_zenodo.py`, Warsaw, 50 minutes at 1 Hz,
kinematic PPP-AR with the Wuhan products minus the fixed baseline solution
to JOZE, both computed with the same troposphere model):

| model | float, 1018 epochs: E / N / U median [cm] | fixed in both, E / N / U RMS [cm] |
|---|---|---|
| GPT2w | −1.5 / −17.8 / −7.3 | 0.7 / 1.3 / 4.6 |
| VMF3 | −1.6 / −17.8 / −7.2 | 0.7 / 1.3 / 4.5 |
| GPT3 | −1.5 / −17.9 / −7.1 | 0.7 / 1.3 / 4.6 |

No meaningful change: in 50 minutes the solution is dominated by the
ambiguities and the urban multipath, and the baseline solution (≤13 km)
cancels most of the troposphere. The fix rates are identical.

### 8.4 Summary

| question | answer |
|---|---|
| better a priori zenith delay? | yes, 3x (12-15 vs 40-42 mm RMS) |
| better static heights? | yes, 5.3 → 3.9 mm (3° mask), 4.6 → 3.8 mm (7°); better at all 12 stations |
| better estimated ZTD? | yes, 10.0 → 6.5 mm RMS against CODE |
| better kinematic positions? | slightly, ~1 mm, from the a priori gradients |
| better short urban kinematic / RTK? | no measurable change |
| lower elevation masks usable? | with VMF3 yes (3° as good as 7°), with GPT2w no |

## 9. Limitations

* VMF3 operational files appear about one day after the observations;
  for `today` the pipeline falls back to GPT3 with a warning. The forecast
  version (`FC`) is not downloaded (password protected).
* The grid interpolation uses the 1° (or 5°) orography; for stations far
  above or below the surrounding grid points (isolated mountains, deep
  valleys) the height reduction of the zenith wet delay is crude. The
  estimated ZWD absorbs this.
* The site-wise files cover only the stations of `gnss.ell`; a new
  station appears there only after TU Wien adds it.
* Single point positioning is not affected (it keeps Saastamoinen with a
  standard atmosphere and a simple mapping function).
* The engines estimate gradients with `C = 0.0032`, the a priori GRAD/GPT3
  gradients use 0.0031/0.0007; the difference is negligible for the
  corrections that are estimated.
* No ray-traced slant delays (the "RADIATE" products) and no VMF1 grids
  are used.

## 10. References

* Landskron D, Böhm J (2018) VMF3/GPT3: refined discrete and empirical
  troposphere mapping functions. J Geod 92:349-360,
  doi:10.1007/s00190-017-1066-2
* Landskron D, Böhm J (2018) Refined discrete and empirical horizontal
  gradients in VLBI analysis. J Geod 92:1387-1399,
  doi:10.1007/s00190-018-1127-1
* Böhm J, Möller G, Schindelegger M, Pain G, Weber R (2015) Development of
  an improved empirical model for slant delays in the troposphere (GPT2w).
  GPS Solut 19:433-441, doi:10.1007/s10291-014-0403-7
* Böhm J, Werl B, Schuh H (2006) Troposphere mapping functions for GPS and
  very long baseline interferometry from European Centre for Medium-Range
  Weather Forecasts operational analysis data. J Geophys Res 111:B02406,
  doi:10.1029/2005JB003629
* Kouba J (2008) Implementation and testing of the gridded Vienna Mapping
  Function 1 (VMF1). J Geod 82:193-205, doi:10.1007/s00190-007-0170-0
* Chen G, Herring TA (1997) Effects of atmospheric azimuthal asymmetry on
  the analysis of space geodetic data. J Geophys Res 102(B9):20489-20502,
  doi:10.1029/97JB01739
* Niell AE (1996) Global mapping functions for the atmosphere delay at
  radio wavelengths. J Geophys Res 101(B2):3227-3246,
  doi:10.1029/95JB03048
* Marini JW (1972) Correction of satellite tracking data for an arbitrary
  tropospheric profile. Radio Science 7(2):223-231,
  doi:10.1029/RS007i002p00223
* VMF Data Server, TU Wien, re3data.org, doi:10.17616/R3RD2H; products
  based on ECMWF data.
