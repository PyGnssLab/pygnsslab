# Connect your own models, formats and methods

pygnsslab can be extended without changing its code. One rule holds everywhere:

> Where a **name** is accepted, an own **object or function** with the same interface is accepted too. Registered
> under a name, it can be used like a built-in one: in settings, in functions and on the command line.

The built-in models are in the same lists. A new one *inside* pygnsslab is connected in the same way, with one line (see
[Add something to pygnsslab itself](#add-something-to-pygnsslab-itself)).

`pygnsslab extensions` prints all extension points, what is available there and what an entry must look like.

- [In one minute](#in-one-minute)
- [Plugins](#plugins)
- [All extension points](#all-extension-points)
- [Coordinates and heights](#coordinates-and-heights): geoids, projections, reference frames, velocity fields
- [Files and data](#files-and-data): file formats, observations from any source, archives, outputs, orbits, signals
- [Models](#models): troposphere, ionosphere, corrections, displacements
- [Methods](#methods): weights, cycle slips, ambiguities, network RTK, noise of time series, engines, commands
- [Check your extension](#check-your-extension)
- [What cannot be exchanged](#what-cannot-be-exchanged)
- [How the parts depend on each other](#how-the-parts-depend-on-each-other)

All examples on this page run in the automatic tests (from the main directory of the repository).

## In one minute

```python
from pygnsslab import extensions, io, pipeline
from pygnsslab.geoid import load_geoid, read_geoid

@extensions.geoids.register("alps", description="EGM2008, only the Alps")
def alps(downloader):
    return read_geoid("tests/data/egm2008_alps_sample.gtx")

print(load_geoid("alps").height(47.0, 8.0))                       # by name

class Constant:                                                    # any object with height(lat, lon)
    name = "constant"

    def height(self, lat, lon):
        return 48.0 + 0.0 * lat

print(load_geoid(Constant()).height(47.0, 8.0))                    # the object itself
```

Saved in a file, the first part works on the command line:

```
pygnsslab --plugin mygeoid.py ppp ZIMM --date 2024-04-09 --geoid alps
```

## Plugins

A plugin is a Python file or a module that registers its extensions when it is imported. It is loaded

- with `extensions.load("mygeoid.py")`, or `--plugin mygeoid.py` at any place of a command (also several times);
- from the environment variable `PYGNSSLAB_PLUGINS` (files or modules, separated like the entries of `PATH`), for what you always need;
- automatically, if an installed package declares it in its `pyproject.toml`:

```toml
[project.entry-points."pygnsslab.plugins"]
mygeoid = "mypackage.mygeoid"
```

Processes that pygnsslab starts itself (`jobs=4`) load the plugin files as well. What you register in a script or a notebook without
a file exists in that process only.

**A plugin is a program with all rights of your account. Load only plugins you trust.**

A name that exists already is protected; `register(name, ..., replace=True)` takes its place, `unregister(name)` brings the built-in one back.

## All extension points

| `extensions.` | what | where the name or the object goes |
|---|---|---|
| `geoids`, `geoid_formats` | geoid models, their files | `geoid=`, `load_geoid`, `--geoid` |
| `projections` | map projections | `projection=`, `get_projection`, `--map` |
| `frames` | reference frames, national datums | `frames.transform`, `transform --from --to` |
| `velocity_fields` | motion of the ground | `frames.transform(plate=)`, `--plate` |
| `formats` | input files | every function and command that reads files |
| `formats` of the content `inertial` | tables of an IMU with a layout of their own | `ins_files`, `pygnsslab ins` |
| `writers` | output files | `sol.write("track.xyz")`, `--out` |
| `archives` | where data are downloaded | `Downloader(archive=)`, `--archive` |
| `troposphere` | a priori troposphere | `troposphere=`, `--troposphere` |
| `ionosphere` | single-frequency positioning | `SPPConfig.ionosphere`, `--ionosphere` |
| `corrections` | any correction of code and phase | `corrections` of all configurations |
| `displacements` | any movement of the station | `displacements` of the PPP and baseline configurations |
| `code_weights`, `elevation_weights` | stochastic model | `code_weighting`, `elevation_weighting` |
| `slip_detectors` | cycle slips | `SlipConfig.detector` |
| `integer_search`, `ratio_thresholds` | ambiguity resolution | `ARConfig.search`, `ARConfig.ratio` |
| `network_methods` | network RTK | `method=`, `--method` |
| `noise_models` | time series | `fit(noise=)`; own parts of the motion: `fit(terms=)` |
| `engines` | a complete positioning method | `coordinate_series(engine=)` |
| `commands` | new commands | `pygnsslab <name>` |

Every field of a configuration can be set on the command line: `--set slip.detector=mydetector ar.min_fixed=5 corrections="['mine']"`; in
Python `extensions.apply_settings(config, {"slip.detector": "mydetector"})` does the same.

The examples below use these data:

```python
import numpy as np

data = "tests/data/"
f = lambda name: f"{data}COD0OPSFIN_20241000000_{name}.gz"
obs = io.read(data + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz").select(end="2024-04-09T00:40:00")
nav = io.read(data + "brdc1000.24n.gz")
products = pipeline.load_products(f("ORB_sample.SP3"), f("CLK_sample.CLK"), data + "igs20_sample.atx.gz", f("OSB_GPS_sample.BIA"))
```

## Coordinates and heights

**A geoid model** is an object with `height(lat, lon)` in degrees that returns metres (NaN where it has none); see above. A new **file
format** needs a function that recognises the file and one that reads it:

```python
from pygnsslab.geoid import Geoid

def read_xyz_grid(path):
    """Lines of latitude, longitude, geoid height."""
    lat, lon, n = np.loadtxt(path, unpack=True)
    la, lo = np.unique(lat), np.unique(lon)
    grid = np.full((la.size, lo.size), np.nan)
    grid[np.searchsorted(la, lat), np.searchsorted(lo, lon)] = n
    return Geoid("my grid", la[0], lo[0], la[1] - la[0], lo[1] - lo[0], grid)

extensions.geoid_formats.register("xyz", extensions.Format(lambda head, path: str(path).endswith(".xyz"), read_xyz_grid))

with open("grid.xyz", "w") as out:
    out.writelines(f"{a} {b} {40 + a / 10}\n" for a in (46.0, 47.0, 48.0) for b in (7.0, 8.0, 9.0))
print(load_geoid("grid.xyz").height(46.5, 7.5))
```

**A projection** has `forward(lat, lon)` and `inverse(easting, northing)`, and if possible `factors(lat, lon)` (convergence [deg], scale) and `name`.
Registered is a function that gets the position (or `None`) and returns the projection, so that it can choose a zone:

```python
from pygnsslab.projection import TransverseMercator, get_projection, map_positions

# a zone of an old system on the International ellipsoid of 1924
extensions.projections.register("old30", lambda lat, lon: TransverseMercator(30.0, name="old zone 30", a=6378388.0, f=1 / 297))

class Web:                                                         # the projection of web maps
    name, r = "Web Mercator", 6378137.0

    def forward(self, lat, lon):
        return self.r * np.radians(lon), self.r * np.arcsinh(np.tan(np.radians(lat)))

    def inverse(self, easting, northing):
        return np.degrees(np.arctan(np.sinh(northing / self.r))), np.degrees(easting / self.r)

print(get_projection("old30").forward(41.0, 29.0), "\n".join(map_positions([4331297.0, 567555.0, 4633133.0], Web()).lines()))
```

With `pyproj` installed, all projections of PROJ are three lines away:

```
class Proj:
    def __init__(self, code): self.t, self.name = pyproj.Transformer.from_crs(4326, code, always_xy=True), f"EPSG:{code}"
    def forward(self, lat, lon): return self.t.transform(lon, lat)
    def inverse(self, e, n): return self.t.transform(e, n, direction="INVERSE")[::-1]
```

**A reference frame** is given by a Helmert transformation from any known frame, with rates if it moves. For anything else (a shift grid, a deformation
model) use an object with the two methods `to_itrf2020(xyz, year, velocity)` and `from_itrf2020(xyz, year, velocity)`, which return
coordinates and velocity.

```python
from pygnsslab import frames

# translations [mm], scale [1e-9], rotations [mas] from ETRF2000 to a national frame
extensions.frames.register("MYDATUM", frames.Similarity((100.0, -50.0, 20.0, 0.0, 0.0, 0.0, 1.0), base="ETRF2000"))
xyz, _ = frames.transform([4331297.0, 567555.0, 4633133.0], "IGS20", "MYDATUM", "2024-04-09")
print(xyz.round(3))

# a velocity field instead of a rigid plate: here constant, in practice interpolated from stations
extensions.velocity_fields.register("mine", lambda x: np.broadcast_to([-0.014, 0.018, 0.011], np.shape(x)))
print(frames.transform([4331297.0, 567555.0, 4633133.0], "IGS20", "IGS20", 2024.27, plate="mine", target_epoch=2010.0)[0].round(3))
```

## Files and data

**A file format** is registered with what it contains. `extensions.CONTENTS` lists the contents and what the reader must return. Every
function and command that takes such a file then takes the new format as well.

**Observations from any source** become an `ObsData` object with `ObsData.from_records`: one row per epoch and satellite. Together:

```python
import csv

def read_my_receiver(path):
    with open(path) as file:
        rows = list(csv.DictReader(file))
    codes = [c for c in rows[0] if c not in ("time", "sat")]
    return io.ObsData.from_records([r["time"] for r in rows], [r["sat"] for r in rows], {c: [float(r[c]) for r in rows] for c in codes},
                                   marker_name="MINE", approx_position=(4331297.0, 567555.0, 4633133.0))

extensions.formats.register("myreceiver", extensions.Format(
    detect=lambda head, path: head.startswith(b"time,sat,"), read=read_my_receiver, content="observations"))

with open("receiver.csv", "w") as out:                             # a file in this format, for the example
    gps, codes = obs.systems["G"], ["C1C", "L1C", "C2W", "L2W"]
    out.write("time,sat," + ",".join(codes) + "\n")
    for k, s, v in zip(gps.epoch_idx, gps.sat_idx, gps.values):
        out.write(f"{obs.epochs[k]},{gps.sats[s]}," + ",".join(repr(float(v[gps.codes.index(c)])) for c in codes) + "\n")
sol = pipeline.spp_files("receiver.csv", nav)
print(sol.summary())
```

**An output format** is a function registered under the extension of the file. It gets the options of `sol.write` by name:

```python
@extensions.writers.register(".xyz", description="positions only")
def write_xyz(solution, path, **options):
    np.savetxt(path, solution.xyz[solution.valid], fmt="%.4f")

sol.write("track.xyz")
```

**An archive** says in which directories the files of a day are; their names must be the usual ones of the IGS. A folder on your computer
needs no registration: `Downloader(archive="/data/gnss")`, `--archive /data/gnss`. Files that are not there (e.g. products, if only observations are in the folder) come from the
usual archives. If the files of an archive have other names, a function `locate(what, **details)` returns the path or the URL of each file.

```python
from pygnsslab.download import Archive, Downloader

extensions.archives.register("university", Archive(
    observations=lambda year, doy: [f"https://gnss.example.org/rinex/{year}/{doy:03d}/"],
    navigation=lambda year, doy: [f"https://gnss.example.org/nav/{year}/"],
    products=lambda week, campaign, long_names: [f"https://gnss.example.org/products/{week}/"],
    centres=("UNI",)))                                             # products with ac="UNI" are looked for here
downloader = Downloader(archive=data, offline=True)                # a folder
print(downloader.archive)

def locate(what, **details):                                       # other file names
    if what == "observations":
        return f"{data}{details['station'][:4]}00CHE_R_20241000000_03H_30S_MO.crx.gz"

extensions.archives.register("mine", Archive(locate=locate))
print(Downloader(archive="mine", offline=True).obs("ZIMM", "2024-04-09").name)
```

**Orbits and clocks** from another source: an object with `has(sat)` and `state(sats, t, dt)` takes the place of the products everywhere
(`load_products(sp3=myorbits)`, `spp(obs, myorbits)`, `ppp(obs, myorbits, ...)`). `state` returns positions (n, 3) [m] in the Earth-fixed frame of the emission time `t + dt` and
clock offsets [s] including the relativistic correction, with `velocity=True` also velocities.

```python
class Shifted:
    """Any wrapper around existing orbits, here with a test shift of 1 m."""
    def __init__(self, orbits):
        self.orbits = orbits

    def has(self, sat):
        return self.orbits.has(sat)

    def state(self, sats, t, dt=0.0, velocity=False):
        position, *rest = self.orbits.state(sats, t, dt, velocity=velocity)
        return (position + [1.0, 0.0, 0.0], *rest)

from pygnsslab.positioning.spp import spp

moved = spp(obs, Shifted(products.ephemeris), nav).mean_position() - spp(obs, products.ephemeris, nav).mean_position()
print(moved.round(2))
```

In the same way an own object can stand for antennas (`receiver(type)`, `satellite(sat, epoch)`), satellite attitude (`axes(sats, t)`) and ionosphere maps
(`vtec(t, lat, lon)`, `slant_delay(...)`).

**A new constellation or signal** (`letter`, band digit and tracking modes as in RINEX):

```python
from pygnsslab import gnss

gnss.add_system("L", "my low orbiters")
gnss.add_band("L", "1", 1575.42e6, "L1", attributes="CX")
gnss.add_band("L", "5", 1176.45e6, "L5", attributes="QX", pair_with="1")
print(gnss.frequency("L", "5"), gnss.DEFAULT_BAND_PAIRS["L"])
```

## Models

**A troposphere model** has `delay(t, lat, lon, height, elevation, azimuth)` (radians, metres) and returns a `TroposphereDelay`. Registered is a function that prepares the
model for a day:

```python
from pygnsslab.models.troposphere import TroposphereDelay
from pygnsslab.positioning.ppp import PPPConfig, ppp

class Simple:
    name = "standard atmosphere with 1 / sin"

    def delay(self, t, lat, lon, height, elevation, azimuth=None):
        m = 1.0 / np.sin(elevation)
        return TroposphereDelay(2.3 * np.exp(-height / 8400.0), 0.1, m, m)

extensions.troposphere.register("simple", lambda date, downloader, start, end, **options: Simple())
print(ppp(obs, products.ephemeris, products.antex, products.bias, troposphere=pipeline.troposphere_model("simple")).info["troposphere"])
```

**An ionosphere model** for single-frequency positioning has `delay(t, lat, lon, azimuth, elevation, frequency)`:

```python
from pygnsslab.positioning.spp import SPPConfig

class Quiet:
    def delay(self, t, lat, lon, azimuth, elevation, frequency):
        return 40.3e16 * 10.0 / frequency ** 2 / np.sin(np.maximum(elevation, 0.2))      # 10 TECU

extensions.ionosphere.register("quiet", Quiet())
print(spp(obs, products.ephemeris, nav, SPPConfig(systems="G", ionosphere="quiet")).info["signals"])
```

**Corrections** are the general hook for effects that pygnsslab does not know: a multipath map, a new bias, a higher-order effect. The function returns
metres that are *added to the computed observation*, per satellite, for one frequency and `kind` `"code"` or `"phase"` (or `None`):

```python
@extensions.corrections.register("multipath", description="map of the site, here a toy")
def multipath(t, satellites, azimuth, elevation, frequency, kind):
    return 0.05 * np.cos(4.0 * elevation) if kind == "code" else None

config = PPPConfig(corrections=["multipath"])                      # also in the configurations of spp, ppp_uc and relative
```

**Displacements** are movements of the station in addition to the tides, Earth-fixed in metres, for example loading by air and water:

```python
@extensions.displacements.register("loading", description="here constant: 5 mm in X")
def loading(t, xyz):
    return np.array([0.005, 0.0, 0.0])

a, b = (ppp(obs, products.ephemeris, products.antex, products.bias, config=PPPConfig(displacements=d)) for d in ([], ["loading"]))
print((1e3 * (b.final_xyz - a.final_xyz)).round(1))                # the position of the marker without the loading
```

## Methods

**Weights.** A function of the elevation replaces the increase of the errors towards the horizon; a class with `set_signals`, `restart` and `scale` (like
`positioning.weighting.CodeWeights`) weights the code observations.

```python
extensions.elevation_weights.register("exponential", lambda el: 1.0 + 4.0 * np.exp(-el / np.radians(10.0)))
config = PPPConfig(elevation_weighting="exponential")
```

**Cycle slips.** The function gets the arrays of all epochs and satellites and says where a new arc starts (`slip`) and what can be used:

```python
from pygnsslab.preprocess.cycle_slip import SlipConfig, geometry_free_detector

@extensions.slip_detectors.register("careful", description="the built-in tests, and a new arc after weak signals")
def careful(epochs, code, phase, lli, freq, config):
    slip, usable = geometry_free_detector(epochs, code, phase, lli, freq, config)
    jump = np.abs(np.diff(code[..., 0] - code[..., 1], axis=0)) > 3.0
    slip[1:] |= np.nan_to_num(jump).astype(bool)
    return slip, usable

config = PPPConfig(slip=SlipConfig(detector="careful"))
```

In PPP this replaces the detector `ionosphere-free`, elsewhere `geometry-free`. A detector with the attribute `needs_levels = True` also gets `level` and `piece` as keyword arguments from the two PPP engines: the ionosphere-free phase of every satellite
without distance and clocks ([`PhaseLevels`](../src/pygnsslab/preprocess/phase_levels.py)), which jumps by some decimetres at a slip whatever the ionosphere does.
`piece` counts the interruptions; levels of different pieces cannot be compared. The built-in detector `ionosphere-free` works like this.

**Ambiguities.** `ARConfig.search` replaces the integer search (called with the decorrelated ambiguities), `ARConfig.ratio` takes a function for the threshold of the ratio test:

```python
from pygnsslab.positioning.ambiguity import ARConfig
from pygnsslab.positioning.lambda_ar import lambda_search

@extensions.integer_search.register("rounding", description="nearest integers, and the best neighbour")
def rounding(a, q, n_candidates):
    weight, z = np.linalg.inv(q), np.round(a)
    others = [z] + [z + s * np.eye(a.size)[i] for i in range(a.size) for s in (-1, 1)]
    norm = np.array([(a - c) @ weight @ (a - c) for c in others])
    best = np.argsort(norm)[:n_candidates]
    return np.array(others)[best], norm[best]

extensions.ratio_thresholds.register("strict", lambda size, success: 5.0 if size < 6 else 3.0)
config = PPPConfig(ambiguity_resolution=True, ar=ARConfig(search="rounding", ratio="strict", min_arc_time=300.0))
```

**Network RTK.** The function gets the corrections of the stations (`net.values`, `net.enu`) and interpolates them at a position:

```python
@extensions.network_methods.register("nearest", description="corrections of the nearest auxiliary station")
def nearest(net, xyz):
    i = int(np.argmin(np.linalg.norm(net.xyz - xyz, axis=1)))
    return net.values[i]
```

**Time series.** A noise model is the covariance matrix of the correlated part of the noise, with a mean variance of 1; its share is estimated. Own
parts of the motion are functions of time, of which a multiple is estimated:

```python
from pygnsslab.timeseries import CoordinateSeries

@extensions.noise_models.register("random walk")
def random_walk(t):
    d = np.abs(t[:, None] - t[None, :])
    c = -0.5 * (d - d.mean(0) - d.mean(1)[:, None] + d.mean())
    return c / np.mean(np.diag(c)) + 1.0

motion = CoordinateSeries.read_csv("studies/coordinate_series/results/positions/POTS.csv").fit(noise="random walk")
print((1e3 * motion.velocity_sigma).round(2))

def afterslip(t):                                                  # an own part of the motion: slow motion after the earthquake
    return np.log1p(np.maximum(t - 24.96, 0.0) / 0.1)              # of 17 December 2024; its size is estimated

series = CoordinateSeries.read_csv("studies/coordinate_series/results/positions/PTVL.csv")
print(series.fit(steps=["2024-12-17"], terms=[afterslip]).summary())
```

**An engine** is a complete method: a function (station, date) that returns a `PositionSolution`. `coordinate_series` can run it for many stations and
days. **A command** makes anything available on the command line:

```python
@extensions.engines.register("code only")
def code_only(station, date, downloader=None, **options):
    return pipeline.spp_files(obs, nav)

class Count:
    """number of epochs in a file"""
    def add_arguments(self, parser):
        parser.add_argument("file")

    def run(self, args):
        print(io.read_as("observations", args.file).n_epochs)
        return 0

extensions.commands.register("count", Count())

from pygnsslab.cli import main

main(["count", "receiver.csv"])
```

## Check your extension

- `pygnsslab --plugin mine.py extensions --own` lists what your plugin has registered.
- An object with a missing method is refused with a message that says what is expected.
- Try the new part against the built-in one on the same data, and against a result you know. A good test for corrections and displacements: add the effect to the
  observations and see that the correction gives the old position back; `tests/test_extensions.py` does this for all engines.
- `sol.info` says which troposphere model, signals and products were used.

## Add something to pygnsslab itself

A new model or method inside the library is connected like a plugin, but with a line in `src/pygnsslab/extensions.py` instead of a call of `register`:

1. Write the function or class in the module where it belongs, with the interface of the extension point.
2. Add `"name": ("module:function", "description")` to the entries of its registry in `extensions.py`. The settings, the command line,
   the list of `pygnsslab extensions` and the error messages know it from then on; the module is imported only when it is used.
3. A test in `tests/test_extensions.py` checks every entry against its interface without further work. Add tests of the results, and follow
   [CONTRIBUTING.md](../CONTRIBUTING.md) for validation, sources, guide and theory book.

A new *kind* of extension is a new `Registry` in `extensions.py`, and `extensions.<name>.resolve(value)` at the place where the method is called.

## What cannot be exchanged

The estimators themselves (the least-squares adjustment and the Kalman filters with their states), the smoothers, the handling of the GLONASS inter-frequency biases and the detection of
slips with one frequency are fixed parts of the engines; a method that needs another one is an engine of its own. Solid Earth tides, phase
wind-up and relativistic effects can be switched off or supplemented with `corrections` and `displacements`, but have no list of alternatives.

## How the parts depend on each other

In one direction only:

```
constants, gnss, gtime, coords, extensions
   └─ io            readers return plain data objects, no processing
   └─ download      knows archives and file names, nothing about formats
   └─ orbits        consume io objects, expose state(sats, t, dt)
   └─ models        pure functions of geometry and time
   └─ preprocess    work on observation grids
   └─ positioning   engines combining the above
   └─ pipeline, cli convenience layers
```

A complete engine of your own can build on `positioning.observables.select_signals`, the cycle slip detector, the orbit providers
and the model functions without touching the readers.
