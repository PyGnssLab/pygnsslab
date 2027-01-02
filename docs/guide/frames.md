# Reference frames and maps

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader
from pygnsslab.positioning.adjustment import Baseline, adjust_network

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
atx = io.read_antex(dl.antex(day))
base_xyz = io.read_sinex(dl.sinex(day)).coordinates("WTZR")
rel = pipeline.relative_auto("WTZZ", "WTZR", day, systems="GE", base_position=base_xyz, downloader=dl)
kin = pipeline.ppp_auto("WTZR", day, systems="GE", mode="kinematic", downloader=dl)
fix = pipeline.ppp_auto("WTZR", day, systems="GE", ambiguity_resolution=True, downloader=dl)
baselines = [Baseline.from_solution(rel, "WTZR", "WTZZ", day)]
```
:::

## Another reference frame, another epoch

Positions refer to the frame of the orbits (IGS20, which is ITRF2020, for products since
27 November 2022) and to the day of the observations. In this frame Europe moves by about
2.5 cm per year. Coordinates of national networks are therefore usually given in ETRS89,
which moves with the stable part of the Eurasian plate; they differ from the IGS20
coordinates by 0.92 m in April 2024 and by 0.99 m at the end of 2026 (Wettzell).

```python
from pygnsslab import frames

etrf, _ = frames.transform(rel.final_xyz, "IGS20", "ETRF2000", day)          # the same day
v = frames.plate_velocity(rel.final_xyz, "EURA")                            # motion of the plate [m/yr]
x2010, v2010 = frames.transform(rel.final_xyz, "IGS20", "IGS14", day, velocity=v, target_epoch=2010.0)
```

```
pygnsslab transform 4075580.2420 931854.1279 4801568.3264 --from IGS20 --to ETRF2000 --epoch 2024-04-09
pygnsslab transform 49.144201141 12.878915128 666.0219 --geodetic --from IGS20 --to ITRF2014 --epoch 2024-04-09 --to-epoch 2010.0 --plate EURA
```

Available are ITRF2020, 2014, 2008, 2005, 2000, 97, 96 and 94, ETRF2020, 2014 and 2000, and the IGS
realisations as other names of their ITRF. The parameters are those of the EPSG dataset;
all pairs agree with an independent evaluation of the parameters in PROJ to better than
0.001 mm. Two things to keep in mind:

* A transformation changes the frame, not the time: without a velocity the result refers to
  the same epoch. A velocity comes from a coordinate time series ([timeseries.md](../timeseries.md)), from
  a SINEX file, or from the plate motion model (`plate=`). At six European stations the model
  agrees with the published horizontal velocities to 1 mm/yr. Near plate boundaries,
  in all of Turkey, Greece or Italy for example, and for heights it is wrong.
* National realisations of ETRS89 can differ from ETRF2000 by some centimetres; ask the
  national agency for the transformation to them.

## Map coordinates and heights above sea level

Every command that computes positions takes `--map` and `--geoid`, and adds easting, northing and the height above the
geoid to its output and to the CSV file:

```
pygnsslab ppp WTZR --date 2024-04-09 --ar --map utm --geoid
pygnsslab adjust baselines.csv --fix ZIMM X Y Z --map utm --geoid --out network.csv
pygnsslab coords 41.0151 28.9795 40 --geodetic --map tm30                 # convert single coordinates
pygnsslab coords 666445.639 4542320.616 40 --from-map utm35n --orthometric --geoid
```

```python
from pygnsslab.geoid import load_geoid
from pygnsslab.projection import get_projection, map_positions

zone = get_projection("utm32n")
east, north = zone.forward(46.8771, 7.4653)                       # degrees
convergence, scale = zone.factors(46.8771, 7.4653)
geoid = load_geoid("egm2008")                                      # downloaded once, 10 MB; or load_geoid("national.gtx")
print(geoid.height(46.8771, 7.4653), geoid.orthometric(46.8771, 7.4653, 956.35))
print("\n".join(map_positions(rel.final_xyz, "utm", geoid).lines()))
kin.write("/tmp/track.csv", projection="utm", geoid=geoid)
```

| `--map` | projection |
|---|---|
| `utm` | UTM zone of the position (with the exceptions in Norway and Svalbard) |
| `utm35n`, `utm23s` | a UTM zone |
| `tm` | 3-degree zone of the position: scale 1, 500 km added to the easting |
| `tm30` | the zone with the central meridian 30° E |
| `tm:9,0.9999,600000,0` | central meridian, scale, false easting, false northing |

* **The frame comes first.** Map coordinates are those of the frame of the solution, IGS20 today. For an official map
  transform the position to its frame and epoch, in the same command. Turkey uses ITRF96 at the epoch 2005.0 with
  3-degree zones ([regulation of 2005](https://www.resmigazete.gov.tr/eskiler/2005/07/20050715-5.htm)); the velocity must come from a velocity field or a time series:

  ```
  pygnsslab transform X Y Z --from IGS20 --to ITRF96 --epoch 2026-10-15 --to-epoch 2005.0 --velocity VX VY VZ --map tm30
  ```

* **Lengths on the map** differ from those on the ground: `scale` is that between ellipsoid and map; a point at the height
  `h` contributes another factor `6371 km / (6371 km + h)`.
* **Which geoid?** EGM2008 agrees with levelling to 5 to 10 cm where good gravity data exist (Pavlis et al. 2012), elsewhere it is worse, and
  national height systems have their own zero. Use the model of the country if you have it: GTX files (NOAA, PROJ), ISG files
  (International Service for the Geoid) and the PGM files of GeographicLib are read.

**Checked:** Transverse Mercator against 287 000 points computed with elliptic functions (test data of GeographicLib): errors of about
5 nm up to 1000 km from the central meridian, below 0.01 mm up to 5000 km; against PROJ in all UTM zones. Geoid heights against 500 000 values computed from the spherical harmonics:
RMS 4 mm with the 5' grid of EGM2008, 1 mm with EGM96. ISG and GTX files against GDAL.

## Google Earth, GPS programs, web maps

`sol.write(path)` chooses the format by the extension: `.kml`, `.gpx`, `.geojson`, `.snx` (next section) or `.csv`;
so does `--out` on the command line.

```python
kin.write("/tmp/track.kml")                    # Google Earth; one colour for fixed, one for float epochs
kin.write("/tmp/track.gpx")
kin.write("/tmp/track.geojson")                # QGIS, web maps; with ellipsoidal heights
```

pygnsslab computes heights above the ellipsoid. GeoJSON expects these. KML refers altitudes to
the geoid, and GPX elevations are usually taken as heights above sea level: with `geoid=` (`--geoid`)
both get heights above the geoid. Without it the KML track is drawn on the ground and the GPX track has no elevations.

## SINEX

SINEX is the format in which analysis centres exchange station coordinates with their covariance matrix. Static solutions and
adjusted networks can be written, so that other programs can combine them:

```python
from pygnsslab.io import read_sinex_covariance, write_sinex

fix.write("/tmp/wtzr.snx")                     # one static solution (PPP or baseline)
write_sinex(fix, "/tmp/wtzr.snx", agency="ABC", organization="my institute", contact="...")      # or a list of solutions
adjusted = adjust_network(baselines, fixed={"WTZR": base_xyz})                    # see "Network adjustment"
write_sinex(adjusted, "/tmp/network.snx", epoch=day, headers={"WTZR": obs.header}, antex=atx)     # with all correlations
parameters, cov = read_sinex_covariance("/tmp/network.snx")
```

```
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --out wtzr.snx
pygnsslab adjust baselines.csv --fix ZIMM X Y Z --out network.snx --epoch 2024-04-09T12:00 --observations *.rnx.gz --antex igs20.atx
```

* The files follow the description of SINEX 2.02 with all blocks that are mandatory for GNSS. The coordinates are those of the marker. Receiver, antenna, antenna height
  and DOMES number come from the header of the observation file. A network does not know these files: give them as `headers=` (`--observations`),
  otherwise the fields are filled with dashes and a comment names the stations.
* Several solutions in one file count as uncorrelated. Baselines from the same base are not; adjust them as a network first.
* Fixed stations have standard deviations of zero and constraint code 0. A free network has code 1 and the inner constraints of its datum as translations in SOLUTION/APRIORI.
* The epochs are in GPS time, as in the files of the IGS, although the format description says UTC.
* The covariance matrix is that of the solution, and the formal errors of GNSS solutions are too small: in the first example of the
  [README](../../README.md) the position is 2.5 mm off, with a formal standard deviation of 1.2 mm (3D). Whoever combines the file with others
  should scale the matrix, or set `sol.final_cov = sol.realistic_cov` before writing a static PPP solution.
* Station names have four characters.
