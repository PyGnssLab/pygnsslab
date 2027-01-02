# Quality check, editing, plots

:::{dropdown} What the examples on this page need
The files are downloaded once and kept in the cache.

```python
from pygnsslab import io, pipeline
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs = io.read_rinex_obs(dl.obs("WTZR", day))
kin = pipeline.ppp_auto("WTZR", day, systems="GE", mode="kinematic", downloader=dl)
snx = io.read_sinex(dl.sinex(day))                 # coordinates to compare with
```
:::

```python
from pygnsslab.preprocess.quality import quality_check

report = quality_check(obs)
print(report.summary())
report.systems["G"].mp1_rms                    # code multipath on L1 [m]
```

```python
from pygnsslab import plot                     # needs matplotlib

plot.report(kin, snx.coordinates("WTZR"), "/tmp/wtzr_report.png")
plot.position_series(kin, snx.coordinates("WTZR"), "/tmp/wtzr_enu.png", theme="dark")
plot.skyplot(kin, "/tmp/wtzr_sky.png")
plot.residuals(kin, "phase", "/tmp/wtzr_res.png")
```

The same from the command line:

```
pygnsslab qc file.crx.gz --satellites
pygnsslab convert file.crx.gz -o part.rnx --systems GE --interval 300
pygnsslab ppp file.crx.gz --mode kinematic --plot report.png --out epochs.csv
pygnsslab ppp-uc file.crx.gz --mode kinematic --plot report_uc.png
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --plot report_nrtk.png
```

`plot.report` and the other figures take the solutions of every engine
(SPP, PPP, uncombined PPP, baselines, network RTK).

**Atmosphere.** Water vapour, TEC and ROTI (`pygnsslab pwv`, `tec`, `roti`) are
described in [atmosphere.md](../atmosphere.md):

```python
wv, wv_ppp = pipeline.water_vapour_auto("WTZR", "2024-04-09", downloader=dl)
print(wv.summary())
```

**Coordinate time series.** Velocity, seasonal motion and steps of a station from daily
positions over years (`pygnsslab series`) are described in [timeseries.md](../timeseries.md).
