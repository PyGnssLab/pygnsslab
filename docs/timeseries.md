# Coordinate time series

Stations move: with their tectonic plate by some centimetres per year, with the
seasons by some millimetres, and suddenly in an earthquake or when the antenna is
changed. `pygnsslab series` computes a static position for every chosen day and
describes the motion.

```
pygnsslab series MATE --start 2022-12-15 --end 2026-11-15 --every month \
    --dir series --jobs 4 --plot mate.png
```

The output has for each of east, north and up:

* **velocity**: of the motion model below, with its standard deviation.
* **robust**: a second estimate from pairs of positions one year apart, see below.
* **annual**, **semi-annual**: amplitudes of the seasonal motion.
* **scatter**: RMS of the daily positions about the model.

The positions are stored in `series/MATE.csv`. A later call processes only the days
that are missing in the file, so an interrupted run continues and a series can be
extended. The analysis alone is repeated from the file:

```
pygnsslab series series/MATE.csv --steps 2024-05-01 --plot mate.png
```

In Python:

```python
from pygnsslab import pipeline

days = pipeline.series_dates("2022-12-15", "2026-11-15", "month")     # or a number of days
series = pipeline.coordinate_series("MATE", days, directory="series", jobs=4)
motion = series.fit()
print(motion.summary())
motion.velocity, motion.velocity_sigma      # east, north, up [m/year]
series.enu                                  # daily positions [m] against the first one
series.failed                               # days without a position, and why
```

With several stations (`["MATE", "POTS"]`) the products of a day are read only once,
and the result is a dictionary.

## How many days?

One day per month is enough for velocities and seasonal motion and takes little time:
about 15 seconds per station and day, 12 minutes for four years of a station on one
processor. More days help less than one may expect, because the errors of neighbouring
days are similar. With simulated series of four years (white and flicker noise, together
about 3 mm as in a height, one known step):

| positions | error of the velocity | stated | error of the size of a step |
|---|---:|---:|---:|
| one day per month | 1.04 mm/yr | 1.10 | 2.2 mm |
| one day per week | 0.82 mm/yr | 0.78 | 1.7 mm |
| every day | 0.75 mm/yr | 0.66 | 1.2 mm |

**The length of the series matters more.** With less than about 2.5 years the seasonal
motion falsifies the velocity (Blewitt and Lavallée 2002); the summary says so.
Daily positions are needed to date a step or to see motion after an earthquake.

## Processing

Static PPP with ambiguity resolution, GPS and Galileo, final products of CODE, VMF3
troposphere, ocean loading (downloaded coefficients), one epoch every two minutes. At
four stations the interval made no difference to the final position: with 30 and
120 seconds the RMS against CODE was 0.3 and 0.4 mm (east), 1.2 mm (north), 3.3 mm (up).

* Days with less than 12 hours of data are left out (`min_hours`).
* CODE changed from the reference frame IGb14 to IGS20 on 2022-11-27. A series
  across this date has a step at every station.
* Do not mix configurations or products in one CSV file.

## Motion model

For each of east, north and up: offset, velocity, annual and semi-annual oscillation,
and steps.

**Steps.** By default there is a step at every change of the antenna or its radome in the
observation files. Other steps, above all earthquakes, must be given (`--steps`,
`fit(steps=[...])`; this replaces the default). If a further step would reduce the scatter
by more than a factor of 1.5, the command says where (`CoordinateSeries.suggest_step`).
In the 296 stations of CODE with at least three years of data it reported five. Three are
known events: Port Vila (earthquake of 2024-12-17), Reykjavik (magma intrusion of November
2023) and Usuda (Noto earthquake of 2024-01-01). A slow change of the velocity can look
like a step, so check the date.

**Uncertainty.** The errors of successive days are correlated: noise in coordinates is a
mixture of white and flicker noise. With white noise alone the standard deviation of the
velocity of a daily series would be five times too small. The share of flicker noise is
estimated from the series; as short series determine it badly, the result is the mean over
all shares, weighted with their likelihood.

**Outliers** farther than five robust standard deviations from the model are left out.

**Robust velocity.** The median of the slopes between positions one year apart (MIDAS,
Blewitt et al. 2016). It needs no model of seasons and noise and is less sensitive to a
forgotten step. Its standard deviation is too large for monthly positions. If it is far
from the velocity of the model, look at the figure.

## Validation

**Whole chain.** The comparison of processed positions with IGS20 and CODE at 13 stations
(`validate_series.py`) is in progress.

**Model.** Fitted to the coordinates of CODE itself at 193 stations of the IGS20 frame (48
days, one per month), the velocities differ from those of the frame by 0.36 mm/yr (east),
0.40 (north) and 0.95 (up), median of the absolute values. This is about twice the stated
standard deviation. Part of it is a common drift (0.3 mm/yr in north), and the velocities
of the frame are from data before 2021: the stated uncertainty describes the noise of the
series, not how constant the velocity of a station is over decades. The largest
differences are real motion: Mizusawa (after the earthquake of 2011), Port Vila,
Sakurajima (Aira), Reykjavik.

Scripts and complete output: [studies/coordinate_series](../studies/coordinate_series).

## Limits

* Slow motion after an earthquake (logarithmic or exponential) is not modelled.
* The seasonal motion is a constant oscillation; real ones change from year to year.
* Atmospheric and hydrological loading are not corrected, they are part of the seasonal
  motion and the scatter.
* East, north and up are fitted independently.

## References

* Blewitt, G., Lavallée, D. (2002): Effect of annual signals on geodetic velocity. J. Geophys. Res. 107(B7).
* Blewitt, G., Kreemer, C., Hammond, W. C., Gazeaux, J. (2016): MIDAS robust trend estimator for accurate GPS station velocities without step detection. J. Geophys. Res. 121.
* Bos, M. S., Fernandes, R. M. S., Williams, S. D. P., Bastos, L. (2008): Fast error analysis of continuous GPS observations. J. Geod. 82.
* Hosking, J. R. M. (1981): Fractional differencing. Biometrika 68.
