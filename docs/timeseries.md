# Coordinate time series

Stations move: with their tectonic plate by some centimetres per year, with the
seasons by some millimetres, and suddenly in an earthquake or when the antenna is
changed. `pygnsslab series` computes a static position for every chosen day and
describes the motion.

![Motion of Port Vila, Vanuatu, 2023 to 2026](images/timeseries.png)

*Port Vila (PTVL), one position per month. The plate moves west by 59 mm per year; the
earthquake of 17 December 2024 displaced the station by 44 mm to the west, 25 mm to the
south and 57 mm down. Grey: motion model.*

```
pygnsslab series MATE --start 2022-12-15 --end 2026-11-15 --every month \
    --dir series --jobs 4 --plot mate.png
```

```
MATE: antenna changed about 2026-08-30: LEIAR20         NONE -> LEIAR20         LEIM
MATE: 48 positions in 3.9 years, 2022-12-15 to 2026-11-15
             velocity [mm/yr]   robust [mm/yr]   annual [mm]   semi-annual [mm]   scatter [mm]   outliers
  east      23.76 +- 0.26    23.66 +- 0.59    1.6 +- 0.3     0.4 +- 0.2         1.1         0
  north     18.80 +- 0.35    19.42 +- 1.45    0.9 +- 0.3     0.3 +- 0.3         1.2         0
  up         1.27 +- 0.85     1.35 +- 4.74    4.5 +- 0.8     1.3 +- 0.7         3.3         0
  step 2026-08-30 [mm]: east -0.1 +- 1.0, north -1.4 +- 1.1, up -2.1 +- 2.9
```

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
motion.predict(["2027-06-01"])              # position of the model at any date [m]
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
| one day per month | 1.06 mm/yr | 0.99 | 2.3 mm |
| one day per week | 0.84 mm/yr | 0.81 | 1.6 mm |
| every day | 0.72 mm/yr | 0.71 | 1.1 mm |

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
all shares, weighted with their likelihood. The model takes into account that the noise
began long before the first position ([chapter 24](../theory/24-time-series.md) of the theory book). In
simulations the stated standard deviations of velocities are right within 3 % for daily positions. With
one day per month the share of flicker noise remains uncertain: they are up to 20 % too small if there is much
flicker noise, and too large if there is little (`studies/coordinate_series/results/simulation.txt`).

**Outliers** farther than five robust standard deviations from the model are left out.

**Robust velocity.** The median of the slopes between positions one year apart (MIDAS,
Blewitt et al. 2016). It needs no model of seasons and noise and is less sensitive to a
forgotten step. Its standard deviation is too large for monthly positions. If it is far
from the velocity of the model, look at the figure.

## Validation

**Whole chain.** 13 stations, one day per month from December 2022 to November 2026. For 10
of the 624 station days there is no observation file and two have less than 12 hours of data; the
ambiguities of the other 612 were all resolved. For the 12 stations that CODE also processes:

| | east | north | up |
|---|---:|---:|---:|
| velocity minus CODE, RMS [mm/yr] | 0.12 | 0.24 | 0.61 |
| velocity minus IGS20, median of the absolute [mm/yr] | 0.46 | 0.49 | 0.83 |
| daily position minus CODE, scatter [mm] | 1.1 | 1.1 | 3.7 |
| daily position minus CODE, mean, RMS of the stations [mm] | 0.7 | 2.3 | 1.5 |

CODE is not independent, its orbits and clocks are the ones used here. The velocities of
IGS20 are independent, but from data before 2021. Three stations differ from them by more
than 4 mm/yr, and in the coordinates of CODE as well: Reykjavik and Port Vila (see below)
and Höfn, which now rises by 16 instead of 10 mm/yr.

**North component at low latitudes.** Close to the equator the positions are 3 to 5 mm
farther north than those of CODE, elsewhere 0 to 2 mm. The difference grows with the
electron content of the ionosphere (0.4 to 0.8 mm per 10 TECU at these stations). The
cause is the [second-order effect of the ionosphere](guide/ppp-corrections.md#second-order-effect-of-the-ionosphere),
which was not corrected in this run. With `--second-order` (`second_order=True`) the mean
difference in north decreases from 2.3 to 0.9 mm (RMS of the stations) and no longer depends
on the electron content. As the solar activity changes over the years, the correction also
changes velocities, by up to 0.4 mm/yr in north. Their agreement with CODE stays the same on
average (0.24 and 0.22 mm/yr in north), that with IGS20 improves from 0.49 to 0.37 mm/yr.
Do not extend a series with another setting than it was started with.

**Model.** Fitted to the coordinates of CODE itself at 193 stations of the IGS20 frame (48
days, one per month), the velocities differ from those of the frame by 0.35 mm/yr (east),
0.41 (north) and 0.95 (up), median of the absolute values. This is about twice the stated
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
* The analysis of ten years of daily positions takes about a minute, that of monthly ones
  less than a second.

## References

* Blewitt, G., Lavallée, D. (2002): Effect of annual signals on geodetic velocity. J. Geophys. Res. 107(B7).
* Blewitt, G., Kreemer, C., Hammond, W. C., Gazeaux, J. (2016): MIDAS robust trend estimator for accurate GPS station velocities without step detection. J. Geophys. Res. 121.
* Bos, M. S., Fernandes, R. M. S., Williams, S. D. P., Bastos, L. (2008): Fast error analysis of continuous GPS observations. J. Geod. 82.
* Hosking, J. R. M. (1981): Fractional differencing. Biometrika 68.
