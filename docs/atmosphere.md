# Atmosphere: water vapour, TEC and ROTI

GNSS signals are delayed by the atmosphere. For positioning this is an error, but
the delays also measure the atmosphere itself. `pygnsslab.atmosphere` turns them
into three quantities:

| quantity | command | meaning | needs |
|---|---|---|---|
| PWV, precipitable water vapour [mm] | `pygnsslab pwv` | height of the water column if all vapour above the station condensed | a day of static PPP |
| TEC, total electron content [TECU] | `pygnsslab tec` | electrons along the signal path or above the station; 1 TECU delays GPS L1 by 16 cm | a day of uncombined PPP |
| ROTI, rate of TEC index [TECU/min] | `pygnsslab roti` | how disturbed the ionosphere is | only observation and navigation file |

![Water vapour at Potsdam, TEC and ROTI at Libreville](images/atmosphere.png)

*Top: moist air reaches Potsdam in the afternoon. Middle and bottom: Libreville, close
to the magnetic equator. After sunset (19 to 21 h) the ionosphere breaks up into
irregularities, the TEC of the single satellites drops by tens of TECU and ROTI
rises from 0.03 to more than 1 TECU/min. (2026-10-13)*

```
pygnsslab pwv  POTS --date 2026-10-13 --average 30 --out pwv.csv --plot pwv.png
pygnsslab tec  NKLG --date 2026-10-13 --out tec.csv --plot tec.png
pygnsslab roti NKLG --date 2026-10-13 --plot roti.png
```

All three also take an observation file instead of a station id and a day.

## Water vapour

```python
from pygnsslab import pipeline

wv, solution = pipeline.water_vapour_auto("POTS", "2026-10-13")
print(wv.summary())
wv.pwv, wv.sigma                 # [mm] at wv.epochs
wv.ztd, wv.zhd, wv.zwd           # zenith delays [m]
half_hours = wv.average(30)
```

1. Static PPP with smoothing gives the zenith total delay (ZTD) at every epoch.
   Fixed ambiguities do not improve it (3.7 instead of 3.6 mm RMS against CODE).
2. The hydrostatic part (about 2.3 m) follows from the air pressure at the antenna
   (Saastamoinen). By default the pressure is that of the ECMWF weather model behind
   VMF3; `met=True` (`--met`) takes the RINEX meteorological file of the station.
3. The rest is the wet delay. `PWV = Q * ZWD` with `Q` = 0.15 to 0.16, which depends on
   the mean temperature of the vapour (Bevis et al. 1994), taken from GPT3.

For your own solutions use `pygnsslab.atmosphere.water_vapour(solution, troposphere,
temperature, met)`. The empirical models (GPT3, Niell) do not know the weather of the
day and must not be used for the pressure.

The hydrostatic delays of VMF3 are 0.11 % larger than Saastamoinen's formula for the
same pressure. This is the ratio of two published values of a refractivity constant
(77.689 and 77.604 K/hPa). `water_vapour` removes it; otherwise the PWV would be
0.4 mm too small.

**Accuracy.** 20 stations between 79° N and 54° S on 2026-10-13 and 2026-11-20:

| compared with | RMS | median difference |
|---|---:|---:|
| zenith total delay, CODE final | 3.6 mm | 0.1 mm |
| PWV, ERA5 (stations within 100 m of its surface) | 2.1 mm | 0.1 mm |
| pressure of VMF3, ERA5 (same stations) | 0.7 hPa | 0.0 hPa |

ERA5 does not use ground-based GNSS, and part of the 2.1 mm is its own error. The
measured pressure of the stations is hardly better (0.6 hPa RMS), and two barometers
(NYA2, MIZU) differ from both models by more than 2 hPa on one of the days, so the
weather model is the default. **In high mountains use `--met` if you can**: the 1° grid of
VMF3 is far above a station in a valley, and its pressure was 2 to 4 hPa below the
barometer at BIK0 and URUM (0.7 to 1.4 mm of PWV). The comparison with ERA5 is not
meaningful there either (Salta: 7 mm). BeiDou or fixed ambiguities change neither result.

## Total electron content

```python
tec, solution = pipeline.ionosphere_auto("NKLG", "2026-10-13")
tec.slant                        # (epochs, satellites) [TECU] along the signal path
tec.vertical                     # the same at the pierce points tec.latitude, tec.longitude
tec.vtec                         # above the station
tec.bias, tec.info["bias_ns"]    # receiver bias per constellation
```

Uncombined PPP on two frequencies estimates the slant delay of every satellite. With
fixed ambiguities their changes are known to a few hundredths of a TECU, but all satellites of
a constellation share an unknown receiver bias of up to tens of TECU. It is
determined in one of two ways:

* `calibration="map"` (default): the bias with which the slant values fit the global
  ionosphere map of CODE best;
* `calibration="local"`: together with a model of the vertical TEC around the station,
  only from its own data, for days without a map.

**Accuracy.** 12 stations between 68° N and 54° S on 2026-10-13 and 2026-11-20.
Receiver biases against those that CODE estimates for the same receivers:

| calibration | GPS, scatter | Galileo, scatter |
|---|---:|---:|
| map | 0.15-0.20 ns (0.5 TECU) | 0.09-0.11 ns (0.25 TECU) |
| local | 0.8 ns (2.3 TECU) | 1.0-1.1 ns (2.5 TECU) |

CODE determined its biases together with the map, so this shows that the slant delays
are right, not how accurate the map itself is (a few TECU). The local model is
independent of it: the vertical TEC above the station differs from the map by 1.6 TECU
RMS at latitudes above 30°, but by 4.3 TECU closer to the equator, where the electron
content is too uneven for a simple model around one station.

The bias refers to the codes used (`tec.info["codes"]`). CODE lists the GPS biases for
C1W, we mostly use C1C; Septentrio PolaRx5 receivers measure these two about 1 ns
apart, which was taken into account in the table (a common offset of 0.3 ns, from the
satellites, remains).

## ROTI

```python
from pygnsslab import io
from pygnsslab.atmosphere import roti
from pygnsslab.orbits.broadcast import BroadcastEphemeris

result = roti(io.read_rinex_obs(obs_file), BroadcastEphemeris(io.read_rinex_nav(nav_file)))
result.roti                      # (windows, satellites) [TECU/min]
result.station()                 # mean of the satellites per window
```

ROTI is the standard deviation over five minutes of the TEC change per minute (Pi et
al. 1997), from the difference of the two phases. It needs no products and no
calibration. Quiet: below 0.05; values above 0.5 are usually taken for irregularities.
A cycle slip of the same small number of cycles on both frequencies looks like a jump of
the TEC (one cycle: ROTI about 0.3) if the receiver does not flag it.
A slip of one cycle on a single frequency that the receiver does not flag (1.8 to 2.3 TECU) stays below the limit as well
and gives a ROTI of 1.1 to 1.4 for one satellite in one window. Look at several satellites before you call it a disturbance.

**ROTI and ambiguity resolution.** The one-hour cold starts of
[the convergence study](../studies/ppp_ar_convergence/README.md) (kinematic, POTS, KIRU,
NKLG, MGUE), separated by the mean ROTI of the hour:

| engine | first fix, 90 % of the sessions: ROTI < 0.2 | ROTI > 0.2 | float after the first fix, per session: ROTI < 0.2 | ROTI > 0.2 |
|---|---:|---:|---:|---:|
| ionosphere-free, default | 16.5 min | 26.5 min | 0.2 min | 1.2 min |
| uncombined, default | 23.5 min | 22.1 min | 0.4 min | 3.0 min |
| ionosphere-free, `--fast-ar` | 8.0 min | 9.2 min | 0.1 min | 0.4 min |
| uncombined, `--fast-ar` | 6.9 min | 7.3 min | 0.1 min | 0.4 min |

Only 8 of the 192 sessions are disturbed (NKLG after sunset, KIRU in the auroral zone),
so this shows a tendency. With the former default for the random walk of the slant delays
(4 instead of 20 mm/√s, too stiff for such an ionosphere) the uncombined engine lost the
fix for 15.9 minutes per disturbed session.

## Limits

* PWV needs the VMF3 files, which appear about a day later, and at least some hours of
  data. It is meant for post-processing.
* TEC is that of a thin shell at 450 km; below 20° elevation the vertical values are
  unreliable, and the plasmasphere is included.
* Only the first-order ionospheric delay is considered.

## References

* Bevis et al. (1992), J. Geophys. Res. 97(D14); (1994), J. Appl. Meteorol. 33
* Pi, Mannucci, Lindqwister & Ho (1997), Geophys. Res. Lett. 24(18)
* Hersbach et al. (2020), The ERA5 global reanalysis, Q. J. R. Meteorol. Soc. 146
