# Accuracy

## All engines on the same data

Twelve stations all over the world on four days of 2026, seven baselines; median error, horizontal / up, in millimetres
([the complete table](../studies/accuracy_matrix/README.md) has every constellation and signal, the RMS and the weak spots; it is computed again before every release):

| | 24 h at rest | 1 h at rest | as if moving, every 30 s |
|---|---:|---:|---:|
| PPP, GPS | 2.1 / 3.0 | 5.2 / 12.7 | 9.2 / 19.4 |
| PPP, GPS + Galileo | 1.8 / 2.5 | 4.6 / 8.0 | 8.1 / 15.3 |
| PPP, four constellations | 2.3 / 2.6 | 4.3 / 6.6 | 7.2 / 13.3 |
| uncombined PPP, GPS + Galileo + BeiDou, three frequencies (not smoothed) | 3.1 / 2.5 | 4.2 / 6.9 | 27.3 / 38.4 |
| PPP with one frequency, GPS + Galileo (not smoothed) | 26 / 19 | 86 / 55 | 123 / 157 |
| baselines of 15 m to 92 km, four constellations | 2.4 / 3.7 | 4.6 / 8.6 | 9.2 / 17.3 |
| code alone, two frequencies, GPS + Galileo | | | 541 / 1153 |

## Compared with other software

The same observations and the same reference; median error, horizontal / up, in millimetres. For every row RTKLIB counts with the version (2.4.3 b34, RTKLIB-EX 2.5.1 or its development
version) and the settings that did best, chosen with the results. All rows, the rules and what went wrong: [studies/other_software](../studies/other_software/README.md).

| | pygnsslab | RTKLIB | CSRS-PPP |
|---|---:|---:|---:|
| PPP, one day at rest, 12 stations | 2.2 / 2.0 | 3.4 / 10.3 | **1.3 / 2.0** |
| PPP, as if moving, typical epoch of the same days | 5.6 / 8.5 | 14.8 / 16.7 | **3.7 / 6.7** |
| PPP, one hour at rest, GPS + Galileo, 72 sessions | **3.6 / 7.9** | 15.0 / 19.1 | |
| the same without integers, which RTKLIB cannot resolve in PPP | 14.6 / 11.4 | 15.0 / 19.1 | |
| baselines of 15 m to 92 km, as if moving, four constellations, typical epoch | 5.6 / 10.2 (98 % fixed) | 4.7 / 12.9 (65 % fixed) | |
| code alone, two frequencies, GPS + Galileo, typical epoch | 468 / 800 | 473 / 868 | |
| six drives through Tokyo and Nagoya, forward, no IMU: share of the way with a 3D error below 50 cm | 45 % | **86 %** | |

**In cities RTKLIB-EX is clearly better**, with the settings that its authors made for these drives. It uses all five epochs per second of the receiver in the car, pygnsslab only those that the base station has too, one per second; with one
epoch per second it reaches 54 %. pygnsslab has 34 % with its default constellations, and 64 % with an IMU and the best settings known. The online service CSRS-PPP is the most accurate in PPP.

## Single tests

These results come from separate studies with other stations and days. The tables from here on were made when the method in question was added, some with version 0.4.0; they show the effect of the method. With the present version daily static
positions differ from those of 0.8.0 by 0.2 mm (median; 95 % of them by less than 2 mm), and kinematic ones are somewhat better. The accuracy of the present version is in the first table.

### Static PPP

Results of `examples/validate_ppp.py` for 2024-04-09 (30 s data, 24 h, CODE
final products, default settings), compared with the station coordinates of
the CODE daily SINEX solution of the same day.

Final estimate minus reference [mm]

| station | GPS: E | N | U | 3D | GPS+Galileo: E | N | U | 3D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZR | 0.6 | 1.4 | 4.9 | 5.1 | 1.7 | 1.3 | 3.5 | 4.1 |
| ZIMM | 0.6 | 1.7 | -0.7 | 1.9 | – | – | – | – |
| MATE | 0.0 | 1.0 | 4.0 | 4.2 | 1.8 | 0.7 | 2.7 | 3.3 |
| POTS | 0.3 | 0.9 | 7.8 | 7.9 | 0.1 | 0.7 | 6.1 | 6.1 |
| GOPE | -0.1 | 1.8 | 9.1 | 9.3 | 0.5 | 1.3 | 8.7 | 8.8 |
| BRUX | -2.2 | 2.0 | 1.4 | 3.3 | -1.6 | 1.4 | -0.2 | 2.1 |
| ISTA | 2.3 | 0.0 | -0.4 | 2.3 | 1.4 | 0.2 | -3.0 | 3.3 |
| ABMF | -10.7 | 1.5 | -7.5 | 13.2 | -4.0 | 3.2 | -1.8 | 5.4 |
| **RMS** | **4.0** | **1.4** | **5.5** | | **2.0** | **1.5** | **4.5** | |

The ZIMM file of that day contains GPS only. ABMF (Guadeloupe) is the
outlier: its GPS-only east component is off by 11 mm while a Galileo-only
solution agrees to 1 mm. The cause is not established; no ocean loading
correction was applied (no BLQ file), which is a candidate for an island
site.

### Kinematic PPP

Station treated as moving, position re-estimated at every epoch; epoch-wise RMS over the whole day [mm]

| station | GPS: E | N | U | GPS+Galileo: E | N | U |
|---|---:|---:|---:|---:|---:|---:|
| WTZR | 6.4 | 8.0 | 17.5 | 4.1 | 5.9 | 14.3 |
| ZIMM | 7.4 | 5.9 | 14.3 | – | – | – |
| MATE | 6.9 | 6.4 | 18.3 | 5.4 | 4.3 | 13.0 |
| POTS | 6.5 | 7.6 | 16.9 | 4.5 | 5.1 | 15.8 |
| GOPE | 6.4 | 6.7 | 18.2 | 5.7 | 5.8 | 15.9 |
| BRUX | 8.0 | 6.7 | 10.0 | 8.1 | 5.9 | 13.5 |
| ABMF | 12.7 | 11.3 | 26.2 | 7.9 | 8.8 | 23.3 |
| ISTA | 39.8 | 13.1 | 29.9 | 44.8 | 23.1 | 38.7 |

These are smoothed solutions (the default in kinematic mode). With the
forward filter alone the same GPS runs give 65 / 43 / 88 mm, dominated by
the convergence at the start of the day and after losses of lock. ISTA lost
lock on all satellites 17 times that day, which still shows after smoothing.

A full day at 30 s takes 15–30 s per station on one core.

### Ambiguity resolution

Same day and stations (ZIMM tracks GPS only),
CODE final products with their phase biases and attitude files, ANTEX
version `igs20_2309`. Static sessions of different length, cut out of the
day one after the other; RMS of the final position of each session against
the CODE coordinates [mm]:

| session | systems | sessions | fixed | float: E | N | U | fixed: E | N | U |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 min | GPS | 384 | 88 % | 58.6 | 21.1 | 44.7 | 4.9 | 5.3 | 17.9 |
| 30 min | GPS+Galileo | 384 | 96 % | 29.4 | 13.6 | 31.7 | 3.5 | 4.0 | 14.8 |
| 1 h | GPS | 192 | 100 % | 27.2 | 10.0 | 25.5 | 3.6 | 4.2 | 14.2 |
| 1 h | GPS+Galileo | 192 | 100 % | 17.3 | 7.1 | 19.3 | 3.1 | 3.4 | 13.0 |
| 2 h | GPS | 96 | 100 % | 14.0 | 5.3 | 15.0 | 3.1 | 3.3 | 11.8 |
| 2 h | GPS+Galileo | 96 | 100 % | 8.3 | 4.5 | 13.2 | 2.7 | 2.9 | 11.1 |
| 24 h | GPS | 8 | 100 % | 4.0 | 1.5 | 5.5 | 0.6 | 1.5 | 6.6 |
| 24 h | GPS+Galileo | 8 | 100 % | 1.9 | 1.6 | 4.2 | 0.7 | 1.8 | 4.8 |

The float and fixed columns refer to the same (fixed) sessions; such a table
is produced by `python examples/validate_ppp.py 2024-04-09 WTZR POTS ...
--systems GE --ar --session 1`. Among the
30-minute sessions one fixed GPS-only solution is off by more than 3 cm
horizontally (4.5 cm); none of the others. The 11 mm east offset of the
GPS-only float solution at ABMF becomes 0.7 mm.

Kinematic, forward filter restarted every hour (192 one-hour sessions), which
shows how fast a fixed solution is available:

| | GPS | GPS+Galileo |
|---|---:|---:|
| time to the first fixed epoch, median / 90 % | 23 / 40 min | 10 / 23 min |
| fixed epochs, all / after the first 30 minutes | 55 % / 88 % | 76 % / 98 % |
| horizontal RMS of the fixed epochs | 8.9 mm | 7.5 mm |
| horizontal RMS of the float solution at these epochs | 80 mm | 56 mm |
| fixed epochs off by more than 5 cm horizontally | 7 of 12 739 | 10 of 17 540 |

The largest of these errors is 15.8 cm with GPS and 5.8 cm with GPS+Galileo.

Kinematic over the whole day: the smoothed solutions are fixed at 100 % of
the epochs (96–99 % at ISTA with its 17 losses of lock), the forward filter
at 100 % after the first hour (77–87 % at ISTA). The fixed epochs have an
RMS of 4–8 mm in east and north (9 mm at ABMF) and 12–26 mm in height;
no fixed epoch is off by more than 5 cm horizontally. Compared with the
smoothed float solution the gain is modest (e.g. ZIMM east 7.4 → 4.7 mm),
compared with the forward float solution it is large (POTS after the first hour, east 25 → 5 mm).

![Kinematic PPP of POTS with and without ambiguity resolution](images/pots_kinematic_ar.png)

*POTS, GPS only, forward filter without smoothing
(`pygnsslab ppp POTS --date 2024-04-09 --mode kinematic --no-smoothing --ar --plot ...`):
the float solution needs hours to settle in the east component, the fixed
one is at the centimetre level 20 minutes after the start.*

The same one-hour static sessions with the Wuhan all-frequency rapid
products (now the default for ambiguity resolution) give practically the
same result as CODE on these open-sky stations: all 192 sessions fixed,
RMS 3.2 / 3.2 / 13.8 mm (east / north / up) for GPS+Galileo against
3.1 / 3.4 / 13.0 mm with CODE, and 3.2 / 3.3 / 13.9 mm with BeiDou-3 added.
The benefit of the Wuhan products shows where the CODE Galileo biases fail
or BeiDou helps, as in the car drive below.

Three things turned out to be necessary for reliable fixing, and are done
automatically by `ppp_auto(..., ambiguity_resolution=True)`: the antenna
corrections also on the Melbourne-Wübbena combination; the satellite antenna
offsets of the ANTEX version the products were computed with (the offsets of
G28 were changed by 27 mm in the meantime, a quarter of a narrow-lane cycle);
and rejecting partial fixes that leave the position essentially float.

### Products with incomplete biases (lenient signal matching)

Many
analysis centres publish phase biases for a subset of the tracking modes
(NRCan GPS `L1W`/`L2W` only; JAXA and GFZ no Galileo `C1X`/`C5X`), so with
exact matching their products fix nothing at receivers that track other
modes. 2026-10-12, WTZR, ALIC, UNB3, two 6 h kinematic sessions each,
forward filter, 2-minute arcs:

| product | constellations | fix rate, strict | fix rate, lenient | fixed H / U RMS [cm] |
|---|---|---:|---:|---|
| CODE `COD0OPSFIN` | GE | 96.6 % | 96.6 % (identical) | 1.0 / 2.2 |
| NRCan `EMR0OPSFIN` | G | 0.0 % | 88.9 % | 1.2 / 2.5 |
| JAXA `JAX0MGXFIN` | GE | 61.2 % | 96.0 % | 1.1 / 2.4 |
| GFZ `GFZ0MGXRAP` | GE | 60.8 % | 91.0 % | 1.0 / 2.2 |

The GFZ attitude files (ORBEX with an empty `FRAME_TYPE`) were rejected
before; they are now read as Earth-fixed and checked against the orbit
(details in the [guide](guide/ppp-ambiguities.md#attitude-files-orbex-without-a-frame-type)).

### Baselines

Pairs of stations with coordinates in the CODE solution of
2024-04-09, 24 hours at 30 s, broadcast ephemerides
(`pygnsslab relative ROVER BASE --date 2024-04-09 --systems GE --compare`).
Static: estimated minus published baseline. Kinematic: RMS of the epoch
solutions with fixed ambiguities, which are all epochs unless noted.

| rover - base | length | static: E | N | U [mm] | kinematic RMS: E | N | U [mm] | fixed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WTZZ - WTZR | 1.6 m | 0.4 | 1.0 | -1.5 | 1.3 | 1.8 | 3.3 | 100 % |
| MAT1 - MATE | 10.7 m | -2.2 | -1.7 | 0.0 | 2.7 | 2.5 | 4.1 | 100 % |
| ZIM2 - ZIMM (GPS) | 18.8 m | 0.2 | 0.5 | 1.5 | 1.7 | 2.2 | 4.2 | 100 % |
| JOZ2 - JOZE | 84 m | -1.9 | -1.1 | -7.9 | 2.1 | 2.2 | 8.8 | 100 % |
| SUTM - SUTH | 142 m | 2.8 | 2.5 | 1.5 | 3.1 | 2.8 | 3.2 | 100 % |
| HARB - HRAO | 2.1 km | 4.2 | 1.8 | -6.2 | 8.6 | 6.0 | 18.2 | 100 % |
| KIR0 - KIRU | 4.5 km | -1.3 | -0.6 | -1.8 | 4.9 | 6.4 | 15.1 | 99.7 % |
| TID1 - STR2 | 9.6 km | -0.2 | -1.0 | -6.1 | 5.0 | 5.7 | 14.5 | 99.7 % |
| BOGO - JOZE (GPS) | 42.1 km | -1.5 | 1.9 | -0.9 | 6.6 | 10.6 | 21.4 | 97 % |

The kinematic RMS includes the offset seen in the static column (the 8 mm
height difference of JOZ2 - JOZE with its two different antenna types, for
instance). The largest horizontal error of a fixed kinematic epoch is 7 to
11 mm on the baselines up to 142 m and 29 to 42 mm on the longer ones.
Zero baseline (ZIM3 and ZIM2 share an antenna): 0.1 / 0.1 / 0.2 mm static,
0.1 / 0.1 / 0.3 mm epoch scatter. Without the ionospheric parameters the
two longest baselines came out 19 and 62 mm (2 and 1.5 ppm) too short on
this day near the solar maximum.

### Baselines with one frequency

15 pairs of permanent stations on two days that were not used to choose the settings, L1 and E1 only,
224 sessions of two hours that start without any information
(`studies/single_frequency_baselines/validate.py`, [study](../studies/single_frequency_baselines/README.md)):

| length | static: fixed after 5 / 10 / 20 / 60 min [%] | static, RMS after 2 h, E / N / U [mm] | as if moving: epochs fixed | RMS of the fixed epochs, E / N / U [mm] |
|---|---:|---:|---:|---:|
| up to 3 km | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 98 % | 3 / 8 / 11 |
| 3 to 10 km | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 93 % | 6 / 7 / 17 |
| 11 km | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 86 % | 9 / 9 / 26 |
| 19 to 24 km | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 45 % | 13 / 24 / 48 |

Five low-cost receivers with patch antennas 4 to 8 km from the base reach 2 to 9 mm horizontally after two hours; two more with an obstructed
sky are fixed late or never. With two frequencies the same sessions end at 2 / 2 / 7 mm (3 to 10 km) and 4 / 7 / 19 mm (19 to 24 km). Beyond some 15 km one in ten fixed sessions is more than 3 cm off, and near the
magnetic equator the errors begin at a few kilometres: with one frequency the ionosphere stays in the position.

### Two antennas, heading and pitch

Geodetic antennas with a free view of the sky, two frequencies, about 20 000 epochs
(`studies/moving_base`, [study](../studies/moving_base/README.md)):

| pairs of permanent stations at rest, processed as if both moved | distance | heading, RMS | pitch, RMS |
|---|---:|---:|---:|
| the two shortest (used during the development) | 1.6 and 1.8 m | 0.05 - 0.06° | 0.13 - 0.16° |
| WTZA - WTZR | 3.1 m | 0.03° | 0.07° |
| GOP6 - GOPE | 4.1 m | 0.01° | 0.03° |
| DELF - DLF1 | 14.3 m | 0.004° | 0.009° |
| the worst of 14 pairs, WUH2 - WUHN | 3.9 m | 0.07° | 0.16° |

With one frequency, GPS only and six satellites the ambiguities are fixed at 70 % of the epochs, the first time after 11 minutes; with the known distance of the
antennas at 91 %, from the first epoch on.

In a simulated drive with bends (15 m/s, real observations moved onto two antennas 1 m apart) the heading is good to 0.07° and the pitch to 0.15°. If one receiver measures 4 ms
later than the other and the antennas stand side by side, the heading would be 3.4° wrong; with the correction it is good to 0.08°.

Real motion: a car as moving base and a station at rest as rover, 50 minutes through a city: at all 1019 epochs with fixed ambiguities
the vector agrees with the ordinary baseline of the same data (median difference 0.04 mm, largest 8.5 mm). The station measured 0.84 ms after the car; without the
correction for this time the median difference would be 7 mm.

### GLONASS ambiguities in baselines

12 zero and short baselines (up to
59 m) between Septentrio, Leica, Javad and Trimble receivers of the EPN,
2026-10-12, four 6-hour windows each in kinematic mode
(`python examples/glonass_rtk_validation.py`). The GLONASS inter-frequency
bias rate between the receivers (up to 30 mm per frequency channel) is
confirmed from the RINEX header or estimated from the data; GLONASS is then
fixed in 97-100 % of the epochs. With an obstructed sky (30° elevation
mask), fixed epochs and fixed epochs more than 5 cm wrong over all 12
baselines:

| constellations | fixed | wrong fixes |
|---|---:|---:|
| GPS | 97.6 % | 588 (1.7 %) |
| GPS + GLONASS | 99.6 % | 33 (0.1 %) |
| GPS + Galileo | 99.9 % | 36 |
| GPS + Galileo + GLONASS | 100.0 % | 0 |

At 10° there is no wrong fix with any combination. The estimated rates of
different sites close within 0.3 mm per channel; the header records of the
Trimble receivers are 6 mm per channel off and are therefore only used
once the data confirm them. Details: [GLONASS ambiguity
resolution](glonass.md).

### Moving receivers (open data from Zenodo)

The tests above use antennas
that do not move. A public car drive was processed as well
([Zenodo 19347614](https://doi.org/10.5281/zenodo.19347614), CC BY 4.0):
Septentrio PolaRx5S with a choke-ring antenna (the record only says "kinematic receiver"; the route
along streets at up to 60 km/h is that of a car), 1 Hz, 50 minutes on
2025-11-27, driving from the city centre to the EPN station
JOZE (base, PolaRx5) with stops at traffic lights; the baseline shrinks from
14 km to 0.4 km. No reference trajectory is included, so the same data were
also processed with RTKLIB 2.4.3 (`rnx2rtkp`, kinematic, combined
forward/backward, GPS+Galileo).

![Route of the car drive on OpenStreetMap, coloured by the ambiguity status of each epoch](images/car_drive_route.png)

*The kinematic baseline solution of the car drive (rover WUT0 relative to
JOZE, GPS+Galileo, broadcast orbits), drawn with
`python examples/kinematic_zenodo.py --no-ppp --map route.png`. Far from the
base the ambiguities stay float; within about 2 km they are fixed at most
epochs. Map tiles © OpenStreetMap contributors.*

Fixed epochs and their agreement with the fixed RTKLIB epochs (horizontal
median and 95 %, number of epochs more than 5 cm apart, height median):

| | fixed: all | first 30 min (14-3 km) | last 20 min (2-0.4 km) | both fixed | horizontal | > 5 cm | height |
|---|---:|---:|---:|---:|---:|---:|---:|
| pygnsslab, GPS+Galileo | 34 % | 3 % | 80 % | 623 | 6.4 / 15 mm | 4 | 19 mm |
| pygnsslab, GPS+Galileo, `iono_sigma_ppm=1` | 48 % | 20 % | 91 % | 689 | 3.1 / 16 mm | 4 | 12 mm |
| pygnsslab, GPS only | 43 % | 17 % | 81 % | 615 | 6.6 / 23 mm | 2 | 48 mm |
| RTKLIB, broadcast ionosphere | 38 % | 21 % | 66 % | | | | |
| RTKLIB, ionosphere estimated | 25 % | 0 % | 63 % | | | | |

At half of the epochs that differ by more than 5 cm the two RTKLIB variants
also differ from each other by several centimetres. The height differences
include the different antenna and ionosphere modelling of the programs.
Kinematic PPP-AR of the car (smoothed, 1 Hz) against the fixed baseline
solution, at the epochs where both are fixed, median [cm]:

| products, constellations | PPP epochs fixed | both fixed | east | north | up | horizontal median / 95 % |
|---|---:|---:|---:|---:|---:|---:|
| Wuhan all-frequency rapid, GPS+Galileo+BeiDou-3 (default) | 43 % | 901 | 0.0 | 0.3 | −1.3 | 1.3 / 2.5 |
| Wuhan all-frequency rapid, GPS+Galileo | 38 % | 804 | 0.0 | 0.4 | −0.9 | 1.3 / 2.2 |
| Wuhan all-frequency rapid, GPS | 5 % | 140 | −0.2 | 0.0 | −6.8 | 0.9 / 1.6 |
| CODE final, GPS | 0 % | 2 | | | | |
| CODE final, GPS+Galileo | 0 % | 0 | | | | |

The float solution of the same run (Wuhan, three constellations) is
−5.0 / −16.9 / 6.8 cm (east / north / up, median) from the baseline
solution. The arcs are short in the city (median 76 s between signal
blockages), so a narrow-lane integer is rarely well enough determined; with
GPS alone the ambiguities are fixed only in two minutes near the base. Two
settings were needed for any fix at all: the same signals for all
satellites of a constellation (GPS C1C/L1C and C2W/L2W, Galileo C1C/L1C and
C5Q/L5Q, BeiDou C2I/L2I and C6I/L6I; chosen per satellite, the GPS
satellites fell into four groups with different receiver biases, each too
small) and arcs from 2 minutes on instead of 10. With the CODE products
practically no epoch is fixed; with the Wuhan products the base JOZE, computed
as if moving, is fixed at 95 % of the epochs of the forward filter, first fix after 152 s,
height RMS 0.7 cm. Sharing one receiver clock with BeiDou-3, the BeiDou-2
satellites spoil the float solution by decimetres (the Wuhan BeiDou-2 clocks
are 15 m off in the code datum); with their own inter-system bias they
improve it slightly, but fewer epochs are fixed, so they are not used by
default ([BeiDou-2 in PPP](beidou.md)). Not every fix is right:
the fixed stretch between minutes 5 and 8, where the baseline solution is
float, drifts to 20 cm north of the float solution.

![Kinematic PPP minus the fixed baseline solution, float and fixed epochs](images/car_drive_ppp_ar.png)

*`python examples/kinematic_zenodo.py --ppp-plot ppp.png` (Wuhan products,
GPS+Galileo+BeiDou-3); shaded: epochs where the baseline solution is fixed.*
The run is reproduced by `python examples/kinematic_zenodo.py`;
`--ppp-ac COD --ppp-systems G` gives the CODE run.

This data set exposed two weaknesses that are corrected now: the code was
weighted too optimistically for a moving antenna (0.3 m), which made the
float solution over-confident and let wrong integers pass the ratio test
(91 of 600 epochs in a 10-minute window, and 47 of 315 commonly fixed
epochs of the GPS-only drive; with 1 m: 4 and 2), and the ionospheric
constraint was computed once from the mean baseline length instead of the
current one. Before these changes 11 % of the epochs were fixed.

### GNSS with an IMU (open data of drives through cities)

Seven drives with a reference trajectory of a much better inertial system
([studies/gnss_ins](../studies/gnss_ins/README.md)): one through Austin (TEX-CUP), with which the method was developed, and six through Tokyo and Nagoya
([PPC-Dataset](https://github.com/taroz/PPC-Dataset), MIT licence), processed afterwards with unchanged settings. One position per second, GPS, GLONASS and Galileo, smoothed; seconds without a
position count as misses:

| 3D error below 10 cm / 50 cm / 1 m | RTK without IMU | RTK + IMU, loose | RTK + IMU, tight | PPP without IMU | PPP + IMU, tight |
|---|---:|---:|---:|---:|---:|
| Austin, 83 min, base station at most 3 km away | 64 / 75 / 82 % | 76 / 90 / 92 % | **92 / 100 / 100 %** | 11 / 58 / 72 % | 41 / 94 / 100 % |
| Tokyo, three drives, 2 h, at most 5.7 km | 45 / 63 / 72 % | 56 / 76 / 84 % | **74 / 92 / 97 %** | 0 / 30 / 65 % | 0 / 42 / 94 % |
| Nagoya, three drives, 1.2 h, 7 to 10 km | 3 / 28 / 58 % | 1 / 19 / 36 % | 6 / 18 / 65 % | 0 / 0 / 23 % | 0 / 13 / 30 % |

The IMU closes the gaps and removes the large errors, but where the ambiguities are not fixed, as in Nagoya, reflected signals still make the position wrong by decimetres and the height by metres.
In the competition for which the Japanese data were made, the best three programs reached 78 to 86 % of the way within 50 cm in real time; pygnsslab reaches 49 % in this way (without smoothing) with its default settings,
and 64 % with BeiDou, QZSS and `iono_sigma_ppm=1`, which was tried after the results were known.

### A second day, worldwide

2025-07-15, 14 stations on all continents
(ALIC, BAKO, DGAR, HRAO, ISTA, KIRU, KOUR, MAS1, MCM4, MKEA, REYK, SUTH, THTG,
TSKB), GPS+Galileo where the file has both:

| | E | N | U | mean 3D |
|---|---:|---:|---:|---:|
| static, final minus reference, RMS over stations [mm] | 2.0 | 2.1 | 5.6 | 5.7 |
| kinematic, epoch-wise RMS over the whole day [mm] | 10.4 | 8.9 | 24.4 | 26.9 |

The largest static differences are 11 mm (height at MCM4 and SUTH). On six of
these stations, single-constellation static solutions differ from the
reference by 4.0 mm (Galileo), 9.2 mm (GLONASS) and 11.1 mm (BeiDou) in the
mean, and the four-constellation solution by 4.5 mm.

With ambiguity resolution (13 of these stations, everything downloaded
automatically, 56 to 382 ambiguities fixed per station): static 24 h RMS
1.6 / 1.9 / 7.7 mm in E / N / U against 2.0 / 2.2 / 5.7 mm float. The
horizontal components improve, the height does not; it is 2 mm worse in the
RMS, with the largest change at the island station DGAR (-4 → -14 mm). Ocean
tide loading was not corrected in these runs, and a fixed solution has no
float ambiguities left that could absorb such errors.

The first and last minutes of a day can be degraded by a few centimetres
with the IGS combined products: their orbits end at 23:45 and are continued
with the next day's solution, and the combined clocks are not consistent
with that blend (seen as a 1 cm clock step for G06 in the last minute of the
test day). The CODE products do not show it.

Other checks made during development: the Hatanaka decompression reproduces
the output of the reference `CRX2RNX` tool on ten daily files; broadcast and
precise orbits agree to 0.9–2.8 m (median, per constellation); the SP3
interpolation reproduces withheld 5-minute nodes from 15-minute data to
0.6 mm (median); the GPT2w and GPT3 implementations reproduce the published
verification series of TU Wien, and the VMF3 mapping functions agree with
the reference code to 1e-14.

### Troposphere models

The a priori zenith total delay of VMF3 differs
from the CODE final estimates by 12-15 mm RMS (about 300 stations, one week
in November and one in July 2025), against 40-42 mm for GPT3/GPT2w; details,
the effect on static and kinematic PPP and a figure in
[Troposphere models](troposphere.md#8-validation).

### Earlier first fix (option)

`ARConfig.fast()` and `UCPPPConfig.fast()`
(`--fast-ar`) select a ratio test threshold by the number of ambiguities, hold
accepted integers while they agree with the float solution, and accept wide
lanes by their measured accuracy. One-hour cold starts of POTS, KIRU, NKLG and
MGUE on 2026-10-13 and 2026-11-20 (30 s, Wuhan rapid products, forward filter),
which were not used to choose the settings:

| one-hour cold starts (192 per row) | first fix, median / 90 %: default | option | wrong epochs (sessions): default | option |
|---|---:|---:|---:|---:|
| ionosphere-free (`ppp`), static | 10.5 / 25.0 min | 7.0 / 10.0 min | 4 (2) | 5 (1) |
| ionosphere-free (`ppp`), kinematic | 10.0 / 17.0 min | 6.0 / 8.5 min | 5 (1) | 0 (0) |
| uncombined (`ppp_uc`), static | 13.0 / 28.0 min | 4.5 / 12.0 min | 0 (0) | 0 (0) |
| uncombined (`ppp_uc`), kinematic | 13.0 / 23.5 min | 4.5 / 7.0 min | 0 (0) | 0 (0) |

The default runs use GPS and Galileo, the option adds BeiDou-3. A fix counts as
wrong if it is more than 5 cm (horizontally) or 10 cm (height) from the smoothed
24-hour solution of the day. It is not the default because it was tuned with little data (four
stations on one day and one car drive) and needs many satellites: with GPS and
Galileo only, the ionosphere-free engine had 37 wrong epochs against 9 with the
default rules. Details, and what was tried without success:
[studies/ppp_ar_convergence](../studies/ppp_ar_convergence/README.md).

### Uncombined PPP and network RTK

Both were compared with the other
methods in a study of 36 two-hour kinematic cold starts of the EPN station
MOPS (Modena) in a network of seven EPN stations 23-136 km apart, 25-27
November 2025 (report, scripts and data:
[studies/po_valley_rtk_ppp](../studies/po_valley_rtk_ppp/README.md)):

| solution | time to first fix, median | converged (5 cm H, 10 cm U), median / 90 % | H / U RMS after convergence [cm] |
|---|---|---|---|
| RTK to the nearest station (35 km) | 12.8 min | 12.0 / 15.0 min | 0.8 / 1.6 |
| network RTK, FKP (best of VRS, FKP, MAC) | **2.5 min** | 4.5 min / not within 2 h in 8 % | 1.0 / 1.9 |
| PPP-AR, ionosphere-free | 8.8 min | **8.8 / 14.0 min** | 0.7 / 1.7 |
| uncombined PPP-AR, 3 frequencies + GIM | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 |

Network RTK is the fastest in quiet hours and fails around midday, when the
interpolated ionosphere of this sparse network is off by about 5 cm; the
ionosphere-free PPP-AR is the most robust. The third frequency and the
global ionosphere map did not shorten the convergence of the uncombined
engine. A 24-hour static uncombined solution of WTZR (2024-04-09, GPS and
Galileo on three frequencies, Wuhan products,
`pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare`) fixes
99 % of the epochs and its final (float) position is 2.4 / -1.8 / 1.8 mm
(E / N / U) from the CODE coordinates, against 0.7 / -1.1 / 0.6 mm with the
ionosphere-free engine (`ppp --ar`). In the car drive the uncombined engine fixes 4 % of
the epochs (forward filter, GPS+Galileo+BeiDou-3), the ionosphere-free one
13 % forward and 43 % smoothed
(`python examples/kinematic_zenodo.py --no-ppp --uc`).
