# RTK, network RTK and PPP at one station: Po Valley, November 2025

How long does each positioning method need, from a cold start, before it
delivers centimetre coordinates, and how accurate are they then? One EPN
station in the middle of a group of EPN stations is processed as a
kinematic user with

1. single-baseline RTK to each surrounding station,
2. network RTK from the surrounding stations: VRS, FKP and MAC,
3. PPP float,
4. PPP with ambiguity resolution (PPP-AR, ionosphere-free combination),
5. uncombined PPP-AR with three frequencies, constrained by a global
   ionosphere map,

and compared with the coordinates of the EPN daily combined SINEX solution.
Everything runs with pygnsslab; network RTK and the uncombined PPP engine
were added for this study (`pygnsslab.positioning.network`,
`pygnsslab.positioning.ppp_uc`).

## Short answer

| | time to first fix, median | converged (5 cm H, 10 cm U), median / 90 % | accuracy after convergence (H / U RMS) |
|---|---|---|---|
| RTK to the nearest station (BOLG, 35 km) | 12.8 min | 12.0 / 15.0 min | 0.8 / 1.6 cm |
| RTK to the farthest stations (85-103 km) | 18-22 min | 17-21 / 21-33 min | 0.8-1.0 / 1.6-2.1 cm |
| network RTK (FKP, best of the three) | **2.5 min** | 4.5 min / **not within 2 h in 8 % of the sessions** | 1.0 / 1.9 cm |
| PPP float | - | 22.0 / 37.3 min | 1.8 / 2.4 cm |
| PPP-AR (ionosphere-free, WUM) | 8.8 min | **8.8 / 14.0 min** | 0.7 / 1.7 cm |
| uncombined PPP-AR, 3 frequencies + GIM | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 cm |

* **Network RTK is by far the fastest when the ionosphere is quiet**: at
  night and in the evening it fixes within 1-3 minutes. Around midday
  (10-16 UTC) our network corrections are not good enough: the median
  convergence of those sessions is beyond 100 minutes, and 2 % of all fixed
  epochs are wrong. The stations are 23-136 km from the master; with this
  spacing the interpolated ionosphere is off by 5 cm (95 %) at the user,
  which the rover cannot absorb (details below).
* **PPP-AR (ionosphere-free) is the most robust method**: 8.8 min median,
  14 min for 90 % of the sessions, no wrong fixes, the same accuracy as RTK.
  It is faster than single-baseline RTK over 35 km (12 min) in this
  network, and it needs no reference station.
* **A third frequency and the global ionosphere map do not shorten the
  convergence** here. The uncombined engine is 4-6 minutes slower than the
  ionosphere-free one already with two frequencies; the GIM changes
  nothing measurable (its 2-5 TECU accuracy is 30-80 cm of delay, far from
  what ambiguity resolution needs). With GPS L5 the convergence gets
  slower (see "Open points").
* Accuracy is the same once converged: 0.7-1.0 cm horizontal, 1.6-2.6 cm
  vertical RMS for all fixed methods; PPP float stays at 1.8 / 2.4 cm.

## Data and setup

![network](figures/network.png)

| | |
|---|---|
| user station | MOPS (Modena), Leica GR30, LEIAR10 |
| reference stations | BOLG (master, 35 km), MSEL 57 km, CIMO 52 km, PRAT 84 km, VLFR 85 km, ENZA 101 km, GARI 103 km (distances to MOPS) |
| days | 2025-11-25, 26, 27 (DOY 329-331) |
| sessions | 12 two-hour sessions a day, 36 in total, each a cold start |
| processing | kinematic (new position every epoch), forward filter only, 30 s, elevation mask 10° |
| signals | GPS L1C/L2W (+L5Q), Galileo E1/E5a (+E5b); one tracking mode per band |
| RTK, network RTK | broadcast ephemeris (real-time conditions) |
| PPP | Wuhan rapid multi-GNSS products with all-frequency phase biases (WUM0MGXRAP), CODE final GIM |
| reference | EPN daily combined SINEX `EUR0OPSSNX` of each day |

The region was chosen as the densest group of EPN stations with public
daily data around one central station (stations whose neighbours within
120 km surround them best, from the EPN SINEX of 2025-11-27). PAD1
(Padova) would have closed the gap in the north-east, but its compact
RINEX files of these days are malformed (empty epoch records) and were
left out.

Definitions: time to first fix (TTFF) is the first epoch with fixed
ambiguities; the convergence time is the first epoch from which the
horizontal error stays below 5 cm and the vertical error below 10 cm until
the end of the session; a wrong fix is a fixed epoch outside these
limits.

## Results

![convergence](figures/convergence_times.png)

![error vs time](figures/error_vs_time.png)

![accuracy](figures/accuracy.png)

All numbers: [`results/summary.csv`](results/summary.csv) (per solution),
[`results/sessions.csv`](results/sessions.csv) (per session).

| solution | TTFF median / p90 [min] | convergence median / p90 [min] | converged [%] | fixed epochs [%] | wrong fixes [%] | H / U RMS after convergence [cm] | H 95 % all epochs [cm] | satellites |
|---|---|---|---|---|---|---|---|---|
| RTK BOLG (35 km) | 12.8 / 15.0 | 12.0 / 15.0 | 100 | 88.9 | 0.0 | 0.8 / 1.6 | 7.2 | 15.9 |
| RTK MSEL (57 km) | 15.5 / 22.0 | 15.0 / 25.5 | 100 | 86.0 | 0.0 | 0.9 / 1.7 | 10.0 | 16.0 |
| RTK CIMO (52 km) | 16.5 / 25.0 | 15.8 / 23.0 | 100 | 84.4 | 0.03 | 1.0 / 2.0 | 10.7 | 16.0 |
| RTK PRAT (84 km) | 18.5 / 23.8 | 17.8 / 26.8 | 100 | 83.6 | 0.0 | 1.1 / 2.2 | 11.1 | 15.4 |
| RTK VLFR (85 km) | 18.0 / 21.8 | 16.8 / 21.3 | 100 | 84.5 | 0.0 | 0.8 / 1.6 | 10.6 | 16.1 |
| RTK ENZA (101 km) | 18.8 / 25.3 | 18.5 / 25.3 | 100 | 83.0 | 0.0 | 0.8 / 2.0 | 13.0 | 16.0 |
| RTK GARI (103 km) | 22.0 / 32.8 | 21.0 / 32.5 | 100 | 78.3 | 0.0 | 1.0 / 2.1 | 12.4 | 14.7 |
| NRTK VRS | 3.0 / 39.0 | 21.5 / 116.0 | 91.7 | 83.1 | 2.6 | 1.0 / 2.0 | 34.7 | 10.4 |
| NRTK FKP | 2.5 / 21.3 | 4.5 / 113.5 | 91.7 | 89.0 | 2.1 | 1.0 / 1.9 | 28.0 | 10.4 |
| NRTK MAC | 5.5 / 25.8 | 9.0 / 108.5 | 97.2 | 89.1 | 2.3 | 1.0 / 2.0 | 12.6 | 9.2 |
| PPP float | - | 22.0 / 37.3 | 100 | - | - | 1.8 / 2.4 | 12.7 | 16.3 |
| PPP-AR | 8.8 / 15.0 | 8.8 / 14.0 | 100 | 91.7 | 0.0 | 0.7 / 1.7 | 10.5 | 16.3 |
| UC-PPP-AR 2f | 12.8 / 18.0 | 13.5 / 17.8 | 100 | 88.7 | 0.08 | 1.0 / 2.6 | 14.0 | 16.3 |
| UC-PPP-AR 3f | 15.3 / 21.8 | 15.3 / 21.3 | 100 | 86.2 | 0.01 | 1.0 / 2.5 | 14.6 | 16.3 |
| UC-PPP-AR 3f+GIM | 15.8 / 21.8 | 15.3 / 21.0 | 100 | 86.2 | 0.01 | 1.0 / 2.5 | 14.5 | 16.3 |
| UC-PPP-AR 3f(E)+GIM | 14.3 / 18.8 | 14.0 / 18.5 | 100 | 87.8 | 0.07 | 1.0 / 2.6 | 14.5 | 16.3 |

p90: sessions that never converged count with the length of the session, 120 minutes. The values of network RTK near
this length come mostly from the sessions around midday.
3f = GPS L1/L2/L5 and Galileo E1/E5a/E5b; 3f(E) = only Galileo with three
frequencies.

### Single-baseline RTK

![rtk vs length](figures/rtk_vs_baseline_length.png)

The time to fix grows with the baseline length, from 13 min at 35 km to
about 18 min at 85-100 km (GARI, a Topcon receiver with different signal
types, is slowest). Over these distances the ionosphere has to be
estimated, which is why even the shortest baseline needs minutes, not
seconds. Once fixed, all baselines give the same sub-centimetre horizontal
accuracy; no wrong fixes.

### Network RTK

The network processor fixes the double-difference ambiguities between the
master (BOLG) and each auxiliary station with the known coordinates
(static baseline solutions, ionosphere and troposphere estimated). The
integer differences found by the epoch-wise solution are accepted after
ten consistent epochs and then held along the arcs, as a real-time network
processor would. The remaining phase differences are the errors of each
baseline; referred to a pivot satellite they are interpolated to the
user:

* **VRS**: linear combination model (Han & Rizos 1996) over all stations;
  observations of a virtual station at the user's first single-point
  position are generated and the user processes a baseline of a few metres;
* **FKP**: north and east gradients of a plane through the master fitted
  to all auxiliary stations; the user applies them to the master
  observations;
* **MAC**: the user interpolates linearly in the smallest triangle
  master - auxiliary - auxiliary that contains it (BOLG - CIMO - VLFR).

Interpolation is only done where the user lies inside the stations that
have a value (no extrapolation).

How good are the corrections? MOPS was processed as an additional network
station, so its true baseline errors are known (never used for
positioning). Phase error on L1 at the user, all epochs and satellites
([`results/network_interpolation.csv`](results/network_interpolation.csv)):

| | available | median | 95 % | ionospheric part 95 % | non-dispersive part 95 % |
|---|---|---|---|---|---|
| no correction (baseline MOPS-BOLG) | | 1.2 cm | 8.7 cm | 8.5 cm | 3.0 cm |
| VRS | 84 % | 0.8 cm | 6.6 cm | 6.8 cm | 3.2 cm |
| FKP | 84 % | 0.6 cm | 4.9 cm | 5.1 cm | 2.9 cm |
| MAC | 77 % | 0.7 cm | 5.8 cm | 5.9 cm | 2.6 cm |

The corrections remove 30-45 % of the ionospheric error, not more: with
stations 50-140 km from the master the ionosphere is not linear over the
network. At night this is enough and network RTK fixes in 1-3 minutes,
much faster than any other method; between 10 and 16 UTC the residual
errors reach 5-10 cm and the network solutions fail (median convergence of
the network RTK sessions by start time, minutes):

| session start (UTC) | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| FKP | 19.5 | 2.5 | 5.0 | 2.5 | 1.5 | 107.5 | 115.5 | 103.5 | 55.0 | 2.0 | 2.0 | 1.0 |
| MAC | 83.0 | 48.5 | 9.0 | 2.5 | 3.5 | 6.0 | 118.5 | 20.5 | 74.0 | 2.0 | 2.0 | 2.0 |
| RTK BOLG | 12.0 | 13.5 | 11.0 | 13.0 | 10.0 | 11.5 | 10.0 | 15.0 | 13.5 | 12.0 | 13.0 | 9.0 |
| PPP-AR | 8.5 | 10.0 | 6.5 | 14.0 | 5.5 | 10.0 | 6.0 | 11.5 | 8.0 | 11.5 | 10.5 | 7.5 |

Three further limits of this first network implementation:

* the network fixes the ambiguities of low satellites on the long
  baselines only part of the time (60-65 % of the satellite-epochs of the
  50-140 km baselines), so the user receives corrections for about 10
  satellites instead of 16;
* the rover treats the residual ionosphere as 2 cm (1 sigma) whatever the
  conditions; larger values were tried and did not help (the errors are
  not random but biased per satellite);
* there is no quality indicator of the corrections (as RTCM messages 1030
  / 1031 provide), so the rover cannot tell when to trust them less.

VRS, FKP and MAC differ here only by the interpolation (in post-processing
they use the same network solution). FKP's least-squares plane over all
stations was the most accurate; the minimum-norm weights of the VRS
interpolation gave the largest errors; MAC uses only three stations,
which gives it fewer satellites but the fewest failed sessions.

### PPP

PPP-AR with the ionosphere-free combination (the existing engine, WUM
products) needed 8.8 min to the first fix (median, 15 min for 90 % of the
sessions), without wrong fixes, and was the best method overall in this
network. PPP float reached the 5 cm / 10 cm limits after 22 minutes but
stayed at 1.8 cm horizontal RMS.

The uncombined engine estimates the slant ionospheric delays, which allows
external ionospheric information and more frequencies:

* with two frequencies it is 4 minutes slower than the ionosphere-free
  engine; its ambiguities are resolved on the original frequencies by
  integer least squares, the ionosphere-free engine first averages the
  Melbourne-Wübbena wide lane, which is quicker over 30 s data;
* the third frequency did not help: Galileo E5b alone changed little
  (14.0 vs 13.5 min), GPS L5 made it slower (15.3 min);
* the GIM constraint (CODE, applied to new slant delays, 3 TECU minimum
  sigma or the map RMS) changed the convergence by less than a minute.
  Applying it at every epoch or with 1 TECU was tried on one day, also
  without effect. Its metre-level accuracy is far from the centimetres
  that would speed up ambiguity resolution; for that a regional ionosphere
  model (PPP-RTK) is needed.

## Open points

* **Network RTK ionosphere**: denser networks (as national CORS networks
  with 50-70 km spacing) or a better ionosphere model in the network
  (estimating the dispersive errors with a functional model rather than a
  plane) would be needed for midday conditions; the rover should receive a
  quality indicator. The network ambiguity resolution should also use the
  wide lane to fix low satellites.
* **GPS L5 in the uncombined engine**: the time-varying L5 phase biases of
  the IIF satellites are applied epoch by epoch; why GPS L5 still slows the
  convergence is not understood yet.
* **Uncombined vs ionosphere-free**: a cascaded (extra-wide-lane / wide
  lane / narrow lane) resolution in the uncombined engine should be tried
  before concluding that three frequencies do not help.
* Only three days near the solar maximum and one user station.

## Reproduce

```
pip install -e .[dev]
cd studies/po_valley_rtk_ppp
python run_network.py 329 330 331         # ~2 min per day
python run_solutions.py rtk 329 330 331   # each group ~5-10 min per day
python run_solutions.py nrtk 329 330 331
python run_solutions.py ppp 329 330 331
python analyze.py
```

The WUM products and the GIM are downloaded from CDDIS, which needs an
Earthdata login in `~/.netrc`; observations, broadcast ephemeris and the
SINEX come from BKG. The per-epoch errors of all solutions are in
`results/epochs_<doy>_<group>.npz`.
