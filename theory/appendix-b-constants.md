# B. Constants, frequencies and orders of magnitude

This appendix is for looking things up. The values are those that pygnsslab uses. All derived numbers were computed from them, not copied. The last section shows how to compute them yourself.

Contents: [B.1 physical constants](#b1-physical-constants), [B.2 constants of the systems](#b2-constants-of-the-satellite-systems), [B.3 ellipsoids](#b3-ellipsoids), [B.4 time](#b4-time), [B.5 frequencies](#b5-carrier-frequencies-and-wavelengths), [B.6 GLONASS channels](#b6-glonass-channels), [B.7 combinations](#b7-combinations-of-two-frequencies),
[B.8 sizes of the errors](#b8-how-large-are-the-errors), [B.9 conversions](#b9-conversions), [B.10 accuracies](#b10-what-accuracy-to-expect), [B.11 computing the tables](#b11-computing-the-tables).

## B.1 Physical constants

| name | symbol | value | unit |
|---|---|---:|---|
| speed of light in vacuum (exact) | $c$ | 299 792 458 | m/s |
| gravitational constant times mass of the Earth ([Petit and Luzum, 2010][petit-luzum-2010], chapter 1) | $GM$ | $3.986004418\times10^{14}$ | m³/s² |
| the same, Sun | $GM_\odot$ | $1.32712440018\times10^{20}$ | m³/s² |
| the same, Moon | $GM_M$ | $4.902800066\times10^{12}$ | m³/s² |
| rotation rate of the Earth | $\omega_E$ | $7.2921151467\times10^{-5}$ | rad/s |
| astronomical unit (exact) | AU | 149 597 870 700 | m |
| constant of the relativistic clock term ([IS-GPS-200][is-gps-200]), $-2\sqrt{GM}/c^2$ with the $GM$ of GPS (B.2) | $F$ | $-4.442807633\times10^{-10}$ | s/√m |
| TEC unit | TECU | $10^{16}$ | electrons/m² |
| constant of the ionospheric delay | $K$ | 40.3082 | m³/s² |
| mean radius of the Earth, for the thin ionospheric layer | $R$ | 6 371 000 | m |

The speed of light and the astronomical unit are exact by definition. $GM$ of the Earth, the Sun and the Moon are needed for orbits and tides, for which the last digits of the values of Sun and Moon do not matter (chapters [7](07-orbits.md) and [12](12-tides.md)). The constant $K$ belongs to the formula $I=K\cdot\mathrm{TEC}/f^2$ of [chapter 10](10-ionosphere.md).

## B.2 Constants of the satellite systems

The broadcast orbit of a satellite must be computed with the constants of its interface document ([IS-GPS-200][is-gps-200]; [IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]; [Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]; [GLONASS ICD][glonass-icd]), even if better values are known. The orbit parameters were determined with these constants. Whoever replaces them changes the orbit.

| system | $GM$ [m³/s²] | $\omega_E$ [rad/s] |
|---|---:|---:|
| GPS, QZSS, NavIC, SBAS | $3.986005\times10^{14}$ | $7.2921151467\times10^{-5}$ |
| Galileo | $3.986004418\times10^{14}$ | $7.2921151467\times10^{-5}$ |
| BeiDou | $3.986004418\times10^{14}$ | $7.292115\times10^{-5}$ |
| GLONASS | $3.9860044\times10^{14}$ | $7.292115\times10^{-5}$ |

How large is the effect? The two values of $GM$ for GPS and Galileo differ by $1.5\times10^{-7}$ of the value. By Kepler's third law, at a given semi-major axis the mean motion changes by half of this, and the satellite would be displaced by 1 m along its orbit after an hour.

The integration of GLONASS orbits also needs the figure of the Earth in the system PZ-90 ([GLONASS ICD][glonass-icd]): $a$ = 6 378 136 m and $J_2=1.0826257\times10^{-3}$.

## B.3 Ellipsoids

| ellipsoid | semi-major axis $a$ [m] | $1/f$ | semi-minor axis $b$ [m] | $e^2$ |
|---|---:|---:|---:|---:|
| WGS 84 | 6 378 137 | 298.257223563 | 6 356 752.3142 | 0.006694379990 |
| GRS 80 | 6 378 137 | 298.257222101 | 6 356 752.3141 | 0.006694380023 |

The two ellipsoids, WGS 84 and that of GRS 80 ([Moritz, 2000][moritz-2000]), have the same semi-major axis ([EPSG Geodetic Parameter Dataset][epsg]). Their semi-minor axes differ by 0.1 mm, so in practice they are the same. For the formulas between ellipsoidal and Cartesian coordinates see [chapter 3](03-coordinates.md).

## B.4 Time

| quantity | value |
|---|---|
| one day, one week | 86 400 s, 604 800 s |
| Julian year | 365.25 days |
| beginning of GPS time | 6 January 1980, 00:00 UTC ([IS-GPS-200][is-gps-200]) |
| beginning of the week count of Galileo | 22 August 1999, 00:00 GPS time ([Galileo OS SIS ICD][galileo-icd]) |
| beginning of BeiDou time | 1 January 2006, 00:00 UTC ([BeiDou ICD][beidou-icd]) |
| TAI minus GPS time | 19 s |
| GPS time minus BeiDou time | 14 s |
| GPS time minus UTC, since 1 January 2017 | 18 s |
| GLONASS time | UTC plus 3 hours ([GLONASS ICD][glonass-icd]) |
| Modified Julian Date of the beginning of GPS time | 44 244 |

See [chapter 2](02-time.md).

## B.5 Carrier frequencies and wavelengths

The *band digit* in parentheses is the one that observation files use ([Gini and Hauschild, 2024][gini-hauschild-2024]). $\mu=(f_{L1}/f)^2$ is the size of the ionospheric delay relative to L1. The last two columns give the ionospheric delay for 1 TECU, in millimetres and in cycles of the carrier.

| signals (band digit) | $f$ [MHz] | $f$ / 10.23 MHz | $\lambda$ [mm] | $\mu$ relative to L1 | delay per TECU [mm] | [cycles] |
|---|---:|---:|---:|---:|---:|---:|
| NavIC S (9) | 2 492.028 | 243.6 | 120.301 | 0.3997 | 64.9 | 0.540 |
| GLONASS G1a (4) | 1 600.995 | 156.5 | 187.254 | 0.9683 | 157.3 | 0.840 |
| GPS L1 (1), QZSS L1 (1), Galileo E1 (1), BeiDou B1C (1), NavIC L1 (1), SBAS L1 (1) | 1 575.420 | 154.0 | 190.294 | 1.0000 | 162.4 | 0.853 |
| BeiDou B1I (2) | 1 561.098 | 152.6 | 192.039 | 1.0184 | 165.4 | 0.861 |
| QZSS L6 (6), Galileo E6 (6) | 1 278.750 | 125.0 | 234.442 | 1.5178 | 246.5 | 1.051 |
| BeiDou B3I (6) | 1 268.520 | 124.0 | 236.332 | 1.5424 | 250.5 | 1.060 |
| GLONASS G2a (6) | 1 248.060 | 122.0 | 240.207 | 1.5934 | 258.8 | 1.077 |
| GPS L2 (2), QZSS L2 (2) | 1 227.600 | 120.0 | 244.210 | 1.6469 | 267.5 | 1.095 |
| Galileo E5b (7), BeiDou B2I, B2b (7) | 1 207.140 | 118.0 | 248.349 | 1.7032 | 276.6 | 1.114 |
| GLONASS G3 (3) | 1 202.025 | 117.5 | 249.406 | 1.7178 | 279.0 | 1.119 |
| Galileo E5 (8), BeiDou B2 (8) | 1 191.795 | 116.5 | 251.547 | 1.7474 | 283.8 | 1.128 |
| GPS L5 (5), QZSS L5 (5), Galileo E5a (5), BeiDou B2a (5), NavIC L5 (5), SBAS L5 (5) | 1 176.450 | 115.0 | 254.828 | 1.7933 | 291.2 | 1.143 |

All frequencies are multiples of a tenth of 10.23 MHz. GLONASS G1 and G2 depend on the satellite and are in the next section ([GLONASS ICD][glonass-icd]).

Useful to remember: **1 TECU delays L1 by 16 cm**, less than one wavelength. The highest frequency has the smallest delay.

## B.6 GLONASS channels

$f_1=1602\ \mathrm{MHz}+k\cdot562.5\ \mathrm{kHz}$ and $f_2=1246\ \mathrm{MHz}+k\cdot437.5\ \mathrm{kHz}$ ([chapter 20](20-glonass.md)):

| $k$ | G1 [MHz] | $\lambda_1$ [mm] | G2 [MHz] | $\lambda_2$ [mm] | wide lane [m] | narrow lane [mm] |
|---:|---:|---:|---:|---:|---:|---:|
| −7 | 1598.0625 | 187.597 | 1242.9375 | 241.197 | 0.8442 | 105.524 |
| −6 | 1598.6250 | 187.531 | 1243.3750 | 241.112 | 0.8439 | 105.486 |
| −5 | 1599.1875 | 187.465 | 1243.8125 | 241.027 | 0.8436 | 105.449 |
| −4 | 1599.7500 | 187.400 | 1244.2500 | 240.942 | 0.8433 | 105.412 |
| −3 | 1600.3125 | 187.334 | 1244.6875 | 240.858 | 0.8430 | 105.375 |
| −2 | 1600.8750 | 187.268 | 1245.1250 | 240.773 | 0.8427 | 105.338 |
| −1 | 1601.4375 | 187.202 | 1245.5625 | 240.688 | 0.8424 | 105.301 |
| 0 | 1602.0000 | 187.136 | 1246.0000 | 240.604 | 0.8421 | 105.264 |
| +1 | 1602.5625 | 187.071 | 1246.4375 | 240.519 | 0.8418 | 105.227 |
| +2 | 1603.1250 | 187.005 | 1246.8750 | 240.435 | 0.8415 | 105.190 |
| +3 | 1603.6875 | 186.939 | 1247.3125 | 240.351 | 0.8412 | 105.153 |
| +4 | 1604.2500 | 186.874 | 1247.7500 | 240.266 | 0.8409 | 105.117 |
| +5 | 1604.8125 | 186.808 | 1248.1875 | 240.182 | 0.8406 | 105.080 |
| +6 | 1605.3750 | 186.743 | 1248.6250 | 240.098 | 0.8403 | 105.043 |

## B.7 Combinations of two frequencies

For the ionosphere-free combination $\alpha_1L_1+\alpha_2L_2$, the Melbourne-Wübbena combination and the geometry-free combination ([chapter 8](08-observation-equations.md)). The *noise factor* $\sqrt{\alpha_1^2+\alpha_2^2}$ says how much larger the noise of the ionosphere-free combination is than that of one frequency, if both have the same noise.
$\lambda_{WL}=c/(f_1-f_2)$ and $\lambda_{NL}=c/(f_1+f_2)$ are the wavelengths of the wide lane and the narrow lane.

| pair | $(f_1/f_2)^2$ | $\alpha_1$ | $\alpha_2$ | noise factor | $\lambda_{WL}$ [m] | $\lambda_{NL}$ [mm] | $\sigma_{MW}$ per m of code noise [cycles] | $P_2-P_1$ per TECU [m] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GPS L1/L2 | 1.6469 | 2.546 | −1.546 | 2.98 | 0.862 | 106.95 | 0.83 | 0.1051 |
| GPS L1/L5 | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| GPS L2/L5 | 1.0888 | 12.255 | −11.255 | 16.64 | 5.861 | 124.70 | 0.12 | 0.0238 |
| Galileo E1/E5a | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| Galileo E1/E5b | 1.7032 | 2.422 | −1.422 | 2.81 | 0.814 | 107.74 | 0.88 | 0.1142 |
| Galileo E5b/E5a | 1.0529 | 19.920 | −18.920 | 27.47 | 9.768 | 125.77 | 0.07 | 0.0146 |
| Galileo E1/E6 | 1.5178 | 2.931 | −1.931 | 3.51 | 1.011 | 105.04 | 0.70 | 0.0841 |
| BeiDou B1I/B3I | 1.5145 | 2.944 | −1.944 | 3.53 | 1.025 | 105.95 | 0.69 | 0.0851 |
| BeiDou B1I/B2I | 1.6724 | 2.487 | −1.487 | 2.90 | 0.847 | 108.30 | 0.84 | 0.1112 |
| BeiDou B1C/B2a | 1.7933 | 2.261 | −1.261 | 2.59 | 0.751 | 108.94 | 0.95 | 0.1288 |
| GLONASS G1/G2, $k=0$ | 1.6531 | 2.531 | −1.531 | 2.96 | 0.842 | 105.26 | 0.85 | 0.1026 |

Reading examples. Galileo E1/E5a has less noise than GPS L1/L2, because the frequencies are farther apart. The pair L2/L5 has a wide lane of almost 6 m, whose integer is found at once, but its ionosphere-free combination would be 17 times noisier than a single phase. With a code noise of 0.5 m the Melbourne-Wübbena combination of
GPS L1/L2 has a noise of $0.5\cdot0.83=0.4$ wide-lane cycles; for Galileo E5b/E5a it is 0.04 cycles.

## B.8 How large are the errors?

Orders of magnitude in metres of distance, for a satellite above 5° elevation ([Kouba, 2015][kouba-2015], section 5). "What remains" is what is left after the usual treatment in PPP with precise products.

### Satellite

| cause | size | what remains | chapter |
|---|---|---|---|
| clock error | up to 300 km (1 ms) | broadcast: about 1 m; precise: 2 to 3 cm | [7](07-orbits.md) |
| eccentric orbit, relativity | up to 14 m for GPS (eccentricity 0.02) | nothing | [7](07-orbits.md) |
| orbit | broadcast: 1 to 2 m | precise: 2 to 3 cm | [7](07-orbits.md) |
| position of the antenna on the satellite | 0.5 to 3 m | mm | [11](11-antennas.md) |
| attitude during an eclipse | up to 1 dm | mm with an attitude file | [11](11-antennas.md) |
| code biases | up to 10 m | dm | [8](08-observation-equations.md) |
| phase biases | up to half a cycle | some hundredths of a cycle | [19](19-ppp-ar.md) |
| code variations of BeiDou-2 | 1.5 m between horizon and zenith | 1 to 2 dm | [20](20-glonass.md) |
| L5 phase of GPS Block IIF | up to 12 cm within hours | 1 to 2 cm with a bias as a function of time | [20](20-glonass.md) |

### Path

| cause | size | what remains | chapter |
|---|---|---|---|
| rotation of the Earth during the travel | up to 41 m | nothing | [7](07-orbits.md) |
| ionosphere, first order | 1 to 100 m | nothing with two frequencies | [10](10-ionosphere.md) |
| ionosphere, second order | mm to 2 cm | mm | [10](10-ionosphere.md) |
| troposphere, hydrostatic | 2.3 m at the zenith, 23 m at 5° | mm at the zenith | [9](09-troposphere.md) |
| troposphere, wet | 0 to 0.4 m at the zenith | estimated, some mm | [9](09-troposphere.md) |
| horizontal gradients | some cm at 10° | estimated | [9](09-troposphere.md) |
| relativistic delay | 1.3 to 1.9 cm | nothing | [8](08-observation-equations.md) |

### Receiver and site

| cause | size | what remains | chapter |
|---|---|---|---|
| clock | up to 300 km | estimated | [13](13-single-point-positioning.md) |
| position and pattern of the antenna | up to 15 cm | mm | [11](11-antennas.md) |
| phase wind-up | one wavelength per turn of satellite or receiver | mm | [11](11-antennas.md) |
| solid Earth tide | up to 30 or 40 cm | mm | [12](12-tides.md) |
| ocean tide loading | mm inland, some cm at the coast | mm | [12](12-tides.md) |
| pole tide | up to 2 cm | below 1 mm | [12](12-tides.md) |
| loading by air and water | some mm | remains | [24](24-time-series.md) |
| plate motion | up to 10 cm per year | part of the coordinates | [3](03-coordinates.md), [24](24-time-series.md) |
| GLONASS phase, receivers of different makes | up to some cm per channel | mm | [20](20-glonass.md) |
| multipath of the code | dm to some m | averages out slowly | [11](11-antennas.md) |
| multipath of the phase | mm to 5 cm (a quarter of a wavelength) | averages out slowly | [11](11-antennas.md) |
| noise of the code | 0.1 to 1 m | averages out | [6](06-signals.md) |
| noise of the phase | 1 to 3 mm | averages out | [6](06-signals.md) |
| a cycle slip | 19 cm and multiples on L1 | must be found | [14](14-data-quality.md) |

### Between two receivers

| cause | size per km of distance | chapter |
|---|---|---|
| ionosphere, quiet | 1 to 2 mm | [18](18-baselines.md), [21](21-network-rtk.md) |
| ionosphere, active | 5 to 10 mm and more | [21](21-network-rtk.md) |
| troposphere, after a model | some tenths of a mm | [18](18-baselines.md) |
| broadcast orbit, error 2 m | 0.1 mm | [18](18-baselines.md) |

## B.9 Conversions

### Time into distance

| time | distance at the speed of light |
|---|---:|
| 1 ns | 0.2998 m |
| 1 µs | 299.79 m |
| 1 ms | 299 792 m |
| one chip of the civil GPS code (1/1.023 MHz) | 293.05 m |
| one chip of a code with 10.23 MHz | 29.305 m |

### Angle into distance on the surface of the Earth

| angle | distance |
|---|---:|
| 1° | 111.3 km (along the equator) |
| 1' | 1855 m |
| 1" | 30.9 m |
| 1 mas (a thousandth of a second of arc) | 3.1 cm |
| 0.000 000 01° (eighth decimal place of a degree) | 1.1 mm |
| 1 ms of the rotation of the Earth | 0.47 m at the equator |
| $10^{-9}$ of the radius (1 ppb of scale) | 6.4 mm |

In the direction of longitude the distances must be multiplied by $\cos\varphi$.

### Speeds

| what | value |
|---|---:|
| point on the equator, by the rotation of the Earth | 465 m/s |
| satellite in its orbit: GLONASS, GPS, BeiDou MEO, Galileo | 3.95, 3.87, 3.78, 3.67 km/s |
| geostationary satellite | 3.07 km/s |
| 1 m/s along the line of sight as a Doppler shift: L1, L2, L5 | 5.26, 4.09, 3.92 Hz |

### Atmosphere

| what | value |
|---|---:|
| 1 hPa of air pressure | 2.28 mm of zenith hydrostatic delay |
| 1013 hPa | 2.31 m of zenith hydrostatic delay |
| 1 mm of precipitable water | about 6.5 mm of zenith wet delay |
| 1 TECU | 16.2 cm on L1, 26.7 cm on L2, 29.1 cm on L5 |
| 1 TECU | 0.54 ns on L1 |
| 1 ns of the difference $P_2-P_1$ (GPS L1/L2) | 2.85 TECU |

### Probability

| normal distribution | value |
|---|---:|
| within $\pm1\sigma$, $\pm2\sigma$, $\pm3\sigma$ | 68.3 %, 95.4 %, 99.7 % |
| 95 % of the values lie within | $\pm1.96\sigma$ |
| median of the absolute value | $0.6745\sigma$ |
| RMS distance of random numbers from the nearest integer | 0.289 |

## B.10 What accuracy to expect

Measured with pygnsslab. RMS errors at stations with geodetic receivers and a free view of the sky, unless stated otherwise. For the conditions of the measurements see the chapters.

| method | east | north | up | chapter |
|---|---:|---:|---:|---|
| code of one frequency with an ionosphere map, every epoch | 0.47 m | 0.61 m | 1.50 m | [13](13-single-point-positioning.md) |
| velocity from the Doppler shift, three systems, 1 s | 2.3 mm/s | 2.7 mm/s | 6.0 mm/s | [13](13-single-point-positioning.md) |
| PPP, one frequency, 24 h static | 24 mm | 25 mm | 61 mm | [16](16-uncombined-ppp.md) |
| PPP, one frequency, every epoch after one hour | 59 mm | 60 mm | 131 mm | [16](16-uncombined-ppp.md) |
| PPP, real-valued ambiguities, 1 h static | 17.8 mm | 7.4 mm | 19.1 mm | [15](15-precise-point-positioning.md) |
| PPP, real-valued ambiguities, 24 h static | 1.9 mm | 0.9 mm | 4.3 mm | [15](15-precise-point-positioning.md) |
| PPP with integers, 30 min static | 4.0 mm | 4.0 mm | 15.3 mm | [19](19-ppp-ar.md) |
| PPP with integers, 1 h static | 3.4 mm | 3.2 mm | 13.0 mm | [19](19-ppp-ar.md) |
| PPP with integers, 24 h static | 0.6 mm | 1.0 mm | 5.1 mm | [19](19-ppp-ar.md) |
| baseline up to 150 m, every epoch | 1.3 to 3.1 mm | 1.8 to 2.8 mm | 3.2 to 8.8 mm | [18](18-baselines.md) |
| baseline 2 to 10 km, every epoch | 4.9 to 8.6 mm | 5.7 to 6.4 mm | 14.5 to 18.2 mm | [18](18-baselines.md) |
| baseline 42 km, every epoch, GPS only | 6.6 mm | 10.6 mm | 21.4 mm | [18](18-baselines.md) |
| network of baselines, six sessions of 4 h, adjusted | 0.9 mm | 0.6 mm | 3.9 mm | [22](22-network-adjustment.md) |
| velocity of a station, four years, one day per month | 0.12 mm/yr | 0.24 mm/yr | 0.61 mm/yr | [24](24-time-series.md) |

(PPP: GPS and Galileo. The last row compares with an analysis centre that uses the same orbits.)

**How long until the first integers?** Median of cold starts, in minutes:

| method | time | chapter |
|---|---:|---|
| PPP with integers, GPS only | 23 | [19](19-ppp-ar.md) |
| PPP with integers, GPS and Galileo | 9 to 10 | [19](19-ppp-ar.md) |
| the same with BeiDou-3 and faster rules | 6 to 7 | [19](19-ppp-ar.md) |
| baseline, 35 km, receiver treated as moving | 13 | [21](21-network-rtk.md) |
| network RTK, plane | 2.5 | [21](21-network-rtk.md) |

**Atmosphere** ([chapter 23](23-atmosphere-sounding.md)): zenith delay 3.6 mm RMS against an analysis centre, precipitable water 2.1 mm RMS against a weather model, biases of the receivers 0.1 to 0.2 ns with an ionosphere map.

## B.11 Computing the tables

Every number in sections B.5 to B.7 follows from the frequency alone. A row for any pair of frequencies:

```python
import math

c, K = 299792458.0, 40.3082                      # speed of light, constant of the ionosphere (B.1)

def pair(name, f1, f2):
    a1 = f1 ** 2 / (f1 ** 2 - f2 ** 2)           # ionosphere-free coefficients
    a2 = 1 - a1
    wide, narrow = c / (f1 - f2), c / (f1 + f2)
    mw = math.hypot(f1, f2) / (f1 + f2) / wide   # noise of Melbourne-Wuebbena from 1 m of code noise [cycles]
    p4 = K * 1e16 * (1 / f2 ** 2 - 1 / f1 ** 2)  # P2 - P1 for 1 TECU [m]
    print(f"{name:15s} {a1:7.3f} {a2:8.3f} {math.hypot(a1, a2):6.2f} {wide:7.3f} m {1e3 * narrow:7.2f} mm {mw:5.2f} {p4:7.4f} m")

pair("GPS L1/L2", 1575.42e6, 1227.60e6)
pair("Galileo E1/E5a", 1575.42e6, 1176.45e6)
pair("GLONASS k = 0", 1602.0e6, 1246.0e6)
```

```text
GPS L1/L2         2.546   -1.546   2.98   0.862 m  106.95 mm  0.83  0.1051 m
Galileo E1/E5a    2.261   -1.261   2.59   0.751 m  108.94 mm  0.95  0.1288 m
GLONASS k = 0     2.531   -1.531   2.96   0.842 m  105.26 mm  0.85  0.1026 m
```

And the ellipsoid, the relativistic constant and some conversions, compared with the constants of the software:

```python
from pygnsslab import constants, gnss

a, f = 6378137.0, 1 / 298.257223563
print(f"semi-minor axis {a * (1 - f):.4f} m, e^2 = {f * (2 - f):.12f}, difference to pygnsslab {f * (2 - f) - constants.WGS84_E2:.1e}")
print(f"F = {-2 * math.sqrt(3.986005e14) / c ** 2:.9e} s/sqrt(m), in pygnsslab {constants.F_REL:.9e}")
print(f"1 mas on the surface: {1e3 * math.radians(1 / 3.6e6) * a:.1f} mm")
print(f"1 TECU on L1: {K * 1e16 / gnss.frequency('G', '1') ** 2:.4f} m, 1 ns: {c * 1e-9:.4f} m")
print(f"G1 at channel -7: {gnss.frequency('R', '1', -7) / 1e6} MHz, wavelength {1e3 * gnss.wavelength('R', '1', -7):.3f} mm")
```

```text
semi-minor axis 6356752.3142 m, e^2 = 0.006694379990, difference to pygnsslab 0.0e+00
F = -4.442807633e-10 s/sqrt(m), in pygnsslab -4.442807633e-10
1 mas on the surface: 30.9 mm
1 TECU on L1: 0.1624 m, 1 ns: 0.2998 m
G1 at channel -7: 1598.0625 MHz, wavelength 187.597 mm
```

## Where this is used

* `constants`: the physical constants, `GM` and `OMEGA_E` per system, the ellipsoid, `F_REL`, `K_IONO`.
* `gnss`: `FREQUENCIES`, `frequency`, `wavelength`, `BAND_NAMES`, `iono_free_coefficients`, `wide_lane_wavelength`, `narrow_lane_wavelength`.
* `gtime`: epochs and offsets of the time scales, table of the leap seconds.

## Further reading

* [IS-GPS-200][is-gps-200], [IS-GPS-705][is-gps-705]: constants and frequencies of GPS.
* [Galileo OS SIS ICD][galileo-icd]: Galileo.
* [BeiDou ICD][beidou-icd]: BeiDou.
* [GLONASS ICD][glonass-icd]: GLONASS.
* [Petit and Luzum (2010)][petit-luzum-2010]: IERS Conventions, constants of the Earth.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[epsg]: appendix-e-bibliography.md#epsg
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[moritz-2000]: appendix-e-bibliography.md#moritz-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
