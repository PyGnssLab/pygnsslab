# 23. Water vapour and electron content

In all chapters before, the atmosphere was an enemy. Its delays had to be modelled, eliminated or estimated so that the position came out right. But an estimated delay is also a measurement. A receiver that stands still for a day
knows its position to millimetres, and what then remains uncertain in the ranges is the air and the plasma above it. This chapter turns the errors into results: how much water is in the air, how many electrons are in the ionosphere, and how restless
it is. It builds on [chapter 9](09-troposphere.md), [chapter 10](10-ionosphere.md), [chapter 15](15-precise-point-positioning.md) and [chapter 16](16-uncombined-ppp.md).

## 23.1 The principle

A meteorologist who wants to know the water vapour above a town releases a balloon, twice a day at best. A GNSS station measures it continuously, in all weather and without additional cost ([Bevis et al., 1992][bevis-1992]). The price is that it does not measure a profile, only a sum over the whole height.

| quantity | from | what one must know in addition |
|---|---|---|
| water vapour of the column | zenith total delay | air pressure at the antenna, mean temperature of the vapour |
| electron content | slant ionospheric delays | code biases of satellites and receiver |
| restlessness of the ionosphere | change of the phase difference | nothing |

The table is ordered by the size of the hidden difficulty. The delay by the water is only some 2 to 12 % of the whole delay, so the large rest must be removed very accurately. The electron content is limited by biases. For the last quantity all constants cancel.

## 23.2 From the delay to the water

### Separating the wet delay

Static PPP gives the zenith total delay (ZTD) at every epoch to some millimetres. [Chapter 9](09-troposphere.md) showed that it is the sum of a hydrostatic and a wet part ([Saastamoinen, 1972][saastamoinen-1972]; [Davis et al., 1985][davis-1985]),

```math
\text{ZTD}=\text{ZHD}+\text{ZWD},\qquad \text{ZHD}=\frac{0.0022768\,P}{1-0.00266\cos2\varphi-0.28\times10^{-6}h}, \tag{23.1}
```

with the air pressure $P$ at the antenna in hPa. The whole weight of the air rests on the barometer, and this weight determines the hydrostatic delay. It does not matter how density and temperature are distributed with height.

So the wet delay is what remains after we subtract $2.28$ mm per hPa. An error of the pressure of 1 hPa changes it by 2.3 mm. This sounds little, but the wet delay is only some 5 to 30 cm.

Why is the split done here, and not in the PPP? In the filter, the a priori hydrostatic delay need not be exact, because the estimated wet part takes up its error. Only the *sum* is well determined. So we take the sum from the PPP and subtract a hydrostatic delay that is as good as possible.

### The derivation of the factor Q

How much water makes a delay of one centimetre? The wet delay is the integral (9.15) over the height,

```math
\text{ZWD}=10^{-6}\int\left(k_2'\,\frac eT+k_3\,\frac e{T^2}\right)dh , \tag{23.2}
```

with the partial pressure of the vapour $e$ and the temperature $T$. The water vapour is an ideal gas, so $e=\rho_vR_vT$, with its density $\rho_v$ and the gas constant $R_v=461.5$ J/(kg K). What we look for is the *integrated water vapour*, the mass of water above one square metre,

```math
\text{IWV}=\int\rho_v\,dh=\frac1{R_v}\int\frac eT\,dh . \tag{23.3}
```

The first part of (23.2) is thus $10^{-6}k_2'R_v \text{IWV}$. The second part contains $e/T^2$ instead of $e/T$. We use the mean temperature $T_m$ from (9.18), which was defined for exactly this purpose:

```math
T_m=\frac{\int(e/T)\,dh}{\int(e/T^2)\,dh}
\quad\Rightarrow\quad
\int\frac e{T^2}\,dh=\frac1{T_m}\int\frac eT\,dh=\frac{R_v}{T_m}\,\text{IWV}. \tag{23.4}
```

Both parts together give

```math
\text{ZWD}=10^{-6}R_v\left(k_2'+\frac{k_3}{T_m}\right)\text{IWV} . \tag{23.5}
```

Usually one does not give the mass but the height of the water if it was condensed on the ground: the *precipitable water vapour* (PWV). With the density of liquid water $\rho_w=1000$ kg/m³, $\text{PWV}=\text{IWV}/\rho_w$. One kilogram per square metre is one millimetre. The result is a proportionality between two lengths ([Askne and Nordius, 1987][askne-nordius-1987]; [Bevis et al., 1994][bevis-1994]):

```math
\text{PWV}=Q\cdot\text{ZWD},\qquad Q=\frac{10^6}{\rho_w\,R_v\,(k_3/T_m+k_2')} . \tag{23.6}
```

The constants must be in consistent units. With $k_2'=22.1$ K/hPa $=0.221$ K/Pa and $k_3=3.739\times10^5$ K²/hPa $=3739$ K²/Pa ([Bevis et al., 1994][bevis-1994]) and $T_m=273$ K:

```math
\frac{k_3}{T_m}+k_2'=13.70+0.22=13.92\ \text{K/Pa},\qquad Q=\frac{10^6}{1000\cdot461.5\cdot13.92}=0.156 . \tag{23.7}
```

So 6.4 mm of delay correspond to 1 mm of water. We check the derivation with an atmosphere in which we know everything, and the factor with that of the software:

```python
import numpy as np
from pygnsslab.atmosphere import conversion_factor

RV, K2P, K3 = 461.522, 0.221, 3739.0                                  # J/(kg K), K/Pa, K^2/Pa
h = np.linspace(0, 12000, 24001)                                      # height [m]
T = 288.15 - 0.0065 * h                                               # temperature [K]
e = 1200.0 * np.exp(-h / 2100.0)                                      # partial pressure of the vapour [Pa]
iwv = np.trapezoid(e / (RV * T), h)                                   # (23.3), kg per square metre = mm of water
zwd = 1e-6 * np.trapezoid(K2P * e / T + K3 * e / T**2, h)              # (23.2)
tm = np.trapezoid(e / T, h) / np.trapezoid(e / T**2, h)                # (23.4)
Q = 1e6 / (1000 * RV * (K3 / tm + K2P))
print(f"water {iwv:.3f} mm;  wet delay {1e3 * zwd:.2f} mm;  Tm {tm:.2f} K;  Q {Q:.5f} (software {float(conversion_factor(tm)):.5f})")
print(f"water from the delay: {1e3 * Q * zwd:.3f} mm")
```

```text
water 19.855 mm;  wet delay 127.35 mm;  Tm 273.38 K;  Q 0.15590 (software 0.15590)
water from the delay: 19.855 mm
```

![Water vapour density and temperature against height; the mean temperature is that at about two kilometres](figures/ch23-profile.svg)

*The profile of the example. The shaded area is the integrated water vapour. The mean temperature $T_m$ is an average weighted with the vapour, so it belongs to the height where most of the vapour is.*

### The mean temperature

$T_m$ is the only place where the profile enters, and only weakly. If $T_m$ is wrong by $\delta T$,

```math
\frac{\delta Q}{Q}=\frac{k_3/T_m}{k_3/T_m+k_2'}\,\frac{\delta T}{T_m}\approx\frac{\delta T}{T_m} : \tag{23.8}
```

5 K are 1.8 %, or 0.4 mm of 20 mm. We do not need a balloon for that. The temperature $T_s$ at the ground is enough. [Bevis et al. (1992)][bevis-1992] compared thousands of balloon ascents and found

```math
T_m\approx70.2+0.72\,T_s , \tag{23.9}
```

both in kelvin. Single values scatter around this line by some 5 K. Other sources are

* **an empirical model** such as GPT3 ([Landskron and Böhm, 2018a][landskron-bohm-2018a]), which contains the average seasonal course of $T_m$ on a worldwide grid ([chapter 9](09-troposphere.md)), and
* **a weather model.**

### Where the pressure comes from

This is the critical input. The software knows two sources.

**A barometer at the station.** Its data are in the meteorological file of the station. The sensor often stands some metres above or below the antenna, and the pressure falls by about 0.12 hPa per metre. With the height difference $\Delta h$ (antenna minus sensor) the correction is (9.33),

```math
P=P_s\,\bigl(1-2.26\times10^{-5}\,\Delta h\bigr)^{5.225} . \tag{23.10}
```

**A weather model.** The files of the VMF3 mapping function contain the hydrostatic zenith delay of the weather model of the ECMWF ([Landskron and Böhm, 2018a][landskron-bohm-2018a]). We divide it by the factor of (23.1) and have the pressure at the antenna. The empirical models are useless here. They know the average pressure of the season, and the real one differs from it by 10 or 20 hPa when the weather changes. That would be up to 7 mm of water.

### A constant and its consequences

Here is a lesson about constants. The factor 0.0022768 in (23.1) is $10^{-6}k_1R_d/g_m$ with $k_1=77.604$ K/hPa ([Thayer, 1974][thayer-1974]). Another published value of this constant is $k_1=77.689$ K/hPa ([Rüeger, 2002][rueger-2002]). The two differ by 0.11 %. For positioning nobody notices the difference, because it goes into the estimated wet delay. But 0.11 % of 2.3 m are 2.5 mm of delay or 0.4 mm of water, always in the same direction.

This is not theory. When the pressure from the hydrostatic delays of VMF3 was compared with that of another weather analysis at 20 stations, it was too high by 0.11 %. This is the ratio of the two constants, $77.689/77.604=1.0011$. The software divides the hydrostatic delays of VMF3 by this ratio before it computes the pressure and the wet delay. The rule behind it: *all constants of a chain must belong together*. The
constants $k_2'$ and $k_3$ also exist in several versions. Those of the chapter on the troposphere, 16.5 K/hPa and 377 600 K²/hPa, change $Q$ by 0.6 % against those of (23.7), 0.1 mm of 20 mm of water.

### Uncertainty

The errors of the three inputs are independent, so

```math
\sigma^2_{\text{PWV}}=Q^2\Bigl[\sigma^2_{\text{ZTD}}+(2.28\ \tfrac{\text{mm}}{\text{hPa}}\,\sigma_P)^2\Bigr]+\Bigl(\text{PWV}\,\frac{\sigma_{T_m}}{T_m}\Bigr)^2 . \tag{23.11}
```

With 6 mm, 1 hPa and 4 K the three contributions at 20 mm of water are 0.93, 0.36 and 0.29 mm, together 1.04 mm. The zenith delay dominates.

### A worked example by hand

A station at 52° north and a height of 150 m. The PPP gives ZTD = 2.4135 m. The barometer hangs 12 m below the antenna and shows 1001.6 hPa. The temperature is 12.0 °C.

1. Pressure at the antenna: $1001.6 (1-2.26\times10^{-5}\cdot12)^{5.225}=1001.6\cdot0.998584=1000.18$ hPa.
2. Hydrostatic delay: the denominator is $1-0.00266\cos104^\circ-0.000042=1.000602$, so $\text{ZHD}=0.0022768\cdot1000.18/1.000602=2.2758$ m.
3. Wet delay: $2.4135-2.2758=0.1377$ m.
4. Mean temperature: $70.2+0.72\cdot285.15=275.5$ K.
5. $Q=10^6/\bigl(461522\cdot(3739/275.5+0.221)\bigr)=0.1571$.
6. $\text{PWV}=0.1571\cdot137.7=21.6$ mm.

If somebody forgets the 12 m of height, the pressure is 1.4 hPa too high and the result 0.5 mm too small.

### Real data

We compute the water vapour above Zimmerwald in the three hours that we know from the chapters before. The zenith delays come from static PPP with smoothing, because the smoothed value of an epoch uses the data before and after it:

```python
from pygnsslab import io, pipeline
from pygnsslab.atmosphere import water_vapour
from pygnsslab.models.vmf3 import VMF3Grid
from pygnsslab.positioning.ppp import PPPConfig, ppp

d = "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
vmf3 = VMF3Grid.read([d + "V3GR_20240409.H00_sample.gz", d + "V3GR_20240409.H06_sample.gz"], d + "orography_ell_1x1_sample.txt.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
sol = ppp(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=PPPConfig(mode="static", smoothing=True), troposphere=vmf3, attitude=prod.attitude)
wv = water_vapour(sol, vmf3)
code = io.read_sinex_tro(cod + "TRO_sample.TRO.gz")                    # zenith delays of the analysis centre CODE, for comparison
print("time    ZTD [m]   ZTD of CODE   pressure [hPa]   ZHD [m]   ZWD [mm]   water [mm]   sigma")
for k in range(0, 360, 60):
    t = wv.epochs[k]
    print(f"{str(t)[11:16]}{wv.ztd[k]:10.4f}{code.ztd('ZIMM', t):12.4f}{wv.pressure[k]:14.1f}{wv.zhd[k]:13.4f}{1e3 * wv.zwd[k]:10.1f}{wv.pwv[k]:12.1f}{wv.sigma[k]:9.1f}")
own = 1e6 / (1000 * RV * (K3 / wv.tm + K2P)) * (wv.ztd - 0.0022768 * wv.pressure / (1 - 0.00266 * np.cos(2 * np.radians(wv.info["latitude"])) - 0.28e-6 * wv.info["height"]))
print("largest difference to our own formulas:", f"{1e3 * np.abs(own - wv.pwv / 1e3).max():.4f} mm;   RMS of ZTD minus CODE:",
      f"{1e3 * np.sqrt(np.mean([(wv.ztd[k] - code.ztd('ZIMM', wv.epochs[k]))**2 for k in range(0, 360, 10)])):.1f} mm")
```

```text
time    ZTD [m]   ZTD of CODE   pressure [hPa]   ZHD [m]   ZWD [mm]   water [mm]   sigma
00:00    2.1602      2.1637         907.1       2.0656      94.7        14.7      1.0
00:30    2.1693      2.1688         907.3       2.0659     103.3        16.1      1.0
01:00    2.1702      2.1738         907.5       2.0663     103.9        16.2      1.0
01:30    2.1647      2.1712         907.6       2.0667      98.0        15.3      1.0
02:00    2.1651      2.1686         907.8       2.0670      98.1        15.3      1.0
02:30    2.1669      2.1684         907.9       2.0674      99.5        15.5      1.0
largest difference to our own formulas: 0.0000 mm;   RMS of ZTD minus CODE: 3.7 mm
```

About 15 mm of water stand above the station, 900 m above the sea, on this April night. At sea level in the tropics it can be 60 mm, in winter in the Arctic 2 mm.

### Accuracy

Measured with pygnsslab at 20 stations between 79° north and 54° south on two days: the zenith delays agree with those of CODE to 3.6 mm RMS with a median difference of 0.1 mm. The water vapour agrees with the weather analysis ERA5 ([Hersbach et al., 2020][hersbach-2020]) to 2.1 mm RMS, again without a systematic difference, at stations that lie within 100 m of the
height of the model surface. Part of this difference is the error of ERA5 itself, which does not use ground-based GNSS.

Two findings from this comparison are of general interest. *Integer ambiguities do not improve the zenith delay* (3.7 instead of 3.6 mm). The zenith delay, like the height, depends on the troposphere and the low satellites and not on the ambiguities. And *barometers are not infallible*: the measured pressures were hardly better than those of the weather model (0.6 and 0.7 hPa RMS), and two
instruments were off by more than 2 hPa. In high mountains, however, the model is worse. The grid of VMF3 with its spacing of 1° does not know the valleys, and its pressure was wrong by 2 to 4 hPa there.

## 23.3 From the delay to the electrons

### What the phases and codes tell

The difference of the observations on two frequencies contains no geometry ([chapter 10](10-ionosphere.md)). With the electron content $S$ along the path (in TECU, $10^{16}$ electrons per m²) and $q=\kappa (1/f_2^2-1/f_1^2)\times10^{16}$:

```math
\begin{aligned}
P_2-P_1&=q\,S+(b_{r,2}-b_{r,1})+(b^s_2-b^s_1)+\text{noise},\\
L_1-L_2&=q\,S+(A_1-A_2)+\text{small noise}.
\end{aligned} \tag{23.12}
```

For GPS L1 and L2, $q=0.1051$ m per TECU; for Galileo E1 and E5a, 0.1288 m. This is small. A code difference with a noise of 0.4 m tells the electron content of one epoch only to 4 TECU. A phase difference with a noise of 1 mm tells changes to 0.01 TECU, but not the value.

### Levelling

We combine the two in the usual way: the phase gives the shape, the average of the code gives the level ([Schaer, 1999][schaer-1999]). For one arc with $n$ epochs,

```math
\hat S_k=\frac{(L_1-L_2)_k}q+\frac1n\sum_{i=1}^{n}\frac{(P_2-P_1)_i-(L_1-L_2)_i}q . \tag{23.13}
```

It is the same idea as the smoothed code (13.23), without a drift problem, because both contain the ionosphere with the same sign.

```python
from pygnsslab.positioning.observables import select_signals

sig = select_signals(obs, "G", require_phase=True)
f1, f2 = sig.freq[0]
q = 40.3082e16 * (1 / f2**2 - 1 / f1**2)
print(f"q = {q:.4f} m per TECU;  a bias of 1 ns = {0.299792 / q:.2f} TECU")
print("sat   noise of the code TEC   mean of code minus phase, first and second half   difference")
for sat in ("G05", "G07", "G20", "G30"):
    j = list(sig.sats).index(sat)
    code_tec, phase_tec = (sig.code[:, j, 1] - sig.code[:, j, 0]) / q, (sig.phase[:, j, 0] - sig.phase[:, j, 1]) / q
    level = code_tec - phase_tec
    level -= np.nanmean(level)
    print(f"{sat}{np.nanstd(level):15.1f} TECU{np.nanmean(level[:180]):30.2f}{np.nanmean(level[180:]):9.2f}{np.nanmean(level[:180]) - np.nanmean(level[180:]):18.2f} TECU")
```

```text
q = 0.1051 m per TECU;  a bias of 1 ns = 2.85 TECU
sat   noise of the code TEC   mean of code minus phase, first and second half   difference
G05            2.2 TECU                          0.21    -0.21              0.41 TECU
G07            3.4 TECU                          0.53    -0.53              1.07 TECU
G20            2.5 TECU                          0.26    -0.26              0.52 TECU
G30            1.6 TECU                         -0.01     0.01             -0.02 TECU
```

![Electron content along the path to one satellite from the code, noisy, and from the phase, smooth and shifted to the level of the code](figures/ch23-levelling.svg)

*Real data of ZIMM, satellite G07. Points: code. Line: phase, shifted by the mean difference (23.13). The satellite sets, so the path through the ionosphere becomes longer. The values still contain the biases of satellite and receiver.*

If the noise of the code was independent from epoch to epoch, the mean of 180 epochs would be good to 0.2 TECU. The means of the two halves differ by more than that in some arcs: multipath changes slowly and does not average out. *Levelling errors* of a few tenths up to some TECU are typical; [Ciraolo et al. (2007)][ciraolo-2007] found 1.4 to 5.3 TECU.

### The other way: uncombined PPP

The filter of [chapter 16](16-uncombined-ppp.md) estimates the slant delay $\tilde I$ of each satellite as an unknown. That is better than (23.13) in one respect: all satellites and all observations work together, and the code of one satellite helps to find the ambiguities of the others. With ambiguities resolved to integers, the *differences* between the satellites are known to a few
hundredths of a TECU. The software uses this method. What remains is one unknown per constellation, the bias $d$ of (16.3):

```math
\tilde S^s=S^s+B,\qquad B=\frac{d\,f_1^2}{\kappa\times10^{16}}=\frac{b_{r,2}-b_{r,1}}q . \tag{23.14}
```

### The biases

Everything now depends on $B$. The *satellite* biases are known: the analysis centres publish them ([Dach et al., 2026][dach-2026]). The *receiver* bias must be determined for each receiver. A bias of 1 ns between the two codes is $0.2998/0.1051=2.85$ TECU. Biases of 10 ns and more are normal, so without calibration the values are wrong by tens of TECU.

How can one separate a constant from the electron content? By the elevation. The path through the ionosphere to a low satellite is longer, and if the vertical content was the same everywhere ([Schaer, 1999][schaer-1999]),

```math
\tilde S^s=F(E^s)\,V+B . \tag{23.15}
```

This is a straight line. Plot the slant values against the mapping function $F$. The slope is the vertical electron content, and the value where the line meets $F=0$ is the bias.

```python
from pygnsslab.atmosphere import total_electron_content
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

uc = ppp_uc(obs, prod.ephemeris, prod.antex, prod.bias, prod.erp, attitude=prod.attitude, troposphere=vmf3,
            config=UCPPPConfig(systems="G", mode="static", frequencies=2, iono_noise=0.05))
slant = uc.residuals["ionosphere"] * f1**2 / 40.3082e16                # TECU, with the receiver bias
el = uc.residuals["elevation"]
def F(e):
    return 1 / np.sqrt(1 - (6371 / (6371 + 506.7) * np.sin(0.9782 * (np.pi / 2 - e)))**2)      # (10.21)

for first, last, label in ((60, 120, "00:30 to 01:00"), (180, 240, "01:30 to 02:00"), (300, 360, "02:30 to 03:00")):
    s, x = slant[first:last], el[first:last]
    ok = np.isfinite(s) & (x > np.radians(20))
    (V, B), *_ = np.linalg.lstsq(np.column_stack([F(x[ok]), np.ones(ok.sum())]), s[ok], rcond=None)
    print(f"{label}: vertical {V:5.1f} TECU, bias {B:5.1f} TECU = {-B * q / 0.299792:6.2f} ns (first minus second code)")
```

```text
00:30 to 01:00: vertical  14.2 TECU, bias  31.3 TECU = -10.99 ns (first minus second code)
01:30 to 02:00: vertical  10.9 TECU, bias  35.2 TECU = -12.33 ns (first minus second code)
02:30 to 03:00: vertical  13.6 TECU, bias  31.2 TECU = -10.92 ns (first minus second code)
```

The idea works, but the bias jumps by 4 TECU from one half hour to another. A receiver bias does not do that. The assumption "the vertical content is the same everywhere" is wrong: the satellites look at places hundreds of kilometres apart, and there are gradients, usually from north to south.

The software offers two ways to do better.

**A local model.** The vertical content around the station is a polynomial in the differences of latitude $x$ and of longitude $y$ of the pierce points ([Schaer, 1999][schaer-1999]):

```math
V(x,y,t)=a_0+a_1x+a_2y+a_3x^2+a_4xy+a_5y^2 . \tag{23.16}
```

The six coefficients change with time: they have values at nodes every 30 minutes, with linear interpolation between them. Weak conditions keep neighbouring nodes similar where the data say nothing. In addition there is one constant bias per constellation for the whole day. The bias is constant and the ionosphere is not, and a day of
data under changing geometry separates the two. Observations below 20° are not used, because there the mapping function is unreliable. This method needs nothing from outside.

**A global map.** The map gives $V$ at every pierce point ([Hernández-Pajares et al., 2009][hernandez-pajares-2009]). Then $B$ is the median of $\tilde S^s-F(E^s) V_{\text{map}}$ over all satellites and epochs. This is simple and robust, and it ties the result to the level of the map.

```python
gim = io.read_ionex(cod + "GIM_sample.INX.gz")
for calibration, name in ((gim, "global map"), ("local", "local model")):
    tec = total_electron_content(uc, calibration)
    v = tec.vertical[np.isfinite(tec.vertical)]
    print(f"{name:12s} bias {tec.bias['G']:5.1f} TECU = {tec.info['bias_ns']['G']:6.2f} ns;  above the station {tec.vtec[0]:4.1f} TECU at 0 h, {tec.vtec[-1]:4.1f} at 3 h;"
          f"  all vertical values {v.min():.1f} to {v.max():.1f}")
print(f"bias of this receiver according to CODE (other code signal): {gim.receiver_bias[('G', 'ZIMM')]:.2f} ns")
```

```text
global map   bias  32.2 TECU = -11.30 ns;  above the station 14.1 TECU at 0 h, 13.1 at 3 h;  all vertical values 10.4 to 15.4
local model  bias  34.5 TECU = -12.11 ns;  above the station 12.1 TECU at 0 h, 10.6 at 3 h;  all vertical values 9.2 to 13.7
bias of this receiver according to CODE (other code signal): -11.15 ns
```

![Slant electron content against the mapping function for all satellites during half an hour, with a straight line through them](figures/ch23-calibration.svg)

*The estimated slant values of all satellites above 20° between 01:30 and 02:00, against the mapping function. If the ionosphere was the same everywhere, all points would lie on one line. The line cuts the axis far above zero: this is the bias of the receiver. The scatter around the line is not noise. It is the variation of the ionosphere in space.*

The two calibrations differ by about 2 TECU. Three hours at night are little for the local model. With whole days the software was compared with the receiver biases that CODE determines for the same receivers ([Dach et al., 2026][dach-2026]), 12 stations on two days: with the map the scatter of the difference is 0.15 to 0.20 ns for GPS (0.5 TECU) and 0.09 to 0.11 ns for Galileo (0.25 TECU). With the local model it is about 1 ns (2.5 TECU). (CODE
finds the biases together with the map. So the first comparison shows that the slant delays are right, not that the map is.) The vertical content from the local model differs from the map by 1.6 TECU RMS at latitudes above 30° and by 4.3 TECU near the equator, where the ionosphere is too uneven for a polynomial around one station.

### Negative electrons

Sometimes a list of vertical TEC values contains numbers below zero. There are no negative electrons. A negative value is always the symptom of a wrong bias. If the bias is wrong by $\delta B$, the vertical value is wrong by

```math
\delta V=-\frac{\delta B}{F(E)} . \tag{23.17}
```

The error is largest at the zenith, where $F=1$, and half as large at 20°. So one sees two things: values below zero at night, when the true content is only a few TECU, and curves of the satellites that spread apart like a fan, with high satellites deviating more than low ones. With a correct bias the vertical values of all satellites agree where their pierce points are close together. This is a good test of a calibration,
with the eye alone.

### Which electrons?

The method counts all electrons between satellite and receiver, also those above the ionosphere proper, in the *plasmasphere*, up to 20 000 km. These are some TECU, a large part of the total at night. Ionosondes and satellites in low orbits do not see them. This must be kept in mind when GNSS values are compared with others. The model of a thin layer at 450 km is a further approximation. Below 20° elevation
its error grows quickly.

## 23.4 Restlessness: ROTI

### Definition and noise

Sometimes not the amount of electrons matters but its variation in space and time. We need only the phases and no calibration. [Chapter 10](10-ionosphere.md) defined the rate of TEC (ROT), (10.26), and its standard deviation in windows of five minutes, the *rate of TEC index* ROTI, (10.27; [Pi et al., 1997][pi-1997]).

What does the noise of the phase contribute? $L_1-L_2$ has the noise $\sqrt2 \sigma_L$, the difference of two epochs $2\sigma_L$. With 30 s between the epochs, that is half a minute,

```math
\sigma_{\text{ROT}}=\frac{2\,\sigma_L}{q\,\Delta t}=\frac{2\cdot0.7\ \text{mm}}{0.105\ \text{m/TECU}\cdot0.5\ \text{min}}=0.027\ \text{TECU/min} . \tag{23.18}
```

This is the floor: quiet data give 0.02 to 0.05 TECU per minute. A common threshold for irregularities is 0.5, far above it. [Ma and Maruyama (2006)][ma-maruyama-2006], for example, follow the last remains of a plasma bubble over Japan down to values between 0.5 and 1.

A steady change, like that of a satellite that rises, does not count, because the standard deviation is taken around the mean of the window.

### Cycle slips in disguise

A slip of one cycle on *one* frequency changes $L_1-L_2$ by 19 or 24 cm, that is by 1.8 or 2.3 TECU. In 30 s this is a ROT of 3.6 or 4.6 TECU per minute in one single value. An outlier of the size $a$ among $n$ values that are otherwise equal gives
the standard deviation $a\sqrt{\tfrac1n(1-\tfrac1n)}$, for the ten values of a window $0.3 a$, here 1.1 or 1.4 TECU per minute. In a quiet ionosphere such a step stands out at once. In a disturbed one real changes reach the same size, and a narrow limit would remove
just what one wants to measure. The software takes only changes above 10 TECU per minute for slips, so that a single cycle that the receiver has not marked looks like a strong disturbance of one satellite.

A slip by the *same* number of cycles on both frequencies is harder still. One cycle on both changes the difference by $\lambda_2-\lambda_1=5.4$ cm $=0.51$ TECU, a ROT of 1.03 TECU per minute and a ROTI of $0.3\cdot1.03=0.31$. It looks like a moderate disturbance. If the receiver does not mark the slip, nobody can
tell it from the ionosphere with these data alone. One should therefore be suspicious of a high value of a single satellite in a single window.

```python
rng = np.random.default_rng(11)
minutes = np.arange(0, 180.01, 0.5)
quiet = 20 + 5 * np.sin(2 * np.pi * minutes / 360)                     # smooth slant TEC during three hours
storm = quiet + np.cumsum(np.where((minutes > 60) & (minutes <= 120), 0.3 * rng.standard_normal(minutes.size), 0.0))   # irregular steps
slip = quiet + (minutes >= 90) * (299792458 / f2 - 299792458 / f1) / q
slip1 = quiet + (minutes >= 90) * 299792458 / f1 / q
def roti_of(tec):
    observed = tec + np.sqrt(2) * 0.0007 / q * rng.standard_normal(tec.size)        # phase noise 0.7 mm
    rot = np.diff(observed) / 0.5
    return np.array([np.std(rot[i:i + 10]) for i in range(0, rot.size, 10)])
for name, series in (("quiet", quiet), ("disturbed from 60 to 120 min", storm), ("one cycle on both frequencies", slip), ("one cycle on L1 only", slip1)):
    r = roti_of(series)
    print(f"{name:32s} ROTI: median {np.median(r):.3f}, largest {r.max():.2f}, windows above 0.5: {np.sum(r > 0.5)} of {r.size}")
```

```text
quiet                            ROTI: median 0.027, largest 0.04, windows above 0.5: 0 of 36
disturbed from 60 to 120 min     ROTI: median 0.032, largest 0.67, windows above 0.5: 7 of 36
one cycle on both frequencies    ROTI: median 0.026, largest 0.32, windows above 0.5: 0 of 36
one cycle on L1 only             ROTI: median 0.024, largest 1.10, windows above 0.5: 1 of 36
```

![Simulated electron content with irregularities in the second hour, its rate of change, and ROTI](figures/ch23-roti.svg)

*Simulation. Top: slant electron content. Middle: its change per minute. Bottom: ROTI, the standard deviation in windows of five minutes, with the threshold 0.5.*

The same with the real data of ZIMM, with the function of the software. It uses satellites above 30° and needs positions of the satellites only for this mask:

```python
from pygnsslab.atmosphere import roti
from pygnsslab.orbits.broadcast import BroadcastEphemeris

result = roti(obs, BroadcastEphemeris(io.read_rinex_nav(d + "brdc1000.24n.gz")), systems="G")
print(result.summary())
```

```text
ROTI ZIMM: median 0.025 TECU/min, 0.0 % of 212 values above 0.5 (irregularities)
  most disturbed: 2024-04-09 00:32:30, mean of the satellites 0.04 TECU/min
```

A quiet night in Central Europe: the value is that of the noise.

### After sunset at the equator

The strongest irregularities occur near the magnetic equator in the hours after sunset. When the Sun sets, the ions in the lower ionosphere recombine within minutes, while the upper part survives and is lifted by electric fields. Dense plasma then lies above thin plasma, as if water was lying on oil. Such a layering is unstable. Bubbles of thin plasma break through and rise to more than
1000 km, and within them the density varies on all scales down to metres. The TEC to single satellites drops by tens of TECU within minutes. Signals fluctuate in strength and phase (*scintillation*), and receivers lose lock ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 39).

Measured with pygnsslab at Libreville, close to the magnetic equator, on a day in October 2026: between 19 and 21 h ROTI rose from 0.03 to more than 1 TECU per minute. A second zone of disturbances is the auroral region, during magnetic storms ([Pi et al., 1997][pi-1997]).

**What this means for positioning.** The ionosphere-free combination still removes the delay, but the detection of cycle slips with the difference of the two phases becomes unreliable (section 14.12 shows a better way), arcs become short, and a filter with a stiff ionosphere fails ([chapter 16](16-uncombined-ppp.md)). In one-hour cold starts with pygnsslab, separated by the ROTI of the hour, 90 % of the quiet sessions had resolved ambiguities after 16.5 minutes, 90 %
of the disturbed ones after 26.5 minutes (ionosphere-free engine, 184 quiet and 8 disturbed sessions, so this shows a tendency only). ROTI is therefore a useful companion of any positioning campaign: it tells whether the ionosphere or the receiver was to blame.

## 23.5 Common mistakes

* **Pressure at sea level.** Weather services report the pressure reduced to sea level. At 500 m the difference is about 60 hPa, 20 mm of water. The formula needs the pressure *at the antenna*.
* **Pressure of an empirical model.** It gives water vapour with errors of several millimetres that look like weather.
* **Mixing constants** of different authors in one chain.
* **Reading the water vapour from the estimated wet delay of the filter.** That value contains the error of the a priori hydrostatic delay. Take the sum and separate it again.
* **Taking the slant delays of uncombined PPP for TEC** without calibration, or a map as constraint in the PPP and then "confirming" the map with the result.
* **Forgetting which codes a bias belongs to.** The bias of `C1C - C2W` differs from that of `C1W - C2W`, for some receivers by 1 ns, 3 TECU.
* **Comparing ROTI values with different sampling.** The noise and the scale of the irregularities depend on the interval. The definition needs 30 s, or a statement of what was used.

## Summary

* Water vapour: $\text{PWV}=Q (\text{ZTD}-\text{ZHD})$, $Q=10^6/[\rho_wR_v(k_3/T_m+k_2')]\approx0.156$. The hydrostatic delay follows from the pressure at the antenna, 2.28 mm per hPa.
* 1 hPa of pressure error gives 0.36 mm of water, 5 K of $T_m$ 1.8 %, 6 mm of zenith delay 0.9 mm. The accuracy is about 1 to 2 mm.
* All constants of a chain must belong together: 0.11 % in $k_1$ are 0.4 mm of water.
* Electron content: 0.105 m between L1 and L2 per TECU. Phases give the shape, codes or integers the level.
* The receiver bias, some tens of TECU, is separated by the dependence on the elevation, $\tilde S=F(E)V+B$, with a local model or a map. Negative values show a wrong bias.
* ROTI: standard deviation of the TEC rate in five minutes; quiet below 0.05, irregularities above 0.5 TECU/min. It needs no calibration.

## Exercises

**23.1** ZTD = 2.2010 m, height 980 m, latitude 46.9°, pressure at the antenna 905.3 hPa, $T_m=272$ K. Compute the wet delay and the water vapour.

**23.2** The barometer of a station is 2 hPa too high. How large is the error of the water vapour, and with which sign?

**23.3** Show with (23.6) that $Q\approx T_m/1726$ if $k_2'$ is neglected. How large is the error of this approximation?

**23.4** A receiver has the codes C1C and C5Q of Galileo (E1 and E5a). Its bias between them is 12 ns. How many TECU is that? By how many metres are the slant delays on E1 shifted?

**23.5** Two satellites are observed at the same time at 80° and 25°. The uncalibrated slant values are 41.0 and 55.0 TECU. Compute the vertical content and the bias with (23.15), using the mapping function (10.21). By how much do both change if the vertical content at the pierce point of the low satellite is 3 TECU higher than at the other?

**23.6** Which ROTI does a slip of two cycles on L1 and two on L2 cause at an interval of 30 s? And one cycle at an interval of 60 s, with five values per window?

**23.7** (Computer) Simulate the calibration: a vertical content of $20-0.5 x$ TECU ($x$: latitude difference of the pierce point in degrees), satellites from [chapter 16](16-uncombined-ppp.md) for a station at 47° north during 24 hours, a bias of 30 TECU. Estimate $V$ and $B$ with (23.15) once for the whole day, then with an additional gradient in latitude. How large is the error of the bias in both cases?

**23.8** A thunderstorm front brings 12 mm of additional water vapour within an hour. By how much does the zenith delay change? Compare with the process noise of the filter in [chapter 15](15-precise-point-positioning.md). What would you change in the settings?

## Where this is used

* `pygnsslab.atmosphere.water_vapour`: `conversion_factor` (23.6), `mean_temperature` (23.9), `water_vapour`, with the ratio of the constants as `_VMF3_ZHD_SCALE`.
* `pygnsslab.atmosphere.ionosphere`: `roti`, `total_electron_content` with `calibration="local"` or a map, `slant_factor` (10.21).
* `pygnsslab.pipeline`: `water_vapour_auto`, `ionosphere_auto`; on the command line `pwv`, `tec`, `roti`.

Simplifications of the software: one PPP per day, so the zenith delay of the first and last minutes is less certain. The electron content is that of a thin layer. Only the first-order ionospheric delay is considered. In the calibration with a map each constellation gets one constant bias per day.

## Further reading

* [Bevis et al. (1992)][bevis-1992]: the paper that founded GPS meteorology; mean temperature.
* [Bevis et al. (1994)][bevis-1994]: the conversion factor and its uncertainty, with the refractivity constants used here.
* [Rüeger (2002)][rueger-2002]: the constants of refractivity.
* [Saastamoinen (1972)][saastamoinen-1972] and [Davis et al. (1985)][davis-1985]: the hydrostatic delay.
* [Hersbach et al. (2020)][hersbach-2020]: the weather analysis ERA5.
* [Schaer (1999)][schaer-1999]: electron content from GPS, mapping functions and global maps.
* [Hernández-Pajares et al. (2009)][hernandez-pajares-2009]: the maps of the IGS and their validation.
* [Pi et al. (1997)][pi-1997]: ROT and ROTI.

[askne-nordius-1987]: appendix-e-bibliography.md#askne-nordius-1987
[bevis-1992]: appendix-e-bibliography.md#bevis-1992
[bevis-1994]: appendix-e-bibliography.md#bevis-1994
[ciraolo-2007]: appendix-e-bibliography.md#ciraolo-2007
[dach-2026]: appendix-e-bibliography.md#dach-2026
[davis-1985]: appendix-e-bibliography.md#davis-1985
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[hersbach-2020]: appendix-e-bibliography.md#hersbach-2020
[landskron-bohm-2018a]: appendix-e-bibliography.md#landskron-bohm-2018a
[ma-maruyama-2006]: appendix-e-bibliography.md#ma-maruyama-2006
[pi-1997]: appendix-e-bibliography.md#pi-1997
[rueger-2002]: appendix-e-bibliography.md#rueger-2002
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[thayer-1974]: appendix-e-bibliography.md#thayer-1974
