# 8. Observation equations and combinations

An observation is a number. An *observation equation* says how this number depends on everything that influences it: on the position we want to know, and on clocks, atmosphere, antennas and electronics that we do not want, but cannot avoid. All methods of the
later chapters are different ways of dealing with the same few equations. This chapter derives them step by step from [chapter 6](06-signals.md) (what the receiver measures) and [chapter 7](07-orbits.md) (where the satellite is). Then it shows how to combine
observations so that unwanted terms disappear, what this costs, and which quantities can never be separated from each other. The last question leads to the understanding of ambiguities, the key to millimetre accuracy.

## 8.1 The pseudorange equation

### From two clock readings to a distance

The receiver forms the pseudorange from two clock readings (6.17):

```math
P = c\,(\tilde t_r-\tilde t^{\,s}) .
```

Both clocks are wrong. Let $t_r$ and $t_e$ be the true times of reception and emission, true in the sense of the system time (GPS time). The reading of a clock is the true time plus the clock error, with the convention that a positive error means that the clock is ahead:

```math
\tilde t_r = t_r+dt_r, \qquad \tilde t^{\,s} = t_e+dt^s .
\tag{8.1}
```

We insert this and sort:

```math
P = c\,(t_r-t_e) + c\,(dt_r-dt^s) .
\tag{8.2}
```

The first term is the true travel time multiplied by $c$. If the signal travelled in a straight line through empty space, this would be the geometric distance

```math
\rho = \lvert\mathbf r^s(t_e)-\mathbf r_r(t_r)\rvert
\tag{8.3}
```

with the satellite position at the emission, turned into the frame of the reception (7.38). In reality the signal is late, because the atmosphere and the gravity field of the Earth slow it down:

```math
c\,(t_r-t_e) = \rho+T+\mu_jI+\delta_{\text{rel}} .
\tag{8.4}
```

$T$ is the delay in the troposphere, the electrically neutral lower atmosphere, and $\mu_jI$ that in the ionosphere, the ionised upper atmosphere. $I$ is defined on the first frequency; on the frequency $j$ it is larger by the factor $\mu_j = (f_1/f_j)^2$. $\delta_{\text{rel}}$ is a small relativistic delay (section 8.4).

There is one more effect. The clock reading is not taken at the antenna. The signal runs through cables, filters and amplifiers in the satellite before it is sent, and again in the receiver before it is measured. These **code biases** $b^s_j$ and $b_{r,j}$ are different for each signal. Together with the noise and multipath $\varepsilon$ we obtain the
**observation equation of the pseudorange** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 19):

```math
P_j = \rho+c\,(dt_r-dt^s)+T+\mu_jI+b_{r,j}+b^s_j+\varepsilon_{P,j} .
\tag{8.5}
```

This is an equation for one receiver, one satellite, one frequency and one epoch. Every quantity should carry the indices $r$, $s$ and $t$; we leave them out where they are clear.

### A subtle point: which time does the file show?

The time in the observation file is $\tilde t_r$, the reading of the receiver clock, not $t_r$. For the satellite we have seen in (7.36) that the receiver clock error cancels if we compute the emission time from the pseudorange. For a *moving* receiver, one thing remains: the position belongs to the time $\tilde t_r-dt_r$. At 20 m/s and a clock error of
10 ms this is a difference of 20 cm. It matters when positions are compared with those of another sensor, and in relative positioning with clocks that are not steered ([chapter 18](18-baselines.md)).

## 8.2 The carrier phase equation

### An oscillator is a clock

A clock consists of an oscillator and a counter. The counter counts cycles, and after $f$ cycles it says "one second". Turned around: the phase of the oscillator, in cycles, is its clock reading multiplied by the nominal frequency. For the receiver and the satellite,

```math
\phi_r(t_r) = f\,\tilde t_r+\phi_{r,0} , \qquad \phi^s(t_e) = f\,\tilde t^{\,s}+\phi^s_0 ,
\tag{8.6}
```

where the constants describe the unknown initial phases.

The wave carries the phase of the satellite with it: at the reception the receiver sees the phase that the satellite had at the emission. The receiver measures the difference between its own phase and the received one, the *beat phase*. It can measure the fraction of a cycle and count whole cycles from the beginning on, but not the number of cycles that were there
before. So an unknown integer $N$ is added:

```math
\phi = \phi_r(t_r)-\phi^s(t_e)+N = f\,(\tilde t_r-\tilde t^{\,s})+N+\phi_{r,0}-\phi^s_0 .
\tag{8.7}
```

Compare this with the pseudorange. The same difference of clock readings appears! If we multiply by the wavelength, $\lambda f = c$, the phase in metres is

```math
L = \lambda\phi = c\,(\tilde t_r-\tilde t^{\,s})+\lambda N+\lambda(\phi_{r,0}-\phi^s_0) .
```

So the phase equation is the same as the pseudorange equation, except for three points.

### Three differences

**1. The ambiguity.** The term $\lambda N$. It is constant as long as the receiver does not lose the signal.

**2. The sign of the ionosphere.** In a medium in which the speed depends on the frequency, the crests of the wave (the *phase*) and the information written on it (the *code*) travel with different velocities. In the ionosphere, the refractive index for the phase is, to a very good approximation, $n = 1-K/f^2$ with a positive $K$ that is proportional to
the density of free electrons ([chapter 10](10-ionosphere.md) derives this). A modulation travels with the refractive index $n_g = n+f dn/df$ (chapter 10 as well). With the derivative $dn/df = 2K/f^3$,

```math
n_g = 1-\frac{K}{f^2}+\frac{2K}{f^2} = 1+\frac{K}{f^2} .
\tag{8.8}
```

The code is delayed ($n_g>1$), and the phase is *advanced* by the same amount ($n<1$). Do not worry about the crests being faster than light: a crest carries no information. In the troposphere the refractive index does not depend on the frequency in this range, and code and phase are delayed equally.

**3. Biases and wind-up.** The initial phases and the delays of the electronics are combined into the **phase biases** $\beta_{r,j}$ and $\beta^s_j$. A rotation of an antenna around its axis changes the phase of a circularly polarised signal by the angle of the rotation. This **wind-up** $\omega$, in cycles, is the subject of [chapter 11](11-antennas.md).

The **observation equation of the carrier phase** is

```math
L_j = \lambda_j\phi_j = \rho+c\,(dt_r-dt^s)+T-\mu_jI+\lambda_jN_j+\lambda_j\omega+\beta_{r,j}+\beta^s_j+\varepsilon_{L,j} .
\tag{8.9}
```

Put (8.5) and (8.9) side by side. This pair of equations is the most important formula of the whole book.

A word on signs. In this convention, which is also that of observation files, the phase grows when the distance grows ([Romero, 2020][romero-2020], section 4.3). The sign of $N$ is a matter of definition, as $N$ is any integer. Some older books define the phase with the opposite sign.

## 8.3 The Doppler equation

The Doppler shift is the negative rate of change of the phase in cycles (6.15), $D_j = -\dot\phi_j$. We differentiate (8.9) with respect to time. The ambiguity and the biases are constants, so they disappear:

```math
-\lambda_jD_j = \dot\rho+c\,(\dot{dt}_r-\dot{dt}{}^s)+\dot T-\mu_j\dot I+\varepsilon_D .
\tag{8.10}
```

The rate of the distance follows from $\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)$. Differentiation gives $2\rho\dot\rho = 2(\mathbf r^s-\mathbf r_r)\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)$, thus

```math
\dot\rho = \mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r), \qquad \mathbf u = \frac{\mathbf r^s-\mathbf r_r}{\rho} .
\tag{8.11}
```

If the motion of the satellite is known, the unknowns are the velocity of the receiver and the drift of its clock, four unknowns as in the positioning with pseudoranges ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], section 2.6). The changes of the atmosphere are small, some mm/s. [Chapter 13](13-single-point-positioning.md) uses (8.10) to compute velocities.

## 8.4 All terms and their size

| term | size | how it is treated | chapter |
|---|---|---|---|
| distance $\rho$ | 19 000 to 42 000 km | contains the unknown position | 7 |
| receiver clock $c dt_r$ | up to 300 km (1 ms), often much smaller | estimated | [13](13-single-point-positioning.md) |
| satellite clock $c dt^s$ | up to 300 km | broadcast or precise clocks | 7 |
| relativistic periodic clock term | up to 15 m | formula (7.33), (7.34) | 7 |
| rotation of the Earth during the travel | up to 40 m | in $\rho$, equation (7.38) | 7 |
| ionosphere $I$ | 1 to 100 m | model, combination, or estimated | [10](10-ionosphere.md), [16](16-uncombined-ppp.md) |
| troposphere $T$ | 2.3 m at the zenith, 25 m at 5° elevation | model, and estimated | [9](09-troposphere.md) |
| antenna offsets of the satellite | 0.5 to 3 m | calibration values | [11](11-antennas.md) |
| code biases | up to 10 m | broadcast group delays, bias files, or estimated | this one |
| antenna of the receiver | up to 15 cm | calibration values | [11](11-antennas.md) |
| solid Earth tides | up to 30 cm | model | [12](12-tides.md) |
| ocean tide loading | up to some cm at the coast | model | [12](12-tides.md) |
| pole tide | up to 2 cm | model | [12](12-tides.md) |
| phase wind-up $\lambda\omega$ | up to some dm | model | [11](11-antennas.md) |
| relativistic delay $\delta_{\text{rel}}$ | 1.3 to 1.9 cm | formula (8.13) | this one |
| ambiguity $\lambda N$ | any size | estimated, fixed to integers | [15](15-precise-point-positioning.md) to [19](19-ppp-ar.md) |
| phase biases | below one cycle | bias files, differences | [19](19-ppp-ar.md) |
| multipath of code, of phase | up to metres, up to some cm | weights, long observation, good sites | [11](11-antennas.md) |
| noise of code, of phase | 0.1 to 1 m, 1 to 3 mm | weights | [6](06-signals.md) |

![The sizes of all terms on a logarithmic scale](figures/ch08-magnitudes.svg)

*Typical sizes of the terms of the observation equation (orders of magnitude). Between the largest and the smallest lie more than ten powers of ten. Everything that is larger than the accuracy we want must be modelled, estimated or eliminated.*

The tides and the antenna offsets do not appear in (8.5) and (8.9) as separate terms, because they belong to the positions: the distance $\rho$ is measured between the electrical centres of both antennas at the time of the measurement.

### The relativistic delay of the signal

General relativity says that light passes a mass more slowly than empty space, seen from far away: its coordinate velocity at the distance $r$ from the Earth is $c (1-2GM/(c^2r))$. We do not derive this. (One half of the effect comes from the slower running of time in the gravity field, the other from the curvature of space.) The
additional path is then the integral along the ray,

```math
\delta_{\text{rel}} = \frac{2GM}{c^2}\int_{\text{receiver}}^{\text{satellite}}\frac{dl}{r} .
\tag{8.12}
```

We can solve the integral. Let $q$ be the smallest distance between the straight line and the Earth's centre, and count $l$ from that point. Then $r = \sqrt{l^2+q^2}$, and an antiderivative of $1/\sqrt{l^2+q^2}$ is $\ln(l+\sqrt{l^2+q^2}) = \ln(l+r)$. So the integral is $\ln\frac{l^s+r^s}{l_r+r_r}$, where $r^s$ and $r_r$ are the distances
of satellite and receiver from the Earth's centre. It is more convenient to eliminate $l$. Set $A = l^s+r^s$ and $B = l_r+r_r$. From $r^2-l^2 = q^2$ follows $r^s-l^s = q^2/A$ and $r_r-l_r = q^2/B$. With $\rho = l^s-l_r$,

```math
\frac{r^s+r_r+\rho}{r^s+r_r-\rho} = \frac{A+q^2/B}{B+q^2/A} = \frac{(AB+q^2)/B}{(AB+q^2)/A} = \frac AB .
```

This gives the usual form of the **Shapiro delay** ([Petit and Luzum, 2010][petit-luzum-2010], chapter 11),

```math
\delta_{\text{rel}} = \frac{2GM}{c^2}\,\ln\frac{r^s+r_r+\rho}{r^s+r_r-\rho} .
\tag{8.13}
```

The factor $2GM/c^2$ is 8.9 mm. For GPS the delay is 12.7 mm for a satellite at the zenith and 18.7 mm at the horizon. The common part disappears in the receiver clock. The variation of 6 mm would change the height if it were ignored.

## 8.5 Code biases and the clock they hide in

### What can be measured?

Look at (8.5) again: the satellite clock and the satellite bias appear only in the combination $-c dt^s+b^s_j$. Nobody can separate them. If all satellite clocks were 1 ns ahead and all biases 30 cm larger, all observations would be the same. The same is true for the receiver.

What *can* be measured are differences between signals. On the same frequency, distance, clocks and atmosphere cancel in the difference of two codes. On two frequencies, the ionosphere remains and must be known. These **differential code biases** are called DCB, or DSB (*differential signal bias*; [Schaer, 2018][schaer-2018], section 6.3; [Villiger et al., 2019][villiger-2019]):

```math
\text{DSB}^s_{12} = b^s_1-b^s_2 .
\tag{8.14}
```

### The clock belongs to a combination

The analysis centres that compute satellite clocks use the ionosphere-free combination of two codes ([Kouba, 2015][kouba-2015], section 5.3.4). We anticipate the next section: it is $P_{IF} = \alpha_1P_1+\alpha_2P_2$ with $\alpha_1+\alpha_2 = 1$. The bias in it is $b^s_{IF} = \alpha_1b^s_1+\alpha_2b^s_2$. It cannot be separated from the clock, so what is published as the satellite clock is in truth

```math
c\,dt^s_{IF} = c\,dt^s-b^s_{IF} .
\tag{8.15}
```

One says: the clocks *refer to* the ionosphere-free combination of, for example, the codes `C1W` and `C2W`. Who uses exactly these two codes in this combination needs no satellite bias at all.

What about the others? Insert (8.15) into (8.5) for the first code. What remains of the satellite is

```math
-c\,dt^s+b^s_1 = -c\,dt^s_{IF}+(b^s_1-b^s_{IF}) .
```

With $1-\alpha_1 = \alpha_2$ and $1-\alpha_2=\alpha_1$,

```math
\begin{aligned}
\text{OSB}^s_1 &= b^s_1-b^s_{IF} = \alpha_2\,(b^s_1-b^s_2) = \alpha_2\,\text{DSB}^s_{12} , \\
\text{OSB}^s_2 &= b^s_2-b^s_{IF} = -\alpha_1\,\text{DSB}^s_{12} .
\end{aligned}
\tag{8.16}
```

These are the **observable-specific biases** (OSB). They are not the true delays, but the delays relative to the clock. By construction $\alpha_1\text{OSB}_1+\alpha_2\text{OSB}_2 = 0$. Do you recognise the first line? It is the group delay (7.35) of the navigation message: $\text{OSB}_1 = c T_{GD}$.

The rule for using them is simple ([Schaer, 2018][schaer-2018]): **an OSB is subtracted from the observation of exactly this signal**,

```math
P_j^{\text{corrected}} = P_j-\text{OSB}^s_j .
\tag{8.17}
```

After that all codes of the satellite refer to the same clock, and the user can combine them as he likes. This is the great advantage of the OSB over the older differences. With a file of differences one has to find a chain from the observed signal to the signals of the clock. For example, a receiver gives `C1C`, but the clocks refer to `C1W`:
then `C1C` $-$ DSB(`C1C`,`C1W`) is a substitute for `C1W`.

There is one more freedom. Adding a constant to the biases of *all* satellites and subtracting it from that of the receiver changes nothing. The analysis centres fix this by a condition, for example that the mean over all satellites of a constellation is zero ([Schaer, 1999][schaer-1999]).

Let us verify (8.16) and the connection with $T_{GD}$ with real files. One comes from the analysis centre CODE ([Dach et al., 2026][dach-2026]), the other one from the satellites themselves:

```python
import numpy as np
from pygnsslab import io

c = 299792458.0
f1, f2, f5 = 1575.42e6, 1227.60e6, 1176.45e6
alpha1, alpha2 = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
day = np.datetime64("2024-04-09T01:00:00")
bias = io.read_bias("tests/data/COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz")
gps = io.read_rinex_nav("tests/data/BRDC00IGS_R_20241000000_02H_MN.rnx.gz")["G"]
sats = [s for s in bias.satellites() if gps.select(s, day) is not None]
o1, o2, oc = (np.array([bias.code_osb(s, name, day) for s in sats]) for name in ("C1W", "C2W", "C1C"))
tgd = np.array([gps["tgd"][gps.select(s, day)] for s in sats]) * c
print("satellite  OSB C1W  OSB C2W  OSB C1C   c TGD  [m]")
for i in range(4):
    print(f"{sats[i]:8s} {o1[i]:9.3f}{o2[i]:9.3f}{oc[i]:9.3f}{tgd[i]:9.3f}")
print(f"largest value of alpha1 OSB1 + alpha2 OSB2: {np.abs(alpha1 * o1 + alpha2 * o2).max() * 1000:.2f} mm")
print(f"OSB1 - alpha2 DSB12:                        {np.abs(o1 - alpha2 * (o1 - o2)).max() * 1000:.2f} mm")
print(f"mean of OSB C1W over all satellites:        {np.mean(o1):.3f} m")
print(f"OSB C1W - c TGD:                            mean {np.mean(o1 - tgd):.2f} m, scatter {np.std(o1 - tgd):.2f} m")
```

```text
satellite  OSB C1W  OSB C2W  OSB C1C   c TGD  [m]
G01          3.329    5.483    3.123    1.536
G02         -3.512   -5.784   -3.000   -5.305
G03          2.219    3.654    1.968    0.558
G04         -0.410   -0.676   -0.543   -1.396
largest value of alpha1 OSB1 + alpha2 OSB2: 0.11 mm
OSB1 - alpha2 DSB12:                        0.11 mm
mean of OSB C1W over all satellites:        0.000 m
OSB C1W - c TGD:                            mean 1.60 m, scatter 0.34 m
```

The condition holds within the rounding of the file. The group delays of the navigation message agree with the OSB up to a constant and a scatter of 0.3 m. The constant is the different convention for the mean. It goes into the receiver clock and does no harm.

**Phase biases** can be treated in the same way. A phase OSB is subtracted from the phase observation of the signal, both in the same unit: files give the biases in nanoseconds (multiply by $c$), and the format also allows cycles for phases (multiply by $\lambda_j$). They make it possible to get integer ambiguities with a single receiver ([Schaer et al., 2021][schaer-2021]), see [chapter 19](19-ppp-ar.md).

**When the file lacks the observed signal.** A receiver may track `C1X`, while the file has a bias for `C1C` only. May we use it? If both are components of the *same* signal (data, pilot or both together), their biases are nearly the same, and the substitution is acceptable. If they are different signals, such as C/A and P(Y) of GPS, it is not: the difference reaches a metre between satellites ([Kouba, 2015][kouba-2015], section 5.3.4). For phases, all signals of one band are aligned to each other ([Romero, 2020][romero-2020], section 5.2.12)
(section 6.10), so the bias of any of them can be used.

## 8.6 Linear combinations

### The general theory

We take several observations of the same satellite at the same epoch, multiply each by a number and add them up ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 20). What does the result look like? Let $L_c = \sum_ja_jL_j$. Inserting (8.9) term by term gives four characteristic numbers:

```math
\begin{aligned}
\text{geometry:}\quad & g = \sum_ja_j &&\text{factor of } \rho+c(dt_r-dt^s)+T, \\
\text{ionosphere:}\quad & q = \mp\sum_ja_j\mu_j &&\text{factor of } I \ (-\text{ phase},\ +\text{ code}), \\
\text{ambiguity:}\quad & \sum_ja_j\lambda_jN_j , && \\
\text{noise:}\quad & \sigma_c = \sigma\sqrt{\textstyle\sum_ja_j^2} &&\text{if all } L_j \text{ have the same } \sigma \text{ and are independent.}
\end{aligned}
\tag{8.18}
```

With two frequencies we have two free numbers $a_1, a_2$. We can fulfil two wishes. We always want $g=1$ (the combination behaves like a distance) or $g=0$ (it is free of geometry). Then one wish is left.

One can also combine phases in *cycles* with integer factors, $\phi_c = i\phi_1+j\phi_2$. Then the ambiguity $iN_1+jN_2$ is an integer. If the distance grows by $\delta$, each phase changes by $f\delta/c$ cycles. So the combination behaves like a wave with the frequency and wavelength

```math
f_c = if_1+jf_2, \qquad \lambda_c = \frac{c}{if_1+jf_2} .
\tag{8.19}
```

In metres, $L_c = \lambda_c\phi_c$ and with $\phi_1 = L_1f_1/c$ we find the coefficients

```math
L_c = \frac{if_1L_1+jf_2L_2}{if_1+jf_2} .
\tag{8.20}
```

Their sum is one. The factor of the ionosphere is, because of $f_2\mu_2 = f_1^2/f_2$,

```math
q = -\frac{if_1+jf_1^2/f_2}{if_1+jf_2} = -\frac{f_1}{f_2}\cdot\frac{if_2+jf_1}{if_1+jf_2} .
\tag{8.21}
```

### Ionosphere-free combination

The wish is $g=1$ and $q=0$:

```math
a_1+a_2 = 1, \qquad a_1+\mu_2a_2 = 0 .
```

From the second equation $a_1 = -\mu_2a_2$. Inserted into the first, $a_2 = 1/(1-\mu_2)$. With $\mu_2 = f_1^2/f_2^2$,

```math
\alpha_1 = \frac{f_1^2}{f_1^2-f_2^2}, \qquad \alpha_2 = -\frac{f_2^2}{f_1^2-f_2^2}, \qquad
P_{IF} = \alpha_1P_1+\alpha_2P_2, \quad L_{IF} = \alpha_1L_1+\alpha_2L_2 .
\tag{8.22}
```

For L1 and L2 of GPS $\alpha_1 = 2.546$ and $\alpha_2 = -1.546$. The delay of the ionosphere, metres to tens of metres, is gone completely (up to small terms of higher order, chapter 10). This is the standard combination of precise positioning. The price is the noise: $\sqrt{2.546^2+1.546^2} = 2.98$. It is three times larger than that of a single observation. The two frequencies
should be far apart: for L1 and L5 the factor is 2.59.

### Geometry-free combination

The wish is $g=0$. We take the difference, with the signs chosen such that the ionosphere enters positively:

```math
\begin{aligned}
P_{GF} &= P_2-P_1 = (\mu_2-1)I+(b_2-b_1)+\varepsilon , \\
L_{GF} &= L_1-L_2 = (\mu_2-1)I+\lambda_1N_1-\lambda_2N_2+(\lambda_1-\lambda_2)\omega+(\beta_1-\beta_2)+\varepsilon .
\end{aligned}
\tag{8.23}
```

Everything that is equal on both frequencies has disappeared: distance, clocks, troposphere, and also the motion of the receiver. What remains is the ionosphere, the wind-up of the phase and constants. The code gives the ionospheric delay $I = P_{GF}/(\mu_2-1)$ with much noise, but absolutely (after the correction of the biases). The phase gives its change very precisely. This is how one
measures the electron content of the ionosphere (chapters 10 and [23](23-atmosphere-sounding.md)). A cycle slip changes $L_{GF}$ abruptly by centimetres to decimetres, while the ionosphere changes slowly. So the combination is also used to find slips ([Blewitt, 1990][blewitt-1990]; [chapter 14](14-data-quality.md)).

*Levelling* joins both advantages: shift the phase curve by the mean difference to the code ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 39),

```math
I(t) = \frac{1}{\mu_2-1}\Big[L_{GF}(t)+\big\langle P_{GF}-L_{GF}\big\rangle\Big] ,
\tag{8.24}
```

where the brackets mean the average over an arc without slips.

### Wide lane and narrow lane

These are the combinations of cycles with $i=1, j=-1$ and with $i=j=1$:

```math
L_{WL} = \frac{f_1L_1-f_2L_2}{f_1-f_2}, \quad \lambda_{WL} = \frac{c}{f_1-f_2}; \qquad
L_{NL} = \frac{f_1L_1+f_2L_2}{f_1+f_2}, \quad \lambda_{NL} = \frac{c}{f_1+f_2} .
\tag{8.25}
```

For GPS L1/L2, $\lambda_{WL}$ = 86.2 cm and $\lambda_{NL}$ = 10.7 cm. The **wide lane** has a long wavelength. It is easier to tell the correct one of two neighbouring integers if they are 86 cm apart instead of 19 cm. Its ambiguity is $N_{WL} = N_1-N_2$. The noise of the phase does not profit from this: in metres it is 5.7 times larger than on L1, the wavelength only 4.5 times. But 3 mm on each phase make 17 mm on the wide lane, and this is still only 0.02 cycles. The gain lies in all the other errors.
An error of the distance, of the troposphere or of the code has the same size in metres as on L1, so in cycles it is 4.5 times smaller. The ionosphere, with the factor $f_1/f_2$ = 1.28 of the next paragraph, is 3.5 times smaller.

The factors (8.21) of the ionosphere are $+f_1/f_2$ for the wide lane and $-f_1/f_2$ for the narrow lane, equal except for the sign. This is the reason for the next combination.

### Melbourne-Wübbena combination

Take the wide lane of the *phases* minus the narrow lane of the *codes* ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]):

```math
L_{MW} = \frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2} .
\tag{8.26}
```

What remains? Both parts have the geometry factor 1, so distance, clocks and troposphere cancel. The ionosphere has the factor $+f_1/f_2$ in the wide lane of the phases. In the narrow lane of the codes the sign is reversed compared with phases, so $-(-f_1/f_2) = +f_1/f_2$. The ionosphere cancels as well! Even the wind-up cancels, because it is the same number of
cycles in $\phi_1$ and $\phi_2$. The result is

```math
L_{MW} = \lambda_{WL}N_{WL}+\text{(biases of both phases and both codes)}+\varepsilon .
\tag{8.27}
```

We get the wide-lane ambiguity from the observations of a single satellite, without knowing the position, the clock or the atmosphere. The noise comes from the codes: $\sigma_P\sqrt{f_1^2+f_2^2}/(f_1+f_2) = 0.71 \sigma_P$. With $\sigma_P$ = 0.3 m this is a quarter of a wide-lane cycle. Averaging over some minutes makes it small enough to see the integer.

### Code minus carrier

In $P_j-L_j$ the geometry cancels, too:

```math
P_j-L_j = 2\mu_jI-\lambda_jN_j-\lambda_j\omega+\text{biases}+\varepsilon_{P,j} .
\tag{8.28}
```

The phase noise is negligible, so this combination shows noise and multipath of the code. The ionosphere enters twice, but can be removed with the phases of two frequencies. From (8.23) $I = (L_1-L_2)/(\mu_2-1)$ plus a constant. For the code of any frequency $j$

```math
MP_j = P_j-L_1-\frac{\mu_j+1}{\mu_2-1}\,(L_1-L_2) = \text{constant}+\varepsilon_{P,j} .
\tag{8.29}
```

To verify: $P_j-L_1$ contains $\mu_jI+I$. After subtracting the mean of an arc, $MP_j$ is the error of the code, epoch by epoch. It is the standard tool to judge the quality of a receiver and its surroundings ([Estey and Meertens, 1999][estey-meertens-1999]).

### GRAPHIC

With a single frequency one can still get rid of the ionosphere, because code and phase have opposite signs. The mean of both ([Yunck, 1993][yunck-1993]),

```math
G = \frac{P_1+L_1}{2} = \rho+c\,(dt_r-dt^s)+T+\frac{\lambda_1N_1}{2}+\dots ,
\tag{8.30}
```

is free of the ionosphere (*group and phase ionospheric calibration*). It has half the noise of the code and an ambiguity. [Chapter 16](16-uncombined-ppp.md) discusses it.

### The table

```python
def numbers(a, mu, sign):
    """Geometry, ionosphere and noise factors (8.18); sign -1 for phases, +1 for codes."""
    return sum(a), sign * sum(x * m for x, m in zip(a, mu)), np.sqrt(sum(x * x for x in a))

sigma_p, sigma_l = 0.30, 0.003                    # assumed noise of code and phase [m]
print("pair           combination     a1       a2   geometry  ionosphere  noise factor  wavelength [cm]  sigma: phase [mm]  code [m]")
for pair, fa, fb in (("L1/L2", f1, f2), ("L1/L5, E1/E5a", f1, f5)):
    mu, d = (1.0, (fa / fb) ** 2), fa**2 - fb**2
    for name, a, lam in (("first only", (1.0, 0.0), c / fa), ("iono-free", (fa**2 / d, -fb**2 / d), 2 * c * 10.23e6 / d if fb == f2 else c * 10.23e6 / d),
                         ("geom.-free", (1.0, -1.0), None), ("wide lane", (fa / (fa - fb), -fb / (fa - fb)), c / (fa - fb)),
                         ("narrow lane", (fa / (fa + fb), fb / (fa + fb)), c / (fa + fb))):
        g, q, s = numbers(a, mu, -1)
        wave = "" if lam is None else f"{100 * lam:.2f}"
        print(f"{pair:14s} {name:12s} {a[0]:7.3f} {a[1]:8.3f} {g + 0.0:8.2f} {q + 0.0:11.3f} {s:12.3f} {wave:>16s} {1000 * sigma_l * s:17.1f} {sigma_p * s:10.2f}")
    mw = np.hypot(sigma_p * np.hypot(fa, fb) / (fa + fb), sigma_l * np.hypot(fa, fb) / (fa - fb))
    print(f"{pair:14s} Melbourne-Wuebbena: sigma {mw:.3f} m = {mw / (c / (fa - fb)):.2f} wide-lane cycles")
```

```text
pair           combination     a1       a2   geometry  ionosphere  noise factor  wavelength [cm]  sigma: phase [mm]  code [m]
L1/L2          first only     1.000    0.000     1.00      -1.000        1.000            19.03               3.0       0.30
L1/L2          iono-free      2.546   -1.546     1.00       0.000        2.978             0.63               8.9       0.89
L1/L2          geom.-free     1.000   -1.000     0.00       0.647        1.414                                4.2       0.42
L1/L2          wide lane      4.529   -3.529     1.00       1.283        5.742            86.19              17.2       1.72
L1/L2          narrow lane    0.562    0.438     1.00      -1.283        0.713            10.70               2.1       0.21
L1/L2          Melbourne-Wuebbena: sigma 0.214 m = 0.25 wide-lane cycles
L1/L5, E1/E5a  first only     1.000    0.000     1.00      -1.000        1.000            19.03               3.0       0.30
L1/L5, E1/E5a  iono-free      2.261   -1.261     1.00       0.000        2.588             0.28               7.8       0.78
L1/L5, E1/E5a  geom.-free     1.000   -1.000     0.00       0.793        1.414                                4.2       0.42
L1/L5, E1/E5a  wide lane      3.949   -2.949     1.00       1.339        4.928            75.14              14.8       1.48
L1/L5, E1/E5a  narrow lane    0.572    0.428     1.00      -1.339        0.714            10.89               2.1       0.21
L1/L5, E1/E5a  Melbourne-Wuebbena: sigma 0.215 m = 0.29 wide-lane cycles
```

GPS L1/L5 and Galileo E1/E5a have the same frequencies and therefore the same numbers. Read the lines of the wide and the narrow lane: the factors of the ionosphere have the same size and opposite signs. No combination of two phases has all advantages. Low noise, no ionosphere and a long wavelength exclude each other. A third frequency gives new possibilities, for example a wide lane between E5a and E5b of Galileo with a wavelength of 9.77 m.

### Combinations of real data

Here are three hours of the GPS satellite G07 at Zimmerwald, computed with (8.23), (8.26) and (8.29):

![Melbourne-Wübbena, geometry-free and multipath combinations of satellite G07](figures/ch08-combinations.svg)

*Real observations (station ZIMM, 9 April 2024, satellite G07). Top: the Melbourne-Wübbena combination in cycles of the wide lane. It scatters around a constant. Middle: the geometry-free combinations of code (grey) and phase (blue, levelled). They show the change of the ionosphere; the phase is a hundred times more precise. Bottom: the combination
$MP_1$, noise and multipath of the code on L1. In the last hour the satellite sinks from 30° to 8° elevation, and the scatter of the code grows.*

## 8.7 The ambiguity of the ionosphere-free combination

### Why it is not an integer

The ambiguity term of $L_{IF}$ is

```math
B = \alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2 = \frac{c\,(f_1N_1-f_2N_2)}{f_1^2-f_2^2} .
\tag{8.31}
```

$N_1$ and $N_2$ are integers, but the factors in front of them have no simple ratio. For L1 and L2 we have $f_1 = 154f_0$ and $f_2 = 120f_0$, and one can factor out: $f_1N_1-f_2N_2 = 2f_0 (77N_1-60N_2)$. So $B$ is an integer multiple of $2cf_0/(f_1^2-f_2^2)$. But this "wavelength" is only 6.3 mm, about the size of the noise of $L_{IF}$. No method can find the correct integer in
this way.

### Splitting it into two integers

The way out is to go in two steps, first the wide lane, then the narrow lane. Insert $N_2 = N_1-N_{WL}$ into (8.31):

```math
f_1N_1-f_2N_2 = (f_1-f_2)N_1+f_2N_{WL} .
```

With $f_1^2-f_2^2 = (f_1-f_2)(f_1+f_2)$,

```math
B = \underbrace{\frac{c}{f_1+f_2}}_{\lambda_{NL}}N_1+\underbrace{\frac{c\,f_2}{f_1^2-f_2^2}}_{\beta_{WL}}N_{WL} .
\tag{8.32}
```

This small formula is the basis of ambiguity resolution in precise point positioning ([Ge et al., 2008][ge-2008]). The wide-lane integer comes from the Melbourne-Wübbena combination, for which a precision of some decimetres is enough. When it is known, the rest of $B$ is an integer multiple of the **narrow-lane wavelength**, 10.7 cm. It is much larger than the noise of the phase, so $N_1$ can
be found. Chapter 19 explains the details, above all what happens with the biases.

```python
rng = np.random.default_rng(8)
lam1, lam2, lam_nl, lam_wl = c / f1, c / f2, c / (f1 + f2), c / (f1 - f2)
beta_wl = c * f2 / (f1**2 - f2**2)
n1, n2 = rng.integers(-10**7, 10**7, (2, 1000))
direct = alpha1 * lam1 * n1 + alpha2 * lam2 * n2
split = lam_nl * n1 + beta_wl * (n1 - n2)
print(f"narrow lane {lam_nl * 100:.2f} cm, factor of the wide lane {beta_wl * 100:.2f} cm, wide lane {lam_wl * 100:.2f} cm")
print(f"largest difference between (8.31) and (8.32): {np.abs(direct - split).max() * 1000:.6f} mm")
print(f"effective wavelength of the ionosphere-free combination: {2 * c * 10.23e6 / (f1**2 - f2**2) * 1000:.2f} mm")
```

```text
narrow lane 10.70 cm, factor of the wide lane 37.75 cm, wide lane 86.19 cm
largest difference between (8.31) and (8.32): 0.000002 mm
effective wavelength of the ionosphere-free combination: 6.29 mm
```

### Integers in real data

Can we *see* wide-lane integers? We compute the mean of the Melbourne-Wübbena combination for the GPS satellites that ZIMM observed for more than 100 minutes. By (8.27) the biases remain. Those of the satellites are known from the bias file. That of the receiver is the same for all satellites. So after the correction the
values should be integers plus one common fraction.

There is a detail to consider. A term that is different on the two frequencies does not cancel in (8.26). Some satellites (GPS Block III) have antennas whose electrical centres for L1 and L2 are half a metre apart. A distance error $d_1$ on L1 and $d_2$ on L2, equal for code and phase, changes the combination by

```math
\delta L_{MW} = \frac{f_1d_1-f_2d_2}{f_1-f_2}-\frac{f_1d_1+f_2d_2}{f_1+f_2} = \frac{2f_1f_2}{f_1^2-f_2^2}\,(d_1-d_2) ,
\tag{8.33}
```

that is four times the difference. The example computes the correction with the offsets of an antenna file:

```python
obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
antex = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")

def melbourne_wuebbena(L1, L2, P1, P2):
    """Wide-lane cycles from phases and codes in metres."""
    return ((f1 * L1 - f2 * L2) / (f1 - f2) - (f1 * P1 + f2 * P2) / (f1 + f2)) / lam_wl

print("                            mean of the combination [cycles]            fraction")
print("satellite  epochs  scatter  observed   - biases   - antenna   observed  - biases  - antenna")
last = []
for name in map(str, obs.systems["G"].sats):
    P1, P2, L1, L2 = (obs.series(name, k) for k in ("C1C", "C2W", "L1C", "L2W"))
    mw = melbourne_wuebbena(L1 * lam1, L2 * lam2, P1, P2)
    epochs, scatter = np.isfinite(mw).sum(), np.nanstd(mw)
    if epochs < 200 or scatter > 1:               # long arcs without cycle slips only
        continue
    osb = [bias.phase_osb(name, "L1C", day), bias.phase_osb(name, "L2W", day), bias.code_osb(name, "C1C", day), bias.code_osb(name, "C2W", day)]
    d = [-antex.satellite(name, day).pco(k)[2] * np.cos(np.radians(10)) for k in ("G01", "G02")]     # towards the Earth, mean nadir angle 10 deg
    m0 = np.nanmean(mw)
    m1 = m0 - melbourne_wuebbena(*osb)
    m2 = m1 - melbourne_wuebbena(d[0], d[1], d[0], d[1])
    last.append(m2 % 1)
    print(f"{name:8s} {epochs:6d} {scatter:9.2f} {m0:11.3f} {m1:10.3f} {m2:10.3f} {m0 % 1:11.2f} {m1 % 1:9.2f} {m2 % 1:10.2f}")
print(f"mean fraction {np.mean(last):.2f}, standard deviation {np.std(last):.2f} cycles")
```

```text
                            mean of the combination [cycles]            fraction
satellite  epochs  scatter  observed   - biases   - antenna   observed  - biases  - antenna
G05         360      0.14     -27.114    -29.196    -29.196        0.89      0.80       0.80
G07         360      0.19     -40.894    -43.162    -43.162        0.11      0.84       0.84
G09         218      0.27     -47.149    -44.135    -44.135        0.85      0.87       0.87
G13         360      0.18     -33.864    -36.112    -36.112        0.14      0.89       0.89
G14         345      0.22     -30.779    -33.429    -31.224        0.22      0.57       0.78
G15         233      0.25     -42.113    -44.193    -44.193        0.89      0.81       0.81
G20         360      0.14     -27.571    -28.137    -28.137        0.43      0.86       0.86
G22         263      0.25     -39.252    -41.138    -41.138        0.75      0.86       0.86
G30         360      0.11     -79.773    -75.037    -75.037        0.23      0.96       0.96
mean fraction 0.85, standard deviation 0.05 cycles
```

Look at the last three columns. The fractions of the raw means are scattered between 0 and 1. After the correction of the satellite biases all satellites except one agree on a common fraction. The exception is G14, a Block III satellite. The offset of its antennas changes the combination by more than two cycles, and after this correction it joins the others.
What is left is the common fraction 0.85, the bias of the receiver. Subtract it, and there are integers, with a scatter of 0.05 cycles. The integer nature of the ambiguities is not a theoretical idea. It is in the data.

## 8.8 The equation at work: a budget for one epoch

It is time to insert numbers. The station Zimmerwald has known coordinates, accurate to some millimetres. So for its observations we can compute every term of (8.5). What remains must be the receiver clock, the same for all satellites, plus noise. If a term were missing or had the wrong sign, we would see it. (Tides and the antenna of the receiver, together one or two decimetres, are left out here.)

```python
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic
from pygnsslab.models.satellite import nominal_attitude, sagnac_rotate, shapiro_delay
from pygnsslab.models.troposphere import niell_mapping, zenith_delays
from pygnsslab.orbits.precise import PreciseEphemeris
from pygnsslab.orbits.sunmoon import sun_moon_ecef

orbit = PreciseEphemeris(io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz"), io.read_rinex_clk("tests/data/COD0OPSFIN_20241000000_CLK_sample.CLK.gz"))
station = np.array([4331296.7974, 567556.2244, 4633134.1571])                                # known position

k = int(np.nonzero(obs.epochs == day)[0][0])
P1 = obs.grid("G", "C1C")[k]
names = [str(s) for s, v in zip(obs.systems["G"].sats, P1) if np.isfinite(v)]
P1 = P1[np.isfinite(P1)]
clock = orbit.state(names, day, -P1 / c)[1]
sat, clock = orbit.state(names, day, -P1 / c - clock)                                       # emission time (7.36)
sat = sagnac_rotate(sat, np.linalg.norm(sat - station, axis=1) / c)                          # (7.38)
rho = np.linalg.norm(sat - station, axis=1)
u = (sat - station) / rho[:, None]
az, el = azimuth_elevation(station, sat)
lat, lon, height = map(float, ecef_to_geodetic(station))
dry, wet = zenith_delays(lat, height)
map_dry, map_wet = niell_mapping(el, lat, height, 100.0)
T = dry * map_dry + wet * map_wet                                                            # troposphere, chapter 9
osb = np.array([[bias.code_osb(s, x, day) for x in ("C1C", "C2W")] for s in names])
mu2 = (f1 / f2) ** 2
I = np.empty(len(names))
for i, s in enumerate(names):                                                                # ionosphere, levelled (8.24)
    p_gf = (obs.series(s, "C2W") - osb[i, 1]) - (obs.series(s, "C1C") - osb[i, 0])
    l_gf = obs.series(s, "L1C") * lam1 - obs.series(s, "L2W") * lam2
    I[i] = (l_gf[k] + np.nanmean(p_gf - l_gf)) / (mu2 - 1)
body = nominal_attitude(sat, sun_moon_ecef(day)[0])                                          # axes of the satellites, chapter 11
antenna = np.array([u[i] @ sum(antex.satellite(s, day).pco("G01")[j] * body[j][i] for j in range(3)) for i, s in enumerate(names)])
rest = P1 - (rho - c * clock + T + I + shapiro_delay(station, sat) + antenna + osb[:, 0])

print("sat elev.      P1 [m]        rho [m]   -c dts [m]     T      I    ant.   bias   rest [m]")
for i in np.argsort(-el):
    print(f"{names[i]} {np.degrees(el[i]):4.0f} {P1[i]:14.2f} {rho[i]:14.2f} {-c * clock[i]:12.2f} {T[i]:6.2f} {I[i]:6.2f} {antenna[i]:6.2f} {osb[i, 0]:6.2f} {rest[i]:8.2f}")
print(f"receiver clock (median of the rest): {np.median(rest):.2f} m = {np.median(rest) / c * 1e9:.1f} ns, scatter {np.std(rest):.2f} m")

world = io.read_ionex("tests/data/COD0OPSFIN_20241000000_GIM_sample.INX.gz")                    # map of the ionosphere, chapter 10
b1_minus_b2 = world.receiver_bias["G", "ZIMM"] * 1e-9 * c                                      # of this receiver, from the same file
print(f"column I minus the delay from the map: {np.mean(I - world.slant_delay(day, lat, lon, az, el, f1)):.2f} m, receiver bias (b2 - b1) / (mu2 - 1): {-b1_minus_b2 / (mu2 - 1):.2f} m")
```

```text
sat elev.      P1 [m]        rho [m]   -c dts [m]     T      I    ant.   bias   rest [m]
G30   83    20523946.34    20401631.03    122311.95   2.13   7.63  -1.47   3.13    -8.08
G20   66    20462834.30    20577020.35   -114186.70   2.31   7.58  -1.26  -0.16    -7.84
G07   55    21578375.29    21547480.79     30894.67   2.59   7.69  -0.75  -1.59    -8.13
G05   50    21301580.46    21251079.77     50500.53   2.77   7.64  -0.73  -1.73    -7.80
G13   36    21930936.88    22123151.52   -192215.39   3.61   8.13  -1.26  -1.74    -8.01
G14   26    23142020.62    23253403.42   -111386.54   4.82   9.90  -1.16  -1.57    -8.26
G09   22    23396784.39    23442838.98    -46062.27   5.59   9.23  -1.37   2.06    -7.84
G11   19    23958145.59    23768942.13    189197.65   6.49   9.59  -1.16  -1.86    -7.25
G22   10    24373360.66    24374344.67      -997.25  11.55  10.98  -0.91  -1.26    -7.13
receiver clock (median of the rest): -7.84 m = -26.2 ns, scatter 0.36 m
column I minus the delay from the map: 4.98 m, receiver bias (b2 - b1) / (mu2 - 1): 5.17 m
```

Follow one line from left to right. The pseudorange and the distance differ by up to hundreds of kilometres, because the satellite clocks are that wrong. When all known terms are subtracted, numbers of 20 000 km are reduced to about $-7.8$ m, equal for all satellites within some decimetres. The common value is the receiver clock (including the bias of the receiver), and the scatter is the noise and the multipath
of the code. The observation equation is correct.

One column deserves a second look. An ionospheric delay of 7.6 m in the zenith would be far too much for one o'clock at night. The world map of the ionosphere gives only about 2 m. The difference, some 5 m, is nearly the same for all satellites, and the last line shows where it comes from. The geometry-free combination (8.23) contains
the difference of the code biases, $b_2-b_1$. We have corrected that of the satellites, but not that of the receiver. Divided by $\mu_2-1$ it appears as additional ionosphere. For the positions it is harmless: it is common to all satellites and goes into the rest, that is, into the receiver clock. But whoever wants the ionosphere itself
must know this bias ([chapter 23](23-atmosphere-sounding.md)). In section 8.11 we will see that such mixtures are the rule.

In practice the position is unknown, and we turn the procedure around: we look for the position and the clock for which the rest becomes as small as possible. This is the least-squares adjustment of [chapter 13](13-single-point-positioning.md).

## 8.9 Differences

Instead of modelling a term, we can let it cancel. This is the idea of relative positioning ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26). Two receivers $a$ and $b$ observe the same satellites at the same time.

![Single and double differences between two receivers and two satellites](figures/ch08-differences.svg)

*Two receivers, two satellites, four observations. The single difference between the receivers removes everything that belongs to the satellite. The double difference also removes what belongs to the receivers.*

**Single difference** between receivers, for the same satellite: $\Delta L^s = L_b^s-L_a^s$. The satellite clock and the satellite biases are the same in both observations and cancel:

```math
\Delta L^s_j = \Delta\rho^s+c\,\Delta dt_r+\Delta T^s-\mu_j\Delta I^s+\lambda_j\Delta N^s_j+\Delta\beta_{r,j}+\varepsilon .
\tag{8.34}
```

If the receivers are close together, the signals pass nearly the same atmosphere, and $\Delta T$ and $\Delta I$ are small, too. Errors of the orbit are reduced to the fraction (baseline length)/(distance of the satellite): 1 m of orbit error becomes 0.5 mm on a baseline of 10 km. **The satellite clocks need not be known at all.** (Only the position of the satellite at the emission time
needs a clock error good to a microsecond.)

**Double difference**: the difference of two single differences to different satellites, $\nabla\Delta L^{sk} = \Delta L^s-\Delta L^k$. Now the receiver clocks and the receiver biases cancel as well:

```math
\nabla\Delta L^{sk}_j = \nabla\Delta\rho^{sk}+\nabla\Delta T^{sk}-\mu_j\nabla\Delta I^{sk}+\lambda_j\nabla\Delta N^{sk}_j+\varepsilon .
\tag{8.35}
```

What is left is the geometry, small remains of the atmosphere, and the ambiguity. All biases have cancelled, so the double-difference ambiguity is a true **integer**. That is why ambiguity resolution was first possible with double differences ([chapter 18](18-baselines.md)).

**Triple difference**: the difference of double differences between two epochs. The constant ambiguity cancels. What remains is the change of the geometry. The triple difference has no ambiguities and is good for rough solutions and for finding cycle slips, but it throws away most of the information.

| cancelled by | single difference (receivers) | double difference | triple difference |
|---|---|---|---|
| satellite clock, satellite biases | yes | yes | yes |
| receiver clock, receiver biases | no | yes | yes |
| orbit, atmosphere | reduced on short baselines | reduced | reduced further |
| ambiguity | no | no, but an integer | yes |
| noise of one observation $\sigma$ becomes | $1.4\sigma$ | $2\sigma$ | $2.8\sigma$ |

### A test with two receivers at one antenna

At Wettzell two receivers of different manufacturers are connected to the *same* antenna. The baseline has the length zero. Geometry, atmosphere, and even multipath are identical in both and cancel. According to (8.35) the double difference of the phase should be an integer, plus the noise of the receivers. Let us see:

```python
a = io.read_rinex_obs("tests/data/WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
b = io.read_rinex_obs("tests/data/WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
common = [s for s in map(str, a.systems["G"].sats) if s in set(map(str, b.systems["G"].sats))]
single = {k: np.array([b.series(s, k) - a.series(s, k) for s in common]) for k in ("C1C", "L1C", "C2W", "L2W")}
full = np.all([np.isfinite(v).all(axis=1) for v in single.values()], axis=0)
common = [s for s, ok in zip(common, full) if ok]
print("120 epochs, reference satellite", common[0])
print("            first epoch:  code L1 [m]   phase L1 [cycles]   phase L2 [cycles]   scatter: code L1 [m]   phase L1 [mm]")
for i in range(1, len(common)):
    dd = {k: (v[full][i] - v[full][0]) for k, v in single.items()}
    print(f"{common[i]} - {common[0]} {dd['C1C'][0]:22.2f} {dd['L1C'][0]:19.3f} {dd['L2W'][0]:19.3f} {np.std(dd['C1C']):22.2f} {1000 * lam1 * np.std(dd['L1C']):15.1f}")
print("single difference", common[0], "of the first epochs:", single["L1C"][full][0][:3].round(2), "cycles")
```

```text
120 epochs, reference satellite G03
            first epoch:  code L1 [m]   phase L1 [cycles]   phase L2 [cycles]   scatter: code L1 [m]   phase L1 [mm]
G04 - G03                   0.09             -15.992              -4.001                   0.24             1.4
G06 - G03                   0.36               9.002              -1.004                   0.33             1.7
G09 - G03                  -0.00              18.010               3.001                   0.29             1.3
G17 - G03                  -1.13               8.014              12.991                   0.39             2.2
G19 - G03                  -0.34               6.018              14.000                   0.31             1.7
G31 - G03                   0.35              14.021               4.001                   0.38             2.0
single difference G03 of the first epochs: [-839.45 -839.43 -839.43] cycles
```

![Double differences of a zero baseline](figures/ch08-zero-baseline.svg)

*Double differences of two receivers at the same antenna, all satellites, 120 epochs. Left: code on L1. Right: phase on L1 after subtraction of the integers, in millimetres. The scales differ by a factor of 100.*

The double differences of the phases are integers to about a hundredth of a cycle: $-16$, 9, 18 and so on. The single differences are no integers, and they change with the receiver clocks. The scatter shows the pure noise of the receivers. Divided by 2, because four observations are involved, it is 0.7 to 1.1 mm for the phase and 0.12 to 0.2 m for the code. This is the order
of magnitude that we predicted in section 6.7 from the signal strength.

### Differences are correlated

Two double differences with the same reference satellite contain the same observations of the reference satellite. An error in them appears in both. Therefore double differences are not independent, and an adjustment must know that.

Let the $2n$ observations be independent with the variance $\sigma^2$. The $n$ single differences $\Delta\mathbf y$ consist of different observations, so they are independent, with the variance $2\sigma^2$: $\mathbf R_\Delta = 2\sigma^2\mathbf I$. The double differences are $\nabla\Delta\mathbf y = \mathbf D \Delta\mathbf y$ with, for the reference satellite 1,

```math
\mathbf D = \begin{pmatrix}-1&1&0&\cdots&0\\-1&0&1&\cdots&0\\ \vdots&&&\ddots&\\-1&0&0&\cdots&1\end{pmatrix} .
```

The propagation of covariances ([chapter 4](04-least-squares.md)) gives

```math
\mathbf R_{\nabla\Delta} = \mathbf D\mathbf R_\Delta\mathbf D^\top = 2\sigma^2\mathbf D\mathbf D^\top
= 2\sigma^2\begin{pmatrix}2&1&\cdots&1\\1&2&\cdots&1\\ \vdots&&\ddots&\\1&1&\cdots&2\end{pmatrix} .
\tag{8.36}
```

On the diagonal, the product of a row with itself is $1+1 = 2$. Two different rows have only the $-1$ of the reference satellite in common, which gives 1. So the variance is $4\sigma^2$, and any two double differences have the correlation coefficient $0.5$.

If this matrix is used for the weights, it does not matter which satellite is chosen as the reference. The result is also exactly the same as with the original observations, if a clock error is estimated for each satellite and each receiver at each epoch (exercise 8.7). Differencing is one way of eliminating the clocks, not a source of new information. If the correlations are
ignored, the result depends on the reference satellite and is less precise than possible.

## 8.10 Linearisation: the design matrix

The observations depend on the position through the distance, and this is not linear. For the adjustment (chapter 4) we need the derivatives. From $\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)$ follows for a small change $d\mathbf r_r$

```math
2\rho\,d\rho = -2\,(\mathbf r^s-\mathbf r_r)\cdot d\mathbf r_r \quad\Rightarrow\quad
\frac{\partial\rho}{\partial\mathbf r_r} = -\frac{(\mathbf r^s-\mathbf r_r)^\top}{\rho} = -\mathbf u^\top .
\tag{8.37}
```

**The derivative of the distance is minus the unit vector to the satellite.** This is plausible: a step of one metre towards the satellite makes the distance one metre shorter. A step to the side does not change it.

How good is the linear approximation? The next term of the series is $\lvert\delta_\perp\rvert^2/(2\rho)$, where $\delta_\perp$ is the part of the step perpendicular to the line of sight. For a step of 100 m and $\rho$ = 22 000 km it is 0.2 mm. For 10 km it is 2.3 m, and one iterates.

For the uncombined observations of one satellite on the frequency $j$, with the unknowns position, receiver clock (in metres), wet zenith delay of the troposphere (with the mapping function $m_w$, chapter 9), slant ionospheric delay and ambiguity (in metres), the rows of the design matrix are

```math
\begin{array}{l|ccccc}
 & \delta\mathbf r_r & c\,dt_r & ZWD & I^s & A^s_j \\ \hline
P^s_j & -\mathbf u^\top & 1 & m_w(E) & +\mu_j & 0 \\
L^s_j & -\mathbf u^\top & 1 & m_w(E) & -\mu_j & 1
\end{array}
\tag{8.38}
```

For the ionosphere-free combination the column of $I^s$ disappears. For other constellations a column with an inter-system bias is added. We check two rows with small steps:

```python
def distance(r):
    return np.linalg.norm(sat[0] - r)

step = 1.0
numerical = [(distance(station + step * e) - distance(station - step * e)) / (2 * step) for e in np.eye(3)]
print("derivative of the distance:", np.round(numerical, 6), "   -u:", np.round(-u[0], 6))
for size in (100.0, 10000.0):
    side = np.cross(u[0], [0, 0, 1.0]); side *= size / np.linalg.norm(side)
    print(f"step of {size:6.0f} m to the side: distance changes by {1000 * (distance(station + side) - distance(station)):9.2f} mm, formula {1000 * size**2 / 2 / rho[0]:9.2f} mm")
```

```text
derivative of the distance: [-0.352646  0.51463  -0.781534]    -u: [-0.352646  0.51463  -0.781534]
step of    100 m to the side: distance changes by      0.24 mm, formula      0.24 mm
step of  10000 m to the side: distance changes by   2352.82 mm, formula   2352.82 mm
```

## 8.11 What can be estimated, and what cannot

Now we count. One receiver observes $n$ satellites on two frequencies, code and phase. Suppose that the position, the satellite clocks and the troposphere are known. The unknowns are then the receiver clock, two code biases and two phase biases of the receiver, and for each satellite the ionospheric delay and two ambiguities. Can we estimate all of them from enough
observations?

No, however long we observe. There are changes of the unknowns that leave all observations untouched:

1. **Clock and biases.** Add $x$ to $c dt_r$ and subtract $x$ from all four biases.
2. **Ionosphere and biases.** Add $y$ to the ionospheric delays of all satellites and correct the biases: $b_1-y$, $b_2-\mu_2y$, $\beta_1+y$, $\beta_2+\mu_2y$.
3. **Ambiguities and phase biases.** Add $z$ to all ambiguities of the frequency 1 (in metres) and subtract it from $\beta_1$.
4. The same for the frequency 2.

In the language of matrices, the columns of the design matrix are linearly dependent: it has a **rank defect** of 4 (chapter 4). The normal matrix is singular. This is not a numerical problem, but one of logic: the question was wrong.

The solution is to ask only for what can be known. We combine the unknowns into **estimable** ones. Which combination do we choose? As a rule, we want the clock to absorb the ionosphere-free combination of the code biases, because the satellite clocks are defined in this way. Let us rewrite the code equations with

```math
c\,d\tilde t_r = c\,dt_r+\alpha_1b_1+\alpha_2b_2, \qquad \tilde I = I+\frac{b_2-b_1}{\mu_2-1} .
\tag{8.39}
```

You can verify that $P_1 = \rho+c d\tilde t_r+\tilde I$ and $P_2 = \rho+c d\tilde t_r+\mu_2\tilde I$ hold exactly: the biases have disappeared from the equations, hidden in the new unknowns. (The ionosphere-free combination of both equations gives the first unknown, the geometry-free one the second.) Then the phase equation $L_j = \rho+c d\tilde t_r-\mu_j\tilde I+A_j$ requires

```math
A_j = \lambda_jN_j+\beta_j-(\alpha_1b_1+\alpha_2b_2)+\mu_j\,\frac{b_2-b_1}{\mu_2-1} .
\tag{8.40}
```

This is what a program estimates as *ambiguity*: the integer times the wavelength, **plus the phase bias, plus combinations of the code biases**. It is a real number, not a multiple of the wavelength. Now we understand why ambiguities of a single receiver are not integers at first, and what is needed to change this: the biases of the satellites must be known (from bias files that are consistent
with the clocks), and the biases of the receiver must cancel (by a difference between two satellites). The mathematical theory behind the choice of estimable parameters is called S-system theory; [Odijk et al. (2016)][odijk-2016] apply it to all variants of these equations.

The signals of another constellation take other ways through the receiver and have another combination of biases in (8.39). This is why a second constellation needs a clock of its own or, equivalently, an **inter-system bias** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 21).

The rank can be computed:

```python
n = 6
def design(estimable):
    rows = []
    for epoch in range(3):                        # clock and ionosphere new at each epoch, biases and ambiguities constant
        for s in range(n):
            for j, m in enumerate((1.0, mu2)):
                for phase in (0, 1):
                    clk, ion, amb = np.zeros(3), np.zeros(3 * n), np.zeros(2 * n)
                    clk[epoch], ion[3 * s + epoch], amb[2 * s + j] = 1, (-m if phase else m), phase
                    bias_cols = np.zeros(4)
                    bias_cols[2 * phase + j] = 1
                    rows.append(np.concatenate([clk, ion, amb] + ([] if estimable else [bias_cols])))
    return np.array(rows)

for estimable in (False, True):
    A = design(estimable)
    print(f"{'estimable unknowns' if estimable else 'all unknowns      '}: {A.shape[0]} observations, {A.shape[1]} unknowns, rank {np.linalg.matrix_rank(A)}, defect {A.shape[1] - np.linalg.matrix_rank(A)}")
```

```text
all unknowns      : 72 observations, 37 unknowns, rank 33, defect 4
estimable unknowns: 72 observations, 33 unknowns, rank 33, defect 0
```

The defect is the 4 that we counted. After the four biases of the receiver have been absorbed the matrix has full rank.

Remember the general lesson. Whenever two unknowns appear in all observations only as a sum or a difference, they cannot be separated: clock and code bias, ionosphere and differential code bias, ambiguity and phase bias. One of them must be known, or both are estimated as one. When a program reports "a receiver clock" or "an ambiguity", ask what else is in it.

## 8.12 Common mistakes

* **A wrong sign.** The satellite clock enters with a minus, the ionosphere with opposite signs in code and phase, the OSB is subtracted. A test with known coordinates as in section 8.8 finds such errors at once.
* **The $T_{GD}$ or a single OSB used with the ionosphere-free combination of the clock signals.** The correction must be applied to each frequency before the combination, or not at all. In the combination it then cancels.
* **Bias and clock from different sources.** The OSB refer to the clocks of the same product.
* **Combinations of observations with different biases.** `C1C` and `C2W` in a combination need the bias of `C1C`.
* **"The ionosphere-free combination is always better."** It triples the noise. On short baselines, where the ionosphere cancels in the differences, the single frequencies are better.
* **Correlations of double differences neglected.** See (8.36).
* **"The float ambiguity should be close to an integer."** Without corrections for the biases it is any number (8.40).

## Summary

* Code: $P_j = \rho+c(dt_r-dt^s)+T+\mu_jI+b_{r,j}+b^s_j+\varepsilon$.
* Phase: $L_j = \rho+c(dt_r-dt^s)+T-\mu_jI+\lambda_jN_j+\lambda_j\omega+\beta_{r,j}+\beta^s_j+\varepsilon$.
* Doppler: $-\lambda_jD_j = \mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)+c(\dot{dt}_r-\dot{dt}^s)+\dots$
* Published satellite clocks contain the ionosphere-free combination of the code biases. An OSB is subtracted from the observation; $\text{OSB}_1 = \alpha_2\text{DSB}_{12} = cT_{GD}$.
* A combination has a factor for the geometry, one for the ionosphere, one for the noise, and an ambiguity.

| combination | removes | keeps | noise (L1/L2) |
|---|---|---|---|
| ionosphere-free | ionosphere | geometry, non-integer ambiguity | $3.0\sigma$ |
| geometry-free | geometry, clocks, troposphere | ionosphere, ambiguities | $1.4\sigma$ |
| wide lane | nothing | $\lambda_{WL}$ = 86 cm, integer $N_1-N_2$ | $5.7\sigma$ |
| Melbourne-Wübbena | geometry, clocks, troposphere, ionosphere | $\lambda_{WL}N_{WL}$ and biases | $0.71\sigma_P$ |
| code minus carrier | geometry, clocks, troposphere | code errors, ionosphere, ambiguity | $\sigma_P$ |

* $B = \lambda_{NL}N_1+\beta_{WL}N_{WL}$ splits the ionosphere-free ambiguity into two integers.
* Single differences between receivers cancel what belongs to the satellite, double differences also what belongs to the receiver. Double-difference ambiguities are integers. Double differences are correlated with 0.5.
* The derivative of the distance with respect to the receiver position is $-\mathbf u^\top$.
* Clock and code bias, ambiguity and phase bias are not separable. The estimated ambiguity is $\lambda N$ plus biases.

## Exercises

**8.1** A satellite clock is 100 µs ahead, the receiver clock 2 µs behind. The distance is 22 000 km, $T$ = 5 m, $I$ = 8 m on L1. Neglect biases and noise. Compute $P_1$, $P_2$ and $L_1$ for $N_1$ = 0.

**8.2** Show that the ionosphere-free combination of two codes changes by the same amount as $T$ if the troposphere changes, and that the geometry-free combination does not change if the receiver moves.

**8.3** The code observations of G07 in section 6.11 are `C1C` = 20 917 789.750 m and `C2W` = 20 917 793.988 m. Compute the ionosphere-free combination and the ionospheric delay on L1, both without biases. By how much do they change with OSB(`C1C`) = $-1.594$ m and OSB(`C2W`) = $-2.545$ m?

**8.4** Compute the coefficients, the noise factor and the wavelength of the wide lane between E5a (1176.45 MHz) and E5b (1207.14 MHz). Why is it nevertheless useless for precise positioning in metres, but valuable for ambiguity resolution?

**8.5** Derive (8.21) for the wide lane and for the narrow lane, and show that the Melbourne-Wübbena combination is free of the ionosphere.

**8.6** A cycle slip of 9 cycles on L1 and 7 cycles on L2 occurs. By how much do $L_{GF}$ and $N_{WL}$ change? Which of the two combinations detects it?

**8.7** (Computer.) Two receivers observe 7 satellites at one epoch. The design matrix of the single differences is $(-\mathbf u^\top 1)$. Simulate observations and show that the baseline estimated from single differences with a clock is identical to that from double differences with the matrix (8.36), but not to that from double differences with equal weights.

**8.8** (Computer.) Use the test file of ZIMM to compute $MP_1$ and $MP_2$ (8.29) for all satellites, and plot or print their standard deviation in classes of elevation (or of the signal strength `S1C`). What do you find?

## Where this is used

* `pygnsslab.positioning.ppp`: ionosphere-free observations with OSB applied (8.17), (8.22); the range corrections (Shapiro delay, satellite clock, antennas, wind-up, tides); the design matrix (8.38) without the column of the ionosphere; the Melbourne-Wübbena combination, corrected for the antenna offsets, which do not cancel if they differ between the frequencies.
* `pygnsslab.positioning.ppp_uc`: the uncombined equations with the estimable parameters (8.39), (8.40).
* `pygnsslab.positioning.ambiguity`: the splitting (8.32), `lam_nl` and `beta`; `WidelaneArcs` averages the Melbourne-Wübbena combination.
* `pygnsslab.io.bias`: `BiasData.code_osb`, `phase_osb`, `code_dsb`, all in metres (phase biases in cycles are converted, except on the FDMA frequencies of GLONASS, where they are ignored); the rules for missing signals (`matching="lenient"` or `"strict"`).
* `pygnsslab.models.satellite`: `shapiro_delay` (8.13), `sagnac_rotate`.
* `pygnsslab.gnss`: `iono_free_coefficients`, `wide_lane_wavelength`, `narrow_lane_wavelength`.
* `pygnsslab.preprocess.quality`: the combinations $MP_1$, $MP_2$; `pygnsslab.positioning.weighting.code_minus_carrier`: (8.29) for all bands.
* `pygnsslab.positioning.relative`: double differences.

Simplification: without an OSB file or a DSB, the engines use the codes without a bias correction. The biases then go into the residuals and, for satellites of different signals, into the position.

## Further reading

* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the handbook derives the observation equations and combinations in full generality.
* [Melbourne (1985)][melbourne-1985], [Wübbena (1985)][wubbena-1985]: the origin of the combination that is named after them.
* [Schaer (2018)][schaer-2018]: the SINEX_BIAS format, with the definitions of OSB and DSB.
* [Schaer et al. (2021)][schaer-2021]: code and phase biases in the products of CODE.
* [Odijk et al. (2016)][odijk-2016]: estimability of parameters, with tables of the estimable combinations.
* [Schaffrin and Bock (1988)][schaffrin-bock-1988]: one scheme for the phases of two frequencies, with the correlations that differencing causes.
* [Yunck (1993)][yunck-1993]: combinations for one and two frequencies, among them the mean of code and phase.
* [Kouba and Héroux (2001)][kouba-heroux-2001]: observation equations and corrections of precise point positioning.

[blewitt-1990]: appendix-e-bibliography.md#blewitt-1990
[dach-2026]: appendix-e-bibliography.md#dach-2026
[estey-meertens-1999]: appendix-e-bibliography.md#estey-meertens-1999
[ge-2008]: appendix-e-bibliography.md#ge-2008
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[schaer-2021]: appendix-e-bibliography.md#schaer-2021
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[villiger-2019]: appendix-e-bibliography.md#villiger-2019
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
[yunck-1993]: appendix-e-bibliography.md#yunck-1993
