# 9. The troposphere

A GNSS signal travels almost its whole way through empty space. On the last few dozen kilometres it passes through air, and
air makes it late by an amount that corresponds to 2.3 m of distance in the zenith and to some 25 m at an elevation
of 5°. This chapter explains why, how the delay is computed from the weather, how the delay in the zenith is converted
to any other direction, and why a part of it must always be estimated together with the position.

It builds on the observation equations of [chapter 8](08-observation-equations.md), on least squares
([chapter 4](04-least-squares.md)) and, in section 9.11, on the random walk of [chapter 5](05-kalman-filter.md).

Meteorology and geodesy use the same letters for different things. In this chapter $N$ is the refractivity (not an ambiguity), $P$ and $e$ are pressures
in hPa (not code observations), and in sections 9.2 to 9.9 $T$ is the absolute temperature in kelvin. The zenith delays are written ZHD, ZWD and ZTD (hydrostatic, wet, total).

## 9.1 Why air delays a signal

In vacuum an electromagnetic wave travels with the speed $c$. In air it travels with the speed

```math
v = \frac{c}{n} \tag{9.1}
```

where $n$ is the **refractive index**. The wave makes the electrons of the molecules oscillate. The oscillating charges send out
waves of their own, and the sum of all waves lags behind the original one. The denser the air, the larger the lag.

At sea level $n$ is about 1.0003. As the numbers after the decimal point are what matters, one uses the **refractivity**

```math
N = 10^6\,(n-1) \tag{9.2}
```

which is about 300 at sea level and falls to zero with height.

Now we compute the delay. A short piece $ds$ of the path takes the time $ds/v = n ds/c$. The receiver converts the travel time
into a distance with the speed in vacuum. So it obtains

```math
c\int \frac{ds}{v} = \int n\,ds = \int ds + \int (n-1)\,ds .
```

The first integral is the length of the path that the signal really took, the second one is the delay caused by the lower
speed. The signal takes the fastest path, and this path is slightly curved, because it pays to make a longer way through the
thin upper air. If $S$ is the length of the curved path and $\rho$ that of the straight line, the total delay is

```math
T = 10^{-6}\int_{\text{path}} N\,ds \;+\; (S-\rho) . \tag{9.3}
```

The second term is called the **bending** or geometric delay. We will compute in section 9.7 that it is 1 mm at an elevation of
30°, 3 cm at 10° and 18 cm at 5°. In the zenith it is zero.

A first estimate of the size: if the whole atmosphere were compressed to a layer with the density at sea level, it would
be about 8 km thick. With $N=290$ this gives $290\times10^{-6}\times 8000\ \text{m} = 2.3$ m. This is the right number already.

**The troposphere is not dispersive.** For frequencies below some 15 GHz the refractivity of air does not depend on the
frequency. Code and phase on all GNSS frequencies are delayed by exactly the same amount ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 6). This has two consequences. No combination of
frequencies can eliminate the delay, as it is possible for the ionosphere ([chapter 10](10-ionosphere.md)). And
the delay looks like a change of the distance, so that it can be confused with the height of the antenna.

The word *troposphere* is a habit. The troposphere in the strict sense is the lowest layer, up to about 8 km at the poles and 17 km at the
equator, where the weather takes place. It holds about three quarters of the mass of the air and almost all water. But
the layers above contribute to the delay too. *Delay of the neutral atmosphere* would be the correct term.

## 9.2 The refractivity of air

Air is a mixture of dry gases, whose proportions are almost constant, and of water vapour, whose amount changes all the
time. The two act differently.

* **Dry molecules** (nitrogen, oxygen) have no electric dipole of their own. The field of the wave shifts their electrons a little
  and so induces a dipole. The effect of one molecule is always the same, therefore the refractivity is
  proportional to the number of molecules per volume. By the ideal gas law this number is proportional to pressure over temperature, $P/T$.
* **Water molecules** have a permanent dipole. In addition to the induced effect, the field turns the molecules a little into its
  direction. Collisions disturb this order, and they are the stronger the warmer the air is. The effect per molecule
  is proportional to $1/T$, and with the number of molecules one obtains $1/T^2$.

With the partial pressure $P_d$ of the dry air, the partial pressure $e$ of the water vapour and the temperature $T$ this gives

```math
N = k_1\frac{P_d}{T} + k_2\frac{e}{T} + k_3\frac{e}{T^2} . \tag{9.4}
```

The form follows from the physics above. The constants must be measured in the laboratory. Frequently used values are those of [Thayer (1974)][thayer-1974]:

| constant | value | belongs to |
|---|---|---|
| $k_1$ | 77.604 K/hPa | dry air, induced dipoles |
| $k_2$ | 64.79 K/hPa | water vapour, induced dipoles |
| $k_3$ | 377 600 K²/hPa | water vapour, permanent dipole |

Other laboratories and averages differ a little; ([Rüeger, 2002][rueger-2002]) discusses them and prefers $k_1=77.689$ K/hPa. The
difference of 0.11 % is 2.5 mm in the zenith delay. We will meet it again in section 9.12.

Air also contains droplets of water and crystals of ice. A gram of water delays the signal several times less as droplets than as vapour, because the charges on the surface of a droplet shield its inside from
the field, and even a thick cloud contains far less liquid water than vapour. The delay by clouds is some millimetres at most and is neglected.

```python
import numpy as np

K1, K2, K3 = 77.604, 64.79, 377600.0      # K/hPa, K/hPa, K^2/hPa
P, T, e = 1013.25, 288.15, 8.5            # pressure [hPa], temperature [K], vapour pressure [hPa]
dry, induced, dipole = K1 * (P - e) / T, K2 * e / T, K3 * e / T**2
print(f"dry {dry:.1f}  water, induced {induced:.1f}  water, dipole {dipole:.1f}  sum {dry + induced + dipole:.1f}")
```

```text
dry 270.6  water, induced 1.9  water, dipole 38.7  sum 311.2
```

The vapour is less than 1 % of the molecules in this example (15 °C, relative humidity 50 %), but it causes 13 % of the refractivity. This
is the work of the permanent dipole.

## 9.3 Hydrostatic and wet part

We want to integrate (9.4) over the height. The first term contains the partial pressure of the dry air, which nobody measures. A
barometer measures the total pressure $P = P_d + e$. The following rearrangement brings the total density into the formula. It is due to
([Davis et al., 1985][davis-1985]).

The ideal gas law, written for one kilogram of gas, is

```math
P_d = \rho_d R_d T, \qquad e = \rho_v R_v T, \qquad R_d = \frac{R}{M_d},\quad R_v=\frac{R}{M_w} \tag{9.5}
```

with the densities $\rho_d$ of the dry air and $\rho_v$ of the vapour, the universal gas constant $R$ and the molar masses $M_d = 28.96$ g/mol and
$M_w=18.02$ g/mol. (In this section $\rho$ with an index is a density, not a distance.) Numerically $R_d = 287.05$ J/(kg K).

We replace $P_d/T$ by $\rho_d R_d$ and introduce the total density $\rho_t=\rho_d+\rho_v$:

```math
\begin{aligned}
k_1\frac{P_d}{T} &= k_1 R_d\,\rho_d = k_1 R_d\,\rho_t - k_1 R_d\,\rho_v \\
&= k_1 R_d\,\rho_t - k_1\frac{R_d}{R_v}\frac{e}{T} .
\end{aligned}
```

In the last step we used $\rho_v = e/(R_vT)$. The ratio $R_d/R_v$ equals $M_w/M_d=0.622$. The second term has the same form as the term with $k_2$, so we
combine the two:

```math
N = \underbrace{k_1 R_d\,\rho_t}_{\text{hydrostatic}} + \underbrace{k_2'\frac{e}{T} + k_3\frac{e}{T^2}}_{\text{wet}},\qquad
k_2' = k_2 - k_1\frac{M_w}{M_d} . \tag{9.6}
```

With the constants above $k_2' = 64.79 - 77.604\times0.622 = 16.5$ K/hPa.

The first part is not the *dry* part. It contains the density of all the air, including the water vapour. It is called **hydrostatic**, because its
integral follows from the law of hydrostatics, as we will see now. Nothing has been neglected or approximated in the step from (9.4) to (9.6),
apart from the ideal gas law.

## 9.4 The zenith hydrostatic delay follows from the pressure

Air that does not accelerate vertically is in balance: the difference of the pressure between the lower and the upper side of a layer carries the
weight of the layer. For a layer of thickness $dh$ this is the **hydrostatic equation**

```math
dP = -\rho_t\,g\,dh . \tag{9.7}
```

The zenith hydrostatic delay (ZHD) is the integral of the first part of (9.6) from the antenna height $h_0$ upwards:

```math
\text{ZHD} = 10^{-6}k_1R_d\int_{h_0}^{\infty}\rho_t\,dh .
```

The integral is the mass of the air above one square metre. The surface pressure $P_0$ is the weight of the same column,

```math
P_0 = \int_{h_0}^\infty \rho_t\, g\,dh = g_m\int_{h_0}^\infty\rho_t\,dh ,\qquad
g_m = \frac{\int \rho_t\,g\,dh}{\int\rho_t\,dh} , \tag{9.8}
```

where $g_m$ is the mean of the gravity, weighted with the density. Therefore

```math
\text{ZHD} = 10^{-6}\,\frac{k_1R_d}{g_m}\,P_0 . \tag{9.9}
```

This is a remarkable result. The temperature, its change with height, the humidity: nothing of it matters. One number, measured
with a barometer next to the antenna, gives nine tenths of the delay.

What remains is $g_m$. Gravity decreases with height by 0.0314 % per kilometre and depends on the latitude because the Earth rotates and is flattened:

```math
g(\varphi,h) \approx 9.8062\,\bigl(1-0.00265\cos2\varphi - 0.31\times10^{-6}\,h\bigr)\ \text{m/s}^2
```

with $h$ in metres. As this function is linear in $h$, its weighted mean is its value at the centre of mass of the column. For a station at sea level the centre
of mass is 7.3 km above the ground. For a higher station it moves up too, but by only about 0.9 m for every metre, because the
air above a high station is colder and therefore more compact. With $h_c = 7300\ \text{m}+0.9 h$ ([Saastamoinen, 1972][saastamoinen-1972]) we obtain

```math
\begin{aligned}
g_m &= 9.8062\,\bigl(1-0.00265\cos2\varphi-0.31\times10^{-6}\,(7300+0.9\,h)\bigr)\\
&= 9.784\,\bigl(1-0.00266\cos2\varphi-0.28\times10^{-6}\,h\bigr)\ \text{m/s}^2 . \tag{9.10}
\end{aligned}
```

Now we insert the numbers into (9.9). The unit hPa in $k_1$ and in $P_0$ cancels, and we get $10^{-6}\times77.604\times287.05/9.784=0.0022768$ m/hPa. The result is
the formula that is called after [Saastamoinen (1972)][saastamoinen-1972], here with the constant in the form of [Davis et al. (1985)][davis-1985]:

```math
\text{ZHD} = \frac{0.0022768\,P_0}{1-0.00266\cos2\varphi-0.28\times10^{-6}\,h} \tag{9.11}
```

with $P_0$ in hPa, $h$ in metres and the result in metres. At sea level it gives 2.307 m. The rule of thumb is: **1 hPa of pressure is 2.3 mm of delay.** An
accuracy of 1 mm needs a pressure that is right to 0.4 hPa. As the pressure falls by 1 hPa per 8 m of height, one must also know the
height difference between barometer and antenna to some 3 m.

We check all of this by integrating an atmosphere numerically.

```python
RD = 8.3143 / 28.965e-3                   # gas constant of dry air [J/(kg K)]
K2P = K2 - K1 * 18.0152 / 28.9644         # k2'

def gravity(h, lat):
    return 9.8062 * (1 - 0.00265 * np.cos(2 * lat) - 3.1e-7 * h)

def column(h0, lat, e0=8.5):
    """Atmosphere above h0: heights, temperature, pressure and vapour pressure."""
    h = h0 + np.concatenate([np.arange(0, 12000, 5.0), np.arange(12000, 100001, 20.0)])
    temp = np.maximum(288.15 - 0.0065 * h, 216.65)
    f = gravity(h, lat) / (RD * temp)     # hydrostatic equation: d(ln P) = -g / (Rd T) dh
    integral = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(h))])
    p0 = 1013.25 * (1 - 0.0065 * h0 / 288.15) ** 5.2568
    p = p0 * np.exp(-integral)
    return h, temp, p, e0 * (p / p0) ** 4

print(f"constant 1e-6 k1 Rd / 9.784 = {1e-6 * K1 * RD / 9.784:.7f} m/hPa")
for h0, lat in ((0.0, 45.0), (2000.0, 45.0), (0.0, 0.0)):
    h, temp, p, e = column(h0, np.radians(lat))
    zhd = 1e-6 * np.trapezoid(K1 * p / temp, h)
    centre = np.trapezoid(h * p / temp, h) / np.trapezoid(p / temp, h)
    formula = 0.0022768 * p[0] / (1 - 0.00266 * np.cos(2 * np.radians(lat)) - 0.28e-6 * h0)
    print(f"station {h0:4.0f} m, latitude {lat:2.0f}: centre of mass {centre:5.0f} m, integral {zhd:.4f} m, formula {formula:.4f} m")
```

```text
constant 1e-6 k1 Rd / 9.784 = 0.0022768 m/hPa
station    0 m, latitude 45: centre of mass  7342 m, integral 2.3070 m, formula 2.3070 m
station 2000 m, latitude 45: centre of mass  9087 m, integral 1.8109 m, formula 1.8109 m
station    0 m, latitude  0: centre of mass  7360 m, integral 2.3131 m, formula 2.3131 m
```

The formula agrees with the integral to better than 0.1 mm in all three cases. How well real air follows the hydrostatic equation is another question. Over mountains, in thunderstorms and strong
winds the air is accelerated. Normally the error stays below 1 mm.

## 9.5 A standard atmosphere

Often there is no barometer. The oldest substitute is a **standard atmosphere**: a fixed profile that corresponds to average conditions at
middle latitudes. It assumes a pressure of 1013.25 hPa and a temperature of 15 °C at sea level, and a temperature that falls by $\beta=6.5$ K per kilometre ([U.S. Standard Atmosphere, 1976][us-standard-atmosphere-1976]).

The pressure as a function of the height follows from the hydrostatic equation. We divide (9.7) by the gas law $P=\rho_tR_dT$:

```math
\frac{dP}{P} = -\frac{g}{R_d}\,\frac{dh}{T_0-\beta h} .
```

Both sides can be integrated. The integral of the right side is a logarithm, with the factor $1/\beta$ from the inner derivative:

```math
\ln\frac{P}{P_0} = \frac{g}{R_d\beta}\,\ln\frac{T_0-\beta h}{T_0}
\quad\Longrightarrow\quad
P = P_0\left(1-\frac{\beta h}{T_0}\right)^{g/(R_d\beta)} . \tag{9.12}
```

With $\beta/T_0 = 0.0065/288.15=2.256\times10^{-5}$ and $g/(R_d\beta)=9.80665/(287.05\times0.0065)=5.256$ this is the formula that programs use:

```math
P = 1013.25\,\bigl(1-2.2557\times10^{-5}\,h\bigr)^{5.2568},\qquad T = 288.15-0.0065\,h . \tag{9.13}
```

The humidity is prescribed as a relative humidity, usually 50 %. The vapour pressure at saturation depends only on the temperature, and very strongly: warm air can
hold much more water. An empirical formula of the usual exponential form is

```math
e = 6.108\,r\,\exp\frac{17.15\,T-4684}{T-38.45} \tag{9.14}
```

with the relative humidity $r$ between 0 and 1, $T$ in kelvin and $e$ in hPa. At 15 °C and 50 % we get $e=8.6$ hPa; the examples use the rounded value 8.5.

Such an atmosphere knows the height of the station but neither the climate nor the weather. The real pressure at sea level varies
between some 970 and 1040 hPa. This is 16 cm in the zenith delay. The humidity is worse. So a standard atmosphere is good enough for a position from the
code observations with an accuracy of a metre, and as the starting point of an estimation.

## 9.6 The zenith wet delay

The zenith wet delay (ZWD) is the integral of the wet part of (9.6):

```math
\text{ZWD} = 10^{-6}\int_{h_0}^\infty\left(k_2'\frac{e}{T}+k_3\frac{e}{T^2}\right)dh . \tag{9.15}
```

There is no law like (9.7) for the vapour, because it is not in equilibrium: water evaporates, rises, condenses and falls down again. A humid layer can lie
above dry air. A measurement at the ground therefore says little about the integral. We can only assume a typical profile. [Askne and Nordius (1987)][askne-nordius-1987] use a power
of the pressure:

```math
e = e_0\left(\frac{P}{P_0}\right)^{\lambda+1} . \tag{9.16}
```

The exponent $\lambda$ (here not a wavelength) is about 3. So the vapour falls with the fourth power of the pressure and is concentrated in the lowest
kilometres. With this profile the integral can be solved. From the hydrostatic equation and the gas law we have $dh/T = -\dfrac{R_d}{g}\dfrac{dP}{P}$, therefore

```math
\int_{h_0}^\infty\frac{e}{T}\,dh = \frac{R_d}{g_m}\int_0^{P_0}e_0\left(\frac{P}{P_0}\right)^{\lambda+1}\frac{dP}{P}
= \frac{R_d}{g_m}\,\frac{e_0}{\lambda+1} . \tag{9.17}
```

The second integral has $T^2$ in the denominator. We define the **mean temperature of the water vapour**

```math
T_m = \frac{\int (e/T)\,dh}{\int (e/T^2)\,dh} , \tag{9.18}
```

so that the second integral is the first one divided by $T_m$. The result is

```math
\text{ZWD} = 10^{-6}\left(k_2'+\frac{k_3}{T_m}\right)\frac{R_d}{(\lambda+1)\,g_m}\;e_0 . \tag{9.19}
```

$T_m$ is lower than the temperature at the ground, typically by 10 to 15 K ([Bevis et al., 1992][bevis-1992]). It returns in [chapter 23](23-atmosphere-sounding.md), where the
wet delay is converted into an amount of water.

Saastamoinen gives a formula of the same kind that needs only values at the ground ([Saastamoinen, 1972][saastamoinen-1972]):

```math
\text{ZWD} = 0.002277\left(\frac{1255}{T}+0.05\right)e_0 . \tag{9.20}
```

It corresponds to (9.19) with an exponent near 4 and with $T_m$ expressed by the ground temperature (exercise 9.4).

```python
h, temp, p, e = column(0.0, np.radians(45.0))
zwd = 1e-6 * np.trapezoid(K2P * e / temp + K3 * e / temp**2, h)
tm = np.trapezoid(e / temp, h) / np.trapezoid(e / temp**2, h)
askne = 1e-6 * (K2P + K3 / tm) * RD / (4 * 9.784) * e[0]
saast = 0.002277 * (1255 / temp[0] + 0.05) * e[0]
print(f"Tm = {tm:.1f} K; ZWD: integral {zwd:.4f} m, Askne and Nordius {askne:.4f} m, Saastamoinen {saast:.4f} m")
```

```text
Tm = 274.5 K; ZWD: integral 0.0867 m, Askne and Nordius 0.0868 m, Saastamoinen 0.0853 m
```

As the profile of the example has the form (9.16), the formula must agree with the integral. In reality the error of both formulas is several centimetres,
because (9.16) is only an average.

Order of magnitude of the ZWD: about 1 to 5 cm in polar and desert air, 10 to 20 cm in Europe, 30 to 40 cm in the humid tropics ([Bevis et al., 1992][bevis-1992]). It can change by
several centimetres within hours when a front passes. The hydrostatic delay is ten times larger, but it is known from the pressure to some millimetres and changes
slowly. The wet delay is small, but it is the problem.

How does it change with the height of the station? From (9.16) and the decrease of the pressure one obtains an exponential function with a scale height of 2 to
2.5 km. A common rule is ([Kouba, 2008][kouba-2008])

```math
\text{ZWD}(h) = \text{ZWD}(H)\,e^{-(h-H)/2000\,\text m} . \tag{9.21}
```

![Hydrostatic and wet refractivity as functions of the height](figures/ch09-refractivity.svg)

*Refractivity of the example atmosphere. The hydrostatic part (left) reaches far into the stratosphere; half of the delay is caused below 5.5 km. The wet part
(right, another scale) ends after some kilometres; half of it is caused below 1.5 km.*

## 9.7 From the zenith to the satellite: the mapping function

### A flat Earth

Suppose that the atmosphere consists of horizontal layers over a flat Earth. A ray with the elevation $E$ needs the length
$ds=dh/\sin E$ to cross a layer of thickness $dh$, in every layer. So the slant delay is the zenith delay times

```math
m(E) = \frac{1}{\sin E} . \tag{9.22}
```

The ratio of slant and zenith delay is called the **mapping function**. The formula (9.22) is good to 0.4 % at 30°, which is 17 mm. At 5° it gives
11.47 where 10.13 would be right, an error of 3 m. At the horizon it is infinite.

![A ray through curved layers meets the upper layers at a steeper angle](figures/ch09-slant-path.svg)

*Why the flat Earth fails. The layers are curved. On its way up, the ray meets each layer at a steeper angle than the one before, so that it needs less path in the
upper layers. (The thickness of the atmosphere is exaggerated.)*

### Curved layers

On a sphere of radius $R$, the triangle between the centre of the Earth, the receiver and the point of the ray at height $h$ gives the elevation $E_h$ at this
point: the shortest distance of the straight ray from the centre is $R\cos E$, and also $(R+h)\cos E_h$, therefore

```math
\cos E_h = \frac{R}{R+h}\cos E . \tag{9.23}
```

The path in a layer is $ds = dh/\sin E_h$. For heights that are small compared with $R$ we have $(R/(R+h))^2\approx1-2h/R$, and so

```math
\frac{ds}{dh} = \frac1{\sqrt{1-\cos^2E_h}}
\approx \frac{1}{\sqrt{\sin^2E+\frac{2h}{R}\cos^2E}} . \tag{9.24}
```

Compare with (9.22): the curvature adds the term $2h/R$ below the root. For $h=8$ km it is 0.0025, which is as large as $\sin^2E$ at $E=2.9°$. At high elevations it does not matter; close to the
horizon it is what keeps the delay finite.

### The continued fraction

We can go further and compute the mapping function of an atmosphere whose refractivity falls exponentially, $N=N_0e^{-h/H}$ with the scale height $H$. We write
$s=\sin E$, set $\cos^2E\approx1$ (this is right where the curvature matters), and use $x=h/H$ and $q=2H/R$:

```math
m(E) = \frac{\int e^{-h/H}\,\frac{ds}{dh}\,dh}{\int e^{-h/H}dh} = \int_0^\infty\frac{e^{-x}\,dx}{\sqrt{s^2+q\,x}} . \tag{9.25}
```

The substitution $u^2=(s^2+qx)/q$ turns it into a well-known integral, the complementary error function $\mathrm{erfc}$:

```math
m(E) = \frac{2}{\sqrt q}\,e^{t^2}\int_t^\infty e^{-u^2}du = \sqrt{\frac{\pi}{q}}\,e^{t^2}\mathrm{erfc}(t),\qquad t=\frac{s}{\sqrt q} .
```

This function has a classical expansion as a **continued fraction** (derived in exercise 9.7):

```math
\sqrt\pi\,e^{t^2}\mathrm{erfc}(t) = \cfrac{1}{t+\cfrac{1/2}{t+\cfrac{1}{t+\cfrac{3/2}{t+\cdots}}}}
```

We divide by $\sqrt q$ and move the factors into the fractions. Every step down multiplies the numerator by $q$:

```math
m(E) = \cfrac{1}{\sin E+\cfrac{a}{\sin E+\cfrac{b}{\sin E+\cfrac{c}{\sin E+\cdots}}}},\qquad
a=\frac{H}{R},\quad b=\frac{2H}{R},\quad c=\frac{3H}{R} . \tag{9.26}
```

[Marini (1972)][marini-1972] used this form for an arbitrary profile that depends only on the height; then $a$, $b$, $c$ are no longer tied to one scale height. Only three
coefficients are kept in practice. Finally, a mapping function has to be 1 in the zenith, by definition. One divides by the value for $\sin E=1$ ([Niell, 1996][niell-1996]):

```math
m(E) = \frac{1+\cfrac{a}{1+\cfrac{b}{1+c}}}{\sin E+\cfrac{a}{\sin E+\cfrac{b}{\sin E+c}}} . \tag{9.27}
```

This is the form of all mapping functions that are in use today. The derivation tells us what the coefficients mean. The first one, $a=H/R$, is the ratio of the thickness of the atmosphere
and the radius of the Earth. For the hydrostatic part with $H\approx8$ km this is $1.26\times10^{-3}$; the fitted values of real models are 1.2 to $1.3\times10^{-3}$. For the wet part, with
$H\approx2$ km, a smaller value must result, and the models have 0.5 to $0.6\times10^{-3}$. That is why **the wet mapping function is larger than the
hydrostatic one**: the vapour lies close to the ground, where the ray is still flat.

```python
from math import erfc, exp, pi, sqrt

EARTH = 6371e3

def fraction(s, a, b, c):
    return (1 + a / (1 + b / (1 + c))) / (s + a / (s + b / (s + c)))

H = 8000.0
q = 2 * H / EARTH
print("elevation  1/sin E   erfc   fraction (3 terms)   fraction (30 terms)")
for el in (30, 10, 5, 3):
    s = np.sin(np.radians(el))
    t = s / sqrt(q)
    value = s
    for k in range(30, 0, -1):
        value = s + k * q / 2 / value
    three = 1 / (s + (q / 2) / (s + q / (s + 1.5 * q)))
    print(f"{el:6d} {1 / s:10.3f} {sqrt(pi / q) * exp(t * t) * erfc(t):8.3f} {three:10.3f} {1 / value:20.3f}")
```

```text
elevation  1/sin E   erfc   fraction (3 terms)   fraction (30 terms)
    30      2.000    1.990      1.990                1.990
    10      5.759    5.544      5.545                5.544
     5     11.474   10.130     10.194               10.130
     3     19.107   14.705     15.321               14.705
```

With 30 terms the fraction equals the error function. With three terms it is 0.6 % too large at 5° and 4 % at 3°. Programs therefore do not use the theoretical $c=3H/R$ but
a larger effective value, near 0.06, which takes over the role of all the terms that were cut off.

### Ray tracing

The real path is bent. In layers with the refractive index $n$, Snell's law of refraction takes on a sphere the form

```math
n\,r\cos E_h = \text{constant along the ray},\qquad r=R+h . \tag{9.28}
```

For $n=1$ this is (9.23) again. With a profile of $N$ one can follow a ray from the receiver upwards and add up the delays. This is **ray tracing**. Two quantities come out: the delay
in the layers, and the bending term $S-\rho$ of (9.3).

There is a subtlety. The ray arrives at the antenna a little steeper than the straight line to the satellite. We need the mapping function as a function of the direction of the straight
line, because this is what we can compute from the coordinates. The example returns this *vacuum elevation*.

```python
h, temp, p, e = column(0.0, np.radians(45.0))
n_hyd, n_wet = K1 * p / temp, K2P * e / temp + K3 * e / temp**2
zhd, zwd = 1e-6 * np.trapezoid(n_hyd, h), 1e-6 * np.trapezoid(n_wet, h)
ORBIT = 26560e3                                                    # radius of a GPS orbit [m]

def trace(arrival):
    """Ray that arrives with this elevation [rad]: hydrostatic and wet delay, bending, vacuum elevation."""
    r = EARTH + h
    n = 1 + 1e-6 * (n_hyd + n_wet)
    cos_e = n[0] * r[0] * np.cos(arrival) / (n * r)                # Snell on the sphere
    sin_e = np.sqrt(1 - cos_e**2)
    hyd, wet = (1e-6 * np.trapezoid(x / sin_e, h) for x in (n_hyd, n_wet))
    cos_s = cos_e[-1] * r[-1] / ORBIT                              # above the air: straight on to the satellite
    length = np.trapezoid(1 / sin_e, h) + ORBIT * np.sqrt(1 - cos_s**2) - r[-1] * sin_e[-1]
    angle = np.trapezoid(cos_e / sin_e / r, h) + np.arccos(cos_s) - np.arccos(cos_e[-1])     # at the centre of the Earth
    dx, dy = ORBIT * np.sin(angle), ORBIT * np.cos(angle) - r[0]   # satellite, seen from the receiver
    return hyd, wet, length - np.hypot(dx, dy), np.arctan2(dy, dx)

print("vacuum elevation   m hydrostatic   m wet   1/sin E   bending [m]")
for arrival in (30.0, 15.0, 10.0, 7.0, 5.0, 3.0):
    hyd, wet, bend, el = trace(np.radians(arrival))
    print(f"{np.degrees(el):12.3f} {(hyd + bend) / zhd:16.4f} {wet / zwd:12.4f} {1 / np.sin(el):8.3f} {bend:11.3f}")
```

```text
vacuum elevation   m hydrostatic   m wet   1/sin E   bending [m]
      29.969           1.9946       1.9984    2.002       0.001
      14.934           3.8165       3.8497    3.880       0.010
       9.902           5.6034       5.7111    5.815       0.032
       6.863           7.7819       8.0689    8.368       0.085
       4.817          10.4364      11.1136   11.908       0.199
       2.730          15.5313      17.6447   20.993       0.610
```

By convention the bending is counted with the hydrostatic part ([Boehm et al., 2006][boehm-2006]), as in the example. A ray that arrives under 5° is 0.18° steeper than the straight line. The straight line must go to the satellite and not to the upper edge of the air: nearly all of the bending happens
in the lowest kilometres, and with the end at a height of 100 km the angle and the bending would come out 10 to 20 % too small.

![Slant factors at low elevations](figures/ch09-mapping.svg)

*Left: mapping functions at low elevations. Right: slant delay minus $\text{ZHD}/\sin E$, that is the error of a flat Earth, for a zenith delay of 2.3 m.*

## 9.8 Mapping functions for practical use

Tracing rays for every observation would be laborious. One traces some rays, fits (9.27) to them once, and distributes only $a$, $b$, $c$. The models
differ in what these coefficients depend on.

**NMF.** [Niell (1996)][niell-1996] fitted them to standard profiles. The hydrostatic coefficients are tabulated for five latitudes with a mean value and an annual oscillation. For $a$, and in the same way
for $b$ and $c$,

```math
a(\varphi,t) = a_{\text{avg}}(\varphi) - a_{\text{amp}}(\varphi)\cos\frac{2\pi\,(\text{doy}-28)}{365.25} . \tag{9.29}
```

Here doy is the day of the year. The atmosphere at northern latitudes is coldest and most compact around 28 January, so that $a$ is smallest then; in the southern hemisphere one adds half a year. The wet coefficients depend on the
latitude only. No weather data are needed.

**Height correction.** The fraction (9.27) with coefficients for sea level is not right for a station on a mountain. The air above it is thinner, and the relation comes closer to that of a flat Earth. Niell
adds, for the hydrostatic part,

```math
\Delta m(E) = \left(\frac1{\sin E}-m_{\text{ht}}(E)\right)\frac{h}{1000\ \text m} \tag{9.30}
```

where $m_{\text{ht}}$ is (9.27) with $a=2.53\times10^{-5}$, $b=5.49\times10^{-3}$, $c=1.14\times10^{-3}$. At 5° the correction is 0.022 per kilometre, i.e. 5 cm of delay. The wet part is not corrected.

**VMF1**, the Vienna Mapping Function 1 ([Boehm et al., 2006][boehm-2006]), takes $a$ from the weather of the day. The idea is simple. Of the three coefficients, $a$ has by far the greatest influence. So fix $b$ and $c$ with good average values, trace *one*
ray at a low elevation (3.3°) through the numerical weather model, and solve (9.27) for the $a$ with which the function gives exactly this delay. That is a linear equation. With $s=\sin E$,
$\beta_s=s+b/(s+c)$ and $\beta_1=1+b/(1+c)$, the equation $m (s+a/\beta_s)=1+a/\beta_1$ yields

```math
a = \frac{1-m\,s}{m/\beta_s-1/\beta_1} . \tag{9.31}
```

This is done every six hours. In VMF1 $b_h=0.0029$, $b_w=0.00146$ and $c_w=0.04391$ are constant, and $c_h$ depends on latitude and season.

```python
hyd, wet, bend, el3 = trace(np.radians(3.3))
s, m3, b, c = np.sin(el3), (hyd + bend) / zhd, 0.0029, 0.062
a = (1 - m3 * s) / (m3 / (s + b / (s + c)) - 1 / (1 + b / (1 + c)))
print(f"a from one ray at {np.degrees(el3):.2f} deg: {a:.6f}")
for arrival in (4.0, 5.0, 7.0, 10.0, 20.0):
    hyd, wet, bend, el = trace(np.radians(arrival))
    error = fraction(np.sin(el), a, b, c) * zhd - (hyd + bend)
    print(f"elevation {np.degrees(el):6.2f}: error of the hydrostatic slant delay {1000 * error:5.1f} mm")
```

```text
a from one ray at 3.05 deg: 0.001245
elevation   3.78: error of the hydrostatic slant delay  -8.2 mm
elevation   4.82: error of the hydrostatic slant delay  -7.5 mm
elevation   6.86: error of the hydrostatic slant delay  -4.4 mm
elevation   9.90: error of the hydrostatic slant delay  -2.4 mm
elevation  19.95: error of the hydrostatic slant delay  -0.5 mm
```

One ray is enough to keep the error of the slant delay below 1 cm at all elevations, although the fraction has three coefficients. The value of $a$ is realistic, too: the table of Niell gives 0.00125 for 45° latitude.

**VMF3** ([Landskron and Böhm, 2018a][landskron-bohm-2018a]) is the successor. The $a$ come from rays at 3°, again every six hours. The $b$ and $c$ are no longer constant but depend on place and season: they are given by an expansion in
spherical harmonics up to degree 12 (functions that describe patterns on a sphere as sine and cosine do on a line; more on them in [chapter 10](10-ionosphere.md)), with a mean value, an annual and a semi-annual term for each harmonic. They were
fitted once to ray-traced delays at many elevations and never change.

**GPT2w** ([Böhm et al., 2015][bohm-2015]) and **GPT3** ([Landskron and Böhm, 2018a][landskron-bohm-2018a]) are the *empirical* relatives for users without access to weather data. They contain a global grid of mean values, annual and semi-annual amplitudes for pressure, temperature, humidity, lapse
rate, $T_m$, $\lambda$ and the coefficients $a$. For any quantity $X$ of a grid point

```math
X(t) = X_0 + A_1\cos\Omega t+B_1\sin\Omega t+A_2\cos2\Omega t+B_2\sin2\Omega t,\qquad \Omega=\frac{2\pi}{365.25\ \text{d}} . \tag{9.32}
```

From these the ZHD follows with (9.11), the ZWD with (9.19), the mapping functions with the $b$, $c$ of VMF1 (GPT2w) or VMF3 (GPT3). Such a model knows the climate of a place but not today's weather.

| model | zenith delays from | $a$ from | $b$, $c$ | knows the weather |
|---|---|---|---|---|
| standard atmosphere and Niell | formulas (9.11), (9.13) | table: latitude, season | table | no |
| GPT2w and VMF1 | grid, climate | grid, climate | constant, $c_h$ seasonal | no |
| GPT3 and VMF3 | grid, climate | grid, climate | spherical harmonics, seasonal | no |
| VMF3 | weather model, 6 h | weather model, 6 h | spherical harmonics, seasonal | yes |

## 9.9 From the grid to the station

Products like VMF3 are given at the points of a grid, 1° by 1°, at 0, 6, 12 and 18 h ([Landskron and Böhm, 2018a][landskron-bohm-2018a]). Our station lies between the points, at another height, at another time. The order of the steps matters.

1. **Time.** At each of the four points around the station, interpolate linearly between the two epochs around the observation.
2. **Height.** Bring the zenith delays of each point from the height $H$ of the grid point to the height $h$ of the station. This must come *before* the horizontal interpolation, because
   neighbouring points can differ by more than 1000 m, and 1000 m are 25 cm of hydrostatic delay. The hydrostatic delay goes the way over the pressure ([Kouba, 2008][kouba-2008]): invert (9.11) to get the pressure at $H$, move it with the law (9.12),

   ```math
   p(h) = p(H)\,\bigl(1-2.26\times10^{-5}\,(h-H)\bigr)^{5.225} , \tag{9.33}
   ```

   and apply (9.11) at $h$. The wet delay follows (9.21).
3. **Mapping.** Compute the mapping functions at each point with its $a$, $b$, $c$. The hydrostatic $a$ of the grids refer to the height zero, so (9.30) is applied with the height of the station.
4. **Horizontal position.** Interpolate **bilinearly**. Let $w_\varphi$ be the position of the station between the southern (0) and northern (1) points, $w_\lambda$ that between the western (0) and eastern (1) ones. Then

   ```math
   X = (1-w_\varphi)(1-w_\lambda)X_{SW}+(1-w_\varphi)w_\lambda X_{SE}+w_\varphi(1-w_\lambda)X_{NW}+w_\varphi w_\lambda X_{NE} . \tag{9.34}
   ```

   It is a linear interpolation along both parallels, followed by a linear interpolation between the two results. The four weights add up to 1.

We do this by hand with real files, for a point near Bern at the height 956 m, and compare with the software.

```python
from pygnsslab.models.vmf3 import VMF3Grid, read_orography, read_vmf3_grid, vmf3_bc

files = ["tests/data/V3GR_20240409.H00_sample.gz", "tests/data/V3GR_20240409.H06_sample.gz"]
before, after = (read_vmf3_grid(f) for f in files)
heights = read_orography("tests/data/orography_ell_1x1_sample.txt.gz")
lat, lon, height = 46.8771, 7.4653, 956.4
epoch, w_time = np.datetime64("2024-04-09T01:30"), 1.5 / 6

def slant(el):
    sums = np.zeros(4)
    for la, lo in ((46.5, 6.5), (46.5, 7.5), (47.5, 6.5), (47.5, 7.5)):
        i, j = np.flatnonzero(before.lat == la)[0], np.flatnonzero(before.lon == lo)[0]
        ah, aw, zhd, zwd = ((1 - w_time) * before.values[k][i, j] + w_time * after.values[k][i, j] for k in ("ah", "aw", "zhd", "zwd"))
        top = float(heights.at(la, lo))
        g = lambda h: 1 - 0.00266 * np.cos(2 * np.radians(lat)) - 0.28e-6 * h
        p = zhd * g(top) / 0.0022768 * (1 - 2.26e-5 * (height - top)) ** 5.225
        zwd *= np.exp(-(height - top) / 2000)
        bh, bw, ch, cw = vmf3_bc(np.radians(la), np.radians(lo), epoch)
        s = np.sin(el)
        mh = fraction(s, ah, bh, ch) + (1 / s - fraction(s, 2.53e-5, 5.49e-3, 1.14e-3)) * height / 1000
        w = (1 - abs(lat - la)) * (1 - abs(lon - lo))              # the points are 1 degree apart
        if el > 1.5:
            print(f"point {la} {lo}: height {top:6.1f} m, ZHD there {zhd:.4f}, at the station {0.0022768 * p / g(height):.4f} m, weight {w:.3f}")
        sums += w * np.array([0.0022768 * p / g(height), zwd, mh, fraction(s, aw, bw, cw)])
    return sums

model = VMF3Grid.read(files, heights)
for el in (90.0, 5.0):
    print(f"{el:4.0f} deg by hand  ", np.round(slant(np.radians(el)), 5))
    d = model.delay(epoch, np.radians(lat), np.radians(lon), height, np.radians(el))
    print(f"{el:4.0f} deg pygnsslab", np.round([d.zhd, d.zwd, float(d.mh), float(d.mw)], 5))
```

```text
point 46.5 6.5: height  924.1 m, ZHD there 2.0785, at the station 2.0706 m, weight 0.022
point 46.5 7.5: height 1451.9 m, ZHD there 1.9538, at the station 2.0705 m, weight 0.601
point 47.5 6.5: height  572.8 m, ZHD there 2.1635, at the station 2.0676 m, weight 0.013
point 47.5 7.5: height  586.9 m, ZHD there 2.1585, at the station 2.0662 m, weight 0.364
  90 deg by hand   [2.06891 0.10667 1.      1.     ]
  90 deg pygnsslab [2.06891 0.10667 1.      1.     ]
   5 deg by hand   [ 2.06891  0.10667 10.14636 10.77103]
   5 deg pygnsslab [ 2.06891  0.10667 10.14636 10.77103]
```

The delays at the grid points differ by up to 21 cm, because the points lie at different heights. After the reduction to the height of the station they agree to 4 mm. Now the interpolation is harmless.

## 9.10 Horizontal gradients

So far the delay depended only on the elevation. In reality the atmosphere is thicker towards the equator than towards the pole, and a weather front makes one side of the sky more humid than the other ([Landskron and Böhm, 2018b][landskron-bohm-2018b]).

Suppose that the refractivity changes linearly in a horizontal direction. At the height $h$ and the horizontal distance $\mathbf x$ from the station it is

```math
N(\mathbf x,h) = N(0,h) + \nabla N(h)\cdot\mathbf x .
```

A satellite in the azimuth $\alpha$ at the elevation $E$ is seen along the ray $\mathbf x = h\cot E (\cos\alpha,\sin\alpha)$ (north, east). The additional delay is, over a flat Earth with $ds=dh/\sin E$,

```math
\Delta T = \frac{\cot E}{\sin E}\left(G_n\cos\alpha+G_e\sin\alpha\right),\qquad
\begin{pmatrix}G_n\\G_e\end{pmatrix} = 10^{-6}\int_0^\infty h\,\nabla N(h)\,dh . \tag{9.35}
```

$G_n$ and $G_e$ are the **gradients** of the delay. They have the unit of a length and are typically some tenths of a millimetre up to 1 mm, in extreme weather some millimetres. The factor in front is $1/(\sin E\tan E)$. It grows much faster than the mapping function: a
gradient of 1 mm causes 3.5 mm at 30°, but 5.5 cm at 7° (with the constant $C$ of (9.36), which begins to matter there).

Near the horizon the curvature matters again. We repeat the integration with (9.24). The horizontal distance of the ray at the height $h$ is, for $\cos E\approx1$, $x=R (w-s)$ with $w=\sqrt{s^2+2h/R}$, and $ds=dh/w$. For a gradient profile $g(h)$

```math
\Delta T = 10^{-6}\int g\,\frac{x}{w}\,dh = 10^{-6}\int g\,R\left(1-\frac{s}{w}\right)dh ,\qquad
1-\frac{s}{w} = \frac{h}{Rs^2}-\frac32\frac{h^2}{R^2s^4}+\dots
```

We compare this with $G/(s^2+C) = \dfrac{G}{s^2}\left(1-\dfrac{C}{s^2}+\dots\right)$ and find

```math
m_g(E) = \frac{1}{\sin E\tan E+C},\qquad C = \frac{3}{2R}\,\frac{\int g\,h^2dh}{\int g\,h\,dh} . \tag{9.36}
```

This is the **gradient mapping function** of [Chen and Herring (1997)][chen-herring-1997]. For an exponential profile with the scale height $H_g$ we get $C=3H_g/R$. Usual values are $C=0.0031$ for hydrostatic gradients ($H_g=6.6$ km), $C=0.0007$ for wet ones ($H_g=1.5$ km), and $C=0.0032$ if only one kind is used.

A second way to look at it: tilt the whole atmosphere by a small angle $\delta$ towards the satellite. The ray then has the elevation $E-\delta$ relative to the layers. With $m=1/\sin E$ the delay changes by $-\delta m'(E) \text{ZTD}=\delta \text{ZTD}\cos E/\sin^2E$, which is
again the factor $\cot E/\sin E$. So a gradient is the zenith delay times the tilt: $G=\delta \text{ZTD}$. A gradient of 1 mm corresponds to a tilt of 0.025°.

![A tilted atmosphere](figures/ch09-gradient.svg)

*A horizontal gradient acts like a tilt of the layers. The signal from the left has the longer way through the air.*

A neglected gradient falsifies the horizontal position. Clock and height cannot absorb it, because it has opposite signs on opposite sides of the sky.

## 9.11 Estimating the wet delay

The models of the previous sections leave an error of 1 to 4 cm in the zenith, nearly all of it wet. For centimetre positions this is too much. The solution is to treat the wet zenith delay $Z_w$ as an unknown. The delay of a satellite in the observation equation becomes

```math
T = m_h(E)\,\text{ZHD} + m_w(E)\,Z_w + m_g(E)\,(G_n\cos\alpha+G_e\sin\alpha) \tag{9.37}
```

with ZHD from a model and $Z_w$, and often $G_n$ and $G_e$, as parameters. The design matrix gets the column $\partial T/\partial Z_w=m_w(E)$. The estimated $Z_w$ also absorbs the error of the hydrostatic delay, though with the wrong mapping function. For this reason ZTD $=$ ZHD $+Z_w$ is reliable, whereas the two parts are only as
good as the model of the ZHD.

**It changes with time.** The air does not stand still. In a filter $Z_w$ gets process noise as a random walk ([Kouba, 2015][kouba-2015], section 4; [chapter 5](05-kalman-filter.md)):

```math
Z_w(t+\Delta t) = Z_w(t)+\eta,\qquad \sigma_\eta^2 = q^2\,\Delta t . \tag{9.38}
```

With $q=10^{-4}\ \text{m}/\sqrt{\text s}$ the delay may change by $10^{-4}\sqrt{3600}=6$ mm in one hour (one standard deviation) and by 3 cm in a day. If $q$ is too small, the filter cannot follow a front, and the error enters the height. If it is too large, the parameter loses the averaging over time and follows the noise.

**Can it be separated from the height?** Look at the columns of the design matrix as functions of the elevation:

| parameter | column | from 90° down to 10° |
|---|---|---|
| height $h$ | $-\sin E$ | $-1$ to $-0.17$ |
| receiver clock $c dt_r$ | $1$ | constant |
| wet zenith delay $Z_w$ | $m_w(E)\approx1/\sin E$ | 1 to 5.7 |

At high elevations the three functions are almost linearly dependent. Near the zenith, with $\sin E=1-\epsilon$, we have $1/\sin E\approx1+\epsilon = 2-\sin E$: the delay column is a combination of twice the clock and the height. Only at low elevations does $1/\sin E$ bend away from a straight line. So one *needs* low satellites to separate the wet delay from the height, although exactly there the noise, the
multipath and the errors of the mapping function are largest. The choice of the elevation mask is a compromise.

![The three columns that must be separated](figures/ch09-columns.svg)

*The columns of the design matrix against $\sin E$. The height and the clock are straight lines. The delay is a curve, and only its curvature distinguishes it from the other two. The dashed line is the best combination of clock and height above 30°.*

We quantify this with a sky full of satellites, uniformly distributed above the mask, and weights proportional to $\sin^2E$.

```python
def height_effects(mask, n=400):
    s0 = np.sin(np.radians(mask))
    s = s0 + (1 - s0) * (np.arange(n) + 0.5) / n                   # uniform on the sphere
    az = np.radians(137.50776) * np.arange(n)
    ce = np.sqrt(1 - s**2)
    mw = fraction(s, 5.8e-4, 1.46e-3, 4.39e-2)
    mh = fraction(s, 1.25e-3, 2.9e-3, 6.2e-2)
    A = np.column_stack([-ce * np.sin(az), -ce * np.cos(az), -s, np.ones(n), mw])
    W = s**2
    solve = lambda A, y: np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * y))
    Q = np.linalg.inv(A.T @ (W[:, None] * A))
    Q4 = np.linalg.inv(A[:, :4].T @ (W[:, None] * A[:, :4]))
    wrong = 2.3 * (fraction(s, 1.01 * 1.25e-3, 2.9e-3, 6.2e-2) - mh)       # coefficient a 1 % too large
    return (Q[2, 4] / np.sqrt(Q[2, 2] * Q[4, 4]), np.sqrt(Q[2, 2] / Q4[2, 2]),
            solve(A[:, :4], 0.010 * mh)[2], solve(A, 0.010 * mh)[2], wrong[0], solve(A, wrong)[2])

print("mask  corr(h,Zw)  sigma_h ratio  dh fixed  dh estimated | mapping error at mask  dh   [mm]")
for mask in (3, 5, 7, 10, 15, 20):
    r = height_effects(mask)
    print(f"{mask:3d} {r[0]:10.2f} {r[1]:12.1f} {1000 * r[2]:12.1f} {1000 * r[3]:10.1f} {1000 * r[4]:18.1f} {1000 * r[5]:12.1f}")
```

```text
mask  corr(h,Zw)  sigma_h ratio  dh fixed  dh estimated | mapping error at mask  dh   [mm]
  3      -0.83          1.8         31.7        1.4              -75.4          5.9
  5      -0.85          1.9         30.9        0.9              -26.5          3.8
  7      -0.88          2.1         29.8        0.6              -11.7          2.6
 10      -0.91          2.4         28.0        0.4               -4.5          1.7
 15      -0.94          3.0         24.9        0.2               -1.4          0.9
 20      -0.96          3.7         22.1        0.1               -0.6          0.6
```

The table contains the main facts about troposphere and height:

* The column `dh fixed`: **an error of 10 mm in the zenith delay that is not estimated moves the height by 22 to 32 mm.** The factor is about 3 for the usual masks. The height becomes too large if the modelled delay is too small.
* The column `dh estimated`: if $Z_w$ is estimated, less than 2 mm remain. They come from the difference between hydrostatic and wet mapping function.
* The column `sigma_h ratio`: the price. With a mask of 7° the standard deviation of the height doubles because of the additional unknown, with 20° it is multiplied by 3.7.
* The last two: an error of the mapping function goes into the height in any case. The estimation does not help, because the parameter has the wrong form. In this example about a seventh of the slant error at 5° arrives in the height. The lower the mask, the
  worse. This is why good mapping functions matter ([Davis et al., 1985][davis-1985]).

In kinematic positioning, where every epoch has its own height, the separation relies on the $Z_w$ that the filter carries over from the previous epochs. In relative positioning over a few kilometres the delays of the two stations are almost equal and cancel ([chapter 18](18-baselines.md)); a difference of the *heights* of the
stations remains and must be modelled.

## 9.12 How good are the models?

Measured with pygnsslab: the ZTD of each model at some 300 stations of the world was compared every hour, during one week in November and one in July 2025, with the ZTD that the analysis centre CODE had estimated from GNSS data ([Dach et al., 2026][dach-2026]) (docs/troposphere.md).

| model | RMS November [mm] | RMS July [mm] | mean difference November / July [mm] |
|---|---:|---:|---:|
| VMF3, grid | 12.3 | 15.3 | +1.2 / +1.2 |
| VMF3, site-wise | 10.8 | 12.8 | +2.2 / +1.5 |
| GPT3 | 40.3 | 41.9 | +3.0 / −7.8 |
| GPT2w | 40.3 | 42.0 | +3.1 / −7.9 |
| standard atmosphere | 103.4 | 129.1 | −41.9 / −92.7 |

The climate models are three times better than the standard atmosphere, and the weather model is again three times better. What remains with GPT3, 4 cm, is the weather. Its gradients ([Landskron and Böhm, 2018b][landskron-bohm-2018b]) also explain only a part of the real ones: the correlation with the gradients estimated by CODE is 0.44 and 0.30, for those of the weather model 0.69 and 0.66.

How much of it arrives in the position? In daily static solutions with estimated $Z_w$ and gradients, at 12 stations on 14 days, the RMS error of the height was

| model | mask 3° [mm] | mask 7° [mm] |
|---|---:|---:|
| VMF3, grid | 3.9 | 3.8 |
| GPT3 | 5.3 | 4.5 |
| GPT2w | 5.3 | 4.6 |
| standard atmosphere, Niell | 5.0 | 4.4 |

This confirms the simulation of the last section. An error of 10 cm in the zenith (standard atmosphere) is absorbed by the estimated parameter. What differs is the mapping. With the empirical functions the observations between 3° and 7° do harm; with VMF3 they do not.

A last remark on the pressure. The hydrostatic delays of VMF3 are 0.11 % larger than (9.11) gives for the same pressure (docs/atmosphere.md). This is exactly the difference between the two values of $k_1$ in section 9.2. For positioning it is irrelevant, because $Z_w$ absorbs it. If one wants the water vapour, it is a systematic error of 2.5 mm.

## 9.13 Common mistakes

* **"Dry" and "hydrostatic" are the same.** They are not. The hydrostatic part contains the weight of the vapour. The factor of $e/T$ is 64.8 K/hPa in (9.4) but 16.5 K/hPa in (9.6). For a wet delay of 15 cm this makes 5 mm.
* **Pressure at sea level instead of pressure at the station.** Weather reports reduce the pressure to sea level. At 500 m this makes 60 hPa, or 14 cm of delay.
* **Ellipsoidal height instead of height above sea level** in a standard atmosphere. The two differ by up to 100 m, i.e. 12 hPa.
* **Height reduction after the interpolation.** In the mountains this costs centimetres (section 9.9).
* **A small residual means a good troposphere.** An error of the zenith delay is absorbed by height and clock almost without leaving a trace in the residuals.
* **More low satellites are always better.** Only with a mapping function that is good enough.

## Summary

* Air delays code and phase on all frequencies by the same amount: 2.3 m in the zenith, about ten times as much at 5°.
* The refractivity $N=k_1P_d/T+k_2e/T+k_3e/T^2$ is split into a hydrostatic part, proportional to the total density, and a wet part with $k_2'=k_2-k_1M_w/M_d$.
* The hydrostatic zenith delay follows from the surface pressure: $\text{ZHD}=0.0022768 P_0/(1-0.00266\cos2\varphi-0.28\times10^{-6}h)$; 1 hPa is 2.3 mm.
* The wet zenith delay (0 to 40 cm) cannot be computed from ground data to better than some centimetres. It is estimated as a random walk.
* Mapping functions are continued fractions in $\sin E$. The first coefficient is roughly the scale height of the atmosphere divided by the radius of the Earth. VMF takes it from a weather model.
* Gradients describe a tilt of the atmosphere; their mapping function is $1/(\sin E\tan E+C)$.
* The delay, the height and the clock are strongly correlated. An unestimated zenith error enters the height with a factor of about 3. Low satellites are needed for the separation.

## Exercises

**9.1** The barometer next to an antenna at 47° latitude and 560 m height shows 948.3 hPa. Compute the ZHD. By how much does it change if the barometer is 2 hPa wrong?

**9.2** The refractivity decreases as $N=N_0e^{-h/H}$ with $N_0=273$ and $H=8.4$ km. Compute the zenith delay. How large is the share of the layer above 20 km?

**9.3** A station lies at 1500 m, the nearest grid point at 900 m with ZHD = 2.080 m and ZWD = 0.120 m. Reduce both delays to the station (latitude 46°).

**9.4** For a temperature that falls linearly with height, $T=T_0-\beta h$, and the vapour profile (9.16), show that $1/T_m = \frac{1}{T_0} \frac{\lambda+1}{\lambda+1-\kappa}$ with $\kappa=R_d\beta/g_m$. Compute $T_m$ for $T_0=288.15$ K and $\lambda=3$ and compare with the example in section 9.6. Which exponent $\lambda$ makes (9.19) equal to Saastamoinen's formula (9.20) at this temperature, if the small term with $k_2'$ is left out?

**9.5** Single point positioning often uses the simple function $m(E)=1.001/\sqrt{\sin^2E+0.002001}$. Explain its form with (9.24). Which effective height does the constant correspond to? Compare it with $1/\sin E$ and with the ray-traced values of section 9.7 at 5° and 10°.

**9.6** The height of an antenna is determined at every epoch without estimating the zenith delay. A front passes and the ZWD increases by 4 cm in three hours, while the model stays constant. What does the time series of the height show?

**9.7** (demanding) Define $I_n(t)=\int_t^\infty \frac{(u-t)^n}{n!} e^{-u^2}du$. (a) Show with an integration by parts that $2n I_n = I_{n-2}-2t I_{n-1}$, with $I_{-1}(t)=e^{-t^2}$. (b) Derive from it the continued fraction of $\sqrt\pi e^{t^2}\mathrm{erfc}(t)$ in section 9.7.

**9.8** (computer) Extend `height_effects` by the two gradients. Simulate a north gradient of 0.5 mm and determine the error of the north component and of the height with and without estimated gradients, for masks of 5°, 10° and 20°.

## Where this is used

* `pygnsslab.models.troposphere`: `standard_atmosphere` (9.13, 9.14), `saastamoinen_zhd` (9.11), `saastamoinen_zwd` (9.20), `niell_mapping` (9.27, 9.29, 9.30), `gradient_mapping` with $C=0.0032$ and `chen_herring_mapping` (9.36), `simple_mapping` (exercise 9.5, for single point positioning).
* `pygnsslab.models.gpt`: `GPT2w`, `GPT3` (9.32, bilinear interpolation, pressure reduction), `askne_nordius_zwd` (9.19), `vmf1_mapping`.
* `pygnsslab.models.vmf3`: `VMF3Grid` and `VMF3Sites` (section 9.9), `vmf3_mapping`, `vmf3_bc`, `gradient_delay`. VMF3 is the default of all precise processing (`pygnsslab.pipeline`); an engine that is called directly without a model uses `NiellModel`.
* The PPP engines estimate $Z_w$ as a random walk with $q=10^{-4}\ \text{m}/\sqrt{\text s}$, and in static mode two gradients with $10^{-5}\ \text{m}/\sqrt{\text s}$. The elevation mask of PPP is 7° by default.
* Simplifications: the standard atmosphere is evaluated with the ellipsoidal height; the wet delay is moved in height with a fixed scale height of 2 km; delays by clouds and rain are neglected.

## Further reading

* [Saastamoinen (1972)][saastamoinen-1972]: the classical derivation of the zenith delays.
* [Davis et al. (1985)][davis-1985]: the separation into hydrostatic and wet part, and the influence of mapping errors.
* [Marini (1972)][marini-1972]: the continued fraction.
* [Niell (1996)][niell-1996], [Boehm et al. (2006)][boehm-2006], [Landskron and Böhm (2018a)][landskron-bohm-2018a]: the three generations of mapping functions used here; [Kouba (2008)][kouba-2008] for the use of the grids.
* [Askne and Nordius (1987)][askne-nordius-1987]: the wet delay from ground data. [Böhm et al. (2015)][bohm-2015]: GPT2w.
* [Chen and Herring (1997)][chen-herring-1997], [Landskron and Böhm (2018b)][landskron-bohm-2018b]: horizontal gradients.
* [Thayer (1974)][thayer-1974], [Rüeger (2002)][rueger-2002]: the constants of the refractivity.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the handbook, with a chapter on the atmosphere.

[askne-nordius-1987]: appendix-e-bibliography.md#askne-nordius-1987
[bevis-1992]: appendix-e-bibliography.md#bevis-1992
[boehm-2006]: appendix-e-bibliography.md#boehm-2006
[bohm-2015]: appendix-e-bibliography.md#bohm-2015
[chen-herring-1997]: appendix-e-bibliography.md#chen-herring-1997
[dach-2026]: appendix-e-bibliography.md#dach-2026
[davis-1985]: appendix-e-bibliography.md#davis-1985
[kouba-2008]: appendix-e-bibliography.md#kouba-2008
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[landskron-bohm-2018a]: appendix-e-bibliography.md#landskron-bohm-2018a
[landskron-bohm-2018b]: appendix-e-bibliography.md#landskron-bohm-2018b
[marini-1972]: appendix-e-bibliography.md#marini-1972
[niell-1996]: appendix-e-bibliography.md#niell-1996
[rueger-2002]: appendix-e-bibliography.md#rueger-2002
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[thayer-1974]: appendix-e-bibliography.md#thayer-1974
[us-standard-atmosphere-1976]: appendix-e-bibliography.md#us-standard-atmosphere-1976
