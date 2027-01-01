# 13. Single point positioning and velocity

A receiver has just been switched on. It has one pseudorange to each of eight satellites and the message that the
satellites broadcast. Where is it, and how fast does it move? This chapter answers both questions completely, with an
algorithm that you can program in fifty lines. It joins what the chapters before have prepared: least squares
([chapter 4](04-least-squares.md)), satellite orbits and clocks ([chapter 7](07-orbits.md)), the observation
equations ([chapter 8](08-observation-equations.md)), and the delays in the troposphere
([chapter 9](09-troposphere.md)) and the ionosphere ([chapter 10](10-ionosphere.md)).

*Single point positioning* (SPP) means: one receiver, one epoch, code observations only ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 21). The result is good to about a
metre. All precise methods of the later chapters start from it.

## 13.1 The question as equations

The pseudorange of satellite $s$ on frequency $j$ is

```math
P^s_j = \rho^s + c\,dt_r - c\,dt^s + T^s + \mu_j I^s + b_{r,j} + b^s_j + \varepsilon . \tag{13.1}
```

We sort the terms by what we know about them.

| term | size | how we treat it |
|---|---|---|
| $\rho^s$, distance | 20 000 to 26 000 km | contains the unknown position of the receiver and the known one of the satellite |
| $c dt_r$, receiver clock | up to 300 km (1 ms) and more | unknown, the same for all satellites |
| $c dt^s$, satellite clock | up to 300 km | known from the message |
| $T^s$, troposphere | 2.4 m at the zenith, some 14 m at 10° elevation | model |
| $\mu_j I^s$, ionosphere | some metres to tens of metres | combination of two frequencies, or model |
| $b^s_j$, code bias of the satellite | up to some metres | group delay of the message |
| $b_{r,j}$, code bias of the receiver | up to some tens of metres | the same for all satellites of a constellation: part of the clock |
| $\varepsilon$, noise and multipath | decimetres to metres | least squares |

Four numbers remain unknown: three coordinates and the receiver clock. In this chapter we count the clock in metres,
$c dt_r$, so that all unknowns have the same unit. With four satellites we can solve for the four unknowns, with more
we can check and average.

The receiver clock now contains the receiver's code bias. Nobody can separate the two with one receiver, and for the
position it does not matter.

## 13.2 Linearisation

The distance is not a linear function of the coordinates:

```math
\rho = \lVert \mathbf r^s - \mathbf r_r \rVert = \sqrt{(\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)} . \tag{13.2}
```

Least squares needs linear equations, so we linearise around an approximate position $\mathbf r_0$, as in
[chapter 4](04-least-squares.md). We square (13.2) and differentiate both sides with respect to the position of the receiver:

```math
\rho^2 = (\mathbf r^s-\mathbf r_r)\cdot(\mathbf r^s-\mathbf r_r)
\quad\Rightarrow\quad
2\rho\, d\rho = -2\,(\mathbf r^s-\mathbf r_r)\cdot d\mathbf r_r
\quad\Rightarrow\quad
d\rho = -\mathbf u\cdot d\mathbf r_r ,\qquad \mathbf u=\frac{\mathbf r^s-\mathbf r_r}{\rho}. \tag{13.3}
```

This has a simple meaning. If I walk one metre towards a satellite, the distance becomes one metre shorter. If I walk at a
right angle to the direction of the satellite, the distance does not change. Between these cases the cosine of the angle
counts.

Let $P^s_0$ be the pseudorange that we compute with the approximate position $\mathbf r_0$ and an approximate clock
(section 13.3 shows how). The *observed minus computed* value is $y^s = P^s-P^s_0$, and the linear model for it is

```math
y^s = -\mathbf u^s\cdot\delta\mathbf r + \delta(c\,dt_r) + \varepsilon^s . \tag{13.4}
```

For $n$ satellites we collect the equations in $\mathbf y=\mathbf A \mathbf x+\boldsymbol\varepsilon$ with

```math
\mathbf A=\begin{pmatrix}
-u^1_x & -u^1_y & -u^1_z & 1\\
-u^2_x & -u^2_y & -u^2_z & 1\\
\vdots & \vdots & \vdots & \vdots\\
-u^n_x & -u^n_y & -u^n_z & 1
\end{pmatrix},\qquad
\mathbf x=\begin{pmatrix}\delta x\\ \delta y\\ \delta z\\ \delta(c\,dt_r)\end{pmatrix}, \tag{13.5}
```

and solve

```math
\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,\mathbf y,\qquad
\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}. \tag{13.6}
```

We add $\hat{\mathbf x}$ to the approximate values, compute everything again with the better position, and repeat until
nothing changes. This is the Gauss-Newton iteration of [chapter 4](04-least-squares.md).

**How good must the approximate position be?** The linear model neglects the second-order term. For a step $\delta$ it is

```math
\rho(\mathbf r_0+\boldsymbol\delta)=\rho_0-\mathbf u\cdot\boldsymbol\delta+\frac{\delta_\perp^2}{2\rho_0}+\dots , \tag{13.7}
```

where $\delta_\perp$ is the part of the step at a right angle to $\mathbf u$. The satellites are 20 000 km and more away, so this
term is small even for large steps. Start at the *centre of the Earth*, an error of 6371 km. All satellites are then 26 600 km away. The next error is of the order
of $6371^2/(2\cdot 26600)\approx 760$ km, the one after it $760^2/(2\cdot22000)\approx 13$ km, then some metres, then
far less than a millimetre. (The geometry of the satellites enlarges these numbers, as section 13.5 explains.) Each iteration squares
the error, in suitable units. Five iterations take us from no knowledge at all to the final result, so no approximate position is needed.

We test this with simulated satellites: 24 of them in six orbital planes, like GPS.

```python
import numpy as np

C, OMEGA = 299792458.0, 7.2921151467e-5

def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - OMEGA * t
    u = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(u) - np.sin(node) * np.sin(u) * np.cos(inc),
                                np.sin(node) * np.cos(u) + np.cos(node) * np.sin(u) * np.cos(inc),
                                np.sin(u) * np.sin(inc)])

def station(lat, lon, h):
    """Earth-fixed position [m] and the rotation matrix to east, north, up."""
    e2, sl, cl, so, co = 6.69437999014e-3, np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    n = 6378137.0 / np.sqrt(1 - e2 * sl**2)
    xyz = np.array([(n + h) * cl * co, (n + h) * cl * so, (n * (1 - e2) + h) * sl])
    return xyz, np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])

truth, enu = station(np.radians(47.0), np.radians(8.0), 500.0)
sat = satellites(3600.0)
up = (sat - truth) @ enu[2] / np.linalg.norm(sat - truth, axis=1)          # sine of the elevation
sat = sat[up > np.sin(np.radians(10.0))]
P = np.linalg.norm(sat - truth, axis=1) + C * 0.2e-3                      # the receiver clock is 0.2 ms ahead

r, clock = np.zeros(3), 0.0                                              # start at the centre of the Earth
print(len(sat), "satellites\n iteration    step [m]    error of the position [m]   clock [m]")
for k in range(1, 7):
    d = sat - r
    rho = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / rho[:, None], np.ones(len(sat))])
    x = np.linalg.solve(A.T @ A, A.T @ (P - rho - clock))
    r, clock = r + x[:3], clock + x[3]
    print(f"{k:6d} {np.linalg.norm(x[:3]):15.4f} {np.linalg.norm(r - truth):18.6f} {clock:18.4f}")
```

```text
6 satellites
 iteration    step [m]    error of the position [m]   clock [m]
     1    7722247.2057     1355727.734321       1462003.9530
     2    1305452.2757       50398.125359        115160.6829
     3      50321.9213          76.311192         60039.3831
     4         76.3110           0.000179         59958.4918
     5          0.0002           0.000000         59958.4916
     6          0.0000           0.000000         59958.4916
```

The numbers behave as (13.7) predicts. The software uses the same iteration and stops when the step is
smaller than 0.1 mm.

## 13.3 The computed pseudorange, step by step

"Observed minus computed" hides most of the work. To get $P^s_0$ we go through the following list for every satellite.

**1. The time of emission.** We need the position of the satellite when the signal left it, about 0.07 s before the
reception. At first this looks difficult: the receiver clock is wrong by an unknown amount, and in 1 ms a satellite moves by
4 m. But the pseudorange itself solves the problem. By its definition ([chapter 6](06-signals.md)) it is $c$ times
the reading of the receiver clock at reception minus the reading of the satellite clock at emission:

```math
P = c\,\bigl(t_r^{\text{clock}} - t_{\text{sat}}^{\text{clock}}\bigr)
\quad\Rightarrow\quad
t_{\text{sat}}^{\text{clock}} = t_r^{\text{clock}}-\frac{P}{c} . \tag{13.8}
```

The time tag of the observation *is* the reading of the receiver clock. The error of the receiver clock is in the tag and
in $P$, and in the difference it cancels. The reading of the satellite clock differs from the true time only by the known
error $dt^s$, so

```math
t_{\text{em}} = t_r^{\text{clock}} - \frac{P}{c} - dt^s . \tag{13.9}
```

We compute $dt^s$ first with the time without its correction, then once more. The satellite clock changes by less than
$10^{-10}$ s per second, so one repetition is enough.

**2. Position and clock of the satellite** at $t_{\text{em}}$, from the broadcast ephemeris ([chapter 7](07-orbits.md)). The
clock includes the periodic relativistic term ([IS-GPS-200][is-gps-200]).

**3. The group delay.** The broadcast clock refers to a certain combination of signals, for GPS to the ionosphere-free
combination of L1 and L2. For this combination no correction is needed. Whoever uses L1 alone must subtract the
group delay $T_{GD}$ of the message from the clock ([IS-GPS-200][is-gps-200]):

```math
dt^s_{L1} = dt^s - T_{GD},\qquad dt^s_{Lj} = dt^s-\mu_j\,T_{GD}. \tag{13.10}
```

The factor $\mu_j$ is the same as in the ionospheric delay, because $T_{GD}$ is defined such that the ionosphere-free
combination of the corrections is zero. Typical values are some nanoseconds, up to about 20 ns, which is 6 m. The precise clocks of [chapter 7](07-orbits.md) refer to
an ionosphere-free combination, too. With them and one frequency, the published code biases of the satellites ([chapter 8](08-observation-equations.md)) take the place of $T_{GD}$.

**4. The rotation of the Earth.** Our coordinates are Earth-fixed, and the axes at emission are not those at reception. During the
travel time $\tau=\rho/c$ the Earth turns by $\omega\tau$. We rotate the position of the satellite by this angle around the
$z$ axis ([chapter 3](03-coordinates.md) and [chapter 8](08-observation-equations.md)). Without this step the range is wrong
by up to about 40 m. The position is wrong by 35 m to the east at the equator, by 24 m at 47° latitude and 12 m at 70°.

**5. Distance and direction**, $\rho$ and $\mathbf u$, and from them elevation and azimuth. Satellites below the *elevation mask*
(by default 10°) are left out. This is possible only from the second iteration on, when there is a reasonable position.

**6. The troposphere.** Without weather data a standard atmosphere and the formulas of [Saastamoinen (1972)][saastamoinen-1972] give
the zenith delay, and a simple mapping function the slant one ([chapter 9](09-troposphere.md)). Some decimetres of error
remain at low elevation.

**7. The ionosphere**, if we work with one frequency (section 13.7).

**8. The sum:**

```math
P_0 = \rho_0 + (c\,dt_r)_0 - c\,dt^s + T + \mu_j I . \tag{13.11}
```

In principle the steps 4 to 8 depend on the position of the receiver and are repeated in each iteration. The steps 1 to 3 do not.

## 13.4 Weights

Not all pseudoranges are equally good. A signal from a low satellite crosses more atmosphere, whose models are imperfect. The
antenna receives it with less gain, and reflections from the surroundings are stronger. The common and simple description ([Dach et al., 2015][dach-2015], section 7.4.3) is

```math
\sigma(E)=\frac{\sigma_0}{\sin E},\qquad w=\frac1{\sigma^2(E)} . \tag{13.12}
```

At 30° the standard deviation is twice, at 10° almost six times that at the zenith. The weight, the inverse square, at 10° is only
3 % of the weight at the zenith.

The combination of two frequencies changes $\sigma_0$. With $\alpha=f_1^2/(f_1^2-f_2^2)$ and $\beta=-f_2^2/(f_1^2-f_2^2)$ the
ionosphere-free code is $P_{IF}=\alpha P_1+\beta P_2$, and by the propagation of variances

```math
\sigma_{IF}=\sqrt{\alpha^2+\beta^2}\;\sigma_0 = 2.98\,\sigma_0\quad\text{(GPS L1 and L2)}. \tag{13.13}
```

If some satellites have two frequencies and others one, their weights must reflect this factor.

After the adjustment the residuals tell whether $\sigma_0$ was realistic. The variance factor
$\hat\sigma_0^2=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}/(n-u)$ of [chapter 4](04-least-squares.md), with $u$ unknowns, should be near 1. With eight
satellites the redundancy is 4, and an estimate of a variance from four values is itself uncertain by 70 % ($\sqrt{2/4}$). A
small value can be chance. The software therefore enlarges the covariance when $\hat\sigma_0^2>1$, but never makes it smaller.

## 13.5 Dilution of precision

### Definition

Before we measure anything we can compute how the geometry of the satellites transforms errors of the ranges into errors of the
position. Assume that all ranges have the same standard deviation $\sigma$. Then $\mathbf W=\mathbf I/\sigma^2$ and

```math
\mathbf Q_{\hat x}=\sigma^2\,\mathbf G,\qquad \mathbf G=(\mathbf A^\top\mathbf A)^{-1}. \tag{13.14}
```

$\mathbf G$ contains nothing but directions. We rotate its position part to east, north and up with the matrix of
[chapter 3](03-coordinates.md). This is the same as writing $\mathbf A$ with directions in the local system:

```math
-\mathbf u^s \;\to\; \bigl(-\cos E\sin\alpha,\;-\cos E\cos\alpha,\;-\sin E\bigr). \tag{13.15}
```

The square roots of sums of diagonal elements are the *dilutions of precision* ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 11):

```math
\begin{aligned}
\text{HDOP}&=\sqrt{G_{EE}+G_{NN}}, & \text{VDOP}&=\sqrt{G_{UU}}, & \text{TDOP}&=\sqrt{G_{tt}},\\
\text{PDOP}&=\sqrt{G_{EE}+G_{NN}+G_{UU}}, & \text{GDOP}&=\sqrt{G_{EE}+G_{NN}+G_{UU}+G_{tt}} .
\end{aligned} \tag{13.16}
```

The PDOP does not depend on the axes: the trace of a matrix does not change when we rotate it,
$\mathrm{tr}(\mathbf R\mathbf G\mathbf R^\top)=\mathrm{tr}(\mathbf G)$.

The rule for practice is

```math
\sigma_{\text{horizontal}}=\text{HDOP}\cdot\sigma,\qquad \sigma_{\text{height}}=\text{VDOP}\cdot\sigma . \tag{13.17}
```

A range error of 1 m and an HDOP of 1.2 give 1.2 m in the horizontal position. A PDOP below 3 is normal under an open
sky. The software does not solve epochs with a PDOP above 20.

### Good and bad geometry

![Two pairs of satellites: with directions at a right angle the uncertainty of the position is small, with similar directions it is long and narrow](figures/ch13-geometry.svg)

*A flat world with known clock. Each satellite gives a band in which the receiver must be; the width of the band is the uncertainty of the
range. Left: the bands cross at a right angle and the region they share is small. Right: the satellites stand close together and
the region is long, although the ranges are as good as before.*

Good geometry means that the directions $\mathbf u$ point to all sides. The extreme bad case is that all
unit vectors end in one plane, for instance all satellites at the same elevation. Then the column of the height, $-\sin E$, is a multiple of
the column of the clock, $1$, and $\mathbf A^\top\mathbf A$ has no inverse. Nobody can then tell a higher position from a different clock reading.

### Why the height is worse

The heights of GNSS are about twice as uncertain as the horizontal coordinates. Often the reason given is that all satellites are
above us and none is below. That is right, but it needs the clock to work. We can see it with a formula.

Assume $n$ satellites spread evenly over all azimuths. Then the columns for east and north are not correlated with each other,
nor with height and clock, because $\sum\sin\alpha=\sum\cos\alpha=\sum\sin\alpha\cos\alpha=0$. For east only its own column counts:

```math
G_{EE}=\frac1{\sum\cos^2E\,\sin^2\alpha}=\frac{2}{n\,\overline{\cos^2E}} . \tag{13.18}
```

The bar means the average over the satellites, and the average of $\sin^2\alpha$ is $\tfrac12$. For height and clock we have a
$2\times2$ system with the columns $-\sin E$ and $1$:

```math
\mathbf N=n\begin{pmatrix}\overline{\sin^2E} & -\overline{\sin E}\\ -\overline{\sin E} & 1\end{pmatrix},\qquad
G_{UU}=(\mathbf N^{-1})_{11}=\frac{1}{n\,\bigl(\overline{\sin^2E}-\overline{\sin E}^{\,2}\bigr)}=\frac1{n\,\mathrm{var}(\sin E)} . \tag{13.19}
```

This is the key: with an unknown clock, the height is determined by the *variation* of $\sin E$ between the satellites, not by $\sin E$ itself.

Now let the satellites cover the visible sky evenly above a mask $E_0$. On a sphere equal areas correspond to equal
intervals of $\sin E$, so $\sin E$ is uniformly distributed between $s_0=\sin E_0$ and 1. A uniform distribution of width $1-s_0$ has the variance $(1-s_0)^2/12$, and
the mean of $\sin^2E$ is $(1+s_0+s_0^2)/3$. With the mask at the horizon, $s_0=0$, we get

```math
G_{EE}=\frac{2}{n\cdot\frac23}=\frac3n,\qquad G_{UU}=\frac{12}{n} . \tag{13.20}
```

The height is worse by exactly $\sqrt{12/3}=2$. Now two thought experiments:

* **The clock is known.** Then $G_{UU}=1/(n \overline{\sin^2E})=3/n$, the same as for east. Satellites on one side only are
  no disadvantage if the clock is known.
* **The Earth is transparent** and the satellites below us can be used. Then $\sin E$ is spread from $-1$ to 1, its variance is $1/3$, and
  $G_{UU}=3/n$, again equal.

So it is the *combination* of the one-sided sky and the unknown clock that makes the height worse. A longer range to all satellites can mean
"clock ahead" or "station lower", and only the differences between high and low satellites separate the two. This also explains why low satellites are
valuable for the height, although their observations are bad. With a mask of 10° the ratio becomes 2.3, with 30° it is 3.2.

```python
def sky(n, mask, rng):
    """Directions spread evenly over the sky above the mask: east, north, up components."""
    s, az = rng.uniform(np.sin(mask), 1.0, n), rng.uniform(0, 2 * np.pi, n)
    return np.column_stack([np.sqrt(1 - s**2) * np.sin(az), np.sqrt(1 - s**2) * np.cos(az), s])

rng = np.random.default_rng(1)
print("mask   sqrt(n G_EE): formula, random   sqrt(n G_UU): formula, random   ratio")
for mask in np.radians([0.0, 10.0, 30.0]):
    n, s0 = 200000, np.sin(mask)
    A = np.column_stack([-sky(n, mask, rng), np.ones(n)])
    G = np.linalg.inv(A.T @ A)
    east = np.sqrt(2 / (1 - (1 + s0 + s0**2) / 3))
    height = np.sqrt(12) / (1 - s0)
    print(f"{np.degrees(mask):4.0f}{east:15.3f}{np.sqrt(n * G[0, 0]):9.3f}{height:22.3f}{np.sqrt(n * G[2, 2]):9.3f}{height / east:13.2f}")
```

```text
mask   sqrt(n G_EE): formula, random   sqrt(n G_UU): formula, random   ratio
   0          1.732    1.730                 3.464    3.467         2.00
  10          1.828    1.830                 4.192    4.191         2.29
  30          2.191    2.192                 6.928    6.931         3.16
```

The formulas also show the value of more satellites: every DOP falls with $1/\sqrt n$. With four constellations instead of
one there are four times as many satellites, and the DOP is about half.

### Planning

The orbits are known days ahead, so the DOP can be computed before going to the field: positions from an almanac, directions for the site,
satellites behind buildings or trees removed, then (13.16). Under an open sky this is hardly necessary with several constellations. In a street or next to a wall it still is.

```python
sid = 86164.0                                             # one sidereal day: the geometry repeats
def dops(sat, xyz, enu, mask):
    d = (sat - xyz) @ enu.T
    u = d / np.linalg.norm(d, axis=1)[:, None]
    u = u[u[:, 2] > np.sin(mask)]
    if len(u) < 4:
        return np.array([len(u), np.nan, np.nan, np.nan])
    G = np.linalg.inv(np.column_stack([-u, np.ones(len(u))]).T @ np.column_stack([-u, np.ones(len(u))]))
    return np.array([len(u), np.sqrt(G[0, 0] + G[1, 1]), np.sqrt(G[2, 2]), np.sqrt(np.trace(G[:3, :3]))])

print("mask   satellites   HDOP   VDOP   PDOP   PDOP > 6, share of the day")
for mask in (5.0, 10.0, 20.0, 30.0):
    day = np.array([dops(satellites(t), truth, enu, np.radians(mask)) for t in np.arange(0, sid, 300)])
    med = np.nanmedian(day, axis=0)
    bad = np.mean(~(day[:, 3] <= 6))
    print(f"{mask:3.0f}{med[0]:11.0f}{med[1]:10.2f}{med[2]:7.2f}{med[3]:7.2f}{100 * bad:12.0f} %")
```

```text
mask   satellites   HDOP   VDOP   PDOP   PDOP > 6, share of the day
  5          8      1.04   1.38   1.73           0 %
 10          7      1.10   1.67   2.01           0 %
 20          5      1.58   2.58   3.02          22 %
 30          4      2.70   5.93   6.75          64 %
```

![Sky plot of 24 satellites over a day at 47 degrees north, and the PDOP during the day for two elevation masks](figures/ch13-sky-dop.svg)

*Simulated constellation of 24 satellites, seen from 47° north. Left: the paths of the satellites over a day; the centre is the zenith, the outer
circle the horizon. The hole in the north exists because the orbits reach a geographic latitude of 55° only: no GPS satellite
passes over the pole. Right: PDOP during the day (values above 12 are not drawn).*

With 24 satellites and a mask of 30° only four satellites are in view most of the time, and for two thirds of the day the solution is poor or impossible. That is one of the
reasons why the systems have more than the minimum number of satellites and why receivers combine them.

## 13.6 More than one constellation

GPS, Galileo, GLONASS and BeiDou each keep their own system time, and the receiver delays their signals differently. One clock
unknown for all would force these differences into the position. The remedy is one clock unknown for every constellation ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 21). With GPS and Galileo
the design matrix becomes

```math
\mathbf A=\begin{pmatrix}
-\mathbf u^{G\top} & 1 & 0\\
-\mathbf u^{E\top} & 0 & 1
\end{pmatrix}
\quad\text{with}\quad
\mathbf x=\bigl(\delta\mathbf r,\ c\,dt_{r}^G,\ c\,dt_{r}^E\bigr). \tag{13.21}
```

Another way of writing it is one clock and one *inter-system bias*, $c dt_r^E=c dt_r^G+\text{ISB}^E$, with the columns $(1,0)$ for the
GPS rows and $(1,1)$ for the Galileo rows. Both are the same model: the second set of unknowns is an invertible linear function of the first. Position and residuals are
identical. For one epoch the choice is a matter of taste. In a filter the second form is better, because the inter-system bias hardly changes and
may be carried from epoch to epoch, while the clock may not ([chapter 15](15-precise-point-positioning.md)).

What do we pay? One satellite of each constellation is used up by its clock. With $k$ constellations we need $3+k$ satellites. A single
satellite of a further constellation adds nothing at all: it has one equation and brings one unknown.

## 13.7 What to do about the ionosphere

There are four possibilities.

| treatment | noise factor | systematic error | when |
|---|---:|---|---|
| ionosphere-free combination | 2.98 (L1/L2), 2.59 (L1/L5) | up to about a centimetre | two frequencies |
| broadcast model (Klobuchar) | 1 | about half of the delay remains, metres by day | one frequency, real time |
| global map (IONEX) | 1 | some decimetres to a metre ([Øvstedal, 2002][ovstedal-2002]) | one frequency, later |
| none | 1 | the full delay | only as a test |

The broadcast model was designed to remove about half of the delay ([Klobuchar, 1987][klobuchar-1987]). The choice is a trade between noise and bias. At
night, when the delay is small, the single-frequency position can have a smaller scatter than the ionosphere-free one, as we will see with real data. By
day and in years with an active Sun the ionosphere-free combination is far better.

What does an unmodelled ionosphere do to the position? All ranges are too long, and those of low satellites most. The clock takes the common part.
The rest looks as if the low satellites were farther away compared with the high ones, and this is what a receiver sees that stands *higher* than it does. An uncorrected ionosphere (or
troposphere) therefore gives heights that are too large, while the horizontal position suffers less.

The software chooses automatically: two frequencies if the receiver has them, else the broadcast model. If the navigation file does not contain its eight coefficients, nothing is corrected, and a warning says so.

## 13.8 Finding a bad observation

A reflected signal or a satellite with a wrong clock can falsify a range by tens of metres. Least squares spreads such an error over the position and all
residuals. The simplest test:

1. compute the residuals $\hat{\mathbf v}$ after the iteration has converged;
2. take the satellite with the largest $\lvert\hat v\rvert/\sigma(E)$;
3. if this value is above 5 and $\lvert\hat v\rvert$ above 8 m, remove the satellite and start again.

One satellite at a time, because one bad range makes several residuals large. Two limits, because a satellite at the zenith has a small
$\sigma$ and should not be lost for a deviation of 3 m, which does little harm.

The test needs redundancy. With four satellites and four unknowns all residuals are zero, whatever the errors are. With five, one can see that something is wrong but not which satellite it is: the residual vector has only one degree of freedom, and its direction is given by the geometry. From six satellites on, one bad satellite can be
identified. This idea is known as *receiver autonomous integrity monitoring* (RAIM; [Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 11). [Chapter 14](14-data-quality.md) treats
tests in general, with the redundancy of each observation taken into account.

```python
def solve(P, sat, r0, sigma):
    r, clock = r0.copy(), 0.0
    for _ in range(8):
        d = sat - r
        rho = np.linalg.norm(d, axis=1)
        A = np.column_stack([-d / rho[:, None], np.ones(len(sat))])
        W = np.diag(1 / sigma**2)
        x = np.linalg.solve(A.T @ W @ A, A.T @ W @ (P - rho - clock))
        r, clock = r + x[:3], clock + x[3]
    return r, P - np.linalg.norm(sat - r, axis=1) - clock

rng = np.random.default_rng(3)
el = np.arcsin((sat - truth) @ enu[2] / np.linalg.norm(sat - truth, axis=1))
sigma = 0.5 / np.sin(el)
noisy = P + sigma * rng.standard_normal(len(sat))
noisy[2] += 60.0                                                       # a bad range
use = np.arange(len(sat))
for step in range(2):
    pos, v = solve(noisy[use], sat[use], truth + 1e4, sigma[use])
    e, n, u = enu @ (pos - truth)
    print(f"{len(use)} satellites: error E {e:6.1f} N {n:6.1f} U {u:6.1f} m; residuals", np.round(v, 1))
    worst = np.argmax(np.abs(v) / sigma[use])
    use = np.delete(use, worst)
    print("  largest normalised residual: satellite", worst, f"({np.abs(v[worst]) / sigma[worst]:.0f} sigma)")
```

```text
6 satellites: error E   18.0 N   16.7 U   42.2 m; residuals [-10.   -2.3  26.4 -11.2 -22.9  10.3]
  largest normalised residual: satellite 2 (30 sigma)
5 satellites: error E    0.8 N    1.7 U   -4.2 m; residuals [-0.1 -0.4  0.   0.6  0.1]
  largest normalised residual: satellite 3 (1 sigma)
```

The residual of the bad satellite is much smaller than the 60 m that were added, because the position has given way. Even so it stands out. In the second
round no residual is above 5 sigma, and the solution is accepted with the remaining satellites.

### The satellite with the largest residual is not always the bad one

The test above compares a residual with the standard deviation of the *observation*. Section 4.14 warns against this: a residual has a standard deviation of its own, $\sigma_i\sqrt{r_i}$, with the redundancy number $r_i$ of (4.17). With six satellites and four unknowns the six numbers $r_i$ add up to 2, so many are small. An error
$\nabla$ then leaves only $r_i\nabla$ in its own residual. The rest shifts the position and from there gets into the residuals of the *other* satellites. The *standardised residual* $w_i=\hat v_i/(\sigma_i\sqrt{r_i})$, (4.42), does not have this weakness: $w_i^2$ is exactly the amount by which the sum of all
$(\hat v/\sigma)^2$ falls if satellite $i$ is left out. And $\hat v_i/r_i$ is an estimate of the error itself. We make each of the six satellites wrong by 60 m, one after the other:

```python
def standardised(v, sat, r, sigma):
    """Standardised residuals (4.42), estimated errors, redundancy numbers (4.17)."""
    d = sat - r
    A = np.column_stack([-d / np.linalg.norm(d, axis=1)[:, None], np.ones(len(sat))])
    W = np.diag(1 / sigma**2)
    share = 1 - np.diag(A @ np.linalg.solve(A.T @ W @ A, A.T @ W))
    return np.abs(v) / (sigma * np.sqrt(share)), np.abs(v) / share, share

noisy[2] -= 60.0                                                       # all ranges are good again
print("bad satellite  redundancy   largest |v|/sigma   largest w   estimated error   w^2 minus that of the second")
for bad in range(6):
    wrong = noisy.copy()
    wrong[bad] += 60.0
    pos, v = solve(wrong, sat, truth + 1e4, sigma)
    w, size, share = standardised(v, sat, pos, sigma)
    first, second = np.argsort(-w)[:2]
    print(f"{bad:13d} {share[bad]:11.2f} {np.argmax(np.abs(v) / sigma):19d} {first:11d} {size[first]:15.0f} m {w[first]**2 - w[second]**2:22.1f}")
```

```text
bad satellite  redundancy   largest |v|/sigma   largest w   estimated error   w^2 minus that of the second
            0        0.23                   2           0              60 m                    0.1
            1        0.40                   1           1              59 m                  345.2
            2        0.44                   2           2              60 m                   94.0
            3        0.14                   2           3              60 m                   50.8
            4        0.54                   4           4              61 m                  261.1
            5        0.25                   2           5              60 m                    0.1
```

The simple test finds three of the six. In the other cases it would remove a good satellite and keep the bad one. The standardised residual finds all six, and the estimated error is right to one or two metres.

The last column is a warning. $w_i^2$ of the best explanation is only a little larger than that of the second best for satellites 0 and 5. With a slightly different noise the order would be reversed. With *five* satellites it is always like this: all $\lvert w_i\rvert$ are equal, because the residuals have only one degree of freedom. One
sees that something is wrong, and nothing can tell what. Then it is better not to remove any satellite than to remove a wrong one.

The software works with these quantities. The satellite with the largest $w_i$ is removed if $w_i$ is above 5 and the *estimated error* above 8 m, with one exception: another satellite explains the misfit as well ($w^2$ smaller by less than 1), and the position without the one differs by more than 1 m from the position without
the other. Then nobody knows which position is right. All satellites stay, the standard deviation of the position grows with the residuals, and `extra["unresolved_outlier"]` marks the epoch. Of two satellites of a constellation with a clock of its own either may go: the one that is left does not influence the position (exercise 13.3).
For the same reason it has $r_i=0$ and cannot be tested. (`outlier_test="residual"` selects the simple test.)

How much this helps was measured with real observations of twelve stations (GPS, ionosphere-free). 60 m were added to both codes of one satellite, in 4255 cases:

| satellites | simple test: right one removed | wrong one | with the redundancy: right one removed | wrong one | none, epoch marked |
|---:|---:|---:|---:|---:|---:|
| 5 | 17 % | 39 % | 0 % | 1 % | 72 % |
| 6 | 42 % | 40 % | 77 % | 1 % | 18 % |
| 7 | 68 % | 24 % | 98 % | 1 % | 1 % |
| 8 | 86 % | 13 % | 100 % | 0 % | 0 % |
| 9 | 93 % | 6 % | 100 % | 0 % | 0 % |

In the other cases the error stayed below the limits. With five satellites the simple test finds the right one as rarely as a die with five faces would.

On days without a bad satellite both tests give practically the same positions. In cities, where several ranges are bad at the same time, the gain is small, and the exception is essential. Without it the satellites are taken out one after the other until four are left,
which fit together perfectly, whatever their errors are: with GPS alone on six drives the median error became smaller, but the RMS grew from 101 to 219 m. With the exception it is 103 m, and 6.8 % of the epochs are marked ([study](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/single_point)).
[Section 14.7](14-data-quality.md#147-a-lesson-about-outlier-tests) treats the same trap for the phase.

## 13.9 An example with real data

The repository contains three hours of observations of the station ZIMM (Zimmerwald, Switzerland) and the broadcast ephemerides of that time. We compute one epoch with
our own few lines. Only reading the files and the position of the satellites ([chapter 7](07-orbits.md)) is left to pygnsslab.

```python
from pygnsslab import io
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic, enu_rotation
from pygnsslab.orbits.broadcast import BroadcastEphemeris

data = "tests/data/"
obs = io.read_rinex_obs(data + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
nav = io.read_rinex_nav(data + "brdc1000.24n.gz")
eph = BroadcastEphemeris(nav)
known = np.array([4331296.7974, 567556.2244, 4633134.1571])            # coordinates of the station, good to millimetres

k = 120                                                                # 01:00
g = obs.systems["G"]
rows = (g.epoch_idx == k) & np.isfinite(g.values[:, [g.codes.index("C1C"), g.codes.index("C2W")]]).all(axis=1)
names = [str(g.sats[i]) for i in g.sat_idx[rows]]
P1, P2 = g.values[rows, g.codes.index("C1C")], g.values[rows, g.codes.index("C2W")]
f1, f2 = 1575.42e6, 1227.60e6
a, b = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
P_if = a * P1 + b * P2

t = obs.epochs[k]
_, dts = eph.state(names, t, -P_if / C)                                # satellite clock, first approximation
xs, dts = eph.state(names, t, -P_if / C - dts)                         # position and clock at the time of emission (13.9)
ang = OMEGA * P_if / C                                                 # rotation of the Earth during the travel time

r, clock = np.zeros(3), 0.0
print(" iteration      step [m]    height [m]     clock [m]")
for it in range(1, 8):
    if np.linalg.norm(r) > 6e6:
        ang = OMEGA * np.linalg.norm(xs - r, axis=1) / C
    x = np.column_stack([np.cos(ang) * xs[:, 0] + np.sin(ang) * xs[:, 1], np.cos(ang) * xs[:, 1] - np.sin(ang) * xs[:, 0], xs[:, 2]])
    d = x - r
    rho = np.linalg.norm(d, axis=1)
    u = d / rho[:, None]
    T, sinE = 0.0, np.ones(len(names))
    if np.linalg.norm(r) > 6e6:                                        # near the surface: troposphere and weights
        lat, lon, h = (float(v) for v in ecef_to_geodetic(r))
        sinE = u @ enu_rotation(lat, lon)[2]
        pressure, temp = 1013.25 * (1 - 2.2557e-5 * h)**5.2568, 288.15 - 6.5e-3 * h
        e = 6.108 * 0.5 * np.exp((17.15 * temp - 4684) / (temp - 38.45))
        zenith = 0.0022768 * pressure / (1 - 0.00266 * np.cos(2 * lat) - 0.28e-6 * h) + 0.002277 * (1255 / temp + 0.05) * e
        T = zenith * 1.001 / np.sqrt(0.002001 + sinE**2) if -1000 < h < 20000 else 0.0
    A = np.column_stack([-u, np.ones(len(names))])
    w = np.maximum(sinE, 0.1)**2
    dx = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * (P_if - (rho + clock - C * dts + T))))
    r, clock = r + dx[:3], clock + dx[3]
    print(f"{it:6d} {np.linalg.norm(dx[:3]):16.4f} {float(ecef_to_geodetic(r)[2]):14.3f} {clock:13.3f}")
```

```text
 iteration      step [m]    height [m]     clock [m]
     1     7698331.8779    1331309.861   1368574.284
     2     1277966.4542      55266.334     56527.953
     3       54957.7355       1055.485        98.084
     4         103.6548        954.277        -9.352
     5           0.0739        954.204        -9.449
     6           0.0001        954.204        -9.449
     7           0.0000        954.204        -9.449
```

The first iterations look like those of the simulation. From the second on, the directions are good enough for the weights. From the fourth on, the height is plausible and the troposphere comes into play.

Now the residuals, and the comparison with the known coordinates and with the function `spp` of the software:

```python
from pygnsslab.positioning.spp import SPPConfig, spp

lat, lon, h = (float(v) for v in ecef_to_geodetic(known))
v = P_if - (rho + clock - C * dts + T) - A[:, :3] @ dx[:3]
for name, s, res in zip(names, sinE, v):
    print(f"{name}  elevation {np.degrees(np.arcsin(s)):5.1f} deg   residual {res:6.2f} m")
sol = spp(obs, eph, nav, SPPConfig(systems="G"))
print("ours minus known, E N U [m]:", np.round(enu_rotation(lat, lon) @ (r - known), 2))
print(f"ours minus software: {1e3 * np.linalg.norm(r - sol.xyz[k]):.2f} mm    PDOP {sol.pdop[k]:.2f}")
```

```text
G20  elevation  66.4 deg   residual   0.90 m
G30  elevation  83.1 deg   residual  -0.59 m
G11  elevation  18.8 deg   residual  -0.98 m
G07  elevation  54.7 deg   residual  -0.20 m
G13  elevation  35.7 deg   residual  -0.82 m
G14  elevation  25.9 deg   residual  -0.60 m
G22  elevation  10.2 deg   residual   0.93 m
G05  elevation  49.8 deg   residual   0.32 m
G09  elevation  22.1 deg   residual   1.67 m
ours minus known, E N U [m]: [ 0.19  2.5  -2.14]
ours minus software: 0.00 mm    PDOP 2.05
```

Our program and the software agree to a small fraction of a millimetre, and both are some 3 m from the truth at this epoch. That is the accuracy of the method, not an error of the program.

Next, all epochs, with the four treatments of the ionosphere, and once with the precise orbits and clocks of [chapter 7](07-orbits.md):

```python
from pygnsslab.orbits.precise import PreciseEphemeris

gim = io.read_ionex(data + "COD0OPSFIN_20241000000_GIM_sample.INX.gz")
precise = PreciseEphemeris(io.read_sp3(data + "COD0OPSFIN_20241000000_ORB_sample.SP3.gz"),
                           io.read_rinex_clk(data + "COD0OPSFIN_20241000000_CLK_sample.CLK.gz"))
print("ionosphere  orbits       mean E     N     U  [m]    scatter E     N     U  [m]")
for option, orbits in (("iono-free", eph), ("klobuchar", eph), ("ionex", eph), ("none", eph), ("iono-free", precise)):
    q = spp(obs, orbits, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim).statistics(known)
    print(f"{option:12s}{orbits.name:12s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
ionosphere  orbits       mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   broadcast     -0.05   0.98  -0.28          0.54   0.95   1.75
klobuchar   broadcast     -0.07   0.93  -0.12          0.20   0.38   0.46
ionex       broadcast      0.03   0.51  -0.73          0.23   0.40   0.76
none        broadcast     -0.07   0.96   2.51          0.21   0.43   0.50
iono-free   precise        0.11   0.47  -0.30          0.39   0.84   1.94
```

This confirms section 13.7. Without a correction the height is 2.5 m too large; each of the three corrections removes most of it. The scatter of the ionosphere-free solution is two to four times that of the
others, the price of the combination. These are hours after midnight, when the ionosphere is quiet and even the simple broadcast model does well; at noon and in active years the picture would be different.
The north component is off by up to a metre in all solutions. Half of this disappears with the precise orbits and clocks: errors of the broadcast ones hardly change in three hours and do not average out.

One thing is surprising: with precise orbits and clocks the height scatters as much as before. The reason is the code biases of the satellites. The precise clocks belong to the codes `C1W` and `C2W`, and the receiver gives `C1C`. We subtract the published biases from the observations and repeat the
computation, now also with one frequency and the map:

```python
import copy

osb = io.read_bias(data + "COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz")
corrected = copy.deepcopy(obs)
v = corrected.systems["G"].values
for code in ("C1C", "C2W"):
    b = np.array([osb.find_code_osb(str(s), code, t)[0] or 0.0 for s in g.sats])          # [m] per satellite
    v[:, g.codes.index(code)] -= b[g.sat_idx]
print("precise orbits and clocks       mean E     N     U  [m]    scatter E     N     U  [m]")
for option in ("iono-free", "ionex"):
    for label, o in (("as observed", obs), ("biases subtracted", corrected)):
        q = spp(o, precise, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim).statistics(known)
        print(f"{option:12s}{label:17s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
precise orbits and clocks       mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   as observed         0.11   0.47  -0.30          0.39   0.84   1.94
iono-free   biases subtracted   0.27  -0.34   0.78          0.49   0.59   1.08
ionex       as observed        -1.37   0.76  -2.58          0.31   1.63   4.08
ionex       biases subtracted   0.13  -0.01  -0.03          0.19   0.31   0.64
```

With one frequency the biases decide everything. Without them the result is worse than with the broadcast message, which contains the group delay. With them it is the best of all: some decimetres in the horizontal position and 0.6 m in height, without a phase observation.

One correction is still missing. The precise orbits belong to the centre of mass of the satellites, and the signal starts at the antenna ([section 11.3](11-antennas.md#113-satellite-antennas)). If this offset were the same for all satellites, it would go into the receiver clock. But for the ionosphere-free combination of GPS it lies between 0.6 m (Block IIR-M)
and 2.0 m (Block III), and the differences go into the position. The function `spp` applies the biases and the offsets if it gets the files:

```python
atx = io.read_antex(data + "igs20_2309_satellites_sample.atx.gz")
print("precise orbits, clocks, biases  mean E     N     U  [m]    scatter E     N     U  [m]")
for option in ("iono-free", "ionex"):
    for label, antennas in (("centre of mass", None), ("antenna", atx)):
        q = spp(obs, precise, nav, SPPConfig(systems="G", ionosphere=option), ionex=gim, bias=osb, antex=antennas).statistics(known)
        print(f"{option:12s}{label:17s}" + "".join(f"{x:7.2f}" for x in q["mean"]) + "       " + "".join(f"{x:7.2f}" for x in q["std"]))
```

```text
precise orbits, clocks, biases  mean E     N     U  [m]    scatter E     N     U  [m]
iono-free   centre of mass      0.27  -0.34   0.78          0.49   0.59   1.08
iono-free   antenna             0.06   0.13   0.52          0.36   0.47   1.02
ionex       centre of mass      0.13  -0.01  -0.03          0.19   0.31   0.64
ionex       antenna             0.02   0.24  -0.52          0.12   0.16   0.46
```

The scatter becomes smaller in all components. The means say little, because the errors of the troposphere and of the map hardly change in three hours. Whole days show the effect better: at 29 stations all over the world (GPS, ionosphere-free, 2026-10-13) the error (RMS, 3D) falls from 2.01 to 1.55 m. With the broadcast message it is 1.87 m.
So without the offsets the precise products were *worse* than the broadcast message, at 23 of the 29 stations; with them they are better at 28 ([study](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/single_point)).

## 13.10 What limits the accuracy

The *user equivalent range error* is the sum of all errors that remain in one pseudorange, projected on the range ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 10). Independent errors add quadratically:

| source, typical size [m] | two frequencies | one frequency, broadcast model |
|---|---:|---:|
| broadcast orbit and clock | 0.5 to 1 | 0.5 to 1 |
| ionosphere | 0.0 | 1 to 5 |
| troposphere, after the model | 0.2 | 0.2 |
| receiver noise and multipath | 0.3 × 3 = 0.9 | 0.3 |
| together | 1.1 to 1.4 | 1.2 to 5 |

These are orders of magnitude, not measurements. The position error follows with (13.17). With an HDOP of 1.1 and a VDOP of 1.7 we expect 1.3 m
horizontally and 2.2 m in height for two frequencies. The real data above give, offset and scatter together, about 1.5 m and 1.8 m.

The errors behave differently in time, and this matters when we average. Receiver noise is independent from second to second. Multipath changes over minutes. The errors of the broadcast orbits and
clocks change over an hour or more. Averaging the positions of ten minutes removes the first, reduces the second and leaves the third. Precise orbits and clocks remove the third, too. To
get rid of the noise and the multipath of the code we need the carrier phase.

## 13.11 Smoothing the code with the phase

The carrier phase measures the *change* of the distance to millimetres. Its unknown constant is the ambiguity. The code measures the distance itself, but with noise. We combine them. If the
phase tells how the range changed since the last epoch, the old code observations can be carried forward to the present one and averaged. This is the *Hatch filter* ([Hatch, 1982][hatch-1982]). With $P_k$ and
$L_k$ in metres:

```math
\bar P_k=\frac1k\,P_k+\Bigl(1-\frac1k\Bigr)\bigl(\bar P_{k-1}+L_k-L_{k-1}\bigr),\qquad \bar P_1=P_1 . \tag{13.22}
```

If we subtract $L_k$ on both sides we see what this is:

```math
\bar P_k-L_k=\frac1k\,(P_k-L_k)+\Bigl(1-\frac1k\Bigr)\bigl(\bar P_{k-1}-L_{k-1}\bigr)
\quad\Rightarrow\quad
\bar P_k=L_k+\frac1k\sum_{i=1}^{k}(P_i-L_i). \tag{13.23}
```

It is a running mean of code minus phase, added to the present phase. In other words: the difference between code and phase is averaged to estimate the ambiguity, and
the phase then takes over. The noise of $\bar P_k$ is $\sigma_P/\sqrt k$.

There is a catch with one frequency. The code is delayed by the ionosphere and the phase advanced, so $P-L$ contains $2I$. When $I$ changes, the mean of $2I$ is not the present value of $2I$. Usually one limits
the length of the average to $m$ epochs, that is $1/k$ is not allowed below $1/m$. If the delay changes by $\Delta I$ per epoch, the error $d_k=\bar P_k-(\rho_k+I_k)$ follows from (13.22):

```math
d_k=\Bigl(1-\frac1m\Bigr)\bigl(d_{k-1}-2\,\Delta I\bigr)\quad\Rightarrow\quad d_\infty=-2\,(m-1)\,\Delta I . \tag{13.24}
```

The first equation holds because $\bar P_{k-1}+L_k-L_{k-1}-\rho_k-I_k=d_{k-1}+I_{k-1}-\Delta I-I_k=d_{k-1}-2\Delta I$. The second follows by setting $d_k=d_{k-1}=d_\infty$. With 1 mm/s and an
average over 100 s the bias is 20 cm. With the ionosphere-free combinations of code and phase the problem does not exist, but the noise is three times higher.

```python
rng = np.random.default_rng(5)
n, dI, m = 3600, 1e-3, 100                                             # one hour at 1 Hz, ionosphere grows by 1 mm/s
I = 3.0 + dI * np.arange(n)
distance = 2.2e7 + 300.0 * np.arange(n)
code = distance + I + 0.3 * rng.standard_normal(n)
phase = distance - I + 12345.678 + 0.002 * rng.standard_normal(n)
smooth = code.copy()
for i in range(1, n):
    q = max(1 / (i + 1), 1 / m)
    smooth[i] = q * code[i] + (1 - q) * (smooth[i - 1] + phase[i] - phase[i - 1])
late = slice(600, None)
print(f"code:     scatter {np.std((code - distance - I)[late]):.3f} m, mean {np.mean((code - distance - I)[late]):.3f} m")
print(f"smoothed: scatter {np.std((smooth - distance - I)[late]):.3f} m, mean {np.mean((smooth - distance - I)[late]):.3f} m"
      f"   (13.24): {-2 * (m - 1) * dI:.3f} m")
```

```text
code:     scatter 0.301 m, mean 0.011 m
smoothed: scatter 0.018 m, mean -0.189 m   (13.24): -0.198 m
```

pygnsslab does not use such a filter. The smoothing treats every satellite on its own and decides the weights in advance. The Kalman filter of
[chapter 15](15-precise-point-positioning.md) does the same work better: it carries the ambiguity of each satellite as an unknown, uses code and phase of all satellites together, knows how
certain each ambiguity is, and learns from the motion of the satellites. Smoothed code is a good solution where a small processor must deliver a position in real time.

## 13.12 Velocity from the Doppler shift

### What the receiver measures

When a source of waves comes closer, more wave crests arrive per second than were sent. The tracking loop of the receiver follows the carrier and reports the
difference between the received and the nominal frequency, the Doppler shift $D$, positive when the satellite approaches ([Romero, 2020][romero-2020]). The phase in metres grows with the distance,
so the relation is

```math
-\lambda D=\frac{dL}{dt}=\dot\rho+c\,\dot{dt}_r-c\,\dot{dt}^s+\dot T-\dot I ,\tag{13.25}
```

which is the time derivative of the phase equation. The ambiguity is a constant and has disappeared. The left side is the *range rate*, in m/s.

![Elevation and range rate of a satellite during one pass](figures/ch13-range-rate.svg)

*One pass of a simulated satellite over a receiver at rest at 47° north. While the satellite approaches, the range becomes shorter and the received frequency is higher than the
nominal one; near the highest point the range rate passes through zero.*

The size of the terms: $\dot\rho$ is up to 800 m/s for a receiver at rest. The clock drift of a receiver with a quartz oscillator is some metres to some hundreds of metres per second ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 5). The satellite clock drifts by
$10^{-12}$ to $10^{-11}$ s/s, that is 0.3 to 3 mm/s. The troposphere changes by $T_z\cos E \dot E/\sin^2E$: with $\dot E=10^{-4}$ rad/s this is 0.3 mm/s at 45° and 8 mm/s at 10°.

### The change of the distance

In an inertial system, in which nothing rotates, the signal leaves the satellite at $\mathbf r^s(t-\tau)$ and arrives at $\mathbf r_r(t)$, with $\tau=\rho/c$. We differentiate
$\rho(t)=\lVert\mathbf r^s(t-\tau)-\mathbf r_r(t)\rVert$ with respect to the time of reception. As in (13.3),

```math
\dot\rho=\mathbf u\cdot\bigl[\dot{\mathbf r}^s\,(1-\dot\tau)-\dot{\mathbf r}_r\bigr],\qquad \dot\tau=\dot\rho/c . \tag{13.26}
```

The factor $1-\dot\tau$ appears because the time of emission runs a little slower than the time of reception while the satellite recedes. We solve for $\dot\rho$:

```math
\dot\rho=\frac{\mathbf u\cdot(\dot{\mathbf r}^s-\dot{\mathbf r}_r)}{1+\mathbf u\cdot\dot{\mathbf r}^s/c} . \tag{13.27}
```

The denominator differs from 1 by $3\times10^{-6}$ at most. It changes the range rate by up to 2 mm/s.

Our coordinates are not inertial but turn with the Earth. A point that is fixed on the Earth moves in the inertial system with $\boldsymbol\omega\times\mathbf r$, and in general

```math
\dot{\mathbf r}^{\text{inertial}}=\mathbf v+\boldsymbol\omega\times\mathbf r ,\qquad \boldsymbol\omega=(0,0,\omega)^\top , \tag{13.28}
```

with $\mathbf v$ the velocity in Earth-fixed coordinates ([chapter 3](03-coordinates.md)). At the equator $\omega r$ is 465 m/s. We use (13.28) for the satellite (rotated to the axes at reception, as in step 4 of section 13.3) and for the
receiver.

Now we separate what we look for. The receiver contributes $-\mathbf u\cdot(\mathbf v_r+\boldsymbol\omega\times\mathbf r_r)$. Its second part is known. Let $m^s$ be the complete right side of (13.25) computed for
a receiver at rest with a perfect clock. Then, for every satellite,

```math
-\lambda D^s-m^s=-\mathbf u^s\cdot\mathbf v_r+c\,\dot{dt}_r+\varepsilon . \tag{13.29}
```

This has exactly the form of (13.4). The design matrix is the same as for the position, and four satellites are enough ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], section 2.6; [Wieser, 2007][wieser-2007]). No iteration is needed because the equation is linear in $\mathbf v_r$. (We neglect the product of the velocity
of the receiver and $\mathbf u\cdot\dot{\mathbf r}^s/c$, 0.1 mm/s for a car.) All constellations share *one* clock drift. An inter-system bias is a constant, and the derivative of a constant is zero.

### The trick of the software

The formulas above are correct, but it is easy to forget a term: the velocity of the satellite from the ephemeris, the rotation of the Earth, the factor (13.27), the drift of the satellite clock, the change of its relativistic
correction. The software takes another way. It has a function that computes the pseudorange with all its effects. So it computes the pseudorange of a receiver at rest half a second before and half a second after the epoch and takes the difference:

```math
m^s=\frac{P_0^s(t+h)-P_0^s(t-h)}{2h},\qquad h=0.5\ \text{s}. \tag{13.30}
```

Whatever is in the model of the range is automatically in the model of its rate, with the right sign. The error of this *central difference* is $h^2/6$ times the third derivative of the range
([appendix A](appendix-a-mathematics.md)). That is at most $2\times10^{-5}$ m/s³, which gives a micrometre per second. We compare it with the explicit formulas for the satellites of the last example:

```python
from pygnsslab.models.satellite import sagnac_rotate
from pygnsslab.positioning.velocity import _range_rates

model, xs = _range_rates(eph, names, t, known, np.full(len(names), 0.075))          # the software: (13.30)
tau = np.linalg.norm(xs - known, axis=1) / C
pos, dt0, vel = eph.state(names, t, -tau, velocity=True)
omega = np.array([0.0, 0.0, OMEGA])
rs, vs = sagnac_rotate(pos, tau), sagnac_rotate(vel, tau)                          # axes at reception
vs = vs + np.cross(omega, rs)                                                      # inertial (13.28)
u = (rs - known) / np.linalg.norm(rs - known, axis=1)[:, None]
rate = np.sum(u * (vs - np.cross(omega, known)), axis=1) / (1 + np.sum(u * vs, axis=1) / C)
drift = (eph.state(names, t, 0.5)[1] - eph.state(names, t, -0.5)[1]) * C
print("sat   elevation   range rate   satellite clock   sum        software minus sum [mm/s]")
for i, s in enumerate(names):
    print(f"{s}{np.degrees(np.arcsin(sinE[i])):9.1f}{rate[i]:15.4f}{-drift[i]:14.4f}{rate[i] - drift[i]:14.4f}{1e3 * (model[i] - rate[i] + drift[i]):12.2f}")
```

```text
sat   elevation   range rate   satellite clock   sum        software minus sum [mm/s]
G20     66.4        94.9153        0.0005       94.9158       -0.00
G30     83.1       -40.7259       -0.0023      -40.7282       -0.00
G11     18.8       617.1745        0.0033      617.1778       -0.00
G07     54.7       324.2238        0.0010      324.2248       -0.00
G13     35.7      -494.0505       -0.0002     -494.0506        0.00
G14     25.9      -607.3207       -0.0033     -607.3240        0.00
G22     10.2      -674.0042        0.0028     -674.0015       -0.00
G05     49.8      -356.2697        0.0009     -356.2688        0.00
G09     22.1       563.7751       -0.0038      563.7712        0.00
```

### The accuracy

A tracking loop measures the phase to about a millimetre. Over an interval of one second this gives a range rate of some mm/s, and (13.17) holds for the velocity, too. The formal model of the software
uses 3 cm/s at the zenith, because the loops of simple receivers and reflections in motion are worse. With enough satellites it takes the scatter from the residuals.

Measured with pygnsslab: at the station JOZE, which does not move, 3000 epochs at 1 Hz with GPS, Galileo and BeiDou have a scatter of 2.3 mm/s in east, 2.7 mm/s in north and 6.0 mm/s in height, with a mean below 1 mm/s. With GPS
alone it is 4.7, 4.9 and 16.6 mm/s. Compare this with the position: the code gives a metre, the Doppler shift millimetres per second. The difference is that of the wavelengths, hundreds of metres for the code and 0.19 m for the carrier.

**Do we need a good position?** The direction $\mathbf u$ depends on the position of the receiver. If the position is wrong by $\boldsymbol\delta$,

```math
\delta\dot\rho=\frac{\partial(\mathbf u\cdot\mathbf v)}{\partial\mathbf r_r}\cdot\boldsymbol\delta
=-\frac{\mathbf v_\perp\cdot\boldsymbol\delta}{\rho},\qquad \mathbf v=\mathbf v^s-\mathbf v_r, \tag{13.31}
```

with $\mathbf v_\perp$ the part of the relative velocity at a right angle to the line of sight. We take both velocities in the Earth-fixed system, because there a receiver at rest has the velocity zero wherever we assume it.
The satellites then move with 2.7 to 3.2 km/s, so 10 m of position error change a range rate by at most $3200\cdot10/(2.0\times10^7)=1.6$ mm/s. For the velocity of the receiver the effect of all satellites together is about 1 to 2 mm/s.
A single point position is good enough. The same reasoning applies to the time: the range rate changes by up to 0.15 m/s per second, so an error of the time tag of 1 ms matters 0.15 mm/s.

```python
rng = np.random.default_rng(7)
R = enu_rotation(lat, lon)
v_true = R.T @ np.array([12.0, -20.0, 0.5])                                         # a car: E, N, U [m/s]
lam = C / f1
D = -(model - u @ v_true + 35.0 + 0.003 / sinE * rng.standard_normal(len(names))) / lam   # clock drift 35 m/s, noise 3 mm/s
A = np.column_stack([-u, np.ones(len(names))])
w = sinE**2
for shift in (0.0, 10.0):                                                           # position good, or 10 m too high
    m = _range_rates(eph, names, t, known + R.T @ np.array([0, 0, shift]), np.full(len(names), 0.075))[0]
    x = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * (-lam * D - m)))
    print(f"position {shift:4.0f} m too high: velocity E N U {np.round(R @ x[:3], 4)} m/s, clock drift {x[3]:.4f} m/s")
```

```text
position    0 m too high: velocity E N U [ 12.0036 -20.0024   0.4943] m/s, clock drift 34.9949 m/s
position   10 m too high: velocity E N U [ 12.0043 -20.0023   0.4948] m/s, clock drift 34.9953 m/s
```

## 13.13 Common mistakes

* **The time of emission.** Subtracting $\rho/c$ from the time tag instead of $P/c$ is wrong by the receiver clock error. With 1 ms the satellite is up to 4 m off, and not in the same direction for all satellites.
* **Signs.** If the clock of the receiver is ahead, the pseudorange is too long (+). If the clock of the satellite is ahead, it is too short (−). The row of the design matrix has $-\mathbf u$ when $\mathbf u$ points to the satellite.
* **DOP is not accuracy.** It is a factor. An excellent PDOP does not help against a reflection of 50 m.
* **The group delay** is needed for one frequency and must not be applied to the combination to which the clock refers (GPS: P(Y) on L1 and L2; Galileo: E1 with the partner of the message). Every *other* combination needs it, multiplied by the factors of the combination: GPS L1 and L5, or any pair of BeiDou, whose clock refers to B3I alone ([BeiDou ICD][beidou-icd]). Without it, positions from B1C and B2a are wrong by 20 m, with it by 1 to 2 m (median, 3D, two stations on one day).
* **Precise orbits without the antenna.** They belong to the centre of mass. The offsets must be combined like the observations: a Block III satellite has 1.2 m on L1 and 0.7 m on L2, and this makes 1.9 to 2.0 m for the ionosphere-free combination, not 1.2 m.
* **A good formal accuracy** proves nothing about errors that all satellites share or that repeat. The formal sigma knows only what we told it with $\sigma_0$.
* **Doppler from phase differences.** The difference of two phases divided by the interval is the mean velocity over the interval. The Doppler observation belongs to one epoch, or to the time just before it, depending on the receiver.

## Summary

* The pseudorange minus everything we can model is $-\mathbf u\cdot\delta\mathbf r+\delta(c dt_r)$, (13.4). Three coordinates and one clock per constellation are unknown.
* The iteration converges from the centre of the Earth in about five steps, because the satellites are far away.
* The time of emission is the time tag minus $P/c$ minus the satellite clock error. The receiver clock is not needed.
* $\mathbf G=(\mathbf A^\top\mathbf A)^{-1}$ gives the DOP values. All DOP values fall with $1/\sqrt n$.
* The height is worse than the horizontal position by a factor of 2 and more, because height and clock are separated only by the variation of $\sin E$: $G_{UU}=1/(n\mathrm{var}(\sin E))$.
* The ionosphere-free combination removes a bias of metres and triples the noise.
* Single point positions are good to 1 to 2 m; the velocity from the Doppler shift is good to millimetres to centimetres per second.
* The range rate can be computed by differencing the modelled pseudorange. This contains every effect of the model.

## Exercises

**13.1** A receiver clock is 0.5 ms ahead. By how many kilometres are all pseudoranges wrong? By how much would the satellite positions be wrong if you computed the time of emission without (13.9), using the time tag minus the true travel time? (Speed of the satellite: 3.9 km/s.)

**13.2** Four satellites stand at the azimuths 0°, 90°, 180°, 270°, all at 45° elevation. Show that no solution exists for height and clock. A fifth satellite appears at the zenith. Compute HDOP and VDOP by hand with (13.18) and (13.19).

**13.3** Show that a constellation of which only one satellite is visible changes neither the position nor its covariance, if it has a clock of its own.

**13.4** The range error is 1.2 m, HDOP 0.9 and VDOP 1.6. Which horizontal and vertical errors do you expect? How many satellites, spread evenly above a mask of 10°, does this HDOP need, according to (13.18)?

**13.5** Prove that the position from (13.6) does not change if a constant is added to all pseudoranges. Which error sources therefore do no harm?

**13.6** Derive (13.24) for the ionosphere-free combinations and show that the bias is zero.

**13.7** (Computer) Extend the function `dops` to two constellations: use the satellites of `satellites(t)` as GPS, and `satellites(t, 3, 8, 29.6e6, np.radians(56))` as Galileo, with one clock each. Compare the median PDOP over a day with a mask of 30° for GPS alone, both with two clocks, and both with one clock.

**13.8** A train moves at 80 m/s. How large is the neglected product term in (13.29) for a satellite with $\mathbf u\cdot\dot{\mathbf r}^s=700$ m/s? How large is the error if the Doppler shift belongs to an epoch 0.5 s earlier than assumed and the train brakes with 1 m/s²?

## Where this is used

* `pygnsslab.positioning.spp`: function `spp`, options `SPPConfig` (systems, ionosphere, mask, weights, limits of the outlier test, largest PDOP). The position of the epoch before is the first approximation for the next.
* `pygnsslab.positioning.velocity`: function `doppler_velocity`, options `VelocityConfig`; `_range_rates` is (13.30).
* `pygnsslab.models.troposphere.zenith_delays` and `simple_mapping`, `pygnsslab.models.ionosphere.klobuchar`, `pygnsslab.orbits.broadcast.BroadcastEphemeris.group_delays`.

Simplifications of the software: with precise orbits the offset between the centre of mass and the antenna of the satellite is
applied only if the calibrations are given (`antex=`), and the code biases only with `bias=` (section 13.9 shows what both change). The variation of the phase centre with the direction, up to 3 cm for the ionosphere-free combination of GPS, is always neglected, and so is the antenna of the receiver: the position is that of its phase centre.
With the broadcast clocks the group delay is applied. In the velocity the change of the atmospheric delays is neglected, which matters below about 15° elevation. The PDOP is computed without weights.

## Further reading

* [IS-GPS-200][is-gps-200] (2022): the definition of the broadcast message, the time of emission and the group delay.
* [Klobuchar (1987)][klobuchar-1987]: the broadcast model of the ionosphere.
* [Kaplan and Hegarty (2017)][kaplan-hegarty-2017]: textbook; its section 2.6 treats the velocity.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the standard handbook, for every topic of this chapter.
* [Øvstedal (2002)][ovstedal-2002]: what is possible with one frequency and precise products.
* [Wieser (2007)][wieser-2007]: velocity from GPS and its accuracy.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2015]: appendix-e-bibliography.md#dach-2015
[hatch-1982]: appendix-e-bibliography.md#hatch-1982
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[klobuchar-1987]: appendix-e-bibliography.md#klobuchar-1987
[ovstedal-2002]: appendix-e-bibliography.md#ovstedal-2002
[romero-2020]: appendix-e-bibliography.md#romero-2020
[saastamoinen-1972]: appendix-e-bibliography.md#saastamoinen-1972
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wieser-2007]: appendix-e-bibliography.md#wieser-2007
