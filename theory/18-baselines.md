# 18. Baselines

Two receivers observe the same satellites at the same time. One of them, the **base**, stands on a point with known coordinates. How do we
get the coordinates of the other one, the **rover**, to a few millimetres, within seconds, and with nothing but the orbits that the
satellites themselves broadcast? The answer is subtraction: most errors are common to both receivers and disappear. This chapter derives
what disappears, what remains, and how it grows with the length of the **baseline**, the vector from the base to the rover. We need the
observation equations ([chapter 8](08-observation-equations.md)), the elimination of the clock ([chapter 4](04-least-squares.md)), the
filter ([chapter 5](05-kalman-filter.md)) and the integers ([chapter 17](17-integer-ambiguities.md)).

## 18.1 The idea: subtract what is common

Suppose you want to know how much heavier your suitcase is than that of a friend, and the scale at the airport shows 3 kg too much. You
weigh both. Each result is wrong, but the difference is right. You do not even have to know that the scale has an error.

The observation equations of a receiver $r$ for the satellite $s$ on the frequency $j$ are

```math
\begin{aligned}
P^s_{r,j}&=\rho^s_r+c\,dt_r-c\,dt^s+T^s_r+\mu_jI^s_r+b_{r,j}+b^s_j+\varepsilon,\\
L^s_{r,j}&=\rho^s_r+c\,dt_r-c\,dt^s+T^s_r-\mu_jI^s_r+\lambda_jN^s_{r,j}+\beta_{r,j}+\beta^s_j+\varepsilon .
\end{aligned} \tag{18.1}
```

We subtract the equations of the base from those of the rover and write $\Delta$ for "rover minus base" ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 21). This is the **single difference**
between receivers:

```math
\begin{aligned}
\Delta P^s_j&=\Delta\rho^s+c\,\Delta dt+\Delta T^s+\mu_j\Delta I^s+\Delta b_j+\varepsilon,\\
\Delta L^s_j&=\Delta\rho^s+c\,\Delta dt+\Delta T^s-\mu_j\Delta I^s+\lambda_j\Delta N^s_j+\Delta\beta_j+\varepsilon .
\end{aligned} \tag{18.2}
```

The clock of the satellite and its biases have disappeared. Strictly speaking the two signals left the satellite at slightly different
times, up to some milliseconds apart. But the rate of a satellite clock is wrong by about $10^{-11}$ only. In a few milliseconds this makes
some hundredths of a picosecond, or about a hundredth of a millimetre.

There is one condition: the biases $b^s_j$ and $\beta^s_j$ belong to a certain signal. They cancel only if both receivers track the *same*
signal, for example both `C2W` and not one `C2W` and the other `C2L` ([chapter 6](06-signals.md)).

What is still common to all satellites, the difference of the receiver clocks and of the receiver biases, disappears if we also subtract a
reference satellite. This is the **double difference** $\nabla\Delta$:

```math
\begin{aligned}
\nabla\Delta P_j&=\nabla\Delta\rho+\nabla\Delta T+\mu_j\nabla\Delta I+\varepsilon,\\
\nabla\Delta L_j&=\nabla\Delta\rho+\nabla\Delta T-\mu_j\nabla\Delta I+\lambda_j\nabla\Delta N_j+\varepsilon .
\end{aligned} \tag{18.3}
```

The phase equation contains only the geometry, what is left of the atmosphere, and **an integer number of wavelengths**. All biases that
made the ambiguities fractional are gone. This is the reason why baselines were the first application with integer ambiguities (an early example: [Counselman and Gourevitch, 1981][counselman-gourevitch-1981]), and why they
are still the simplest one.

The noise does not cancel. On the contrary, the variances add: a double difference consists of four observations and has twice the standard
deviation of one. The same is true for multipath, because the reflections at the two antennas have nothing to do with each other.

| error | in one observation | in the double difference |
|---|---|---|
| satellite clock and biases | metres | 0 |
| receiver clock and biases | up to 300 km | 0 |
| broadcast orbit | about 1 to 2 m | about 0.05 to 0.1 mm per km of the baseline |
| ionosphere | 1 to 100 m | some mm per km |
| troposphere | 2 to 25 m | millimetres to centimetres, more with a height difference |
| multipath and noise of the phase | some mm | twice as much |

(Orders of magnitude; the following sections derive them.)

## 18.2 What remains of an orbit error

Let the calculated position of the satellite be wrong by the vector $\mathbf e$. The calculated distance to a receiver changes by the
component of $\mathbf e$ along the line of sight, $\mathbf u_r\cdot\mathbf e$, where $\mathbf u_r$ is the unit vector from the receiver to
the satellite. In the single difference the error is

```math
\delta(\Delta\rho)=(\mathbf u_2-\mathbf u_1)\cdot\mathbf e . \tag{18.4}
```

The two unit vectors are nearly the same, because the satellite is far away. How large is their difference? Let $\mathbf b$ be the baseline
and $\rho$ the distance from the base to the satellite. The vector from the rover to the satellite is $\rho\mathbf u_1-\mathbf b$. For
$b\ll\rho$ its length is $\rho-\mathbf u_1\cdot\mathbf b$, and

```math
\mathbf u_2=\frac{\rho\,\mathbf u_1-\mathbf b}{\rho-\mathbf u_1\cdot\mathbf b}\approx\left(\mathbf u_1-\frac{\mathbf b}{\rho}\right)\left(1+\frac{\mathbf u_1\cdot\mathbf b}{\rho}\right)\approx\mathbf u_1-\frac{\mathbf b-(\mathbf u_1\cdot\mathbf b)\,\mathbf u_1}{\rho}. \tag{18.5}
```

The numerator is the part of the baseline that is perpendicular to the line of sight. Its length is at most $b$, so

```math
|\delta(\Delta\rho)|\le\frac{b}{\rho}\,\lVert\mathbf e\rVert . \tag{18.6}
```

![An error of the satellite position changes both distances by nearly the same amount](figures/ch18-orbit-error.svg)

*The error of the satellite position enters the distances to the base and to the rover almost equally. The difference is proportional to the
angle under which the baseline is seen from the satellite. (Not to scale: in reality the angle is a twentieth of a degree for 20 km.)*

The rule to remember: **the relative error of the baseline is about as large as the relative error of the satellite's distance**,
$\delta b/b\approx\lVert\mathbf e\rVert/\rho$. A broadcast orbit is wrong by about 2 m ([Johnston et al., 2017][johnston-2017]). With $\rho=21000$ km this is $10^{-7}$: 0.1 mm per
kilometre, 2 mm for 20 km, 1 cm for 100 km. Since the errors of the satellites differ, they partly average out. Broadcast orbits are
sufficient for some tens of kilometres. For longer baselines precise orbits with errors of centimetres are used, and then the orbits are of
no concern even over 1000 km.

Compare this with the single point position of [chapter 13](13-single-point-positioning.md), where the same 2 m enter the result in full.

## 18.3 What the coordinates of the base do

The coordinates of the base are held fixed. If they are wrong by $\mathbf e$, two things happen.

**The rover is wrong by the same amount.** The observations determine the vector between the stations, and the rover is the base plus this
vector. An error of 1 m of the base is an error of 1 m of the rover. No quality indicator of the software will tell.

**The vector itself changes a little.** For the geometry it makes no difference whether all satellites or the base are shifted. So the
argument of the last section holds again: the baseline is wrong by about $b/\rho$ times the error. For $b=20$ km and an error of 1 m this
gives 1 m times 20/21000, about 1 mm. The effect has a structure that one can derive from (18.5). If a receiver is moved by $\mathbf d$, its
distance to the satellite changes by $-\mathbf u\cdot\mathbf d$. With the wrong base the calculated distance difference (rover minus base) is
therefore too large by $(\mathbf u_1-\mathbf u_2)\cdot\mathbf e$. Least squares compensates it with a change $\delta\mathbf b$ of the
baseline, which contributes $-\mathbf u_1\cdot\delta\mathbf b$. For a perfect compensation we need
$\mathbf u_1\cdot\delta\mathbf b=(\mathbf u_1-\mathbf u_2)\cdot\mathbf e$ for every satellite.

Suppose the *height* of the base is wrong by $h$, and the baseline is horizontal. With the elevation $E$ we have
$\mathbf u_1\cdot\mathbf e=h\sin E$ and $\mathbf b\cdot\mathbf e=0$, so

```math
\mathbf u_1\cdot\delta\mathbf b=(\mathbf u_1-\mathbf u_2)\cdot\mathbf e=\frac{\mathbf b\cdot\mathbf e-(\mathbf u_1\cdot\mathbf b)(\mathbf u_1\cdot\mathbf e)}{\rho}=-\frac{h\sin E}{\rho}\;\mathbf u_1\cdot\mathbf b . \tag{18.7}
```

This is fulfilled by $\delta\mathbf b=m\mathbf b$ with the scale factor $m=-h\sin E/\rho$: *a wrong height of the base changes the scale*. At
high elevations $m$ is about $-0.05$ ppm per metre of height, at low ones it goes to zero. One $m$ has to fit all satellites, so the result
lies between them. The following program calculates the effect with satellites in simulated circular orbits.

```python
import numpy as np

C, OMEGA = 299792458.0, 7.2921151467e-5


def satellites(t, planes=6, per_plane=5, a=26560e3, inclination=55.0):
    """Earth-fixed positions of a GPS-like constellation in circular orbits [m]."""
    n, i = np.sqrt(3.986004418e14 / a ** 3), np.radians(inclination)
    node = np.repeat(np.arange(planes) * 2 * np.pi / planes, per_plane)
    arg = np.tile(np.arange(per_plane) * 2 * np.pi / per_plane, planes) + 0.7 * node + n * t
    node = node - OMEGA * t
    return a * np.stack([np.cos(node) * np.cos(arg) - np.sin(node) * np.sin(arg) * np.cos(i),
                         np.sin(node) * np.cos(arg) + np.cos(node) * np.sin(arg) * np.cos(i), np.sin(arg) * np.sin(i)], axis=1)


def site(lat, lon, radius=6371e3):
    """Position on a sphere and the unit vectors east, north, up as rows."""
    la, lo = np.radians(lat), np.radians(lon)
    up = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    east = np.array([-np.sin(lo), np.cos(lo), 0.0])
    return radius * up, np.stack([east, np.cross(up, east), up])


def fit(misclosure, base, frame, b, mask=10.0):
    """Change of the baseline (east, north, up) that fits a misclosure of the single differences best."""
    N, g = np.zeros((3, 3)), np.zeros(3)
    for t in range(0, 86164, 600):
        d = satellites(t) - base
        u = d / np.linalg.norm(d, axis=1)[:, None]
        sin_e = u @ frame[2]
        ok = sin_e > np.sin(np.radians(mask))
        G, w = -u[ok] @ frame.T, 1.0 / (1.0 + 1.0 / sin_e[ok] ** 2)
        W = np.diag(w) - np.outer(w, w) / w.sum()                    # clock of the epoch eliminated, chapter 4
        N, g = N + G.T @ W @ G, g + G.T @ W @ misclosure(satellites(t)[ok], base, b, sin_e[ok])
    return np.linalg.solve(N, g)


base, frame = site(47.0, 8.0)
b = 20e3 * frame[0]                                                  # 20 km to the east
distance = lambda s, x: np.linalg.norm(s - x, axis=1)
for name, axis in (("east", 0), ("north", 1), ("up", 2)):
    wrong = frame[axis]                                              # 1 m
    y = lambda s, x, b, sin_e: (distance(s, x + b) - distance(s, x)) - (distance(s, x + wrong + b) - distance(s, x + wrong))
    print(f"base wrong by 1 m {name:5s}: baseline changes by", (1000 * fit(y, base, frame, b)).round(2), "mm (east, north, up)")
```

```text
base wrong by 1 m east : baseline changes by [ 0.   -0.19  0.91] mm (east, north, up)
base wrong by 1 m north: baseline changes by [-0.05 -0.    0.  ] mm (east, north, up)
base wrong by 1 m up   : baseline changes by [-0.54  0.   -0.  ] mm (east, north, up)
```

A wrong height of 1 m makes the baseline of 20 km longer or shorter by 0.5 mm, 0.03 ppm. An error along the baseline tilts it by 0.9 mm. So
the approximate position of a single point solution is good enough for the *vector*, but not for the coordinates of the rover.

## 18.4 What remains of the atmosphere

**Ionosphere.** Over a few kilometres the two signals pass through nearly the same electrons. Two effects are left. The first is irregular:
waves, clouds and gradients of the electron content. In quiet times it is some 1 to 2 mm per km, in active times much more
([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26; [chapter 10](10-ionosphere.md)). The second is systematic, and present even if the ionosphere is perfectly uniform. The rover sees the
satellite at a slightly different zenith angle than the base. If it is nearer to the point below the satellite, its signal takes a steeper
and shorter path through the layer.

We calculate the size. The vertical direction turns by the angle $b/R$ along the baseline ($R$ is the radius of the Earth). For a satellite
in the direction of the baseline, the zenith angle at the rover is smaller by $b/R$, for one with the azimuth difference $A$ by $b\cos A/R$.
If $I(z)$ is the delay at the zenith angle $z$, then

```math
\Delta I=-\frac{dI}{dz}\,\frac{b\cos A}{R}. \tag{18.8}
```

If this is neglected, the phase shows $-\Delta I$, and least squares looks for a change $\delta$ of the length of the baseline that explains
it. The geometry gives $-\delta\sin z\cos A$ for the same satellite. Equating the two,

```math
-\delta\,\sin z\cos A=\frac{dI}{dz}\,\frac{b\cos A}{R}\qquad\Rightarrow\qquad\frac{\delta}{b}=-\frac1R\,\frac{1}{\sin z}\,\frac{dI}{dz}. \tag{18.9}
```

The azimuth cancels: the error looks like a change of scale in every direction. For small zenith angles, $I(z)\approx I_v(1+\frac12z^2)$ for
a layer close to the ground, and the scale error is $-I_v/R$. With a vertical content of 50 TECU, $I_v=8.1$ m on L1 and $I_v/R=1.3$ ppm. For
low satellites it is several times larger. The minus sign says that **baselines processed with one frequency and without a model of the
ionosphere come out too short.** We test it with a thin layer at 450 km.

```python
def slant(sin_e, vtec=50.0, height=450e3, radius=6371e3):
    """Ionospheric delay on L1 [m] of a thin uniform layer."""
    return 0.162 * vtec / np.sqrt(1.0 - (radius / (radius + height)) ** 2 * (1.0 - sin_e ** 2))


def ionosphere(s, x, b, sin_e):
    """Effect of a uniform ionosphere on the phase difference rover minus base."""
    r = x + b
    d = s - r
    sin_rover = (d @ r) / np.linalg.norm(d, axis=1) / np.linalg.norm(r)
    return -(slant(sin_rover) - slant(sin_e))


for name, axis in (("east", 0), ("north", 1)):
    b = 20e3 * frame[axis]
    change = fit(ionosphere, base, frame, b)
    print(f"20 km to the {name}, 50 TECU: baseline changes by", (1000 * change).round(0), f"mm, scale {change[axis] / 20e3 * 1e6:.1f} ppm")
```

```text
20 km to the east, 50 TECU: baseline changes by [-54.  -0.   0.] mm, scale -2.7 ppm
20 km to the north, 50 TECU: baseline changes by [ -0. -56.  -1.] mm, scale -2.8 ppm
```

As a rule of thumb, 0.05 to 0.06 ppm for each TECU. This was also seen in real data. Measured with pygnsslab near the solar maximum:
baselines of 9.6 km and 42 km came out 19 mm and 62 mm too short, 2 and 1.5 ppm, when the ionosphere was neglected.

**Troposphere.** The delay is about 2.3 m at the zenith. A model removes 90 % of it and nearly all of the common part. But the delay depends
strongly on height: 1 % of the air lies between two stations that differ by 80 m. So the model must be evaluated at *both* ends with their
own heights. What is left is the difference of the water vapour. It is of the order of a few millimetres to a centimetre in the zenith over
some ten kilometres, more in the mountains, where the two stations have different air above them. A remaining error of the zenith delay is
dangerous for the height. If it is not estimated, it is magnified: with satellites down to 10°, one millimetre in the relative zenith delay
gives about three millimetres in the height (exercise 18.5).

## 18.5 Double differences, or clocks as unknowns

There are two ways to process (18.2). We can form double differences, or we can keep the single differences and estimate a clock difference
for every epoch. [Chapter 4](04-least-squares.md), section 4.11, has proved that both give the same result *if the correlation of the double
differences is taken into account*. All double differences contain the reference satellite. With single differences of the variance
$\sigma^2$ their covariance matrix is $\sigma^2(\mathbf I+\mathbf 1\mathbf 1^\top)$: twos on the diagonal and ones everywhere else. Whoever
takes it as diagonal gets a worse position and wrong standard deviations, and wrong distances in the integer search.

**The reference satellite does not matter.** Let $\mathbf D$ form differences to satellite 1 and $\mathbf D'$ differences to satellite 5.
Every difference to satellite 5 is a difference of two differences to satellite 1, $(x_i-x_5)=(x_i-x_1)-(x_5-x_1)$. So
$\mathbf D'=\mathbf M\mathbf D$ with a square matrix $\mathbf M$ of zeros, ones and minus ones. $\mathbf M$ can be inverted by the same
argument in the other direction, and its inverse also has integer elements. Two consequences:

* *Real-valued unknowns:*
  $\mathbf D'^\top(\mathbf D'\mathbf R\mathbf D'^\top)^{-1}\mathbf D'=\mathbf D^\top\mathbf M^\top(\mathbf M\mathbf D\mathbf R\mathbf D^\top\mathbf M^\top)^{-1}\mathbf M\mathbf D=\mathbf D^\top(\mathbf D\mathbf R\mathbf D^\top)^{-1}\mathbf D$.
  The normal equations are identical.
* *Integers:* $\mathbf M$ is unimodular, an admissible transformation in the sense of [section 17.6](17-integer-ambiguities.md). Integer
  least squares gives the same integers in another arrangement, the same position and the same ratio.

Simple rounding would depend on the reference satellite; this is one more reason against it. If the satellite chosen as reference sets, one
changes to another one, and the integers known so far can be converted: $N_{i5}=N_{i1}-N_{51}$.

**Single differences as unknowns.** In a filter over many epochs it is inconvenient to change the reference. It is simpler to carry one
ambiguity $A^s_j=\lambda_j\Delta N^s_j+\Delta\beta_j$ per satellite, in metres, together with the clocks. RTKLIB keeps the ambiguities in this form for the same
reason ([Takasu and Yasuda, 2009][takasu-yasuda-2009]). These single-difference
ambiguities have two peculiarities.

1. *They are not integers*, since they contain the receiver phase biases $\Delta\beta_j$.
2. *They cannot be separated from the clock.* If we add 1 m to the clock and subtract 1 m from all ambiguities, the phase equations do not
   change. Only the code determines the level, to some decimetres. This is a rank defect in the phase part
   ([chapter 4](04-least-squares.md)), which the code and a weak a priori information resolve.

Both disappear in the difference of two satellites, $A^s_j-A^p_j=\lambda_j(\Delta N^s_j-\Delta N^p_j)$. So the filter works with the
convenient unknowns, and when it comes to the integers we form

```math
a_{sp}=\frac{A^s_j-A^p_j}{\lambda_j},\qquad \mathbf Q_{\hat a}=\mathbf C\,\mathbf Q_{\hat x}\,\mathbf C^\top, \tag{18.10}
```

where the rows of $\mathbf C$ contain $1/\lambda_j$ and $-1/\lambda_j$. The integers found are returned to the filter state with the
conditioning (17.11).

Differences are allowed only within a *group* of satellites whose receiver biases are the same: the same constellation, the same frequency,
the same pair of signals in both receivers. If some satellites are tracked with `L2W` at both ends and others with `L2X` at the rover and
`L2W` at the base, these are two groups with one reference each. A group with one satellite yields no integer at all. (GLONASS, where every
satellite has its own wavelength, needs the additional care of [chapter 20](20-glonass.md).)

## 18.6 One epoch is enough: a simulation

We now put everything together. Two receivers 280 m apart observe eight satellites on two frequencies, for one epoch. Clocks, receiver
biases and ambiguities are drawn at random, code and phase get their usual noise. First we solve with double differences and two different
reference satellites.

```python
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate, lambda_search

lam = C / np.array([1575.42e6, 1227.60e6])
az = np.radians([20, 75, 130, 185, 230, 290, 330, 60])
el = np.radians([35, 62, 25, 48, 15, 70, 30, 12])
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
baseline = np.array([120.0, -250.0, 30.0])                            # rover minus base: east, north, up [m]
s_code, s_phase = 0.3, 0.003                                          # one observation at the zenith [m]
var = 2.0 * (1.0 + 1.0 / u[:, 2] ** 2)                                # single difference: this times sigma squared

rng = np.random.default_rng(12)
n_sd = rng.integers(-10 ** 6, 10 ** 6, size=(8, 2))                   # single-difference ambiguities, true values
common = -u @ baseline + C * 2.7e-4                                   # geometry and difference of the receiver clocks
noise = rng.normal(size=(8, 4)) * np.sqrt(var)[:, None]
code = common[:, None] + [3.1, -1.7] + s_code * noise[:, :2]          # with receiver code biases
phase = common[:, None] + [0.071, 0.038] + lam * n_sd + s_phase * noise[:, 2:]      # and phase biases


def fix(x, Q, C_, position=slice(0, 3)):
    """Fixed position from the float solution; the rows of C_ form the integer combinations."""
    a, Qa = C_ @ x, C_ @ Q @ C_.T
    z, dist = lambda_search(a, Qa)
    return x[position] - Q[position] @ C_.T @ np.linalg.solve(Qa, a - z[0]), z[0], dist[1] / dist[0]


def double_differences(ref):
    D = np.delete(np.eye(8), ref, axis=0)
    D[:, ref] = -1.0
    y = np.vstack([D @ code, D @ phase]).T.reshape(2, 2, 7).transpose(1, 0, 2).ravel()   # P1, P2, L1, L2
    A = np.hstack([np.vstack([-D @ u] * 4), np.vstack([np.zeros((14, 14)), np.kron(np.diag(lam), np.eye(7))])])
    W = np.kron(np.diag([s_code ** -2] * 2 + [s_phase ** -2] * 2), np.linalg.inv(D @ np.diag(var) @ D.T))
    Q = np.linalg.inv(A.T @ W @ A)
    x = Q @ A.T @ W @ y
    return x, fix(x, Q, np.hstack([np.zeros((14, 3)), np.eye(14)])), (D @ n_sd).T.ravel()


for ref in (0, 7):
    x, (fixed, z, ratio), truth = double_differences(ref)
    print(f"reference satellite {ref + 1}: float error {(x[:3] - baseline).round(2)} m,"
          f" fixed error {(1000 * (fixed - baseline)).round(1)} mm, ratio {ratio:.1f}, integers right: {np.array_equal(z, truth)}")
print("float minus true L1 ambiguities, reference 8:", (x[3:10] - truth[:7]).round(1))
```

```text
reference satellite 1: float error [-0.53  0.33  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9, integers right: True
reference satellite 8: float error [-0.53  0.33  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9, integers right: True
float minus true L1 ambiguities, reference 8: [ 2.9  2.  -0.9  1.7  2.5  4.4  4.7]
```

The float ambiguities are wrong by up to five cycles, and still integer least squares finds all 14 of them. The error of the position falls
from 0.8 m to 7 mm. The choice of the reference satellite changes nothing, as predicted. Now the same data with single differences, clocks
and weak a priori information, the way a filter does it.

```python
y = np.concatenate([code.T.ravel(), phase.T.ravel()])
clock_columns = np.vstack([np.kron(np.eye(2), np.ones((8, 1)))] * 2)            # one clock per frequency
A = np.hstack([np.vstack([-u] * 4), clock_columns, np.vstack([np.zeros((16, 16)), np.eye(16)])])
W = np.diag(1.0 / np.concatenate([np.tile(var, 2) * s_code ** 2, np.tile(var, 2) * s_phase ** 2]))
level = np.median(code, axis=0)                                                  # clocks and ambiguities from the code
x0 = np.concatenate([np.zeros(3), level, (phase - level).T.ravel()])
prior = np.diag(1.0 / np.array([1000.0] * 5 + [300.0] * 16) ** 2)
Q = np.linalg.inv(A.T @ W @ A + prior)
x = x0 + Q @ A.T @ W @ (y - A @ x0)

pairs = np.kron(np.diag(1.0 / lam), np.hstack([-np.ones((7, 1)), np.eye(7)]))    # equation (18.10)
fixed, z, ratio = fix(x, Q, np.hstack([np.zeros((14, 5)), pairs]))
print(f"float error {(x[:3] - baseline).round(2)} m, fixed error {(1000 * (fixed - baseline)).round(1)} mm, ratio {ratio:.1f}")
levels = fix(x, Q, np.hstack([np.zeros((14, 5)), pairs]), slice(5, 13))[0]                   # fixed L1 ambiguities [m]
print("fixed single-difference ambiguities on L1, fractional part:", ((levels / lam[0]) % 1).round(2))
print("the same integers as before:", np.array_equal(z, double_differences(0)[2]))
```

```text
float error [-0.53  0.34  0.46] m, fixed error [-6.7 -2.5 -1.1] mm, ratio 4.9
fixed single-difference ambiguities on L1, fractional part: [0.55 0.55 0.55 0.55 0.55 0.55 0.55 0.55]
the same integers as before: True
```

The same position, the same ratio, the same integers. This is what we wanted to show: differencing is a question of convenience and not of
accuracy. The line of the fractional parts illustrates the two peculiarities. After the integers have been used, the eight single-difference
ambiguities are still not integers, but they all have the *same* fractional part. It contains the receiver bias and the error of the clock.

How strong is one epoch? The success rate of [chapter 17](17-integer-ambiguities.md) answers without data: 99 % with eight satellites and
two frequencies, but only 10 % with one frequency, for the noise that we assume. The second frequency is worth so much because it brings a
second, independent integer for the same distance: a wrong position would have to fit whole numbers of 19.0 cm *and* of 24.4 cm waves at the
same time. With one frequency one needs more satellites, a better code, or some minutes.

## 18.7 The same with real data

The repository contains three hours of observations of two permanent stations in Zimmerwald, Switzerland: ZIMM (base) and ZIM2 (rover), 18.8
m apart, GPS only. The coordinates of both are known from the daily solution of the analysis centre CODE. We process **every epoch on its
own**, with broadcast orbits, without any correction of the atmosphere or the antennas.

Compared with the simulation there is one new step: the distances must be calculated from the positions of the satellites at the times of
*emission*. The time of emission is the time of reception minus the travel time, and the pseudorange contains both, including the error of
the receiver clock ([chapter 13](13-single-point-positioning.md)). It is done separately for the two receivers. Section 18.10 explains why
this is important.

```python
from pygnsslab import io
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals

rover_obs = io.read_rinex_obs("tests/data/ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz")
base_obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
ephemeris = BroadcastEphemeris(io.read_rinex_nav("tests/data/brdc1000.24n.gz"))
x_base = np.array([4331296.7974, 567556.2244, 4633134.1571])                     # known coordinates [m]
x_known = np.array([4331299.6073, 567537.6690, 4633133.9367])                    # of the rover, for comparison only
rov, bas = (select_signals(o, "G", ("1", "2"), require_phase=True) for o in (rover_obs, base_obs))
both = [s for s in rov.sats if s in bas.sats]
ir, ib = ([list(o.sats).index(s) for s in both] for o in (rov, bas))


def calculated(x, sats, t, code):
    """Distance minus satellite clock [m], and unit vectors, for one receiver."""
    _, clock = ephemeris.state(sats, t, -code / C)
    s, clock = ephemeris.state(sats, t, -code / C - clock)                       # time of emission
    turn = OMEGA * np.linalg.norm(s - x, axis=1) / C                             # rotation of the Earth meanwhile
    s = np.stack([s[:, 0] * np.cos(turn) + s[:, 1] * np.sin(turn),
                  s[:, 1] * np.cos(turn) - s[:, 0] * np.sin(turn), s[:, 2]], axis=1)
    rho = np.linalg.norm(s - x, axis=1)
    return rho - C * clock, (s - x) / rho[:, None]


def one_epoch(k):
    """Float position, fixed position and ratio of one epoch."""
    t = rover_obs.epochs[k]
    single = np.hstack([rov.code[k, ir] - bas.code[k, ib], rov.phase[k, ir] - bas.phase[k, ib]])      # P1 P2 L1 L2
    good = np.isfinite(single).all(axis=1)
    single, sats = single[good], np.array(both)[good]
    at_base, u = calculated(x_base, sats, t, bas.code[k, ib][good, 0])
    sin_e = u @ x_base / np.linalg.norm(x_base)
    keep = sin_e > np.sin(np.radians(10.0))
    n, ref = keep.sum(), np.argmax(sin_e[keep])                                  # reference: the highest satellite
    D = np.delete(np.eye(n), ref, axis=0)
    D[:, ref] = -1.0
    V = np.linalg.inv(D @ np.diag(2.0 * (1.0 + 1.0 / sin_e[keep] ** 2)) @ D.T)
    W = np.kron(np.diag([s_code ** -2] * 2 + [s_phase ** -2] * 2), V)
    Aa = np.vstack([np.zeros((2 * n - 2, 2 * n - 2)), np.kron(np.diag(lam), np.eye(n - 1))])
    x = x_base.copy()                                                            # start at the base
    for _ in range(3):
        at_rover, u = calculated(x, sats, t, rov.code[k, ir][good, 0])
        y = (D @ (single - (at_rover - at_base)[:, None])[keep]).T.ravel()       # observed minus calculated
        A = np.hstack([np.vstack([-D @ u[keep]] * 4), Aa])
        Q = np.linalg.inv(A.T @ W @ A)
        est = Q @ A.T @ W @ y
        x = x + est[:3]
    correction, _, ratio = fix(np.concatenate([np.zeros(3), est[3:]]), Q, np.hstack([np.zeros((2 * n - 2, 3)), np.eye(2 * n - 2)]))
    return x, x + correction, ratio


results = [one_epoch(k) for k in range(rover_obs.n_epochs)]
lat, lon, _ = (float(v) for v in ecef_to_geodetic(x_known))
error = lambda i: 1000 * ecef_to_enu(np.array([r[i] for r in results]) - x_known, lat, lon)
ratios = np.array([r[2] for r in results])
print(f"{len(results)} epochs, ratio: smallest {ratios.min():.1f}, median {np.median(ratios):.0f}")
print("float, RMS east, north, up     [mm]:", np.sqrt((error(0) ** 2).mean(axis=0)).round(0))
print("fixed, RMS east, north, up     [mm]:", np.sqrt((error(1) ** 2).mean(axis=0)).round(1))
print("fixed, mean of all epochs      [mm]:", error(1).mean(axis=0).round(1))
print("fixed, largest single error    [mm]:", np.abs(error(1)).max(axis=0).round(1))
```

```text
360 epochs, ratio: smallest 13.5, median 44
float, RMS east, north, up     [mm]: [137. 196. 376.]
fixed, RMS east, north, up     [mm]: [1.5 1.8 4.2]
fixed, mean of all epochs      [mm]: [0.2 0.5 0.1]
fixed, largest single error    [mm]: [ 5.2  5.4 12.3]
```

All 360 epochs are fixed, each one from nothing but its own observations of 8 to 10 satellites, and not one with wrong integers. The float
positions scatter by decimetres, the fixed ones by 1.5 mm, 1.8 mm and 4 mm. The factor of 100 of [chapter 17](17-integer-ambiguities.md) is
not only theory. The scatter is even two to three times smaller than the formal values of the simulation: these are good antennas on an open site, and our 0.3 m and
3 mm were cautious. The two antennas are of different types; neglecting this costs less than a millimetre here, but one cannot rely on it
(section 18.12).

![Float and fixed positions of 360 single epochs of a real baseline](figures/ch18-real-rtk.svg)

*Measured: 360 independent single-epoch solutions of the baseline ZIMM - ZIM2, difference to the known position. Left the float, right the
fixed solutions. The scale of the right picture is a hundred times larger.*

The complete engine of pygnsslab gives practically the same numbers for this file:

```python
from pygnsslab.positioning.relative import RelativeConfig, relative

solution = relative(rover_obs, base_obs, ephemeris, x_base, None, RelativeConfig(mode="kinematic", code_sigma=0.3))
difference = ecef_to_enu(solution.xyz - x_known, lat, lon) * 1000
print("pygnsslab, RMS east, north, up [mm]:", np.sqrt((difference ** 2).mean(axis=0)).round(1),
      " fixed:", f"{solution.extra['fixed'].mean():.0%}")
```

```text
pygnsslab, RMS east, north, up [mm]: [1.5 1.8 4.2]  fixed: 100%
```

## 18.8 The filter, static and kinematic

For longer sessions and longer baselines the epochs are connected in a filter. The state contains:

| state | how it changes | why |
|---|---|---|
| position of the rover | static: constant. Kinematic: new at every epoch, or a random walk | a moving antenna can be anywhere |
| clock difference, per constellation and frequency | new at every epoch | quartz clocks jump; contains the code biases of the receivers |
| relative zenith wet delay | random walk, 0.1 mm per $\sqrt{\text{s}}$ | changes slowly |
| ionospheric delay per satellite, rover minus base | Gauss-Markov process | next section |
| ambiguity per satellite and frequency | constant, new after a cycle slip | contains the phase biases of the receivers |

The delays of the last three rows connect the epochs, even if the position is new every time. A moving receiver therefore also profits from
a long observation: its ambiguities become known better and better, and with them every single position.

At every epoch the float state is converted to a fixed one with (18.10) and (17.11). The filter itself continues with the float state. If
the integers are wrong at one epoch, the next epochs are not affected. The price is that a found integer is not used as a hard fact later
on; it has to be confirmed again at each epoch, which is fast.

**Static sessions.** For a receiver at rest the ambiguities of satellites that have already set still contain information on the position.
If they are kept as constants in the filter, *all* ambiguities of the session can be fixed together at the end. This gives the best final
position.

## 18.9 Longer baselines: the weighted ionosphere

Over 100 m we can forget the ionosphere. Over 500 km we must eliminate it. What do we do over 10 km? Neither extreme is good. If we neglect
it, the errors of some centimetres spoil the integers. If we eliminate it with the ionosphere-free combination, we throw away the knowledge
that the difference between the two stations is *small*, and pay with three times the noise and a loss of the quick integers.

The way out is to use exactly what we know. The difference $\Delta I$ is an unknown, and we add an observation for it ([Schaffrin and Bock,
1988][schaffrin-bock-1988]):

```math
0=\Delta I^s+\varepsilon_I,\qquad \sigma_I=k\,b, \tag{18.11}
```

with the length $b$ and a constant $k$ of a few millimetres per kilometre. The value zero is our best guess; the standard deviation tells
how good it is.

**What this does to the phases.** Take one satellite whose integers are known. Two phases give $L_1=g-I$ and $L_2=g-\mu I$, where $g$ is the
geometric part, which we want, and $\mu=\mu_2=1.647$ for GPS. If $I$ is treated as an additional error with $\sigma_I$, the covariance
matrix of the two phases is

```math
\mathbf R=\sigma_L^2\,\mathbf I+\sigma_I^2\,\mathbf m\mathbf m^\top,\qquad \mathbf m=\begin{pmatrix}1\\\mu\end{pmatrix}. \tag{18.12}
```

Its inverse follows from the matrix inversion lemma of chapter 4. The information on $g$ is $\mathbf 1^\top\mathbf R^{-1}\mathbf 1$, and we
get

```math
\frac{1}{\sigma_g^2}=\frac{1}{\sigma_L^2}\left[2-\frac{\sigma_I^2(1+\mu)^2}{\sigma_L^2+\sigma_I^2(1+\mu^2)}\right]. \tag{18.13}
```

The two limits are familiar. For $\sigma_I\to0$ we have $\sigma_g=\sigma_L/\sqrt2$: the mean of two phases. For $\sigma_I\to\infty$

```math
\sigma_g=\sigma_L\,\frac{\sqrt{1+\mu^2}}{\mu-1}=2.98\,\sigma_L , \tag{18.14}
```

which is the noise of the ionosphere-free combination. So one model contains both cases and everything between them, and the length of the
baseline moves it from one to the other. The transition of the *position* happens where $\sigma_I$ is about as large as the noise of the
phase, some millimetres, that is within the first kilometres.

**What it does to the integers.** For them the constraint is useful much longer, as long as $\sigma_I$ is a small part of a wavelength. We
calculate the success rate of a single epoch and the precision of the fixed position with the geometry of section 18.6. The unknown delays
are eliminated by adding their variance to the covariance matrix, as in (18.12).

```python
D = np.hstack([-np.ones((7, 1)), np.eye(7)])
A = np.hstack([np.vstack([-D @ u] * 4), np.vstack([np.zeros((14, 14)), np.kron(np.diag(lam), np.eye(7))])])
white = np.kron(np.diag([s_code ** 2] * 2 + [s_phase ** 2] * 2), D @ np.diag(var) @ D.T)
mu = (lam / lam[0]) ** 2
m = np.concatenate([mu, -mu])                                           # code +, phase -
print("sigma_I [mm]  success rate  fixed position, sigma E N U [mm]")
for sigma_i in (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 100.0):
    R = white + sigma_i ** 2 * np.kron(np.outer(m, m), D @ D.T)
    Q = np.linalg.inv(A.T @ np.linalg.inv(R) @ A)
    Q_fixed = Q[:3, :3] - Q[:3, 3:] @ np.linalg.solve(Q[3:, 3:], Q[3:, :3])
    print(f"{1000 * sigma_i:9.0f} {bootstrap_success_rate(Q[3:, 3:]):13.4f}     ", (1000 * np.sqrt(np.diag(Q_fixed))).round(1))
```

```text
sigma_I [mm]  success rate  fixed position, sigma E N U [mm]
        0        0.9907      [ 5.3  4.2 10.3]
        1        0.9907      [ 5.4  4.3 10.5]
        3        0.9846      [ 6.2  5.  12.1]
       10        0.9017      [10.3  8.8 20.6]
       30        0.3715      [17.6 14.7 35. ]
      100        0.0078      [21.6 17.3 42.1]
   100000        0.0000      [22.2 17.7 43.1]
```

With 3 mm per km the third line belongs to a baseline of 1 km, the fourth to 3 km and the fifth to 10 km. A single epoch is enough for the
first kilometres. At 10 km it fixes the integers in one case of three, at 30 km practically never. There the filter has to collect data,
until the change of the geometry separates the ambiguities from the delays.

**The delay in time.** From epoch to epoch the delay changes slowly. In the filter it is a Gauss-Markov process
([chapter 5](05-kalman-filter.md)) with the correlation time $\tau$:

```math
\Delta I_k=\varphi\,\Delta I_{k-1}+w,\qquad \varphi=e^{-\Delta t/\tau},\qquad \mathrm{Var}(w)=(1-\varphi^2)\,(k\,b)^2 . \tag{18.15}
```

It wanders, but it is always pulled back towards zero, and its variance stays $(kb)^2$. A random walk would forget the constraint after some
minutes. When a rover approaches the base, $b$ becomes smaller, the variance shrinks, and the integers become easier to find. The length to
be used is the current one, not the mean of the session.

The figure shows how long it takes. It is calculated from covariances alone, with the noise of this chapter.

![Time until the ambiguities can be fixed over the length of the baseline](figures/ch18-time-to-fix.svg)

*Simulation: time until the bootstrapped success rate of all ambiguities reaches 99.9 % for a moving rover (30 s interval, correlation time
of the ionosphere 300 s, relative zenith delay estimated, median of seven start times). Solid lines: $k$ = 3 mm/km, dashed: 1 mm/km.*

Up to a few kilometres the integers are there within a minute with two constellations, and within some minutes with GPS alone. (With the
weaker demand of 99 % one epoch is often enough, as the table shows.) Then the time grows quickly, and for long baselines it approaches the value of a
model without any knowledge of the ionosphere. From there on the length does not matter any more, and the baseline behaves like PPP. More
satellites shorten the time more than anything else. And the constant $k$ is worth a thought: with $k=1$ mm/km the fix comes much sooner,
but if the ionosphere is restless, the model promises too much, and wrong integers are the result.

**How large is $k$ today?** The base station can measure it before any integer is known. The line of sight to a satellite pierces the
ionosphere, thought of as a thin layer at 450 km, at a point that moves with the satellite, typically at 50 to 200 m/s. After some minutes this
point is 20 km away. How much the delay has changed on this way follows from the phases of two frequencies to some millimetres, and the unknown
ambiguities cancel, because they are the same at both epochs:

```math
\Delta I=\frac{\Delta(L_1-L_2)}{f_1^2/f_2^2-1},\qquad k\approx\mathrm{RMS}\left(\frac{\Delta I'}{s}\right),
```

where $s$ is the way of the point. The prime means that three things have been removed before: the change with the elevation, a plane, and the change of the
whole layer with time. They follow from a smooth ionosphere and do not disturb a short baseline much. What is left differs from satellite to satellite.

This is an estimate, not a measurement of the baseline itself. The delay also changes with time while the point moves, and the phase noise of some
millimetres over 20 km looks like some tenths of mm/km. Six baselines of 5 to 25 km on three days show how good it is. The size found later with fixed integers was 1.3 times the
estimate in the median, and between 0.4 and 2.4 times in 80 % of the hours. That is not precise, but it tells the calm place from the dangerous one: in Germany and Italy the estimate was
mostly below 1 mm/km on quiet days and 1 to 3 mm/km in the geomagnetic storm of 11 May 2024. At Kiruna in the north of Sweden, below the aurora, it was 5 to 20 mm/km in the storm. A fixed $k=3$ mm/km is too
large for the first case and too small for the last one.

Once integers are fixed, the delays of the satellites are known to millimetres. Then their size can be learned from them directly, and $k$ can be reduced further.

**Troposphere.** Beyond some kilometres, or with a height difference of some hundred metres, one relative zenith wet delay is estimated for
the whole baseline. Both stations see the satellites at nearly the same elevations, so only the *difference* of their zenith delays can be
determined. Over hundreds of kilometres the elevations begin to differ, and the two delays can be separated.

An unknown that is estimated needs a value for "unknown". How different are the zenith delays of neighbours, after a model has been subtracted from both? The
network solutions of the IGS analysis centres answer this. In the troposphere of CODE on eight days of 2024 and 2025 the difference was 3 mm (RMS) below 1 km, 5 mm at 1 to
5 km, 5 to 8 mm at 5 to 15 km and 10 to 21 mm at 15 to 30 km.

It is tempting to play safe and to start with 10 cm. But an unknown with too much freedom is not safe, it is harmful. The error of the zenith delay and the height look nearly the
same to the satellites (section 18.4), and the float ambiguities follow both. On a drive through Warsaw, up to 14 km from the base station, 37 % of the epochs were fixed with a start value of 10 cm,
and 66 % with 13 mm, the value for this distance. Nothing else was changed.

**Where it ends.** Beyond some tens of kilometres a single baseline loses its advantage of speed. The options are a network of reference
stations ([chapter 21](21-network-rtk.md)) or PPP.

## 18.10 The two receivers do not measure at the same time

The difference of two observations makes sense only if both belong to the same moment. How exactly "the same"? The answer needs one number:
the speed at which the distance to a satellite changes.

**The range rate.** Let the satellite move with the speed $v$ on a circle of radius $a$. The distance changes by the component of the
velocity along the line of sight. The velocity is perpendicular to the radius, so this component is $v\sin\eta$ at most, where $\eta$ is the
angle at the satellite between the receiver and the centre of the Earth. For a receiver on the Earth $\sin\eta\le R/a$, which is reached at
the horizon:

```math
|\dot\rho|\le v\,\frac{R}{a}=3874\,\frac{6371}{26\,560}=929\ \text{m/s}. \tag{18.16}
```

The rotation of the Earth carries the receiver along with the satellite and takes away a part. In practice one finds up to 750 to 800 m/s
for GPS satellites that rise or set, and zero at the highest point of the arc.

**What if the times differ by 4 ms?** Many simple receivers do not steer their clocks. Their files contain times such as 10:00:00.996, while
the base station gives 10:00:01.000. In 4 ms the distance to a satellite changes by up to

```math
800\ \text{m/s}\times0.004\ \text{s}=3.2\ \text{m}, \tag{18.17}
```

a different amount for every satellite, positive for the setting and negative for the rising ones. It does not cancel in any difference.
Whoever simply subtracts the two observations and uses one satellite position for both gets errors of metres, sixteen wavelengths. To keep
the error below 1 mm, the times have to be known to about one microsecond.

Fortunately this is easy, because the code tells the time. The distances to the two receivers are calculated with the satellite positions at
*their own* times of emission,

```math
t^s=t_{\mathrm{tag}}-\frac{P}{c}-dt^s, \tag{18.18}
```

where $t_{\mathrm{tag}}$ is the time written in the file. If the receiver clock is ahead by $dt_r$, the time tag is too large by $dt_r$, and
the pseudorange is too long by $c$ times $dt_r$. In (18.18) both cancel. The time of emission is right to some nanoseconds, no matter how
wrong the clock is.

**Aligning the epochs.** The same formula shows how to move an observation to another time tag. We change $t_{\mathrm{tag}}$ to
$t_{\mathrm{tag}}-\delta$ and correct code and phase at the same time:

```math
t_{\mathrm{tag}}'=t_{\mathrm{tag}}-\delta,\qquad P'=P-c\,\delta,\qquad \phi_j'=\phi_j-f_j\,\delta . \tag{18.19}
```

The time of emission (18.18) stays the same. Nothing has been measured anew and nothing interpolated. We have only described the same
measurement with a clock that is wrong by another amount, $dt_r'=dt_r-\delta$. A tag of 10:00:00.996 becomes 10:00:01.000 with
$\delta=-0.004$ s, and now the epoch has a partner in the file of the base.

What this does *not* do: it does not move the antenna. The measurement took place 4 ms earlier than the new tag says. A car at 20 m/s has
moved by 8 cm in this time, and the position belongs to the real moment of the measurement. The satellites have moved too, but this is taken
into account by (18.18). The clock and the atmosphere of the base refer to a moment 4 ms later, which does not matter. For larger
differences it does: an offset of half a second means that the two receivers really measured at different times. Then one has to
*interpolate* the base observations, and that is no longer exact. Differences above some 50 ms should not be repaired by relabelling.

**A base station that measures less often.** A receiver in a car records five epochs per second, the base station one, or one every 30 seconds. To
interpolate the phase itself would be hopeless: it changes by hundreds of metres per second, and not linearly. But the base station is at rest at a known place, so
most of this change can be calculated. What remains of its observation after the distance, the satellite clock and the troposphere have been subtracted is small and
changes slowly. This remainder is interpolated, and then the distance, clock and troposphere of the wanted moment are added again. Tested with a station that really recorded every second and was thinned: if it
records every 5 s, the calculated phases are wrong by 1 to 3 mm, if every 30 s, by 4 to 5 mm. In real time the next epoch of the base station is not known yet. Keeping the last remainder costs 3 to 6 mm after at most 5 s, and 12
to 30 mm after at most 30 s.

Two traps: all calculations between two epochs must use the same navigation message, because a new one changes orbit and clock by decimetres. And a cycle slip of
the base station must be found before the interpolation, which would hide it in many small steps.

## 18.11 A rover that moves

**The weight of the code.** On an open field the code has errors of some decimetres that change quickly. In a city the reflections from
walls are stronger, they last for many seconds, and sometimes the direct signal is missing completely. If the filter still assumes 0.3 m of
independent noise, the float solution becomes over-confident, and wrong integers pass the ratio test. This is the mechanism of
[section 17.10](17-integer-ambiguities.md). Measured with pygnsslab in a car drive: with 0.3 m, 91 of 600 epochs in a period of ten minutes
were fixed to wrong integers; with 1 m there were 4. The larger value makes the first fix later. That is the price of a realistic model.

**More epochs are not more information.** A Kalman filter assumes that the errors of one epoch know nothing of those of the epoch before. A reflection from
a wall does not vanish within a second. On a drive through Austin the errors of the code had a correlation of 0.92 after one second and still 0.62 after five. The filter counts the same error five times and
believes it five times as firmly. The consequence is strange at first sight: with one epoch in five the fixed share *rose* from 61 to 67 %. Instead of throwing data away one can
let all epochs within the correlation time $\tau_e$ share the weight of one, that is multiply their variances by $\tau_e/\Delta t$ if the interval $\Delta t$ is shorter. With 5 s for code and phase 71 % were
fixed. The test for outliers must keep the variance of a single epoch: an error of one epoch does not become larger because it lasts longer.

**A car cannot jump.** So far the position was unknown again at every epoch, as if the rover could be anywhere. For a car this gives away knowledge. Its velocity changes by a few metres per
second in a second, not more. In the filter this becomes a motion model with position, velocity and acceleration as states. The acceleration is a Gauss-Markov process like the ionosphere in (18.15): random, but changing
gradually within some seconds ([Singer, 1970][singer-1970]). How well does it know the next position before any satellite has been observed?

```python
def predicted(dt, sigma_a=1.5, tau=3.0, sigma_x=0.01):
    """Standard deviation [m] of one coordinate at the next epoch, if all positions before are known to sigma_x."""
    a, e = 1 / tau, np.exp(-dt / tau)
    Phi = np.array([[1, dt, (a * dt - 1 + e) / a ** 2], [0, 1, (1 - e) / a], [0, 0, e]])
    s = (np.arange(1000) + 0.5) / 1000 * dt                                  # noise that enters s seconds before the end
    G = np.stack([(a * s - 1 + np.exp(-a * s)) / a ** 2, (1 - np.exp(-a * s)) / a, np.exp(-a * s)])
    Q = 2 * a * sigma_a ** 2 * (G @ G.T) * dt / 1000
    P = np.diag([100.0, 100.0, sigma_a ** 2])
    for _ in range(300):
        P = Phi @ P @ Phi.T + Q
        ahead = np.sqrt(P[0, 0])
        P = P - np.outer(P[:, 0], P[0]) / (P[0, 0] + sigma_x ** 2)
    return ahead


for dt in (0.1, 0.2, 1.0, 5.0):
    print(f"next epoch after {dt:.1f} s: position known to {100 * predicted(dt):6.1f} cm")
```

```text
next epoch after 0.1 s: position known to    1.8 cm
next epoch after 0.2 s: position known to    3.4 cm
next epoch after 1.0 s: position known to   70.1 cm
next epoch after 5.0 s: position known to 2288.1 cm
```

The interval decides everything. With five epochs per second the prediction is much better than the wavelength of 19 cm. If a bridge interrupts all signals for a moment, the integers are found again at the first epoch behind it, and
a cycle slip or a reflected code betrays itself. With one epoch per second the prediction is worse than the code of a good receiver in the open, but in a street canyon it still helps. With 30 s it is useless. An
inertial sensor ([chapter 25](25-inertial-sensors.md)) does the same without this limit, because it measures the acceleration instead of guessing it.

**Going on with the integers.** The integers of an epoch can be used for this epoch only, and the filter keeps its float ambiguities. Or the filter takes them over, so that from then on it knows the ambiguities to
some millimetres ("fix and hold"). Then single bad epochs do no harm: the phases that remain are precise distances at once. The danger is plain. Wrong integers are taken over as well, and the filter believes them. Two precautions
help. The integers must have been accepted without interruption for some time, and a little noise is added to them at every epoch, so that the filter can leave them again. On the drive through Austin a waiting time of 5 s raised the number of wrong
epochs from 3 to 16 of 496. With 30 s there were 3 as before, and 76 instead of 73 % were fixed.

**Smoothing.** After the drive one can run through the data backwards as well ([chapter 5](05-kalman-filter.md)). In a forward filter an
ambiguity that is resolved after two minutes helps only from then on. In the smoothed states it is known from the beginning of the arc, and
the epochs before can be fixed too. So the integers are resolved again from the smoothed state of every epoch. Measured with pygnsslab: four
stations of known position, processed as if they moved, 23 to 71 km from the base, in windows of two hours.

| | all epochs, RMS east / north / up [mm] | epochs fixed | fixed epochs, RMS east / north / up [mm] |
|---|---:|---:|---:|
| filter | 25.5 / 20.6 / 57.3 | 87.8 % | 4.3 / 5.7 / 15.1 |
| smoothed | 4.2 / 5.7 / 13.6 | 100.0 % | 4.2 / 5.7 / 13.6 |

The fixed epochs themselves hardly become better. The gain is that the first minutes, and the minutes after each interruption, become as
good as the rest. In a car drive through a city the share of fixed epochs rose from 34 to 46 %, but the share of fixed epochs that differ by
more than 5 cm from another program rose as well, from 1.2 to 3.0 %. The smoother carries the ambiguities also into places where the data
are bad.

**A fixed solution is not always a position.** Known integers turn phases into precise distances. They do not replace satellites. Three
coordinates need at least three double differences. With one constellation this means four satellites. With two constellations, each of
which has its own clock difference, two satellites of each give only one difference each, and four satellites are not enough.

```python
def position_sigma(sats, systems):
    """3-D standard deviation [m] of one epoch with known integers; one clock difference per constellation."""
    clocks = np.array([[float(s == g) for g in sorted(set(systems))] for s in systems])
    H = np.hstack([-u[sats], clocks])
    if np.linalg.matrix_rank(H) < H.shape[1]:
        return np.inf
    N = H.T @ np.diag(1.0 / (var[sats] * s_phase ** 2 / 2.0)) @ H             # two frequencies
    return np.sqrt(np.trace(np.linalg.inv(N)[:3, :3]))


for text, sats, systems in (("8 satellites, 1 constellation ", range(8), "GGGGGGGG"), ("4 satellites, 1 constellation ", [0, 1, 3, 5], "GGGG"),
                            ("5 satellites, 2 constellations", [0, 1, 3, 5, 2], "GGGEE"), ("4 satellites, 2 constellations", [0, 1, 3, 5], "GGEE")):
    print(f"{text}: {position_sigma(list(sats), systems):.3f} m")
```

```text
8 satellites, 1 constellation : 0.012 m
4 satellites, 1 constellation : 0.022 m
5 satellites, 2 constellations: 0.020 m
4 satellites, 2 constellations: inf m
```

With smoothing this is a real trap: the integers of an arc are known from later epochs, also at the exit of a tunnel where only four
satellites are tracked. In the car drive such epochs were 17 m off: the integers were known, the status was "fixed", and the position was
not determined. The remedy is a limit for the standard deviation of the position itself, for example 10 cm.

## 18.12 Antennas, receivers, tides

**Antennas.** The electrical centre of an antenna is not a point, and its position differs between L1 and L2 and with the direction of the
satellite ([chapter 11](11-antennas.md)). If both stations use the same type and point to the same direction, the effect cancels over short
distances. With different types it does not cancel, no matter how short the baseline is, and it falls mostly into the height, where errors
of a centimetre or more are possible. So the calibrations have to be applied at both ends. And the antenna heights above the marks must be
right at both ends. This is the most frequent gross error in practice, and no statistical test finds it in a single baseline.

**Receivers of different makes.** Their biases differ, but they are common to all satellites of a group and vanish in the double difference.
This holds for the constellations with code division. For GLONASS the biases depend on the frequency of the satellite
([chapter 20](20-glonass.md)).

**Solid Earth tides.** The ground rises and falls by up to 20 or 30 cm, but at neighbouring points almost equally. How much is left? The
tide of one body has the form $u=H(\frac32\cos^2\psi-\frac12)$, where $\psi$ is the angle between the station and the point below the Moon
([chapter 12](12-tides.md)). Its slope is

```math
\left|\frac{1}{R}\frac{du}{d\psi}\right|=\frac{3H}{2R}\,|\sin2\psi|\le\frac{3H}{2R}. \tag{18.20}
```

With $H=0.22$ m for the Moon this is $5\times10^{-8}$, with the Sun up to $7.5\times10^{-8}$: 1.5 mm over 20 km, 7 mm over 100 km. Below
some 10 km the tides can be ignored; beyond, the correction has to be applied at both stations.

**Phase wind-up** cancels between two receivers with parallel antennas. If the rover's antenna turns about its vertical axis, all its phases
change by the same angle, and this goes into the clock. On long baselines the antennas are not parallel, because the Earth is curved ([Wu et al., 1993][wu-1993]). The
rest is small: the formulas of [chapter 11](11-antennas.md) give some tenths of a millimetre on L1 for 100 km and up to 3 mm for 1000 km, after
the part that is common to all satellites has gone into the clock.

## 18.13 What accuracy to expect

Measured with pygnsslab: pairs of stations with known coordinates, 24 hours, broadcast orbits, near the solar maximum. *Static* is one
position from the whole day, *kinematic* the RMS of the epochs, which are treated as if the antenna moved.

| length | static, difference east / north / up [mm] | kinematic, RMS east / north / up [mm] | epochs fixed |
|---:|---:|---:|---:|
| 1.6 m | 0.4 / 1.0 / -1.5 | 1.3 / 1.8 / 3.3 | 100 % |
| 18.8 m (GPS only) | 0.2 / 0.5 / 1.5 | 1.7 / 2.2 / 4.2 | 100 % |
| 84 m (two antenna types) | -1.9 / -1.1 / -7.9 | 2.1 / 2.2 / 8.8 | 100 % |
| 142 m | 2.8 / 2.5 / 1.5 | 3.1 / 2.8 / 3.2 | 100 % |
| 2.1 km | 4.2 / 1.8 / -6.2 | 8.6 / 6.0 / 18.2 | 100 % |
| 4.5 km | -1.3 / -0.6 / -1.8 | 4.9 / 6.4 / 15.1 | 99.7 % |
| 9.6 km | -0.2 / -1.0 / -6.1 | 5.0 / 5.7 / 14.5 | 99.7 % |
| 42.1 km (GPS only) | -1.5 / 1.9 / -0.9 | 6.6 / 10.6 / 21.4 | 97 % |

The table shows what the theory predicts. Over some metres the noise and multipath of the phase set the limit, and the height is two to
three times worse than the horizontal position. From the first kilometres on the noise grows by a factor of three, because the ionosphere
has to be estimated (18.14). After that the length has little influence as long as the integers are found. The third line shows the effect
of two different antennas, in the height. When two receivers were connected to the *same* antenna (a *zero baseline*), the difference was
0.1 mm: this is the noise of the receivers alone. Everything else comes from the antennas and their surroundings.

The formal standard deviations of static baselines are too small. In a network of 30 baselines of four hours each they had to be multiplied
by 2.7 to agree with the real differences. [Chapter 22](22-network-adjustment.md) shows how to find such a factor.

## 18.14 Receivers with one frequency

Simple receivers observe L1 and E1 only. Everything in this chapter remains valid, but three things are lost with the second frequency: the
second integer for the same distance, the combination that shows cycle slips, and the possibility to measure the ionosphere.

**The integers.** Section 18.6 gave a success rate of 10 % for one epoch with eight satellites. Two things help. During $m$ epochs the
ambiguities stay the same, so the noise of the code that they inherit falls to $\sigma_P/\sqrt m$, even if the rover moves. (Reflections
last for minutes, so $m$ counts the independent epochs, not all.) And a second constellation doubles the number of observations, but not that
of the coordinates. We calculate both. For the second constellation we turn the first one by 22°.

```python
def one_frequency(constellations=1, epochs=1, sigma_i=0.0, bands=1):
    """Success rate, and formal precision [mm] of an epoch with known integers."""
    blocks, weights, n_amb = [], [], 7 * bands * constellations
    m = np.concatenate([mu[:bands], -mu[:bands]])                                # code +, phase -
    for g in range(constellations):                                              # each has its own reference satellite
        turn = np.radians(22.0 * g)
        ug = u @ np.array([[np.cos(turn), -np.sin(turn), 0], [np.sin(turn), np.cos(turn), 0], [0, 0, 1]])
        amb = np.zeros((7 * bands, n_amb))
        amb[:, 7 * bands * g:7 * bands * (g + 1)] = np.kron(np.diag(lam[:bands]), np.eye(7))
        blocks.append(np.hstack([np.vstack([-D @ ug] * 2 * bands), np.vstack([np.zeros_like(amb), amb])]))
        noise = np.diag([s_code ** 2 / epochs] * bands + [s_phase ** 2 / epochs] * bands)
        weights.append(np.linalg.inv(np.kron(noise, D @ np.diag(var) @ D.T) + sigma_i ** 2 * np.kron(np.outer(m, m), D @ D.T)))
    Q = np.linalg.inv(sum(A.T @ W @ A for A, W in zip(blocks, weights)))
    fixed = Q[:3, :3] - Q[:3, 3:] @ np.linalg.solve(Q[3:, 3:], Q[3:, :3])
    return bootstrap_success_rate(Q[3:, 3:]), 1000 * np.sqrt(np.diag(fixed))


print("success rate        epochs:     1      4     16     64")
for text, constellations in (("8 satellites ", 1), ("16 satellites", 2)):
    print(f"{text}                ", " ".join(f"{one_frequency(constellations, m)[0]:6.3f}" for m in (1, 4, 16, 64)))
```

```text
success rate        epochs:     1      4     16     64
8 satellites                   0.102  0.759  0.999  1.000
16 satellites                  0.956  1.000  1.000  1.000
```

With eight satellites it takes some ten independent epochs, with sixteen a few. This is why one frequency needs a second constellation more
than anything else. With two constellations, a simple receiver comes close to one with two frequencies and GPS alone ([Odolinski and Teunissen,
2017][odolinski-teunissen-2017], for GPS and BeiDou).

**The ionosphere.** With two frequencies the constraint $\sigma_I=kb$ was a help that is not needed in the end: for long baselines the
fixed solution becomes the ionosphere-free one (18.14). With one frequency nothing in the data separates the delay from the distance.
Known integers give $L_1=g-I$, and the constraint is all we know of $I$:

```math
\sigma_g^2=\sigma_L^2+\sigma_I^2=\sigma_L^2+(k\,b)^2 . \tag{18.21}
```

Compare this with (18.13). There the loss of precision has a limit, here it has none.

```python
print("sigma_I [mm]   one frequency: success, E N U [mm]       two frequencies: E N U [mm]")
for sigma_i in (0.0, 0.003, 0.01, 0.03, 0.1):
    (rate, one), (_, two) = one_frequency(2, 16, sigma_i), one_frequency(2, 16, sigma_i, bands=2)
    print(f"{1000 * sigma_i:9.0f} {rate:18.3f}   {one[0]:5.1f} {one[1]:5.1f} {one[2]:5.1f} {two[0]:19.1f} {two[1]:5.1f} {two[2]:5.1f}")
```

```text
sigma_I [mm]   one frequency: success, E N U [mm]       two frequencies: E N U [mm]
        0              1.000     1.3   1.1   2.6                 0.9   0.8   1.8
        3              1.000     2.1   1.8   4.2                 2.0   1.8   4.0
       10              0.998     4.9   4.7  10.4                 3.3   2.8   6.7
       30              0.276    13.7  13.4  29.1                 3.8   3.1   7.5
      100              0.000    37.8  34.8  78.3                 3.9   3.1   7.6
```

**So with one frequency "fixed" says nothing about the ionosphere.** The integers can be right, and the position is wrong by
centimetres. And there is a systematic part. Section 18.4 showed that even a uniform ionosphere shortens the baseline by 0.05 to 0.06 ppm for each
TECU, 2 cm over 10 km on a day with 40 TECU. A model that expects delays around zero cannot know this. A global map can: it does not contain the
small waves, but the electron content and its slope over hundreds of kilometres. If its difference between the two stations is subtracted, the uniform part
disappears, and the constraint can be made tighter, because it has to describe the rest only.

**Cycle slips.** The change of the phases between two epochs replaces the missing combination: without a slip the changes of all
satellites agree with one change of the clock and, if the rover moves, of three coordinates ([chapter 14](14-data-quality.md)). For
a baseline the test is applied to the single differences between the receivers. That makes it sharper than for a single receiver, since the
changes of the ionosphere and of the satellite clocks cancel.

**Measured with pygnsslab.** 15 pairs of permanent stations, 224 sessions of two hours that start without any information, L1 and E1 only,
delays from the global map, $k$ = 1.5 mm/km for the rest:

| length | static: fixed after 5 / 10 / 20 / 60 min [%] | static, after 2 hours, RMS east / north / up [mm] | as if moving, RMS of the fixed epochs [mm] |
|---|---:|---:|---:|
| up to 3 km | 94 / 96 / 99 / 100 | 2 / 7 / 8 | 3 / 8 / 11 |
| 3 to 10 km | 34 / 88 / 100 / 100 | 4 / 5 / 11 | 6 / 7 / 17 |
| 11 km | 0 / 25 / 100 / 100 | 5 / 4 / 15 | 9 / 9 / 26 |
| 19 to 24 km | 0 / 0 / 0 / 80 | 52 / 30 / 81 | 13 / 24 / 48 |

Up to ten kilometres one frequency is enough, if one can wait some minutes. (With two frequencies the static sessions end at 2 / 2 / 7 mm for 3 to 10 km and at
4 / 7 / 19 mm in the last line.) In the last line the sessions are fixed as well, but one in ten is
more than 3 cm off, at the island of Guam near the magnetic equator by decimetres. That is (18.21). Without the map the
error in east of a baseline of 22 km was 35 instead of 13 mm, about 1.5 ppm of its length.

## 18.15 Two antennas on one vehicle: heading

Put two antennas on the roof of a car, one in front and one behind. The vector between them is a baseline like any other, only that the base
moves as well. Its direction is the direction in which the car points. A compass needs the magnetic field, a course from
successive positions needs motion. Two antennas need neither ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 27).

**Where is the base?** We do not know it to better than some metres, from its code. Is this enough? Section 18.3 gave the answer: an
error $\delta$ of the base changes the vector by about $\delta b/\rho$. With an error of 5 m, a vector of 10 m and a distance of 20 000 km to the
satellites this is 2.5 micrometres. So the positions of the vehicle may be rough, and the vector is still right to millimetres. Orbits and atmosphere cancel completely.

**The angles.** With the components $E,N,U$ of the vector from the rear to the front antenna, the *heading* $\psi$, counted from north over east,
and the *pitch* $\theta$ are

```math
\psi=\mathrm{atan2}(E,N),\qquad \theta=\arcsin\frac{U}{b}. \tag{18.22}
```

A sideways error $\sigma_H$ of the vector turns it by $\sigma_H/b$, a vertical one $\sigma_U$ tilts it:

```math
\sigma_\psi=\frac{\sigma_H}{b\cos\theta},\qquad \sigma_\theta\approx\frac{\sigma_U}{b}\qquad\text{(in radians)}. \tag{18.23}
```

The error of the vector does not depend on its length. So the angles become better in proportion to the distance. With 2 mm
sideways and 4 mm in height:

```python
for b in (0.3, 1.0, 3.0, 10.0):
    print(f"{b:4.1f} m: heading {np.degrees(0.002 / b):.3f} deg, pitch {np.degrees(0.004 / b):.3f} deg")
```

```text
 0.3 m: heading 0.382 deg, pitch 0.764 deg
 1.0 m: heading 0.115 deg, pitch 0.229 deg
 3.0 m: heading 0.038 deg, pitch 0.076 deg
10.0 m: heading 0.011 deg, pitch 0.023 deg
```

One vector has two angles. The rotation *about* it, the roll of the car, does not change it. For the complete attitude one needs a third
antenna that is not on the same line.

**The two receivers do not measure at the same moment.** Section 18.10 dealt with the satellites. Now the base moves too. If the
rover measures by $\delta t$ later than the base, the vehicle has moved in between, and the vector contains this way:

```math
\mathbf b_{\text{measured}}=\mathbf b+\mathbf v\,\delta t. \tag{18.24}
```

With 4 ms, as simple receivers have it, and 20 m/s this is 8 cm. If the antennas stand one behind the other, the vector becomes longer and
the heading remains right. If they stand side by side, the heading is wrong by $\arctan(0.08/1)=4.6°$. The time difference is known from the two
receiver clocks of the code solutions, the velocity from the Doppler observations ([chapter 13](13-single-point-positioning.md)), and the term can be
taken off. An error of 0.1 m/s then leaves 0.4 mm.

**The distance is known.** One can measure the distance $\ell$ of the two antennas with a tape. This is a strong piece of information. Of all vectors
that belong to integer candidates only those are possible that end on a sphere of radius $\ell$. The search for the integers gets
an additional term. In the exact theory ([Teunissen, 2006][teunissen-2006]; [Teunissen, 2010][teunissen-2010]) it is the distance of the vector from this sphere, measured with the
covariance matrix of the vector. We use a simpler form that compares the lengths only:

```math
\min_{\mathbf z}\ (\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)+\frac{\big(|\check{\mathbf b}(\mathbf z)|-\ell\big)^2}{\sigma_\ell^2+\sigma_{\check b}^2}, \tag{18.25}
```

where $\check{\mathbf b}(\mathbf z)$ is the fixed vector that belongs to $\mathbf z$. The second term is not quadratic in $\mathbf z$, so one cannot search it directly. But one
can take the nearest candidates of the ordinary search one after the other and add it. We test it with the hardest case, one epoch, one
frequency, eight satellites:

```python
def compass(size, trials=300, candidates=300, sigma=0.005):
    """Share of right integers without and with the known distance."""
    rng = np.random.default_rng(3)
    A = np.vstack([np.hstack([-D @ u, np.zeros((7, 7))]), np.hstack([-D @ u, lam[0] * np.eye(7)])])
    V = D @ np.diag(var) @ D.T
    W = np.linalg.inv(np.block([[s_code ** 2 * V, 0 * V], [0 * V, s_phase ** 2 * V]]))
    Q = np.linalg.inv(A.T @ W @ A)
    G = Q[:3, 3:] @ np.linalg.inv(Q[3:, 3:])
    precision = np.trace(Q[:3, :3] - G @ Q[3:, :3]) / 3
    plain = known = 0
    for _ in range(trials):
        azimuth = rng.uniform(0, 2 * np.pi)
        b = size * np.array([np.sin(azimuth), np.cos(azimuth), 0.0])
        e = rng.normal(size=(8, 2)) * np.sqrt(var)[:, None] * [s_code, s_phase]
        y = np.concatenate([D @ (-u @ b + e[:, 0]), D @ (-u @ b + e[:, 1])])                     # the true integers are zero
        x = Q @ A.T @ W @ y
        z, cost = lambda_search(x[3:], Q[3:, 3:], candidates)
        vectors = x[:3] - (x[3:] - z) @ G.T
        total = cost + (np.linalg.norm(vectors, axis=1) - size) ** 2 / (sigma ** 2 + precision)
        plain += not z[0].any()
        known += not z[np.argmin(total)].any()
    return plain / trials, known / trials


for size in (0.5, 1.0, 3.0):
    without, with_length = compass(size)
    print(f"antennas {size:.1f} m apart: right integers without the distance {without:.0%}, with it {with_length:.0%}")
```

```text
antennas 0.5 m apart: right integers without the distance 12%, with it 90%
antennas 1.0 m apart: right integers without the distance 12%, with it 84%
antennas 3.0 m apart: right integers without the distance 12%, with it 76%
```

Without the distance one epoch in eight has the right integers. With it there are more than three in four. The shorter the distance, the more it
helps, because on a small sphere there is room for few vectors only.

**Measured with pygnsslab.** Neighbouring permanent stations, whose vector is known, processed as if both moved:

| pairs of permanent stations at rest, processed as if both moved | distance | heading, RMS | pitch, RMS |
|---|---:|---:|---:|
| the two shortest (used during the development) | 1.6 and 1.8 m | 0.05 to 0.06° | 0.13 to 0.16° |
| WTZA - WTZR | 3.1 m | 0.03° | 0.07° |
| GOP6 - GOPE | 4.1 m | 0.01° | 0.03° |
| DELF - DLF1 | 14.3 m | 0.004° | 0.009° |
| the worst of 14 pairs, WUH2 - WUHN | 3.9 m | 0.07° | 0.16° |

The lines with 4.1 m and 3.9 m show the influence of the site: the distances are nearly the same, the errors differ by a factor of five. With one frequency, GPS only and six satellites the ambiguities are fixed at 70 % of the epochs, the first time after 11 minutes; with the known distance of the
antennas at 91 %, from the first epoch on.

In a simulated drive with bends (15 m/s, real observations moved onto two antennas 1 m apart) the heading is good to 0.07° and the pitch to 0.15°. If one receiver measures 4 ms
later than the other and the antennas stand side by side, the heading would be 3.4° wrong; with the correction it is good to 0.08°.

Real motion: a car as moving base and a station at rest as rover, 50 minutes through a city: at all 1019 epochs with fixed ambiguities
the vector agrees with the ordinary baseline of the same data (median difference 0.04 mm, largest 8.5 mm). The station measured 0.84 ms after the car; without the
correction for this time the median difference would be 7 mm.

## 18.16 Common mistakes

* **A wrong or approximate position of the base.** The rover inherits the error completely, and the solution still says "fixed".
* **Different reference frames.** If the base has coordinates in the national system ETRS89, the rover gets them too, although the broadcast
  orbits belong to WGS 84. This is often intended, but one has to know it ([chapter 3](03-coordinates.md)).
* **Double differences with a diagonal weight matrix.**
* **Mixing signals.** Differences between satellites that are tracked with different signals contain receiver biases.
* **Antenna type or height missing.** The result is a precise position of the wrong point.
* **Neglecting the ionosphere because the solution is fixed.** The integers can be right and the baseline still too short by 1 to 2 ppm.
* **Trusting a fixed solution of a long baseline with one frequency.** Its integers can be right and its position centimetres off.
* **Longer is not only less accurate.** Up to some tens of kilometres it mainly takes longer.
* **Calling an epoch good because it is "fixed".** Look at the number of satellites and the standard deviation too.

## Summary

* The difference between two receivers removes the clock and the biases of the satellite; the difference to a second satellite removes those
  of the receivers. The ambiguities of double differences are integers.
* An orbit error is reduced by the factor $b/\rho$: 2 m of error give 0.1 mm per km.
* An error of the base coordinates is passed on to the rover completely; the vector itself changes by about 1 mm per metre of error over 20
  km.
* A uniform ionosphere shortens single-frequency baselines by about 0.05 ppm per TECU.
* Double differences and single differences with estimated clocks are equivalent. The reference satellite does not influence position,
  integers or ratio.
* One epoch with two frequencies and eight satellites is enough for short baselines. The example with real data gives 1.5, 1.8 and 4 mm per
  epoch.
* The weighted ionosphere, $\sigma_I=kb$, connects the short baseline ($\sigma_L/\sqrt2$) with the ionosphere-free solution
  ($2.98\sigma_L$).
* What is assumed about the atmosphere decides how soon the integers are found. The base station can estimate the size of the ionosphere from its own phases, and the troposphere models leave less than 10 mm of
  the zenith delay between stations 5 to 15 km apart.
* The errors of neighbouring epochs are related. A filter that does not know this trusts reflections too much.
* A motion model predicts the next position of a car to 3 cm after 0.2 s, but only to 70 cm after 1 s. Integers that were accepted for some time can be kept in the filter, at the risk of keeping wrong ones.
* With one frequency the integers need a second constellation, and "fixed" says nothing about the ionosphere: the error
  $kb$ stays in the position.
* Two antennas on a vehicle give heading and pitch with an accuracy of 0.1 to 0.2 degrees at a distance of one metre, and in proportion better at longer ones. The position of the vehicle need
  not be known, but the time between the two measurements and the velocity must be. A known distance helps to find the integers.
* The observations of both receivers are used with the satellite positions at their own times of emission. 4 ms correspond to up to 3 m. A
  time tag can be changed if code and phase are changed with it, $P'=P-c\delta$, $\phi'=\phi-f\delta$.
* A solution with correct integers is a position only if the geometry is sufficient.

## Exercises

**18.1** A broadcast orbit is wrong by 1.5 m. In which direction must the error point to do the greatest harm to a baseline? What is the
largest error in the single difference for baselines of 5 km, 50 km and 500 km? Which orbit accuracy is needed for 1 mm over 500 km?

**18.2** Four satellites have the single differences $x_1,\dots,x_4$, independent and with $\sigma=4$ mm. Give the covariance matrix of the
double differences to satellite 1. Find the matrix $\mathbf M$ that converts them to differences to satellite 3, show that
$\det\mathbf M=\pm1$, and calculate the covariance matrix of the new differences.

**18.3** The rover's clock is 0.8 ms ahead, the base's clock is exact. The software uses the satellite positions of the base also for the
rover. How large can the errors of the single differences be, and why can the clock parameter not absorb them?

**18.4** Derive (18.13) from (18.12) with the matrix inversion lemma, and the two limits. At which $\sigma_I$ is $\sigma_g=\sigma_L$, for
$\mu=1.647$ and $\sigma_L=3$ mm? To which length of the baseline does this correspond at 3 mm/km?

**18.5** (Computer) Use the function `fit` to calculate how an error of 1 mm of the relative zenith delay changes the height, if it is not
estimated. (The misclosure is 1 mm divided by $\sin E$.) Compare the elevation masks of 5°, 10°, 15° and 30°.

**18.6** An antenna height at the rover was entered as 1.500 m instead of 1.050 m. What happens to the integers, the ratio, the formal
standard deviation and the coordinates? What would reveal the error?

**18.7** (Computer) Change the function `one_epoch` so that it uses only the first frequency. How many of the 360 epochs are still right
(error below 5 cm)? How many pass the ratio test with the threshold 3, and how many of these are wrong?

**18.8** (Computer) Test equation (18.19) with real data: subtract $\delta=4$ ms from the time tags of the rover and correct code and phase.
Show that the positions change by less than 0.1 mm. Then change only the time tags and see what happens.

**18.9** A ship has two antennas, 12 m apart, across the keel. The vector is good to 2 mm sideways and 5 mm in height. How good are heading and
roll? One receiver measures 0.5 ms later than the other and nobody notices. The ship moves at 10 m/s. How large is the error of the heading?
What would it be for antennas along the keel?

## Where this is used

* `positioning/relative.py`: the function `relative` with the filter of section 18.8. It works on single differences with one clock per
  constellation and frequency. `_Station.geometry` calculates the distances of each receiver with the satellites at their own times of
  emission, `ion_sigma` is (18.11) with `iono_sigma_ppm` = 3 (mm/km), the Gauss-Markov process (18.15) has `iono_correlation_time` = 300 s.
  The ionosphere is estimated for baselines longer than 500 m, the relative zenith delay beyond 5 km or 200 m of height difference.
  `iono_sigma_ppm="auto"` measures $k$ with `atmosphere/gradients.py` (`delay_gradient`) and takes twice the estimate, `iono_adaptive` learns it from fixed epochs, and
  `zwd_sigma=None` takes the start value of the zenith delay from the distance (`zenith_delay_sigma`). By default they are off: 3 mm/km and 10 cm.
  `code_sigma` is 0.3 m for static and 1 m for moving rovers, `smoothing_fix_sigma` = 0.10 m is the limit of section 18.11.
* `positioning/ambiguity.py`: `Resolver.fix_direct` forms (18.10). The reference is the satellite with the smallest variance; it is kept as
  long as it is nearly as good as the best one, so that the integers of the previous epoch can be compared.
* `io/rinex_obs.py`: `ObsData.align_epochs` is (18.19), limited to 50 ms. `RelativeConfig(align_epochs=True)` applies it to both receivers.
  The position of a moving rover then still belongs to the moment of the measurement, not to the new time tag (section 18.10).
* `positioning/base_epochs.py`: observations of the base station calculated for the epochs of the rover (section 18.10), `RelativeConfig(base_epochs="interpolate")` or `"last"`. The
  default is to use only epochs that both files contain. `error_correlation_time` is $\tau_e$ of section 18.11, by default 0.
* `positioning/motion.py`: the motion model of section 18.11, `RelativeConfig(smooth_motion=True)`; its options are in `MotionConfig`. `hold_time` is the time after which the filter goes on with the integers. Both are off by default.
* Simplifications: Phase wind-up is not modelled. The variance of the
  ionospheric delay does not depend on the elevation.
* `RelativeConfig.single` contains the settings for one frequency (section 18.14): GPS and Galileo, $k$ = 1.5 mm/km and the ionosphere map
  given as `ionex`. The slips are found by `time_difference_slips` in `preprocess/cycle_slip.py`.
* `positioning/attitude.py`: `direction` is (18.22) with the full covariance matrix instead of (18.23), `way_between` the last term of (18.24), and
  `length_search` is (18.25) with the 60 nearest candidates. `RelativeConfig(moving_base=True, baseline_length=...)` uses them.
* The [guide](../docs/guide/baselines.md), `studies/baselines`, `studies/single_frequency_baselines`, `studies/moving_base`, `studies/high_rate` and `studies/city_integers` contain the options and the tests from which the measured numbers come.

## Further reading

* [Schaffrin and Bock (1988)][schaffrin-bock-1988]: the weighted ionosphere, one scheme for all baseline lengths.
* [Odijk and Teunissen (2008)][odijk-teunissen-2008]: the strength of single-baseline models with several frequencies.
* [Teunissen (2006)][teunissen-2006], [Teunissen (2010)][teunissen-2010]: integers with a known length, the theory of the compass with two antennas.
* [Odolinski and Teunissen (2017)][odolinski-teunissen-2017]: baselines of low-cost receivers with one frequency and two constellations.
* [Teunissen (1995)][teunissen-1995]: integer estimation, illustrated with baselines.
* [Takasu and Yasuda (2009)][takasu-yasuda-2009]: an open-source program for the same task.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: handbook with chapters on differential positioning.

[counselman-gourevitch-1981]: appendix-e-bibliography.md#counselman-gourevitch-1981
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[odijk-teunissen-2008]: appendix-e-bibliography.md#odijk-teunissen-2008
[odolinski-teunissen-2017]: appendix-e-bibliography.md#odolinski-teunissen-2017
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[singer-1970]: appendix-e-bibliography.md#singer-1970
[takasu-yasuda-2009]: appendix-e-bibliography.md#takasu-yasuda-2009
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[teunissen-2006]: appendix-e-bibliography.md#teunissen-2006
[teunissen-2010]: appendix-e-bibliography.md#teunissen-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wu-1993]: appendix-e-bibliography.md#wu-1993
