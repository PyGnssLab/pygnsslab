# 21. Network RTK

With a reference station next door, a receiver finds its integer ambiguities within seconds ([chapter 18](18-baselines.md)). With a station 50 km away it needs many minutes. Must
there be a reference station every 10 km, then? No. A few stations at larger distances, processed *together*, can tell the user what the errors are at his place. This chapter
explains how: what a network measures, how its corrections are interpolated, how they reach the user, and when the whole idea fails.

We build on the double differences of [chapter 18](18-baselines.md), on the integers of [chapter 17](17-integer-ambiguities.md), and on the ionosphere and the troposphere of chapters
[10](10-ionosphere.md) and [9](09-troposphere.md). Least squares comes from [chapter 4](04-least-squares.md).

## 21.1 Why a baseline has a length limit

A baseline works because two receivers close to each other see the same errors. The signals travel through the same air, and the difference of the observations is free of it. The farther the receivers are apart, the
less true this is. What remains in the double difference are the *distance-dependent errors* ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26):

| error | typical size in a double difference | depends on the frequency |
|---|---|---|
| ionosphere, quiet | some 1 to 2 mm per km | yes |
| ionosphere, active | 5 to 10 mm per km and more | yes |
| troposphere, after a model | some tenths of a mm per km, more with height differences | no |
| orbit error of 1 m | 0.05 mm per km | no |

(Orders of magnitude.) The first group is called *dispersive*, the second *non-dispersive*.

**The orbit error** was treated in chapter 18, (18.4) to (18.6). We repeat the result, because we need one property of it below. Let the satellite position used in the computation be wrong by $\delta\mathbf r$. The computed distance is then wrong by $\mathbf u\cdot\delta\mathbf r$, with the
unit vector $\mathbf u$ from the receiver to the satellite. A second receiver at the distance $\mathbf b$ sees the satellite in a slightly different direction. If $\rho$ is the distance of the satellite, the change of the unit vector is

```math
\mathbf u(\mathbf r+\mathbf b)-\mathbf u(\mathbf r)\approx-\frac{1}{\rho}\bigl(\mathbf b-(\mathbf u\cdot\mathbf b)\,\mathbf u\bigr) \tag{21.1}
```

(only the part of $\mathbf b$ perpendicular to $\mathbf u$ turns the direction). The difference of the two errors is therefore at most

```math
\frac{\lVert\mathbf b\rVert}{\rho}\,\lVert\delta\mathbf r\rVert \tag{21.2}
```

With a distance $\rho$ of 22 000 km, a baseline of 100 km turns an orbit error of 1 m into 4.5 mm. Two things are worth remembering. Orbit errors play almost no role in baselines. And their effect is *linear* in $\mathbf b$. We shall use this below.

**The limit.** For the integers to be found quickly, the double differences must be closer to the right integer than to the next one. With several satellites, errors above about a quarter of a wavelength, 5 cm on L1,
begin to destroy the solution. At 2 mm per km this happens at 25 km, at 5 mm per km already at 10 km.

There is an alternative: estimate the ionosphere as an unknown for every satellite. Then the length is no longer limited by the size of the error. But the additional unknowns take away most of the strength of the
model, and the geometry must change before the integers can be separated. This costs time. Measured with pygnsslab with permanent stations in the Po Valley: over 35 km the first fix came after 12.8 minutes (median), over 85 to 100 km after 18 to 22 minutes.

A network attacks the problem at its root. It does not estimate the errors at the rover; it measures them around the rover.

## 21.2 The idea

You want to know the temperature in your garden, but you have no thermometer. There are weather stations in the villages around. If the village to the west reports 20° and the one to the east 22°, and you live halfway,
you guess 21°. You do not know why it is warmer in the east. You only assume that the temperature changes evenly in between.

Network RTK does the same with the errors of the satellite signals ([Wübbena et al., 2001][wubbena-2001]). In place of the villages there are reference stations with known coordinates, in place of the temperature the error of the phase of each satellite. One station, usually the
one nearest to the user, is chosen as the *master*. The others are called *auxiliary stations* ([Euler et al., 2001][euler-2001]). There are three steps:

1. The network determines the errors of the baselines from the master to the auxiliary stations.
2. The errors are interpolated to the position of the rover.
3. The rover processes a baseline to the master with these corrections. To him it behaves like a baseline of a few metres.

## 21.3 What the network measures

Let $m$ be the master and $a$ an auxiliary station. For satellite $s$ and frequency $j$, the difference of the phases is ([chapter 18](18-baselines.md))

```math
\Delta L^s_{a,j} = \Delta\rho^s_a + c\,\Delta dt_a + \lambda_j\Delta N^s_{a,j} + \underbrace{\Delta T^s_a - \mu_j\Delta I^s_a + \Delta o^s_a}_{e^s_{a,j}} \tag{21.3}
```

$\Delta$ means station $a$ minus master. $\Delta o$ is the effect of the orbit error; noise and receiver biases are left out for the moment. The sum of the distance-dependent parts, $e^s_{a,j}$, is what we want.

The coordinates of both stations are known. So we can compute $\Delta\rho$ and subtract it:

```math
\Delta L^s_{a,j}-\Delta\rho^s_a = e^s_{a,j}+\lambda_j\Delta N^s_{a,j}+c\,\Delta dt_a \tag{21.4}
```

Two unknowns still stand in the way, the integer and the clock.

### The integers

The ambiguities between the reference stations must be fixed. The network has a great advantage over a rover: it knows its coordinates. No position has to be estimated, and every satellite can be treated almost on its own. With two frequencies one
can go in two steps, as in PPP ([chapter 19](19-ppp-ar.md)):

* the double difference of the **wide lane** $\phi_1-\phi_2$ has a wavelength of 86 cm. Ionospheric errors of a decimetre do not disturb it. Rounding gives $N_1-N_2$;
* the **ionosphere-free combination** then contains only $N_1$, with a wavelength of 10.7 cm, plus the errors of the troposphere and the orbit. If these are below some 2 cm, rounding gives $N_1$.

In practice the network runs a filter for each baseline, with the ionosphere and the troposphere as unknowns and the coordinates held fixed, and resolves the integers as usual.

An integer that is known once remains known as long as the signal is not interrupted. A network therefore *holds* its integers. But it should not do so on the first occasion. A wrong integer of one station shifts its value by a
whole wavelength, and with the weight $w$ of the station the correction of the rover is wrong by $w\lambda_1$. For $w=0.4$ this is 8 cm. A careful rule is to accept an integer only after several epochs, say ten, have given the same result and none a different one.

### On a common ambiguity level

Could we not leave out the integers? The rover has unknown integers of its own; an additional one should do no harm. This is a tempting thought, and it is wrong. Suppose station $a$ delivers
$e^s_a+\lambda M_a$ with some unknown integer $M_a$. After the interpolation with weights $w_a$ the rover finds the additional term

```math
\lambda\sum_a w_aM_a \tag{21.5}
```

With a *single* station and the weight 1 this would be an integer number of cycles and would disappear in the rover's own ambiguity. With several stations and fractional weights it is not an integer any more. The integers of the rover are destroyed. All
stations must therefore refer to the same integer count for every satellite, that of the master. One says that the corrections are *on a common ambiguity level* ([Euler et al., 2001][euler-2001]).

### The clock, and the pivot satellite

With the integers removed, the value of station $a$ is

```math
v^s_a=e^s_a+\kappa_a \tag{21.6}
```

where $\kappa_a$ collects everything that is the same for all satellites: the clock difference, the receiver biases and the integer of the reference satellite. Does $\kappa_a$ disturb the rover? After the interpolation it receives

```math
\sum_aw_av_a^s=\sum_aw_ae^s_a+\sum_aw_a\kappa_a \tag{21.7}
```

The last sum is the same for all satellites and hides in the clock of the rover, **as long as the same stations with the same weights are used for all satellites.** In reality a satellite may be missing at one station. For this satellite the weights are different, the sum has another value, and the
correction is wrong by the difference, which can be metres.

The remedy is to refer the values of every station to one satellite $p$ that all stations have, the *pivot satellite*:

```math
r^s_a=v^s_a-v^p_a=e^s_a-e^p_a \tag{21.8}
```

Now $\kappa_a$ has disappeared before anything is interpolated. What is lost? The part $\sum w_ae_a^p$ is common to all satellites again and goes into the clock of the rover. The $r^s_a$ are the double-differenced errors of the baseline from the master to $a$. For the master itself they are zero by definition.

## 21.4 Three ways to interpolate

We have the values $r_a$ of the auxiliary stations for one satellite and one frequency, and the value zero at the master. We look for the value at the rover. Let $\mathbf x_a$ be the horizontal position of station $a$ relative to the
master (east and north), and $\mathbf x_u$ that of the rover. We assume that the errors change *linearly* with the position:

```math
e(\mathbf x)=g_Ex_E+g_Nx_N=\mathbf g\cdot\mathbf x \tag{21.9}
```

For the orbit errors this is true by (21.1). For the atmosphere it is an assumption, and section 21.5 will ask how good it is. Every reasonable method gives a weighted sum of the values, $\hat e_u=\sum_aw_ar_a$. The methods differ in the weights.

### The linear combination

We count the master as station 0 with $\mathbf x_0=\mathbf 0$ and $r_0=0$ and seek weights $\alpha_0,\alpha_1,\dots,\alpha_n$ for all stations. [Han and Rizos (1996)][han-rizos-1996] stated the conditions:

```math
\sum_{i=0}^n\alpha_i=1,\qquad \sum_{i=0}^n\alpha_i\mathbf x_i=\mathbf x_u,\qquad \sum_{i=0}^n\alpha_i^2=\min \tag{21.10}
```

The first condition: an error that is the same everywhere must be passed on unchanged. The second: an error that grows linearly must be passed on correctly. For $e=c_0+\mathbf g\cdot\mathbf x$ the two conditions give indeed

```math
\sum_i\alpha_ie(\mathbf x_i)=c_0\sum_i\alpha_i+\mathbf g\cdot\sum_i\alpha_i\mathbf x_i=c_0+\mathbf g\cdot\mathbf x_u=e(\mathbf x_u) \tag{21.11}
```

The third condition makes the noise as small as possible, since $n+1$ stations with the same independent noise $\sigma$ give the standard deviation $\sigma\sqrt{\sum\alpha_i^2}$.

These are three linear equations for $n+1$ unknowns. We write them as $\mathbf B\boldsymbol\alpha=\mathbf b$ with

```math
\mathbf B=\begin{pmatrix}1&1&\cdots&1\\x_{E,0}&x_{E,1}&\cdots&x_{E,n}\\x_{N,0}&x_{N,1}&\cdots&x_{N,n}\end{pmatrix},\qquad
\mathbf b=\begin{pmatrix}1\\x_{E,u}\\x_{N,u}\end{pmatrix} \tag{21.12}
```

and minimise $\boldsymbol\alpha^\top\boldsymbol\alpha$ under this condition with Lagrange multipliers ([appendix A](appendix-a-mathematics.md)). The function $\boldsymbol\alpha^\top\boldsymbol\alpha-2\mathbf k^\top(\mathbf B\boldsymbol\alpha-\mathbf b)$ has a zero derivative for
$\boldsymbol\alpha=\mathbf B^\top\mathbf k$. Inserted into the condition: $\mathbf B\mathbf B^\top\mathbf k=\mathbf b$. Hence

```math
\boldsymbol\alpha=\mathbf B^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf b \tag{21.13}
```

The correction is $\hat e_u=\sum_{a\ge1}\alpha_ar_a$. The weight $\alpha_0$ of the master does not appear, because its value is zero, but it is not lost: $\alpha_0=1-\sum_{a\ge1}\alpha_a$.

There is a second way to see (21.13). Fit a plane $c_0+\mathbf g\cdot\mathbf x$ to the values of *all* stations, including the zero at the master, by least squares, and read it at the rover. The design matrix is $\mathbf B^\top$, so the solution is
$(\mathbf B\mathbf B^\top)^{-1}\mathbf B\mathbf r$, and its value at the rover

```math
\mathbf b^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf B\,\mathbf r=\boldsymbol\alpha^\top\mathbf r \tag{21.14}
```

The same weights. **The linear combination with minimum norm is a least-squares plane that need not pass through the zero at the master.**

### The plane through the master

One can demand that the plane is zero at the master, as the errors relative to the master are. Then there are only two unknowns, the gradients $\mathbf g$. With the matrix $\mathbf X$ whose rows are the positions $\mathbf x_a^\top$ of the auxiliary stations,

```math
\hat{\mathbf g}=(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf r \tag{21.15}
```

and the correction of the rover is

```math
\hat e_u=\mathbf x_u\cdot\hat{\mathbf g}=\mathbf w^\top\mathbf r,\qquad \mathbf w^\top=\mathbf x_u^\top(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top \tag{21.16}
```

The two gradients of every satellite are called *area correction parameters*, or FKP after the German word *Flächenkorrekturparameter* ([Wübbena et al., 2001][wubbena-2001]).

### The triangle

The simplest method uses only the master and two auxiliary stations $a$ and $b$ that together form a triangle around the rover. Three points determine a plane without any adjustment. We write the position of the rover as a combination of the two sides:

```math
w_a\mathbf x_a+w_b\mathbf x_b=\mathbf x_u,\qquad \hat e_u=w_ar_a+w_br_b \tag{21.17}
```

Two equations, two unknowns. The rover lies inside the triangle exactly if $w_a\ge0$, $w_b\ge0$ and $w_a+w_b\le1$. If several triangles contain the rover, one takes the smallest. This is how the corrections of the *master-auxiliary concept* (MAC) are used here ([Euler et al., 2001][euler-2001]).

### With three stations all are equal

**Claim.** If the network consists of the master and two auxiliary stations that do not lie on one line, the three methods give the same correction.

*Proof.* In (21.12) $\mathbf B$ is then a square matrix, and it is invertible because the three points form a triangle. The two conditions of (21.10) have exactly one solution, so there is nothing left to minimise. Its second condition, with $\mathbf x_0=\mathbf0$, is
$\alpha_a\mathbf x_a+\alpha_b\mathbf x_b=\mathbf x_u$. This is (21.17). In (21.16) $\mathbf X$ is a square, invertible matrix as well, so
$(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top=\mathbf X^{-1}\mathbf X^{-\top}\mathbf X^\top=\mathbf X^{-1}$, hence $\mathbf w^\top\mathbf X=\mathbf x_u^\top$, which is (21.17) once more. $\blacksquare$

With more stations the methods differ. An example with a master, three auxiliary stations and a rover:

```python
import numpy as np

stations = np.array([[0.0, 0.0], [-20.0, 45.0], [48.0, 22.0], [30.0, -40.0]])    # master, A, B, C: east, north [km]
rover = np.array([18.0, 14.0])

def linear_combination(aux, u):
    """(21.13): weights of the auxiliary stations; the master has the rest."""
    B = np.vstack([np.ones(len(aux) + 1), np.vstack([[0.0, 0.0], aux]).T])
    return (B.T @ np.linalg.solve(B @ B.T, [1.0, u[0], u[1]]))[1:]

def plane(aux, u):
    """(21.16): plane through the master."""
    return u @ np.linalg.solve(aux.T @ aux, aux.T)

def triangle(aux, u):
    """(21.17): the smallest triangle master - auxiliary - auxiliary around u."""
    best, size = None, np.inf
    for i in range(len(aux)):
        for j in range(i + 1, len(aux)):
            w = np.linalg.solve(aux[[i, j]].T, u)
            s = max(np.hypot(*aux[i]), np.hypot(*aux[j]), np.hypot(*(aux[i] - aux[j])))
            if w.min() >= 0 and w.sum() <= 1 and s < size:
                best, size = np.zeros(len(aux)), s
                best[[i, j]] = w
    return best

aux = stations[1:]
weights = {"nothing": np.zeros(3), "linear combination": linear_combination(aux, rover),
           "plane": plane(aux, rover), "triangle": triangle(aux, rover)}
for name, w in weights.items():
    master = 1 - w.sum()
    print(f"{name:19s} master {master:5.3f}   A, B, C {np.round(w, 3)}   noise {np.sqrt(master ** 2 + w @ w):.2f}")
```

```text
nothing             master 1.000   A, B, C [0. 0. 0.]   noise 1.00
linear combination  master 0.191   A, B, C [0.264 0.386 0.159]   noise 0.53
plane               master 0.489   A, B, C [ 0.098  0.421 -0.008]   noise 0.65
triangle            master 0.475   A, B, C [0.106 0.419 0.   ]   noise 0.64
```

Check the conditions for the triangle by hand: $0.106\cdot(-20)+0.419\cdot48=18.0$ and $0.106\cdot45+0.419\cdot22=14.0$. The linear combination spreads the weights over all stations. Its noise is the smallest, as it must be. The plane gives nearly all the weight to the master and to B, the two stations between which the rover lies. Which
one is better in reality depends on what dominates, the noise of the stations or the irregularity of the ionosphere. We come back to this.

![Four reference stations and a rover with the weights of three interpolation methods](figures/ch21-weights.svg)

*The example network. The area of each circle is the weight of the station. With three auxiliary stations the methods differ in how far they spread the weight.*

## 21.5 How good is the interpolation?

### Inside

Interpolation is exact for errors that are linear in the position. The real ionosphere is not. How large is the mistake? Take one direction first, a line with two stations at the distance $D$. Let the error have the curvature $q$, so that it is $\frac12qx^2$ plus a linear part. The linear part is interpolated exactly. For the quadratic one the straight line through the values at $x=0$ and
$x=D$ is $\frac12qDx$. The difference between line and curve is

```math
\hat e(x)-e(x)=\tfrac12q\,x(D-x),\qquad \max=\tfrac18qD^2 \ \text{ at } x=\tfrac D2 \tag{21.18}
```

In the plane, for a curvature that is the same in all directions, there is an equally simple result. Let $\mathbf c$ be the centre and $R$ the radius of the circle through the three stations. Then

```math
\hat e(\mathbf x)-e(\mathbf x)=\tfrac12q\left(R^2-\lVert\mathbf x-\mathbf c\rVert^2\right) \tag{21.19}
```

*Proof.* The function $\frac12q(\lVert\mathbf x-\mathbf c\rVert^2-R^2)$ is zero at all three stations. It differs from $\frac12q\lVert\mathbf x\rVert^2$ only by a linear function of $\mathbf x$, which is interpolated exactly. So this function is precisely the part of the error field that the interpolation cannot see, and it is missing with the opposite sign. $\blacksquare$

Both formulas say the same: **the error grows with the square of the station spacing.** Half the distance means a quarter of the error. An example: a travelling wave in the ionosphere with an amplitude $A=5$ cm (on L1) and a length of $\Lambda_w=200$ km has the largest curvature $A(2\pi/\Lambda_w)^2=4.9\times10^{-5}$ m/km². With stations
100 km apart (21.18) gives 6 cm in the middle, with 50 km 1.5 cm. The first is too much for ambiguity resolution on L1, the second is acceptable.

### Outside

What if the rover is outside the network? The formulas still give an answer. But consider the noise. For two stations at the distance $D$ and the rover at $x=tD$ the weights are $1-t$ and $t$, and the variance of the correction is

```math
\sigma^2\left((1-t)^2+t^2\right) \tag{21.20}
```

In the middle this is $0.5\sigma^2$, at $t=1.5$ it is $2.5\sigma^2$, at $t=2$ it is $5\sigma^2$. And the interpolation error (21.18) has no bound any more: at $t=2$ it is $-qD^2$, eight times the largest error inside, and it continues to grow. Interpolation uses knowledge from around the rover. Extrapolation is guessing: nobody has measured what comes next. A cautious system therefore refuses
corrections outside the network.

![Linear interpolation of a wavy ionosphere between reference stations](figures/ch21-interpolation.svg)

*Simulated ionospheric error along a line (blue) and what a network makes of it. With stations every 50 km (dots) the straight lines between them follow the curve, with stations 100 km apart (squares) they miss it by centimetres. Beyond the last station the
extrapolation goes astray.*

## 21.6 Two frequencies: two kinds of error

So far we have treated each frequency separately. But the errors on two frequencies are related. By (21.3), $r_1=n-I$ and $r_2=n-\mu_2I$, where $n=\Delta T+\Delta o$ is the non-dispersive part and $I$ the ionospheric delay on the first frequency (all as double differences). We solve for both:

```math
I=\frac{r_1-r_2}{\mu_2-1},\qquad n=r_1+I \tag{21.21}
```

This is the geometry-free and the ionosphere-free combination of [chapter 8](08-observation-equations.md) in another form. The split has three uses.

* **The code.** The rover also needs corrections for the code, where the ionosphere has the opposite sign: $n+I$ and $n+\mu_2I$. One could interpolate the codes of the stations, but their noise is a hundred times larger. The phases give the code corrections for nothing.
* **Different rates.** The ionosphere can change within seconds, the troposphere and the orbits change slowly. A service can send the dispersive part often and the non-dispersive part rarely ([Euler et al., 2001][euler-2001]).
* **Different models.** The two parts are spread differently in space. They can be interpolated in different ways, or the rover can give them different uncertainties.

## 21.7 How the corrections reach the rover

The interpolation can be done in the computing centre or in the receiver of the user. This, and little else, distinguishes the three established ways:

| | the rover sends | the rover receives | who interpolates |
|---|---|---|---|
| **VRS**, virtual reference station | its approximate position | observations of a station next to it | the centre |
| **FKP**, area correction parameters | nothing | observations of the master, two gradients per satellite | the rover, with (21.16) |
| **MAC**, master-auxiliary concept | nothing, or its position | observations of the master, corrections of the auxiliary stations | the rover, with any method |

### The virtual station

VRS is the most convenient one for the user, because his receiver needs no knowledge of networks ([Landau et al., 2002][landau-2002]). It receives the data of a station that does not exist and processes a baseline of a few metres. How are such observations made?

Take the phase of the master $m$ and ask what a receiver with the *same clock, the same biases and the same ambiguities* would have observed at the virtual position $v$. Clock, biases and ambiguities stay as they are. The distance, the model of the troposphere and the distance-dependent errors change:

```math
L^s_{v,j}=L^s_{m,j}+\left(\rho^s_v-\rho^s_m\right)+\left(T^s_v-T^s_m\right)+\hat e^s_{v,j} \tag{21.22}
```

$\hat e_v$ is the interpolated error. The difference of the distances is large. With the vector $\mathbf b$ from the master to the virtual station,

```math
\rho_v=\sqrt{\rho_m^2-2\rho_m\,\mathbf u\cdot\mathbf b+\lVert\mathbf b\rVert^2}\approx\rho_m-\mathbf u\cdot\mathbf b+\frac{\lVert\mathbf b\rVert^2-(\mathbf u\cdot\mathbf b)^2}{2\rho_m} \tag{21.23}
```

For $\lVert\mathbf b\rVert=35$ km the second term reaches 35 km, and the third still 28 m. So one must not use the series but compute both distances strictly. This includes the emission times: the signal to $v$ needs up to 0.12 ms longer, and in this time the satellite moves half a metre ([chapter 7](07-orbits.md)). The
troposphere is treated by a model because it depends on the height of the station, which a horizontal interpolation does not know. The network corrections contain only what the model has left over.

The integer ambiguities of the virtual station are those of the master. That is why the rover can fix its integers as in any other baseline.

With FKP and MAC the rover corrects the observations of the master, $L_m+\hat e_u$, and processes the long baseline to the master, whose errors have been removed. If all methods use the same weights, the result is the same: the geometric part of (21.22) is known exactly and cancels again when the rover subtracts it.

### What the rover sees

The rover forms the difference between its own phase and the corrected base:

```math
\Delta L^s_{u,j}=\Delta\rho^s_u+c\,\Delta dt_u+\lambda_j\Delta N^s_{u,j}+\left(e^s_{u,j}-\hat e^s_{u,j}\right) \tag{21.24}
```

The bracket is the interpolation error of section 21.5. It does not depend on the distance to the master, but on the spacing of the network and on the state of the ionosphere. A rover should know this. The usual rule of a baseline, "ionospheric uncertainty = some mm per km times the length", is wrong here. For the
virtual station it would give zero, and the rover would be far too confident. For the master in FKP it would give several centimetres, and the corrections would be thrown away. The right setting is a constant uncertainty of the ionosphere, for example 2 cm, and no additional unknown for the troposphere.

## 21.8 A complete example

We now simulate the whole chain: four stations and a rover, nine satellites, two frequencies. The ionosphere consists of a slope of 1 mm per km and a wave 250 km long. The troposphere and the orbits have errors, too. All receivers have clocks of their own and arbitrary integers. The network knows its coordinates, but
not its integers. It finds them by rounding, first the wide lane, then the ionosphere-free combination, as described in section 21.3.

```python
c = 299792458.0
f = np.array([1575.42e6, 1227.60e6])
lam, mu = c / f, (f[0] / f) ** 2
sites = np.vstack([stations, rover])

def errors(rng, wave, n=9):
    """Directions of n satellites and their distance-dependent errors [m] at all sites on L1 and L2."""
    az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(20, 80, n))
    e = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
    pierce = sites[:, None] + 350 * e[:, :2] / e[:, 2:]                         # points in the ionosphere, 350 km high
    towards, phase = rng.uniform(0, 2 * np.pi, 2)
    along = pierce @ [np.sin(towards), np.cos(towards)]
    iono = 3 + 0.001 * along + wave * np.sin(2 * np.pi * along / 250 + phase)
    iono = iono / np.sqrt(1 - (np.cos(el) / 1.055) ** 2)                        # longer way at low elevation
    zenith = sites @ rng.normal(0, 1e-4, 2) + rng.normal(0, 0.002, len(sites))  # troposphere: 0.1 mm/km, 2 mm local
    orbit = sites @ rng.normal(0, 1.0, (2, n)) / 22000                          # orbit errors of 1 m
    return e, (zenith[:, None] / np.sin(el) + orbit)[..., None] - mu * iono[..., None]

def epoch(rng, wave):
    e, true_error = errors(rng, wave)
    N = rng.integers(-10**6, 10**6, true_error.shape)
    clock = rng.normal(0, 1000, (len(sites), 1, 1))
    y = true_error + clock + lam * N + rng.normal(0, 0.002, true_error.shape)   # phase minus computed geometry
    dd = (y - y[0])[:, 1:] - (y - y[0])[:, :1]                                  # minus master, minus pivot satellite
    a = dd[1:4]                                                                 # the auxiliary stations
    wide = np.round(a[..., 0] / lam[0] - a[..., 1] / lam[1])
    free = (f[0] ** 2 * a[..., 0] - f[1] ** 2 * a[..., 1]) / (f[0] ** 2 - f[1] ** 2)
    N1 = np.round((free - c * f[1] / (f[0] ** 2 - f[1] ** 2) * wide) / (c / f.sum()))
    fixed = np.stack([N1, N1 - wide], axis=-1)
    true_N = (N - N[0])[:, 1:] - (N - N[0])[:, :1]
    return e, a - lam * fixed, dd[4] - lam * true_N[4], np.array_equal(fixed, true_N[1:4])

e, corrections, own, right = epoch(np.random.default_rng(1), 0.06)
print("integers of the network right:", right)
print("L1, all satellites against the first one [mm]")
for name, r in zip("ABC", corrections):
    print(f"  measured at station {name}     ", np.round(1e3 * r[:, 0]).astype(int))
print("  true error at the rover  ", np.round(1e3 * own[:, 0]).astype(int))
for name in ("linear combination", "plane", "triangle"):
    print(f"  {name:25s}", np.round(1e3 * weights[name] @ corrections[..., 0]).astype(int))
```

```text
integers of the network right: True
L1, all satellites against the first one [mm]
  measured at station A      [-31 -28 -25 -37 -40 -34 -10 -41]
  measured at station B      [235 241 208 146 195 271  26 267]
  measured at station C      [ 85  82  71  77  93 101  15 107]
  true error at the rover   [ 96  99  80  85 104 120  12 130]
  linear combination        [ 96  98  85  59  79 112  10 109]
  plane                     [ 95  98  85  57  77 110  10 108]
  triangle                  [ 95  98  85  57  77 110  10 108]
```

Compare the last three rows with the row above them. (Nearly all values are large and have the same sign, because the error of the first satellite, which is subtracted everywhere, happens to be large.) Without corrections the rover would have errors of half a wavelength. With them, 2 to 3 cm remain in the worst case.

Now 300 such epochs with new satellites and a new wave each time, for a quiet and for an active ionosphere (amplitude of the wave 5 and 60 mm). For every method we compute how much of the errors remains, how often *all* double differences are within a quarter of a cycle, and how large the horizontal
position error is if the integers are right.

```python
for label, wave in (("quiet", 0.005), ("active", 0.06)):
    rng = np.random.default_rng(21)
    left, position, right = {k: [] for k in weights}, {k: [] for k in weights}, 0
    for _ in range(300):
        e, corrections, own, ok = epoch(rng, wave)
        right += ok
        A = e[0] - e[1:]                                     # double differences: change with the position
        W = np.linalg.inv(np.eye(8) + 1)                     # they share the first satellite
        for name, w in weights.items():
            v = own[:, 0] - w @ corrections[..., 0]
            left[name].append(v)
            position[name].append(np.linalg.solve(A.T @ W @ A, A.T @ W @ v))
    print(f"{label} ionosphere: integers of the network right in {right} of 300 epochs")
    for name in weights:
        v, p = np.array(left[name]), np.array(position[name])
        print(f"  {name:19s} 95 % of the errors below {1e3 * np.quantile(np.abs(v), 0.95):2.0f} mm, all below 1/4 cycle: "
              f"{np.mean(np.abs(v).max(axis=1) < lam[0] / 4):4.0%}, position {1e3 * np.median(np.hypot(p[:, 0], p[:, 1])):4.1f} mm")
```

```text
quiet ionosphere: integers of the network right in 300 of 300 epochs
  nothing             95 % of the errors below 22 mm, all below 1/4 cycle: 100%, position  4.5 mm
  linear combination  95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.8 mm
  plane               95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.9 mm
  triangle            95 % of the errors below  8 mm, all below 1/4 cycle: 100%, position  2.9 mm
active ionosphere: integers of the network right in 300 of 300 epochs
  nothing             95 % of the errors below 75 mm, all below 1/4 cycle:  49%, position 24.2 mm
  linear combination  95 % of the errors below 41 mm, all below 1/4 cycle:  89%, position 16.1 mm
  plane               95 % of the errors below 26 mm, all below 1/4 cycle: 100%, position  8.9 mm
  triangle            95 % of the errors below 26 mm, all below 1/4 cycle: 100%, position  9.3 mm
```

In quiet conditions every method leaves the noise only. Even without corrections the integers would be found; the corrections then improve the position. In active conditions the baseline without corrections fails at half of the epochs. With corrections nearly all of them become usable.

The plane and the triangle are better here than the linear combination. The rover lies close to the line between the master and station B, and both methods take their information from there. The linear combination also listens to the distant stations A and C, where the wave has another phase. It has
the smallest noise, but here noise is not the problem. This is not a law; for other positions and shapes of the network it may be different.

![Distribution of the remaining errors for a quiet and an active ionosphere](figures/ch21-remaining.svg)

*Simulated network of the example: share of double differences whose error is below the value on the horizontal axis. The dashed line is a quarter of the L1 wavelength.*

## 21.9 What was measured

The method was tested with pygnsslab on seven permanent stations in the Po Valley: a master and six auxiliary stations 23 to 136 km away from it (studies/po_valley_rtk_ppp/README.md). An eighth station, 35 km from the master, played the rover. Three days in November 2025, a time of high solar activity, were cut into 36 sessions of two hours, each started without any knowledge. The rover was also
processed as if it were a network station, so its true errors are known.

**The corrections.** Error of the phase on L1 at the rover, all epochs and satellites:

| | median | 95 % |
|---|---:|---:|
| no correction | 1.2 cm | 8.7 cm |
| linear combination (VRS) | 0.8 cm | 6.6 cm |
| plane (FKP) | 0.6 cm | 4.9 cm |
| triangle (MAC) | 0.7 cm | 5.8 cm |

The network reduces the typical error by a third to a half. The large errors it reduces by only 25 to 45 %. With this spacing the ionosphere is often not linear between the stations.

**The rover.**

| solution | first fix, median | converged for good, median | never within 2 hours | wrong fixes |
|---|---:|---:|---:|---:|
| baseline, 35 km | 12.8 min | 12.0 min | 0 % | 0 % |
| network, linear combination (VRS) | 3.0 min | 21.5 min | 8 % | 2.6 % |
| network, plane (FKP) | 2.5 min | 4.5 min | 8 % | 2.1 % |
| network, triangle (MAC) | 5.5 min | 9.0 min | 3 % | 2.3 % |
| PPP with integers | 8.8 min | 8.8 min | 0 % | 0 % |

"Converged for good" means that the errors stay below 5 cm horizontally and 10 cm in height until the end of the session. The medians hide two different worlds. In the evening, and in most hours of the night and the morning, the network solution with the plane was ready after one to five minutes, faster than anything else.
Between 10 and 16 hours UTC, when the ionosphere is active, the corrections were wrong by 5 to 10 cm, and the same solution needed more than an hour and a half (median). The single baseline, which *estimates* the ionosphere, needed its 9 to 15 minutes at any time of the day. Once the integers were right, all methods had the same accuracy, about
1 cm horizontally and 2 cm in height.

The lesson: network RTK trades time for trust. It is fast because it believes the network, and it is wrong when the network is wrong.

## 21.10 Quality indicators

How can the rover know whether to trust? The network itself can tell, if it has more stations than the interpolation needs.

**Residuals of the plane.** A plane through the master has two unknowns. With $n>2$ auxiliary stations the residuals $\hat{\mathbf v}=\mathbf r-\mathbf X\hat{\mathbf g}$ show how far the errors deviate from a plane:

```math
\hat\sigma_e=\sqrt{\frac{\hat{\mathbf v}^\top\hat{\mathbf v}}{n-2}} \tag{21.25}
```

**Leave one out.** Interpolate the value of station $a$ from all the others and compare it with its own measured value. This is the exact situation of a rover at this place, except that the distances are larger, so the result is a pessimistic estimate. By (21.18) one may even scale it with the square of the distances.

Computed separately for the dispersive and the non-dispersive part and sent to the rover, such numbers can replace the constant uncertainty of section 21.7. A rover that is told "ionosphere uncertain by 8 cm" will wait and estimate it, and will not fix wrong integers. With the triangle method there is no redundancy, and
no indicator can be computed from the three stations alone.

If the ionosphere is active, four things help: a denser network; a better model of the ionosphere than a plane; estimating the remaining ionosphere at the rover with a realistic uncertainty; more satellites and frequencies.

## 21.11 From network RTK to PPP

Network RTK and PPP look like opposites: one uses differences to stations nearby, the other products from a global network. In fact there is a continuous path between them.

Consider equation (21.4) without the difference. The station $m$ knows its position. The observation minus the computed distance is

```math
L^s_{m,j}-\rho^s_m=c\,dt_m-c\,dt^s+T^s_m-\mu_jI^s_m+\lambda_jN^s_{m,j}+\beta_{m,j}+\beta^s_j+o^s_m \tag{21.26}
```

This one number contains *all* errors of the satellite $s$ as they are seen near the station: clock, orbit, atmosphere, biases. If the rover subtracts it from its own observation, it has formed the single difference. In other words, a difference to a base station is the same as an undifferenced observation with a correction from one
station. [Zou et al. (2013)][zou-2013] built a network RTK with such undifferenced corrections. The rover then works as in PPP, with ambiguities that are integers relative to those of the network.

The next step is to separate the sum (21.26) into its parts: satellite clocks and biases, orbits, a map of the ionosphere, a map of the troposphere. This is called *state-space representation* ([Wübbena et al., 2005][wubbena-2005]), in contrast to the *observation-space representation*, which transmits the sum. Its advantages: each part can be sent at its own rate, the parts are valid over
large areas, and one stream of data serves any number of users. PPP with integers that also receives the ionosphere and the troposphere of a regional network is called **PPP-RTK**. It combines the short waiting time of network RTK with the wide validity of PPP. Which of the parts in (21.26) can really be separated, and which only in combination, is a question of the theory of
estimability ([Odijk et al., 2016][odijk-2016]), which we met in chapters [16](16-uncombined-ppp.md) and [19](19-ppp-ar.md).

| | needs | first fix | limited by |
|---|---|---|---|
| RTK | one station within 10 to 20 km | seconds | distance |
| network RTK | stations every 50 to 70 km around the user | seconds to minutes | ionosphere between the stations |
| PPP with integers | global products | some 10 minutes | time to separate the ionosphere |
| PPP-RTK | global products and a regional network | seconds to minutes | quality of the regional ionosphere |

(Orders of magnitude.)

## 21.12 Common mistakes

* **Thinking that the nearest station is enough** because the rover sees a short baseline. The virtual station has the errors of the network, not those of a real station at this place.
* **Interpolating values with different integer levels or different pivot satellites.** The result is wrong by fractions of a wavelength or by metres.
* **Extrapolating.** The formulas do not protest.
* **Setting the ionosphere to zero at the rover** because the baseline to the virtual station is only a few metres long.
* **Forgetting the height.** Horizontal interpolation does not know that the rover is 800 m higher than the master. The troposphere model must take care of it.
* **Letting a moving rover keep its first virtual station.** The corrections are valid for the position they were computed for. After some kilometres they must be computed anew.
* **Judging a network by its night hours.**

## Summary

* Errors of a baseline grow with its length. The ionosphere (dispersive) dominates, troposphere and orbit (non-dispersive) are smaller.
* A network with known coordinates and fixed integers measures the errors of the baselines from the master to the auxiliary stations, $r^s_a=e^s_a-e^p_a$. The pivot satellite removes everything common to a station.
* All stations must be on the ambiguity level of the master; otherwise fractional weights destroy the integers of the rover.
* Interpolation: minimum-norm weights $\boldsymbol\alpha=\mathbf B^\top(\mathbf B\mathbf B^\top)^{-1}\mathbf b$ (a free plane), a plane through the master $\hat{\mathbf g}=(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf r$, or a triangle. With three stations they are identical.
* The interpolation error grows with the square of the station spacing, $\frac18qD^2$. Outside the network noise and error grow without limit.
* With two frequencies the errors are split into $I=(r_1-r_2)/(\mu_2-1)$ and $n=r_1+I$.
* VRS, FKP and MAC differ in who interpolates and what is transmitted. A virtual station has the clock, the biases and the integers of the master and the geometry of its own place.
* The remaining error at the rover does not depend on the distance to the master. Give the ionosphere a constant uncertainty.
* Measured: first fix after 2.5 minutes instead of 12.8, but unreliable around midday with auxiliary stations 23 to 136 km from the master.

## Exercises

**21.1** The broadcast orbit of a satellite is wrong by 2 m. How large can the error of a double difference become for baselines of 10, 100 and 1000 km? From which length on is it larger than 5 mm?

**21.2** Two reference stations, master and A, are 80 km apart. The error of a satellite relative to the master is $+48$ mm at A. The rover is on the line between them, 30 km from the master. Compute the correction. The network has fixed the ambiguity of this satellite at A wrongly by one cycle of L1. What does
the rover receive then, and by how much is its double difference wrong?

**21.3** On L1 and L2 the corrections of a satellite are $r_1=-62$ mm and $r_2=-108$ mm. Compute the ionospheric and the non-dispersive part and the corrections for both codes.

**21.4** (Proof) Show that for a rover exactly at an auxiliary station $a$ of a network with more than three stations the triangle method returns the value $r_a$, and that the plane and the linear combination in general do not. What does this say about the two latter methods?

**21.5** (Proof) Show that the weights (21.13) of the linear combination are all $1/(n+1)$ if the rover is at the centre of gravity of all stations. Which weights does the plane through the master have in this case for a network whose centre of gravity is the master itself?

**21.6** Use (21.18) to find the largest station spacing that keeps the interpolation error below 2 cm for an ionospheric wave with (a) amplitude 5 cm and length 200 km, (b) amplitude 3 cm and length 100 km.

**21.7** (Computer) Repeat the simulation of section 21.8 with a wave of 100 mm. Why are the integers of the network no longer always right? Then use only those epochs at which they are right, and compare the results.

**21.8** (Computer) Compute the noise factor $\sqrt{\sum\alpha_i^2}$ of the linear combination for the example network on a grid from $-150$ to $150$ km. Where is it smallest? Where does it exceed 1, that is, where is a correction noisier than the observation of a single station?

## Where this is used

* `positioning.network.network_corrections` fixes the baselines between the master and the auxiliary stations with known coordinates, holds integers after ten consistent epochs (`_hold_integers`) and refers the values to a pivot satellite (`_to_pivot`).
* `NetworkCorrections.at(position, method)` interpolates: `"vrs"` is (21.13), `"fkp"` (21.16), `"mac"` (21.17); `gradients` returns (21.15), `split` is (21.21), `code_corrections` the code corrections of section 21.6.
* `virtual_station` computes (21.22) with strict distances, the emission times, the troposphere model and the tides; `corrected_master` applies the corrections to the observations of the master.
* `rover_config` sets the constant uncertainty of the ionosphere (2 cm) and switches off the unknown for the troposphere.
* `pipeline.network_rtk_auto` and the command `pygnsslab nrtk` run the whole chain.

Simplifications of the software: it works on files, not in real time; the corrections are computed for one position of the rover per run; there is no quality indicator and no extrapolation; two frequencies, without GLONASS. The dispersive and the non-dispersive part are interpolated with the same weights.

## Further reading

* [Han and Rizos (1996)][han-rizos-1996]: the linear combination of the reference stations.
* [Wübbena et al. (2001)][wubbena-2001]: network techniques and area correction parameters.
* [Euler et al. (2001)][euler-2001]: the master-auxiliary concept and the common ambiguity level.
* [Landau et al. (2002)][landau-2002]: virtual reference stations.
* [Zou et al. (2013)][zou-2013]: network RTK without differences.
* [Odijk et al. (2016)][odijk-2016]: which parameters a network and its PPP-RTK users can estimate.

[euler-2001]: appendix-e-bibliography.md#euler-2001
[han-rizos-1996]: appendix-e-bibliography.md#han-rizos-1996
[landau-2002]: appendix-e-bibliography.md#landau-2002
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-2001]: appendix-e-bibliography.md#wubbena-2001
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
[zou-2013]: appendix-e-bibliography.md#zou-2013
