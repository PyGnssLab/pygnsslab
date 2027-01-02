# 19. Integer ambiguities in PPP

In PPP one receiver works alone. There is no base station whose subtraction would remove the biases of the satellites, and therefore the
ambiguities that the filter estimates are not integers. Still they contain integers, hidden under biases that somebody has to determine and
publish. This chapter shows which biases these are, how a network of stations finds them, how the user removes them and resolves the
integers in two steps, and why this takes ten minutes and not one second. The method is called **PPP with ambiguity resolution**, PPP-AR. We
need PPP ([chapter 15](15-precise-point-positioning.md)), the combinations of observations ([chapter 8](08-observation-equations.md)) and
integer estimation ([chapter 17](17-integer-ambiguities.md)).

## 19.1 Why the ambiguities of PPP are not integers

The filter of [chapter 15](15-precise-point-positioning.md) uses the ionosphere-free combinations. We write them with the factors

```math
\alpha_1=\frac{f_1^2}{f_1^2-f_2^2},\qquad \alpha_2=-\frac{f_2^2}{f_1^2-f_2^2},\qquad \alpha_1+\alpha_2=1 \tag{19.1}
```

(called $\alpha$ and $\beta$ in chapter 15; here $\beta$ is needed for the phase biases). For any quantity $x$ with values on two
frequencies, $x_{IF}=\alpha_1x_1+\alpha_2x_2$. The complete equations with all biases are

```math
\begin{aligned}
P_{IF}&=\rho+c\,dt_r-c\,dt^s+T+b_{r,IF}+b^s_{IF}+\varepsilon,\\
L_{IF}&=\rho+c\,dt_r-c\,dt^s+T+\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2+\beta_{r,IF}+\beta^s_{IF}+\varepsilon .
\end{aligned} \tag{19.2}
```

(The wind-up is assumed to be corrected.) A clock can only be determined together with the code biases. So the clocks that we really have
are

```math
c\,d\tilde t_r=c\,dt_r+b_{r,IF},\qquad c\,d\tilde t^s=c\,dt^s-b^s_{IF}. \tag{19.3}
```

The first is estimated by our filter, the second is published by the analysis centre. We insert them into the phase equation and collect
what is left:

```math
L_{IF}=\rho+c\,d\tilde t_r-c\,d\tilde t^s+T+A,\qquad
A=\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2+\underbrace{(\beta_{r,IF}-b_{r,IF})}_{d_r}+\underbrace{(\beta^s_{IF}-b^s_{IF})}_{d^s}. \tag{19.4}
```

This $A$ is what the filter estimates, in metres. Two things stand between it and an integer. First, it is a mixture of two integers with
awkward factors. Second, it contains $d_r$ and $d^s$, a bias of the receiver and one of the satellite. They come from filters, cables and
amplifiers, and they are real numbers of any size ([Ge et al., 2008][ge-2008]).

**The receiver part** is the same for all satellites, as long as these are tracked with the same signals. The difference between two
satellites, written $\nabla$, removes it. A single integer of one satellite can never be found, but differences can. This costs nothing but
one ambiguity per group of satellites.

**The satellite part** remains: $\nabla d^s$. In a baseline it would disappear in the difference to the base. In PPP we must know it. How
precisely? An error of a quarter of the wavelength of about 11 cm would already make rounding unreliable. The biases have to be known to about a
centimetre.

## 19.2 Two integers, two lanes

First we treat the mixture of the two integers. We write $N_2=N_1-N_{WL}$ with the **wide-lane ambiguity** $N_{WL}=N_1-N_2$. With
$\alpha_1\lambda_1=cf_1/(f_1^2-f_2^2)$ and $\alpha_2\lambda_2=-cf_2/(f_1^2-f_2^2)$,

```math
\alpha_1\lambda_1N_1+\alpha_2\lambda_2N_2=\frac{c\,(f_1-f_2)}{f_1^2-f_2^2}N_1+\frac{c\,f_2}{f_1^2-f_2^2}N_{WL}=\lambda_{NL}N_1+\beta_{WL}N_{WL}, \tag{19.5}
```

```math
\lambda_{NL}=\frac{c}{f_1+f_2},\qquad \beta_{WL}=\frac{c\,f_2}{f_1^2-f_2^2}. \tag{19.6}
```

This is equation (8.32) of [chapter 8](08-observation-equations.md). Do not confuse the two uses of the letter $\beta$: $\beta_{WL}$, with the
index $WL$, is a known factor in metres, computed from the frequencies. All other $\beta$ ($\beta_{r,j}$, $\beta^s_j$, $\beta^s_{IF}$) are
phase biases. If the wide lane $N_{WL}$ is known, the ionosphere-free ambiguity has only one unknown integer, $N_1$, with the **narrow-lane
wavelength** $\lambda_{NL}$ of about 11 cm.

And the wide lane can be found separately. The Melbourne-Wübbena combination ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]) of
[chapter 8](08-observation-equations.md) subtracts the narrow-lane code from the wide-lane phase. Geometry, clocks, troposphere and
ionosphere cancel, and the wavelength is 86 cm:

```math
M=\frac1{\lambda_{WL}}\left[\frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2}\right]=N_{WL}+w_r+w^s+\varepsilon,\qquad \lambda_{WL}=\frac{c}{f_1-f_2}. \tag{19.7}
```

The biases of the receiver and of the satellite enter it in the same combination as the observations:

```math
w^s=\frac1{\lambda_{WL}}\left[\frac{f_1\beta^s_1-f_2\beta^s_2}{f_1-f_2}-\frac{f_1b^s_1+f_2b^s_2}{f_1+f_2}\right],\qquad w_r\ \text{in the same way}. \tag{19.8}
```

The user therefore has two equations for each pair of satellites, both in cycles:

```math
\begin{aligned}
\nabla M&=\nabla N_{WL}+\nabla w^s+\varepsilon,\\
\frac{\nabla A-\beta_{WL}\nabla N_{WL}}{\lambda_{NL}}&=\nabla N_1+\frac{\nabla d^s}{\lambda_{NL}}+\varepsilon .
\end{aligned} \tag{19.9}
```

Two numbers per satellite, $w^s$ and $d^s$, are all that is missing.

```python
import numpy as np

C = 299792458.0


def lanes(f1, f2):
    """Wide-lane and narrow-lane wavelength, factor of the wide lane, ionosphere-free factors: (19.1), (19.6), (19.7)."""
    g = f1 ** 2 - f2 ** 2
    return C / (f1 - f2), C / (f1 + f2), C * f2 / g, f1 ** 2 / g, -f2 ** 2 / g


print("                 wide lane [cm]  narrow lane [cm]  beta_WL [cm]  beta_WL / narrow lane")
for name, fa, fb in (("GPS L1, L2", 1575.42e6, 1227.60e6), ("Galileo E1, E5a", 1575.42e6, 1176.45e6), ("BeiDou B1I, B3I", 1561.098e6, 1268.52e6)):
    lw, ln, k, *_ = lanes(fa, fb)
    print(f"{name:16s} {100 * lw:14.1f} {100 * ln:17.2f} {100 * k:13.2f} {k / ln:22.3f}")
```

```text
                 wide lane [cm]  narrow lane [cm]  beta_WL [cm]  beta_WL / narrow lane
GPS L1, L2                 86.2             10.70         37.75                  3.529
Galileo E1, E5a            75.1             10.89         32.12                  2.949
BeiDou B1I, B3I           102.5             10.59         45.94                  4.336
```

## 19.3 How a network finds the biases

Many stations with known coordinates observe the same two satellites. Each station has its own integers, but the satellite biases are the
same for all of them. So the *fractional parts* of (19.9) must agree at all stations. [Ge et al. (2008)][ge-2008] used this for PPP with daily
observations. The fractional parts are averaged on a circle, because 0.98 and 0.02 are close neighbours. One takes the mean of $\cos2\pi x$
and $\sin2\pi x$ and converts it back to an angle.

We simulate it. The function `arc` produces the observations of a pair of satellites (all quantities are differences between the two), with
a geometry, an ionosphere, code reflections that last for minutes, and biases that nobody knows. It also delivers the ionosphere-free
ambiguity with an error `sigma_float`, as a filter would.

```python
f1, f2 = 1575.42e6, 1227.60e6
lam, mu = C / np.array([f1, f2]), np.array([1.0, (f1 / f2) ** 2])
lam_w, lam_n, beta_wl, a1, a2 = lanes(f1, f2)
code_bias = np.array([1.93, 3.18])                               # of the satellite pair [m], unknown to everybody
phase_bias = np.array([0.112, -0.047])


def melbourne_wuebbena(P, L):
    """Equation (19.7) in wide-lane cycles; the rows of P and L are the two frequencies."""
    return ((f1 * L[0] - f2 * L[1]) / (f1 - f2) - (f1 * P[0] + f2 * P[1]) / (f1 + f2)) / lam_w


def arc(N, minutes, sigma_float, rng):
    """Observations of a satellite pair every 30 s, and its ionosphere-free ambiguity as a filter would give it [m]."""
    n, phi = 2 * minutes + 1, np.exp(-30.0 / 300.0)
    reflection = rng.normal(size=(2, n)) * 0.35
    for k in range(1, n):                                        # correlation time 5 minutes, chapter 5
        reflection[:, k] = phi * reflection[:, k - 1] + np.sqrt(1 - phi ** 2) * reflection[:, k]
    geometry, ionosphere = 2.1e7 + 500.0 * np.arange(n), 4.0 + 0.01 * np.arange(n)
    P = geometry + mu[:, None] * ionosphere + code_bias[:, None] + reflection + rng.normal(scale=0.2, size=(2, n))
    L = geometry - mu[:, None] * ionosphere + (lam * N + phase_bias)[:, None] + rng.normal(scale=0.004, size=(2, n))
    clock = a1 * code_bias[0] + a2 * code_bias[1]                # the clock product contains the code biases, (19.3)
    A = np.mean(a1 * L[0] + a2 * L[1] - geometry - clock) + sigma_float * rng.normal()
    return P, L, A


def circular_mean(x):
    return np.arctan2(np.sin(2 * np.pi * x).mean(), np.cos(2 * np.pi * x).mean()) / (2 * np.pi)


rng = np.random.default_rng(7)
M, A = np.zeros(30), np.zeros(30)
for station in range(30):                                        # 30 stations, three hours each
    P, L, A[station] = arc(rng.integers(-40, 40, size=2), 180, 0.008, rng)
    M[station] = melbourne_wuebbena(P, L).mean()
w = circular_mean(M)                                             # wide-lane bias of the pair [cycles]
N_wl = np.round(M - w)                                           # wide lanes of the stations
narrow = (A - beta_wl * N_wl) / lam_n
d = circular_mean(narrow)                                        # narrow-lane bias of the pair [cycles]
print("first five stations, wide lane   :", (M[:5] % 1).round(2))
print("first five stations, narrow lane :", (narrow[:5] % 1).round(2))
print(f"wide-lane bias {w:.3f}, scatter {np.std(M - w - N_wl):.3f};  narrow-lane bias {d:.3f}, scatter {np.std((narrow - d + 0.5) % 1):.3f} cycles")
```

```text
first five stations, wide lane   : [0.1  0.93 0.96 0.02 0.97]
first five stations, narrow lane : [0.45 0.3  0.33 0.44 0.36]
wide-lane bias -0.075, scatter 0.057;  narrow-lane bias 0.417, scatter 0.057 cycles
```

The integers of the stations are all different, but the fractional parts agree within some hundredths of a cycle (0.97 and 0.02 are
neighbours on the circle). Their mean over 30 stations is known to about a hundredth.

A real network has many satellites and a receiver bias per station, which must be determined together. This is done in turns or in one
least-squares adjustment. Three properties of the result are important.

* **A common constant is free.** If all $w^s$ grow by 0.1 and all $w_r$ shrink by 0.1, nothing changes. One bias is set to zero, or their
  sum. The user does not notice, because differences between satellites are not affected.
* **Integers are free.** A bias can be changed by whole cycles, if the integers change in the opposite direction.
* **The two biases belong together.** If $w^s$ is changed by one cycle, $N_{WL}$ changes by $-1$, and in the second equation (19.9) the bias
  $d^s$ changes by $\beta_{WL}$, which is *not* a whole number of narrow lanes (3.53 for GPS). So one must not combine wide-lane biases from one
  source with narrow-lane biases or clocks from another.

How stable are they? The wide-lane biases of GPS satellites hardly change over days. The narrow-lane biases contain $\beta^s_{IF}-b^s_{IF}$
and in addition everything that is wrong in the clocks. If the clocks of the network were computed with real-valued ambiguities, they drift
by centimetres against the phase, and the narrow-lane biases have to be updated every quarter of an hour or so ([Ge et al., 2008][ge-2008]). If the network resolves its
own ambiguities and computes the clocks with them, the drift disappears, and one value per day is enough ([Schaer et al., 2021][schaer-2021]).

## 19.4 Four ways to deliver the same information

The literature knows several products for PPP-AR. They look different, and they contain the same information.

1. **Fractional cycle biases** ([Ge et al., 2008][ge-2008]). The clocks stay as they are. In addition two numbers per satellite are published, $w^s$
   and $d^s$, reduced to fractions of a cycle.
2. **Integer recovery clocks** ([Laurichesse et al., 2009][laurichesse-2009]). The narrow-lane bias is moved into the clock: the published clock, in metres, is
   that of (19.3) minus $d^s$. With it the ambiguities of (19.4) contain no satellite bias at all. The wide-lane bias is still published
   separately. The clock no longer fits the code perfectly, but the error of some centimetres is small compared with the noise of the code.
3. **Decoupled clocks** ([Collins et al., 2010][collins-2010]). Code and phase get separate clocks, for the satellite and also for the receiver. The phase
   clock contains the phase biases, the code clock the code biases.
4. **Observable-specific biases**, OSB ([Schaer et al., 2021][schaer-2021]; [Geng et al., 2022b][geng-2022b]). For every signal of every satellite one correction is
   published, to be subtracted from the observation: `C1C`, `C2W`, `L1C`, `L2W` and so on. The user corrects each observation and need not
   know how the biases were found.

**Why they are equivalent.** For one satellite and two frequencies there are five numbers: the clock and the four biases
$b_1,b_2,\beta_1,\beta_2$. Two changes of these five numbers cannot be noticed by any user.

* *Clock and biases:* add $\delta$ to the satellite clock (in metres) and to all four biases. In the observation equations (18.1) the clock
  has a minus sign and the biases have a plus sign, so $\delta$ cancels.
* *Ionosphere and biases:* add $\mu_jg$ to the code biases and $-\mu_jg$ to the phase biases. This looks exactly like an additional
  ionospheric delay $g$. In the ionosphere-free and in the Melbourne-Wübbena combination it cancels.

Five numbers minus two free directions are three: the clock of the ionosphere-free code, $w^s$ and $d^s$. These three are all that PPP-AR
needs, and every one of the four products contains them. The conventions only decide where they are written. For OSBs one demands, for
example, that the ionosphere-free combination of the code biases is zero (the clock belongs to the code) and that the difference of the code
biases is the DCB of the satellite ([Schaer, 2018][schaer-2018], section 6.3.3). With $w^s$ and $d^s$ these are four linear equations for four biases:

```math
\begin{aligned}
\alpha_1b_1+\alpha_2b_2&=0,& b_1-b_2&=\mathrm{DCB},\\
\frac{f_1\beta_1-f_2\beta_2}{f_1-f_2}-\frac{f_1b_1+f_2b_2}{f_1+f_2}&=\lambda_{WL}w^s,& \alpha_1\beta_1+\alpha_2\beta_2&=d^s .
\end{aligned} \tag{19.10}
```

```python
def signal_biases(w, d, dcb):
    """OSBs of C1, C2, L1, L2 [m] from the wide-lane and narrow-lane biases [cycles], equation (19.10)."""
    rows = np.array([[a1, a2, 0, 0], [1, -1, 0, 0],
                     [-f1 / (f1 + f2), -f2 / (f1 + f2), f1 / (f1 - f2), -f2 / (f1 - f2)], [0, 0, a1, a2]])
    return np.linalg.solve(rows, [0.0, dcb, lam_w * w, lam_n * d])


for dcb in (-1.25, 0.0):                                          # the DCB is a convention for this purpose
    print("OSB of C1, C2, L1, L2 [m]:", signal_biases(w, d, dcb).round(3))

from pygnsslab import io

osb_file = "tests/data/COD0OPSFIN_20241000000_OSB_GPS_sample.BIA.gz"      # analysis centre CODE, 2024-04-09
bias = io.read_bias(osb_file)
for sat in ("G02", "G05", "G30"):
    c1, c2, l1, l2 = (bias.code_osb(sat, "C1W"), bias.code_osb(sat, "C2W"), bias.phase_osb(sat, "L1W"), bias.phase_osb(sat, "L2W"))
    print(f"{sat}: C1W {c1:6.3f}  C2W {c2:6.3f}  L1W {l1:6.3f}  L2W {l2:6.3f} m;  ionosphere-free code {a1 * c1 + a2 * c2:6.3f} m,"
          f" w = {melbourne_wuebbena([c1, c2], [l1, l2]):6.3f}, d = {(a1 * l1 + a2 * l2) / lam_n:6.3f} cycles")
```

```text
OSB of C1, C2, L1, L2 [m]: [ 1.932  3.182 -1.802 -2.997]
OSB of C1, C2, L1, L2 [m]: [0.    0.    0.13  0.185]
G02: C1W -3.512  C2W -5.784  L1W -0.136  L2W -0.229 m;  ionosphere-free code  0.000 m, w =  5.452, d =  0.074 cycles
G05: C1W -1.431  C2W -2.357  L1W  0.242  L2W  0.370 m;  ionosphere-free code  0.000 m, w =  1.886, d =  0.407 cycles
G30: C1W  2.940  C2W  4.842  L1W  0.120  L2W  0.211 m;  ionosphere-free code -0.000 m, w = -4.611, d = -0.197 cycles
```

The two sets of simulated OSBs are different, but both contain the same $w$ and $d$. And in the real file the ionosphere-free combination of
the code biases is zero for every satellite, as (19.10) demands: the clocks of this product belong to the codes `C1W` and `C2W`.

One more remark on the third way. If code and phase have separate receiver clocks, the receiver bias $d_r$ is part of the phase clock, and
one ambiguity must be fixed by definition to make the system solvable ([Collins et al., 2010][collins-2010]). This is the same as our reference satellite.

## 19.5 Step one: the wide lane

**The noise.** The phase part of (19.7) is precise. The code part has the noise $\sigma_P\sqrt{f_1^2+f_2^2}/(f_1+f_2)=0.71\sigma_P$. With
$\sigma_P=0.3$ m this is 21 cm, or 0.25 cycles, at the zenith, and several times more for low satellites. One epoch is not enough. The mean
of a whole arc is needed.

**The averaging time.** If the errors were independent, 20 epochs would bring 0.25 cycles down to 0.06. But the reflections last for
minutes, and only the number of *independent* values counts. By equation (4.26) of [chapter 4](04-least-squares.md) it is about the duration
divided by twice the correlation time: with 5 minutes, one independent value every 10 minutes (exercise 19.6).

![Error of simulated Melbourne-Wübbena values and of their running mean for a high and a low satellite](figures/ch19-wide-lane.svg)

*Simulation with a correlation time of 5 minutes. Dots: single values, lines: mean since the start. The mean of the high satellite is safe
after a minute. That of the low satellite would be rounded to the wrong integer in the first six minutes.*

Measured with pygnsslab at four stations: means over 10 minutes are wrong by 0.05 cycles for high and by 0.12 cycles for low satellites (68
% of the cases). Wide lanes of satellites above 25 to 40 degrees can be fixed after a minute, low ones need more than ten. There are two
ways to turn this into a rule: a fixed minimum time such as ten minutes for all, or a model of the accuracy that depends on elevation and
duration.

**The bias of the receiver.** $w_r$ is common to all satellites of a group. One can take differences between satellites, or look for the
common fractional part of all arcs: try the values 0.00, 0.05, ..., 0.95, take the one with which most arcs lie close to an integer, and
refine it by a circular mean. The second method uses all satellites and does not depend on the quality of a single reference.

**The antenna corrections.** The Melbourne-Wübbena combination is free of the geometry, but only of the part that is equal on both
frequencies. Corrections $d_1$ and $d_2$ of the phase centres on the two frequencies ([chapter 11](11-antennas.md)) enter it with

```math
\frac{f_1d_1-f_2d_2}{f_1-f_2}-\frac{f_1d_1+f_2d_2}{f_1+f_2}=\frac{2f_1f_2}{f_1^2-f_2^2}\,(d_1-d_2)=3.97\,(d_1-d_2)\quad\text{for L1, L2}. \tag{19.11}
```

A difference of 2 cm between the L1 and L2 phase centres becomes 8 cm, almost a tenth of a wide-lane cycle, and it changes with the
elevation. It has to be corrected before averaging.

## 19.6 Step two: the narrow lane

With $N_{WL}$ known, the second equation (19.9) gives a real-valued $N_1$. Its precision is that of the ionosphere-free ambiguity in the
filter: 1 cm is 0.09 cycles, 2.7 cm are a quarter of a cycle. Here the filter needs its time. The Melbourne-Wübbena combination does not
depend on the geometry; the ionosphere-free ambiguity does. It gets precise only when the satellites have moved
([chapter 15](15-precise-point-positioning.md)).

But the ambiguities are highly correlated, because they share the uncertain position, clock and zenith delay. So the methods of
[chapter 17](17-integer-ambiguities.md) are applied to the vector of all narrow lanes: decorrelation, search ([Teunissen, 1995][teunissen-1995]), ratio test, partial
resolution. The integers are found when the single standard deviations are still several tenths of a cycle.

**What if a wide lane was wrong?** Suppose we took $N_{WL}+1$ instead of $N_{WL}$. Then the narrow lane changes by $-\beta_{WL}/\lambda_{NL}$, see the
last column of the table in section 19.2. For GPS L1/L2 this is $-3.529$. The fractional part becomes 0.47, exactly between two integers.
The error is noticed as soon as the float solution is good. For Galileo E1/E5a it is $-2.949$, only 0.05 from an integer. Here a wrong wide
lane is followed by a wrong narrow lane, and hardly anything looks suspicious. The good news is that the position does not suffer much: the
ionosphere-free ambiguity $\lambda_{NL}N_1+\beta_{WL}N_{WL}$ changes only by $0.051\times10.9$ cm $=5.6$ mm. For BeiDou B1I/B3I the fraction is
0.34.

## 19.7 Both steps with numbers

Now a user observes the two satellites of section 19.3 for 30 minutes. His filter gives the ambiguity with an uncertainty of 12 mm. He
receives $w$ and $d$ from the network.

```python
rng = np.random.default_rng(11)
P, L, A_float = arc(np.array([23, -14]), 30, 0.012, rng)
series = melbourne_wuebbena(P, L)
print("minutes   mean of the Melbourne-Wuebbena values   minus the bias w")
for minutes in (1, 5, 10, 20, 30):
    print(f"{minutes:7d} {series[:2 * minutes + 1].mean():26.3f} {series[:2 * minutes + 1].mean() - w:25.3f}")
N_wl = np.round(series.mean() - w)

n1 = (A_float - beta_wl * N_wl) / lam_n
N_1 = np.round(n1 - d)
A_fixed = lam_n * (N_1 + d) + beta_wl * N_wl
truth = lam_n * 23 + beta_wl * 37 + a1 * (phase_bias[0] - code_bias[0]) + a2 * (phase_bias[1] - code_bias[1])
print(f"float ambiguity {A_float:.4f} m;  minus beta_WL * {N_wl:.0f}, in narrow lanes: {n1:.3f};  minus d: {n1 - d:.3f}  ->  {N_1:.0f}")
print(f"error of the ambiguity: float {1000 * (A_float - truth):.1f} mm, fixed {1000 * (A_fixed - truth):.1f} mm")
print(f"with the wrong wide lane {N_wl + 1:.0f}: {(A_float - beta_wl * (N_wl + 1)) / lam_n - d:.3f}")

osb = signal_biases(w, d, dcb=-1.25)
corrected = melbourne_wuebbena(P - osb[:2, None], L - osb[2:, None]).mean()
print(f"the same with signal biases: wide lane {corrected:.3f}, narrow lane {(A_float - a1 * osb[2] - a2 * osb[3] - beta_wl * N_wl) / lam_n:.3f}")
```

```text
minutes   mean of the Melbourne-Wuebbena values   minus the bias w
      1                     34.712                    34.788
      5                     34.754                    34.829
     10                     34.663                    34.738
     20                     34.834                    34.910
     30                     34.866                    34.941
float ambiguity 16.7694 m;  minus beta_WL * 35, in narrow lanes: 33.263;  minus d: 32.846  ->  33
error of the ambiguity: float -17.3 mm, fixed -0.8 mm
with the wrong wide lane 36: 29.317
the same with signal biases: wide lane 34.941, narrow lane 32.846
```

Without the biases the user would have seen 34.87 and 33.26. The second number is far from an integer, and nothing would have told him that
the first one is right by luck. With the biases the values are 34.94 and 32.85. The remaining 0.15 of the narrow lane is the error of the
float solution. The fixed ambiguity is right to a millimetre, although the float value was wrong by 17 mm.

Look at the integers themselves: 35 and 33. The simulation used $N_1=23$ and $N_2=-14$, so the "true" values would be 37 and 23. This is not
an error. The network has chosen its biases with other whole cycles, and (19.9) shows that only the sum of integers and biases has a
meaning. The ambiguity in metres is what the position needs, and that is right. The last line shows the equivalence of section 19.4: the
user who subtracts signal biases from his observations gets the same two numbers.

## 19.8 Step three: the fixed solution

The integers of the combinations $\nabla N_1$, or of the transformed ones that passed the test, are known now. The float state of the
filter, with position, clock, zenith delay and all ambiguities, is conditioned on them with equation (17.11): each row of $\mathbf C$
contains the difference of two ambiguity states divided by $\lambda_{NL}$, and $\mathbf c$ the integers plus the known parts
$\beta_{WL}\nabla N_{WL}/\lambda_{NL}$ and the biases. (If the observations were corrected with OSBs, the biases are already gone.)

**Why not tell the filter?** It would be tempting to feed the integers back as observations without noise. Then all following epochs would
be precise. But if one of them is wrong, all following epochs are wrong too, and the filter is so sure of itself that it rejects the good
observations instead. The alternative is to derive the fixed solution anew from the float state at every epoch, and to leave the filter
alone. A wrong decision then affects a single epoch, and a later and better float solution corrects it automatically. The cost is one
integer search per epoch, which takes milliseconds. This is the way pygnsslab works. A compromise is to *hold* the integers of the last
accepted solution outside the filter as long as the arcs continue and the float solution does not contradict them. This bridges epochs in
which the test fails by a narrow margin.

**Static sessions.** At the end of a session at one point there are many arcs: satellites that have set, and arcs that were interrupted. If
their ambiguities stay in the filter as constants, all of them can be fixed together at the end, with the wide lanes from the complete arcs.
The final position then rests on all integers of the session. On a full day with two constellations these were 56 to 382 ambiguities at 13
stations (measured with pygnsslab).

**Smoothed solutions.** For a moving receiver whose data are processed afterwards, the smoother ([chapter 5](05-kalman-filter.md)) gives at
every epoch a float state that contains the data before and after it. Its ambiguities are as precise at the beginning of an arc as at its
end. Resolving the integers from these states fixes also the epochs in which the forward filter was still converging.

## 19.9 The same with real data

The repository contains three hours of GPS data of the station ZIMM and the products of CODE for that day ([Dach et al., 2026][dach-2026]). We run the PPP engine of
pygnsslab with ambiguity resolution and look at the ambiguities of all arcs longer than ten minutes, first with and then without the phase
biases of the satellites.

```python
from pygnsslab import pipeline
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ppp import PPPConfig

data = "tests/data/"
solution = pipeline.ppp_files(
    io.read_rinex_obs(data + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz"), data + "COD0OPSFIN_20241000000_ORB_sample.SP3.gz",
    data + "COD0OPSFIN_20241000000_CLK_sample.CLK.gz", data + "igs20_sample.atx.gz", osb_file, data + "COD0OPSFIN_20241000000_01D_01D_ERP.ERP.gz",
    config=PPPConfig(systems="G", mode="static", ambiguity_resolution=True, record_arcs=True),
    attitude=data + "COD0OPSFIN_20241000000_ATT_sample.OBX.gz", satellite_antex=data + "igs20_2309_satellites_sample.atx.gz")

arcs = solution.extra["arcs"]
use = np.where(arcs["mw_span"] >= 600.0)[0]
ref = np.argmax(arcs["mw_span"][use])                             # reference: the longest arc
between = lambda v: np.delete(v - v[ref], ref)                    # differences to the reference satellite
fraction = lambda v: v - np.round(v)
beta = np.array([[bias.phase_osb(arcs["satellite"][i], arcs["signals"][i][k]) for k in (1, 3)] for i in use])

wide = between(arcs["mw_mean"][use])                              # bias-corrected means of equation (19.7)
N_wl = np.round(wide)
narrow = (between(arcs["float"][use]) - beta_wl * N_wl) / lam_n      # equation (19.9)
wide_raw = wide + between((f1 * beta[:, 0] - f2 * beta[:, 1]) / (f1 - f2)) / lam_w
narrow_raw = narrow + between(a1 * beta[:, 0] + a2 * beta[:, 1]) / lam_n
rms = lambda v: np.sqrt(np.mean(fraction(v) ** 2))
print("arcs:", wide.size, "  RMS distance from an integer [cycles] (0.29 would be pure chance)")
print(f"without phase biases: wide lane {rms(wide_raw):.2f}, narrow lane {rms(narrow_raw):.2f}")
print(f"with phase biases   : wide lane {rms(wide):.2f}, narrow lane {rms(narrow):.2f}")

known = np.array([4331296.7974, 567556.2244, 4633134.1571])
lat, lon, _ = (float(v) for v in ecef_to_geodetic(known))
for name, xyz in (("float", solution.info["float_final_xyz"]), ("fixed", solution.final_xyz)):
    print(f"{name} position minus known, east, north, up [mm]:", (1000 * ecef_to_enu(xyz - known, lat, lon)).round(1))
print("final ambiguities:", solution.info["final_ambiguities"]["fixed"], "of", solution.info["final_ambiguities"]["candidates"], "fixed")
```

```text
arcs: 16   RMS distance from an integer [cycles] (0.29 would be pure chance)
without phase biases: wide lane 0.31, narrow lane 0.36
with phase biases   : wide lane 0.08, narrow lane 0.05
float position minus known, east, north, up [mm]: [-5.7  0.7 11.8]
fixed position minus known, east, north, up [mm]: [-2.   1.2  9.1]
final ambiguities: 16 of 16 fixed
```

![Distance of wide-lane and narrow-lane ambiguities from integers without and with satellite phase biases](figures/ch19-fractions.svg)

*Measured: 16 arcs of the station ZIMM relative to a reference satellite. Without the satellite phase biases (circles) the fractional parts
are spread evenly. With them (dots) they gather near zero.*

An evenly spread number has a mean square distance from the nearest integer of $\int_{-1/2}^{1/2}x^2dx=1/12$, that is 0.29 as a standard
deviation. Without the biases we find about this value, that is pure chance. With them the narrow lanes lie within 0.1 cycles, one
centimetre, of an integer. Remember what these numbers are made of: a receiver in Switzerland, orbits and clocks from Bern computed with
stations all over the world, antenna calibrations, tides, troposphere. All of it fits together to a centimetre, otherwise the integers would
not appear. The final position from these three hours of GPS alone improves in the east component from 6 to 2 mm. The height hardly changes,
a point to which section 19.15 returns.

## 19.10 Products must be consistent

A baseline forgives many errors of the model, because they are common to both receivers. The integers of PPP forgive nothing that differs
between satellites and is larger than a centimetre or two. The most important sources of trouble:

* **Clocks and biases from different sources.** The narrow-lane bias is defined relative to one clock product. With another product the
  ambiguities are fractional, even if both clocks are excellent. The same holds for wide-lane and narrow-lane biases (section 19.3).
* **The antenna offsets of the satellites.** The clocks were computed with certain values of the phase centre offset. If the user takes
  others, the difference enters every distance. An offset that is wrong by $\delta z$ in the direction to the Earth changes the range by
  $\delta z\cos\eta$, where the nadir angle $\eta$ is at most 14°. That is almost a constant per satellite: it hides in the float ambiguity
  and is harmless for a float solution. For integers it is a bias. Example: between two versions of the antenna file, the offset of one GPS
  satellite (G28) was changed by 27 mm. This is 0.25 narrow-lane cycles. The file of the time of the product has to be used ([Kouba, 2015][kouba-2015], section 5.3.3), not the newest
  one.
* **The attitude of the satellites.** The wind-up and the offset of the antenna depend on the orientation. In the shadow of the Earth and
  near it, satellites do not follow the simple model ([chapter 11](11-antennas.md)). If user and analysis centre assume different yaw
  angles, the wind-up differs. A difference of 90° is a quarter of a cycle on both frequencies, $0.25\lambda_{NL}=2.7$ cm. For this reason
  analysis centres publish the attitude they used ([Loyer et al., 2021][loyer-2021]).
* **Corrections on both lanes.** The antenna corrections belong into the Melbourne-Wübbena combination as well, see (19.11).
* **The sign.** By the convention of the SINEX-BIAS format a bias is *subtracted* from the observation ([Schaer, 2018][schaer-2018]). With the wrong sign
  nothing fits, and one can see it at once in a picture like the one above.

## 19.11 Which signals share a bias

A receiver reports, for example, the phase `L1C` or `L1W`, the code `C1C` or `C1W`. A product contains biases for some of these signals but
not always for all. Two rules help, and one warning.

* **Phases of one frequency are aligned to each other.** By the convention of RINEX 3 ([Romero, 2020][romero-2020], section 5.2.12) the known quarter-cycle shifts between the tracking
  modes of one carrier are removed ([chapter 6](06-signals.md)). The analysis centres publish the same phase bias for all modes of a band.
  So the bias of `L1W` may be used for `L1C`.
* **Codes are different signals.** `C1C` and `C1W` of GPS differ by up to a few nanoseconds, that is by a metre or so ([Kouba, 2015][kouba-2015], section 5.3.4). One metre in the code
  of L1 changes the wide lane by 0.65 cycles. A code bias may only be replaced by that of another *component of the same signal*, such as
  the data and the pilot channel of Galileo E1 (`C1B`, `C1C`, `C1X`).
* **Receivers make groups.** The receiver biases $w_r$ and $d_r$ depend on the signals that the receiver uses. Differences are allowed only
  between satellites that are tracked in the same way. If a receiver uses `L2W` for old and `L2X` for new satellites, it splits one
  constellation into groups, each of which loses one ambiguity to its reference. It is better to use one signal for all satellites, even if
  another one is a little less noisy.

How much depends on this was measured with pygnsslab with three stations: with the products of one centre that contain only `L1W` and `L2W`
the share of fixed epochs was 0 % when exact names were demanded, and 89 % when the rules above were applied. Where both variants worked,
the coordinates were the same within the noise.

## 19.12 Three frequencies

GPS, Galileo and BeiDou transmit on three or more frequencies. Each pair of frequencies has its own wide lane. For close frequencies the
wavelength becomes very long:

```python
print("pair                     wavelength [m]   noise of one epoch [cycles]")
for name, fa, fb in (("extra-wide  L2 - L5  ", 1227.60e6, 1176.45e6), ("wide        L1 - L2  ", 1575.42e6, 1227.60e6), ("wide        L1 - L5  ", 1575.42e6, 1176.45e6),
                     ("extra-wide  E5b - E5a", 1207.14e6, 1176.45e6), ("wide        E1 - E5a ", 1575.42e6, 1176.45e6)):
    wavelength = C / (fa - fb)
    code = 0.3 * np.hypot(fa, fb) / (fa + fb)                     # code 0.3 m, phase 3 mm
    phase = 0.003 * np.hypot(fa, fb) / (fa - fb)
    print(f"{name} {wavelength:14.2f} {np.hypot(code, phase) / wavelength:21.3f}")
```

```text
pair                     wavelength [m]   noise of one epoch [cycles]
extra-wide  L2 - L5             5.86                 0.040
wide        L1 - L2             0.86                 0.249
wide        L1 - L5             0.75                 0.286
extra-wide  E5b - E5a           9.77                 0.027
wide        E1 - E5a            0.75                 0.286
```

The **extra-wide lane** has a noise of a few hundredths of a cycle and can be fixed from a single epoch. The usual cascade is: extra-wide
lane, wide lane, narrow lane, each with the help of the one before ([Geng and Bock, 2013][geng-bock-2013]).

One might expect that three frequencies solve the waiting problem. They do so only in part. A fixed extra-wide lane is a distance without
ambiguity, but its noise is that of the phase multiplied by $\sqrt{f_2^2+f_5^2}/(f_2-f_5)=33$, about 10 cm, and it contains the ionosphere.
That is better than the code, but not good enough to decide between narrow lanes of 11 cm. The last step still needs the geometry to change,
or the ionosphere to be known. In our tests with an uncombined PPP on two and three frequencies ([chapter 16](16-uncombined-ppp.md)) the
third frequency did not shorten the time to the first fix (12.8 minutes with two, 15.3 minutes with three frequencies).

**Uncombined processing** makes the lanes superfluous as a recipe. If the filter carries one ambiguity per satellite *and frequency* and the
ionospheric delays as unknowns, all integers go into one vector, and the Z-transformation of [chapter 17](17-integer-ambiguities.md) finds
the wide lanes, extra-wide lanes and all better combinations by itself. The observations are corrected with the OSBs of each signal ([Geng et al., 2022b][geng-2022b]), and
differences between satellites of one group divided by $\lambda_j$ are integers, exactly as in a baseline.

## 19.13 How long until the first fix?

The time from the start to the first fixed solution is the **time to first fix**. What determines it?

1. **The change of the geometry.** This is the main reason. As long as the satellites have not moved, position, zenith delay and ambiguities
   cannot be separated ([chapter 15](15-precise-point-positioning.md)). A higher observation rate does not help much.
2. **The number of satellites and constellations.** Each satellite brings one new ambiguity but two observations at every epoch.
3. **The code.** Its noise and reflections decide about the wide lanes and about the start of the float solution.
4. **The rules.** A minimum time for the wide lanes, a strict threshold of the ratio test, and the requirement that a partial set must give
   a good position delay the fix, for safety.
5. **What is known of the ionosphere.** If the delays were known to some centimetres, the two or three frequencies would determine the
   integers much faster.

The figure shows the success rate of a model without data, for a moving receiver.

![Success rate of the ambiguities of PPP over the observation time](figures/ch19-success.svg)

*Simulation: bootstrapped success rate of all ambiguities of a moving receiver (two frequencies, ionospheric delays estimated, median of
seven start times). Solid: ionosphere unknown. Broken lines: GPS and Galileo with an ionosphere that is known to 5 cm and to 2 cm, as a
regional network can deliver it.*

In this simulation 99 % are reached after 24 minutes with GPS and after 11.5 minutes with GPS and Galileo. Measured with pygnsslab, one-hour
sessions in which the filter starts from nothing (192 sessions of eight stations):

| | GPS | GPS and Galileo |
|---|---:|---:|
| first fixed epoch, median / 90 % of the sessions | 23 / 40 min | 10 / 23 min |
| fixed epochs after the first 30 minutes | 88 % | 98 % |
| horizontal RMS of the fixed epochs | 8.9 mm | 7.5 mm |
| horizontal RMS of the float solution at the same epochs | 80 mm | 56 mm |
| fixed epochs that are more than 5 cm off | 7 of 12 739 | 10 of 17 540 |

With other rules (a threshold of the ratio that depends on the number of ambiguities, holding, wide lanes by their accuracy) and BeiDou-3 as
a third system the median fell to 6 minutes in a kinematic test. But the study also shows the price: with GPS and Galileo alone the same
rules gave four times as many wrong epochs as the cautious ones, 37 instead of 9. An early fix and a safe fix are opposite aims.

## 19.14 False fixes

All that [chapter 17](17-integer-ambiguities.md) says about wrong integers applies here, with two additions.

* **The float solution of PPP has more systematic errors.** Orbits, clocks and the troposphere are not reduced by a difference. After hours
  the formal standard deviations of the ambiguities are far too small. A single biased ambiguity can then be rounded to the wrong integer
  with apparent certainty and pull the others along. In 24-hour solutions of one station this happened for up to an hour and shifted the
  height by up to 19 cm, with an excellent ratio. The *misfit* (17.31), the weighted square sum of the changes per integer, revealed it: up
  to 87 for right fixes, 476 and more for the wrong ones.
* **The height and the troposphere.** The most likely wrong integer sets are those that look like a change of the height together with the
  zenith delay. Wrong fixes in PPP therefore often show up in the height.

What can a user do? Look for jumps between float and fixed epochs. Compare the zenith delay before and after a fix. In post-processing,
compare the forward solution with the smoothed one. And do not take "fixed" as a certificate.

## 19.15 What the integers bring

Measured with pygnsslab: static sessions of eight stations on one day, products of CODE, GPS and Galileo, RMS against the coordinates of
CODE in millimetres.

| session | fixed | float, east / north / up | fixed, east / north / up |
|---|---:|---:|---:|
| 30 min | 96 % | 30.8 / 13.8 / 31.4 | 4.0 / 4.0 / 15.3 |
| 1 h | 100 % | 17.8 / 7.4 / 19.1 | 3.4 / 3.2 / 13.0 |
| 2 h | 100 % | 8.6 / 4.3 / 12.4 | 3.0 / 2.6 / 10.6 |
| 24 h | 100 % | 1.9 / 0.9 / 4.3 | 0.6 / 1.0 / 5.1 |

* **Short sessions gain most.** Half an hour with integers is as good horizontally as many hours without.
* **East gains most.** The satellites move mainly north and south, so the east component is the one that the float ambiguities blur most
  ([chapter 15](15-precise-point-positioning.md)). With integers this weakness disappears ([Ge et al., 2008][ge-2008]).
* **The height of long sessions gains nothing.** It is limited by the troposphere and the antennas, not by the ambiguities. It can even
  become slightly worse: float ambiguities absorb some errors of the model that fixed ones cannot absorb.

For a receiver in motion on a whole day the fixed epochs have an RMS of 4 to 8 mm in east and north (9 mm at one tropical station) and 12
to 26 mm in height. In a city the picture is different. In a car drive the time between two interruptions was often little more than a
minute, and even the smoothed solution could fix only a third of the epochs.

## 19.16 PPP-RTK

Compare the lines of the figure in section 19.13. With an ionosphere that is known to 2 cm the integers are found within a minute or two.
Where could this knowledge come from? From a network of stations in the region, which resolves its own ambiguities and then knows the
ionospheric delays of its satellites to a centimetre or two. It publishes them, together with the troposphere, as additional corrections.
The user puts them into the filter as observations with a standard deviation, as in the weighted ionosphere of
[chapter 18](18-baselines.md). This is **PPP-RTK**: the parameters of PPP and the speed of RTK ([Wübbena et al., 2005][wubbena-2005]; [Odijk et al., 2016][odijk-2016]).

So the methods of the last three chapters are not competitors, but members of one family. They differ in what is known in advance.

| | satellite biases | ionosphere | first fix |
|---|---|---|---|
| PPP | unknown | unknown | none, only convergence |
| PPP-AR | from a global network | unknown | some 10 minutes |
| PPP-RTK | from a network | from a regional network | seconds to some minutes |
| short baseline | cancel | cancels | seconds |

(Times are orders of magnitude.) [Chapter 21](21-network-rtk.md) looks at the same transition from the side of the baselines.

## 19.17 Common mistakes

* **Combining products of different centres** or of different days for clocks and biases.
* **Taking the newest antenna file** for old products.
* **Averaging fractional parts without the circle.** The mean of 0.98 and 0.02 is 0.00, not 0.50.
* **Fixing wide lanes too early.** For GPS a wrong wide lane blocks the narrow lane, for Galileo it goes unnoticed.
* **Mixing tracking modes** in one group of satellites.
* **Correcting the phase biases but not the code biases.** The wide-lane bias (19.8) contains both.
* **Believing that three frequencies give instant centimetres.** Without knowledge of the ionosphere they do not.
* **Comparing the time to the first fix without the rate of false fixes.**

## Summary

* The ambiguity of PPP is $A=\lambda_{NL}N_1+\beta_{WL}N_{WL}+d_r+d^s$. The receiver part cancels between satellites, the satellite part must be
  known.
* The wide lane $N_{WL}$ follows from the mean of the Melbourne-Wübbena combination, wavelength 86 cm, bias $w^s$. The narrow lane $N_1$
  follows from the ionosphere-free ambiguity, wavelength 10.7 cm, bias $d^s$.
* A network finds the biases from the common fractional parts of many stations. Two numbers per satellite, consistent with one clock
  product, are enough.
* Fractional cycle biases, integer clocks, decoupled clocks and signal biases contain the same information in different places.
* The float solution is conditioned on the integers at every epoch, without feedback.
* Clocks, biases, antenna file and attitude must come from the same processing. 2.7 cm are a quarter of a narrow lane.
* The time to the first fix is governed by the change of the geometry and the number of satellites: about 20 minutes with one, 10 minutes
  with two constellations. Knowledge of the ionosphere shortens it to a minute or two.
* Integers improve short sessions and the horizontal position, hardly the height of long sessions.

## Exercises

**19.1** Derive $\lambda_{NL}$, $\lambda_{WL}$ and $\beta_{WL}$ for Galileo E1 and E5b (1207.14 MHz). By how much does the narrow-lane ambiguity
change if the wide lane is wrong by one? Would the error be noticed?

**19.2** The mean of the Melbourne-Wübbena combination of a satellite pair is 12.36, its bias is $-0.72$ cycles. The float ionosphere-free
ambiguity is $\nabla A=6.442$ m, its bias $\nabla d^s=0.031$ m. Find $\nabla N_{WL}$, $\nabla N_1$ and the fixed value of $\nabla A$ (GPS L1,
L2).

**19.3** Show that the Melbourne-Wübbena combination does not change if $\mu_jg$ is added to the code biases and $-\mu_jg$ to the phase
biases, and that the ionosphere-free combinations do not change either.

**19.4** An analysis centre publishes integer clocks. Write the user equation for the ionosphere-free phase, and show that the code
residuals contain $d^s$. How large can this effect be if $d^s$ is reduced to one narrow lane, and why is it harmless?

**19.5** The user's antenna file gives a satellite offset that is 40 mm larger than that of the analysis centre. Calculate the change of the
range at the nadir angles 0° and 14°. How does the effect split into a part that the ambiguity absorbs and one that remains?

**19.6** Estimate from equation (4.26) how long a Melbourne-Wübbena series must be, so that its mean has a standard deviation of 0.10
cycles, if a single value has 0.25 cycles and the correlation time is 5 minutes.

**19.7** (Computer) Repeat the network of section 19.3 with 3, 10, 30 and 100 stations, 50 times each. How does the scatter of the estimated
biases depend on the number of stations? What happens if the wide-lane bias of the network is replaced by one that is larger by one cycle,
while $d$ is kept?

**19.8** (Computer) In the example with real data, replace the phase bias of one satellite by a value that is wrong by 27 mm on both
frequencies. What happens to its wide and narrow lane?

## Where this is used

* `positioning/ambiguity.py`: `WidelaneArcs` averages the Melbourne-Wübbena values of each arc and models their accuracy,
  `_receiver_wl_bias` finds the common fraction, `Resolver.fix` performs steps one to three: `_differences_wl` forms (19.9), `_search`
  rounds the certain ambiguities one after the other and searches the rest, `_condition` is (17.11). The defaults are: arcs of at least 600
  s, wide lanes within 0.25 cycles of an integer and with a standard deviation below 0.10, at least 4 integers, `max_misfit` = 200.
  `ARConfig.fast()` contains the rules for an earlier fix.
* `positioning/ppp.py`: groups of satellites with equal signals, the antenna corrections of the Melbourne-Wübbena combination with the
  factor (19.11), the arcs kept for the end of a static session, the fixed solution from smoothed states.
* `positioning/ppp_uc.py`: uncombined PPP. Its ambiguities per frequency are resolved with `Resolver.fix_direct`, as in a baseline.
* `io/bias.py`: `BiasData.find_phase_osb` and `find_code_osb` with the substitution rules of section 19.11.
* Simplifications: the wide lanes are rounded one by one, not searched together. Code biases are
  taken at the first epoch and kept for the whole session. Phase biases are those of each epoch, which
  matters for products that give the L5 bias of some GPS satellites every 15 minutes ([chapter 20](20-glonass.md)).
* The guide ([two frequencies](../docs/guide/ppp-ambiguities.md), [three](../docs/guide/ppp-uncombined.md)) and `studies/ppp_ar_convergence` describe the options, the rules and the tests.

## Further reading

* [Ge et al. (2008)][ge-2008]: wide-lane and narrow-lane biases from a network.
* [Laurichesse et al. (2009)][laurichesse-2009]: integer recovery clocks.
* [Collins et al. (2010)][collins-2010]: decoupled clocks and the datum of the ambiguities.
* [Schaer et al. (2021)][schaer-2021]: signal biases and integer clocks of CODE.
* [Geng et al. (2022a)][geng-2022a], [Geng et al. (2022b)][geng-2022b]: signal biases of Wuhan University for all frequencies.
* [Geng and Bock (2013)][geng-bock-2013]: three frequencies.
* [Melbourne (1985)][melbourne-1985], [Wübbena (1985)][wubbena-1985]: the wide-lane combination of code and phase.
* [Odijk et al. (2016)][odijk-2016]: which parameters of PPP-RTK can be estimated.

[collins-2010]: appendix-e-bibliography.md#collins-2010
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-2022b]: appendix-e-bibliography.md#geng-2022b
[geng-bock-2013]: appendix-e-bibliography.md#geng-bock-2013
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[laurichesse-2009]: appendix-e-bibliography.md#laurichesse-2009
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[schaer-2021]: appendix-e-bibliography.md#schaer-2021
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
