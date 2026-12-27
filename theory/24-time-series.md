# 24. Coordinates over the years

The ground is not fixed. Continents drift by centimetres per year, the land rises where ice sheets have melted, cities sink where water is pumped, and an earthquake moves a station by decimetres within a minute. If we determine the position of a station again and again over years, we can
see all of this. This chapter explains how daily positions become a velocity, and above all how well we know it. The second question is the harder one. It leads us to a kind of noise that does not average out.

We need daily positions from [chapter 15](15-precise-point-positioning.md) (or 18 and 22), the local axes east, north and up and the plate motions from [chapter 3](03-coordinates.md), and least squares from [chapter 4](04-least-squares.md).

## 24.1 From positions to a time series

For every chosen day we have one position of the station: a static solution with all data of the day, as geocentric coordinates $\mathbf r_i$ at the epoch $t_i$ (the middle of the day). Numbers like 4 075 580.2399 m tell us little. We therefore choose a reference position $\mathbf r_0$, for instance the first one, and turn
the differences into the local axes,

```math
\begin{pmatrix}e_i\\n_i\\u_i\end{pmatrix}=\mathbf R_{\text{ENU}}\,(\mathbf r_i-\mathbf r_0) \tag{24.1}
```

with the rotation matrix $\mathbf R_{\text{ENU}}$ of chapter 3, taken once at $\mathbf r_0$ and then kept. The result is three *time series*: east, north and up. They are treated one after the other. In the following, $y_i$ stands for a value of any of them.

![Four years of monthly positions of a station in Vanuatu with the motion model](figures/ch24-port-vila.svg)

*Measured with pygnsslab: one position per month of the station Port Vila (Vanuatu), and the motion model of the next section. The motion of the plates carries the station to the west by 59 mm per year. On 17 December 2024 an earthquake displaced it by 44 mm to the west, 25 mm to the south and 57 mm down.*

The figure shows everything that can happen. A straight trend. Small waves that repeat every year. A jump. And scatter.

## 24.2 The motion model

We describe a component by a motion model, also called *trajectory model* ([Bevis and Brown, 2014][bevis-brown-2014]):

```math
y(t)=a+v\,(t-t_0)+\sum_{P}\left(c_P\cos\frac{2\pi t}{P}+s_P\sin\frac{2\pi t}{P}\right)+\sum_kg_k\,H(t-\tau_k)+\varepsilon(t) \tag{24.2}
```

* $a$ is the position at the epoch $t_0$, and $v$ the *velocity*, the unknown we care about most.
* The sums over the periods $P=1$ year and $P=\frac12$ year describe the *seasonal motion* ([Blewitt and Lavallée, 2002][blewitt-lavallee-2002]). A real annual wave is not a pure sine; the second period allows a different shape of summer and winter.
* $g_k$ is a *step* at the known time $\tau_k$. $H(x)$ is 0 for $x<0$ and 1 for $x\ge0$. Steps occur when the antenna is changed or in an earthquake.
* $\varepsilon$ is the noise, the subject of half of this chapter.

Time is counted in years of 365.25 days.

**Amplitude and phase.** Why cosine *and* sine? A wave with the amplitude $C$ and its maximum at the time $t_m$ is $C\cos(2\pi(t-t_m)/P)$. In this form $t_m$ enters nonlinearly. The addition theorem gives

```math
C\cos\frac{2\pi(t-t_m)}{P}=\underbrace{C\cos\frac{2\pi t_m}{P}}_{c_P}\cos\frac{2\pi t}{P}+\underbrace{C\sin\frac{2\pi t_m}{P}}_{s_P}\sin\frac{2\pi t}{P} \tag{24.3}
```

which is linear in $c_P$ and $s_P$. After the adjustment one returns to the readable quantities:

```math
C=\sqrt{c_P^2+s_P^2},\qquad t_m=\frac{P}{2\pi}\,\mathrm{atan2}(s_P,c_P),\qquad
\sigma_C^2=\frac{1}{C^2}\begin{pmatrix}c_P&s_P\end{pmatrix}\mathbf Q_{cs}\begin{pmatrix}c_P\\s_P\end{pmatrix} \tag{24.4}
```

The last formula is the propagation of variances with the derivatives $\partial C/\partial c_P=c_P/C$ and $\partial C/\partial s_P=s_P/C$.

**The design matrix.** The model is linear in all unknowns. With one step the row of the epoch $t_i$ is

```math
\begin{pmatrix}1&t_i-t_0&\cos2\pi t_i&\sin2\pi t_i&\cos4\pi t_i&\sin4\pi t_i&H(t_i-\tau_1)\end{pmatrix} \tag{24.5}
```

and the solution $\hat{\mathbf x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}\mathbf A^\top\mathbf R^{-1}\mathbf y$ is that of chapter 4. Three practical remarks:

* $t_0$ is best put in the middle of the series. Offset and velocity are then nearly uncorrelated, and the numbers stay small.
* A step before the first or after the last position, or two steps without data between them, cannot be determined. Such columns are linear combinations of others and must be left out.
* Positions far away from the model (*outliers*) falsify everything. One estimates the model, computes the residuals, and leaves out those that are larger than five times their typical size. This is repeated until nothing changes. The "typical size" must not itself be spoiled by the outliers. One uses the *median* of the
  absolute residuals. For normally distributed values half of them are smaller than $0.6745\sigma$, so

```math
\hat\sigma=1.4826\cdot\mathrm{median}\,\lvert\hat v_i-\mathrm{median}(\hat v)\rvert,\qquad 1.4826=1/0.6745 \tag{24.6}
```

## 24.3 How accurate is a velocity? The simple answer

Suppose the noise is *white*: the errors of different days are independent and have the same standard deviation $\sigma$. We look at offset and velocity only. For a straight line chapter 4 gives

```math
\sigma_v=\frac{\sigma}{\sqrt{\sum_i(t_i-\bar t)^2}} \tag{24.7}
```

Let $N$ positions be spread evenly over the time $T$. The mean of $(t-\bar t)^2$ over an interval of the length $T$ is $\frac1T\int_{-T/2}^{T/2}t^2dt=T^2/12$. Hence

```math
\sigma_v\approx\frac{\sqrt{12}\,\sigma}{T\sqrt N} \tag{24.8}
```

An example: heights with $\sigma=4$ mm, every day for four years, $N=1461$. Then $\sigma_v=3.46\cdot4/(4\cdot38.2)=0.09$ mm per year. This sounds wonderful. It is wrong, by a factor between five and ten. Sections 24.5 to 24.8 explain why.

## 24.4 Why at least two and a half years?

First another trap, which has nothing to do with noise. Let a station with no velocity at all move up and down once a year, $y=C\sin(2\pi t+\varphi)$. We observe it for a time $T$ and fit a straight line. Which velocity do we find?

We count the time from the middle of the observations. For dense, evenly spaced data the slope of the line is the integral version of $\sum ty/\sum t^2$:

```math
\delta v=\frac{12}{T^3}\int_{-T/2}^{T/2}t\,C\sin(2\pi t+\varphi)\,dt \tag{24.9}
```

By the addition theorem $\sin(2\pi t+\varphi)=\sin2\pi t\cos\varphi+\cos2\pi t\sin\varphi$. The product $t\cos2\pi t$ is odd and its integral vanishes. The other part is integrated by parts:

```math
\int_{-T/2}^{T/2}t\sin2\pi t\,dt=\left[-\frac{t\cos2\pi t}{2\pi}\right]_{-T/2}^{T/2}+\int_{-T/2}^{T/2}\frac{\cos2\pi t}{2\pi}dt=-\frac{T\cos\pi T}{2\pi}+\frac{\sin\pi T}{2\pi^2}
```

The largest velocity error, for the worst phase $\varphi$, is therefore

```math
\lvert\delta v\rvert_{\max}=\frac{6C}{\pi T^2}\left\lvert\cos\pi T-\frac{\sin\pi T}{\pi T}\right\rvert \tag{24.10}
```

Look at the structure. The factor $6C/(\pi T^2)$ falls quickly with the length of the series. The bracket oscillates. It is about 1 for whole years and zero where $\tan\pi T=\pi T$, which is close to $T=1.43,\ 2.46,\ 3.47$ years, a little less than one and a half, two and a half, three and a half years.

| $T$ [years] | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| error for $C=1$ mm [mm/yr] | 4.86 | 1.91 | 0.18 | 0.48 | 0.04 | 0.21 | 0.12 | 0.08 |

With an annual height signal of 5 mm, one year of data gives a velocity that may be wrong by 10 mm per year. After two and a half years only 0.2 mm per year are left, and later the error never exceeds about 1 mm per year.

One may object that (24.2) contains the seasonal terms, so they cannot falsify the velocity. This is true if the seasonal motion is the same every year. In a short series, however, the separation is weak: trend and wave look alike within one year. And real seasons differ from each other. [Blewitt and Lavallée (2002)][blewitt-lavallee-2002] studied the problem in detail and recommended
2.5 years as the shortest series from which a velocity should be taken for scientific use. They also pointed out the advantage of whole years plus a half.

![Error of the velocity caused by a seasonal motion against the length of the series](figures/ch24-annual-bias.svg)

*Largest velocity error caused by an annual motion of 1 mm amplitude if only a straight line is fitted, equation (24.10). The dashed line is the envelope $6/(\pi T^2)$.*

## 24.5 Noise with a memory

Formula (24.8) contains $\sqrt N$. It claims that ten times more positions make the velocity three times better. If that were true, one could divide each day into 24 hours and gain another factor of five. Everybody feels that something is wrong here. The errors of two neighbouring hours are not independent. Neither are those of two neighbouring days.

Many things disturb a daily position: the water vapour of the weather, errors of the orbits, reflections at the wet or snowy ground, the pressure of air and water on the crust, the pillar of the antenna that bends in the sun. Each of them has its own time scale, from hours to decades. Together they produce noise that has a *memory*.

### Three kinds of noise

A useful tool is the *power spectrum*. Every series can be thought of as a sum of waves of different frequencies $f$ (cycles per year). The spectrum $P(f)$ says how strong the waves of each frequency are. For coordinates one finds, to a good approximation, a power law ([Williams, 2003][williams-2003])

```math
P(f)=\frac{P_0}{f^{\,\kappa}} \tag{24.11}
```

with the *spectral index* $\kappa$. Three whole numbers have names.

* $\kappa=0$, **white noise.** All frequencies are equally strong. Every value is independent of the others. Averaging helps.
* $\kappa=2$, **random walk.** Every value is the one before plus an independent step, like the position of a walker who tosses a coin before every step. The variance grows with time without limit.
* $\kappa=1$, **flicker noise.** It lies between the two. Between $f_1$ and $f_2$ it contains the power $\int_{f_1}^{f_2}df/f=\ln(f_2/f_1)$. This depends on the *ratio* of the frequencies only: the variations between one and ten days are as large as those between one and ten years. Flicker noise looks the same whether one looks at a month or at a decade. It has no
  natural time scale.

[Zhang et al. (1997)][zhang-1997] examined the daily positions of a network in California and found a mixture of white and flicker noise. This has been confirmed many times, for example with 954 series of 414 sites by [Williams et al. (2004)][williams-2004].

![White noise, flicker noise and random walk with the same scatter](figures/ch24-noise.svg)

*Simulated series of four years with a scatter of 1 mm. White noise fluctuates around zero. In flicker noise one sees slow waves and apparent trends that mean nothing. A random walk wanders away. The straight lines are fitted velocities; the true velocity is zero.*

### What it does to a velocity

For **random walk** the calculation is easy. Let the values be equally spaced, $x_i=x_{i-1}+v\Delta t+w_i$ with independent steps $w_i$ of the standard deviation $\sigma_w$. The differences $x_i-x_{i-1}$ are then independent observations of $v\Delta t$, all with the same weight. The best estimate is their mean,

```math
\hat v=\frac{1}{(N-1)\Delta t}\sum_{i=2}^N(x_i-x_{i-1})=\frac{x_N-x_1}{T} \tag{24.12}
```

All values between the first and the last cancel. They contain no information about the velocity! The standard deviation is

```math
\sigma_v=\frac{\sigma_w\sqrt{N-1}}{T}=\frac{\sigma_{rw}}{\sqrt T},\qquad \sigma_{rw}=\frac{\sigma_w}{\sqrt{\Delta t}} \tag{24.13}
```

$\sigma_{rw}$ (in mm per $\sqrt{\text{year}}$) describes the noise independently of the sampling. The result does not depend on $N$ at all. More positions per year are useless. Only a longer series helps, and only with the square root of the time.

For **flicker noise** there is no such short derivation. [Williams (2003)][williams-2003] gives the formulas. We compute it numerically below. The result: like random walk, the accuracy depends hardly on the number of positions, and it improves with about $1/T$.

## 24.6 A recipe for flicker noise: fractional differencing

To calculate with noise in least squares we need its covariance matrix. For this we use a beautiful idea ([Hosking, 1981][hosking-1981]).

Let $B$ be the operator that shifts a series back by one step, $Bx_i=x_{i-1}$. A random walk satisfies $x_i-x_{i-1}=w_i$, that is

```math
(1-B)\,x=w \tag{24.14}
```

with white noise $w$. In words: differencing once turns random walk into white noise. White noise needs no differencing, $(1-B)^0x=w$. Flicker noise lies in the middle. So we difference it "half a time":

```math
(1-B)^{\kappa/2}\,x=w\qquad\Rightarrow\qquad x=(1-B)^{-\kappa/2}\,w \tag{24.15}
```

What can a fractional power of an operator mean? We expand it into a power series, as one does with a number. For $\lvert z\rvert<1$ the binomial series is

```math
(1-z)^{-\kappa/2}=\sum_{i=0}^\infty h_iz^i \tag{24.16}
```

**The coefficients.** Let $d=\kappa/2$ and $F(z)=(1-z)^{-d}$. Its derivative is $F'=d(1-z)^{-d-1}$, so $(1-z)F'=dF$. We insert the series and compare the coefficients of $z^{i-1}$ on both sides:

```math
i\,h_i-(i-1)\,h_{i-1}=d\,h_{i-1}\qquad\Rightarrow\qquad h_0=1,\quad h_i=h_{i-1}\,\frac{i-1+\kappa/2}{i} \tag{24.17}
```

This is all we need. A value of the noise is a weighted sum of the present and all earlier independent disturbances:

```math
x_i=\sum_{j=0}^{i}h_j\,w_{i-j} \tag{24.18}
```

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| white, $\kappa=0$ | 1 | 0 | 0 | 0 | 0 | 0 |
| flicker, $\kappa=1$ | 1 | 0.5 | 0.375 | 0.313 | 0.273 | 0.246 |
| random walk, $\kappa=2$ | 1 | 1 | 1 | 1 | 1 | 1 |

White noise forgets everything at once. Random walk forgets nothing. Flicker noise forgets, but ever more slowly: for large $j$ the coefficients behave like $1/\sqrt{\pi j}$. After 2000 days there is still 1.3 % left of every disturbance.

*That this is really a noise with the spectrum* $1/f^\kappa$ can be seen as follows. For a wave $e^{\mathrm i\omega i}$ the shift $B$ is a multiplication with $e^{-\mathrm i\omega}$. The filter (24.15) multiplies its amplitude by $\lvert1-e^{-\mathrm i\omega}\rvert^{-\kappa/2}$ and its power by the square of this. Since
$\lvert1-e^{-\mathrm i\omega}\rvert=2\sin\frac\omega2\approx\omega$ for low frequencies, the power is $\omega^{-\kappa}$. White noise with a constant spectrum becomes noise with (24.11).

**The covariance matrix.** We write (24.18) for all epochs, $\mathbf x=\mathbf U\mathbf w$, with the triangular matrix

```math
\mathbf U=\begin{pmatrix}h_0&0&0&\cdots\\h_1&h_0&0&\cdots\\h_2&h_1&h_0&\cdots\\\vdots&\vdots&\vdots&\ddots\end{pmatrix},\qquad
\mathrm{Cov}(\mathbf x)=\mathbf U\,(\sigma_w^2\mathbf I)\,\mathbf U^\top=\sigma_w^2\,\mathbf J,\qquad \mathbf J=\mathbf U\mathbf U^\top \tag{24.19}
```

by the propagation of covariances. This matrix is used for coordinate series by [Bos et al. (2008)][bos-2008], among others.

**Missing days** are no problem. $\mathbf U$ is set up for *all* days from the first to the last, also those without a position, because the disturbances continue. Then only the rows of the days with data are kept. With $\mathbf U_s$ for the remaining rows, $\mathbf J_s=\mathbf U_s\mathbf U_s^\top$.

**The past.** (24.18) starts at the first epoch, as if the station had no past. In reality the noise began long before the first position. We could start the sum far earlier, but how early? For flicker noise the variance of $x_i$ grows without limit when the past becomes longer, because the squares $h_j^2\approx1/(\pi j)$ have no finite sum.
The way out: we do not need the variance of $x_i$. An offset $a$ is always estimated, so only *differences* of positions matter. The variance of a difference is finite even with an infinite past. We call it

```math
D_k=E\left[(x_{i+k}-x_i)^2\right] . \tag{24.20}
```

We calculate it from the spectrum. White noise with the variance $\sigma_w^2$ has the same power $\sigma_w^2/2\pi$ at every frequency $\omega$ between $-\pi$ and $\pi$. The filter (24.15) with $\kappa=1$ multiplies the power by $1/(2\sin\frac{\lvert\omega\rvert}2)$, as we have just seen. Taking the difference over $k$ steps multiplies it by $\lvert1-e^{-\mathrm ik\omega}\rvert^2=4\sin^2\frac{k\omega}2$. The variance is the sum of the power over all frequencies. With $u=\omega/2$

```math
D_k=\frac{\sigma_w^2}{2\pi}\int_{-\pi}^{\pi}\frac{4\sin^2\frac{k\omega}2}{2\sin\frac{\lvert\omega\rvert}2}\,d\omega=\frac{4\sigma_w^2}{\pi}\int_0^{\pi/2}\frac{\sin^2ku}{\sin u}\,du .
```

The integral is solved step by step in $k$. The identity $\sin^2ku-\sin^2(k-1)u=\sin((2k-1)u)\sin u$ shows that going from $k-1$ to $k$ adds $\int_0^{\pi/2}\sin((2k-1)u) du=\frac1{2k-1}$. So

```math
D_k=\frac{4\sigma_w^2}{\pi}\left(1+\frac13+\frac15+\dots+\frac1{2k-1}\right) . \tag{24.21}
```

This is the whole secret of flicker noise in one line. For white noise $D_k=2\sigma^2$, no matter how long one waits. For a random walk $D_k=k \sigma_{rw}^2$, in proportion to the time (what happened before the first position is then only a constant). For flicker noise the sum grows like $\frac12\ln k$: from a day to a month by a factor of 2.7, from a month to four years by another 1.7.

Now back to a covariance matrix. Let $\mathbf D$ contain $D_{\lvert i-j\rvert}$ and let $\mathbf H=\mathbf I-\frac1n\mathbf1\mathbf1^\top$ subtract the mean from a vector ($\mathbf1$ is a column of ones). If the values had an ordinary covariance matrix $\mathbf C$, then $D_{ij}=C_{ii}+C_{jj}-2C_{ij}$. Multiplied by $\mathbf H$ from both sides the first two terms vanish, because each of them is constant along a row or a column. What is left is

```math
\sigma_w^2\,\mathbf J=-\tfrac12\,\mathbf H\,\mathbf D\,\mathbf H , \tag{24.22}
```

the covariance matrix of the noise after subtraction of its mean value. Nothing is lost by the subtraction. The estimate of a velocity (or of an amplitude or a step) is a sum $\sum_i l_iy_i$ whose coefficients add up to zero, since a constant added to all positions must not change it; so the mean value has no influence. Only the offset itself means something else: the noise is counted from its mean over the series.

Missing days are again no problem: $D_k$ is taken for the number of days between two positions. How much does the past matter? With (24.19) the stated uncertainty of a velocity is about 10 % smaller than with (24.22) for daily and weekly positions over some years, and about 5 % smaller for monthly ones. That is not much, but it is always in the wrong direction. Therefore we use (24.22).

Now we can compute the uncertainty of a velocity for all three kinds of noise, always with a scatter of 1 mm:

```python
import numpy as np

def design(t, steps=()):
    """(24.5): offset, velocity, annual and semi-annual oscillation, steps; t in years."""
    columns = [np.ones_like(t), t - 0.5 * (t[0] + t[-1])]
    for period in (1.0, 0.5):
        columns += [np.cos(2 * np.pi * t / period), np.sin(2 * np.pi * t / period)]
    return np.column_stack(columns + [(t >= s).astype(float) for s in steps])

def difference(kappa, k):
    """Variance of the difference of two values k steps apart, k = 0, 1, 2, ...; for kappa = 1 (24.21)."""
    if kappa == 0:
        return 2.0 * (k > 0)
    if kappa == 2:
        return 1.0 * k
    return np.concatenate([[0.0], 4 / np.pi * np.cumsum(1 / (2.0 * k[1:] - 1))])

def covariance(kappa, day, scaled=True):
    """(24.22) for positions at the given days; scaled: with a mean variance of 1 about the mean value.
    The added constant, which the offset takes up, makes the matrix invertible."""
    D = difference(kappa, np.arange(day[-1] - day[0] + 1))[np.abs(day[:, None] - day[None, :])]
    J = -0.5 * (D - D.mean(axis=0) - D.mean(axis=1)[:, None] + D.mean())
    return (J / np.mean(np.diag(J)) if scaled else J) + 1.0

print("standard deviation of the velocity [mm/yr] for a scatter of 1 mm")
print("years  positions   white   flicker   random walk")
for years, every in ((4, 30), (4, 7), (4, 1), (8, 7), (16, 7)):                  # every 30, 7 or 1 days
    day = np.arange(0, int(years * 365.25), every)
    A = design(day / 365.25)
    s = [np.sqrt(np.linalg.inv(A.T @ np.linalg.solve(covariance(kappa, day), A))[1, 1]) for kappa in (0, 1, 2)]
    print(f"{years:4d}   {day.size:6d}     {s[0]:.3f}    {s[1]:.3f}      {s[2]:.3f}")
```

```text
standard deviation of the velocity [mm/yr] for a scatter of 1 mm
years  positions   white   flicker   random walk
   4       49     0.127    0.277      0.615
   4      209     0.061    0.260      0.613
   4     1461     0.023    0.256      0.613
   8      418     0.021    0.123      0.306
  16      835     0.008    0.059      0.153
```

Read the first three rows: thirty times more positions make the velocity better by a factor of 5.6 with white noise, by 8 % with flicker noise, and not at all with random walk. Then the rows 2, 4 and 5: a series four times as long is better by a factor of 8 with white noise ($T^{3/2}$ at a fixed sampling rate), by 4.4 with flicker noise (about $T$), and by 4 with random walk. (Here the *scatter*
is kept at 1 mm. With a given $\sigma_{rw}$ it grows with the length of the series, and the gain is only 2, as in (24.13).)

Two consequences for practice. **It is the length of the series that counts, not the number of positions.** And one position per week, even one per month, is nearly as good as one per day as far as flicker noise is concerned. Real positions contain white noise as well, which averages out, so that more of them do help; section 24.12 shows how much.

## 24.7 Does it matter? A test

We simulate 300 daily series of four years. All have a velocity of 12 mm per year, seasonal motion, white noise of 2 mm, and flicker noise with $\sigma_w=1.5$ mm that began eleven years before the first position. For every series we estimate the velocity twice: with ordinary least squares (white noise), and with the covariance matrix
$\mathbf R=4\mathbf I+2.25\mathbf J$ in mm², with $\mathbf J$ from (24.22). Then we compare what the formulas promise with what really happens.

```python
rng = np.random.default_rng(24)
n, past = 4 * 365, 4000
t = 20 + np.arange(n) / 365.25                                  # years since 2000
A = design(t)
truth = np.array([0.0, 12.0, 3.0, 0.0, 1.0, 0.0])               # mm, mm/yr
h = np.ones(n + past)
for i in range(1, n + past):                                    # (24.17)
    h[i] = h[i - 1] * (i - 0.5) / i

def flicker(n):
    return np.convolve(h, rng.normal(size=n + past))[past:n + past]

Y = np.column_stack([A @ truth + 1.5 * flicker(n) + rng.normal(0, 2.0, n) for _ in range(300)])

J = covariance(1, np.arange(n), scaled=False)
residuals = Y - A @ np.linalg.lstsq(A, Y, rcond=None)[0]
scatter = np.sqrt(np.sum(residuals ** 2) / (300 * (n - A.shape[1])))
print(f"scatter of the daily positions about the model: {scatter:.1f} mm")

for name, R in (("white noise only ", scatter ** 2 * np.eye(n)), ("white and flicker", 4 * np.eye(n) + 2.25 * J)):
    WA = np.linalg.solve(R, A)
    Q = np.linalg.inv(A.T @ WA)
    v = (Q @ WA.T @ Y)[1]                                       # velocities of all series
    print(f"{name}: stated {np.sqrt(Q[1, 1]):.2f} mm/yr, true scatter of the velocities {v.std():.2f} mm/yr")
```

```text
scatter of the daily positions about the model: 3.0 mm
white noise only : stated 0.07 mm/yr, true scatter of the velocities 0.61 mm/yr
white and flicker: stated 0.61 mm/yr, true scatter of the velocities 0.56 mm/yr
```

The two methods give velocities of nearly the same quality. The correct weights gain only 6 %. But what they say about their own accuracy is entirely different. Ordinary least squares is wrong by a factor of nine. Whoever believes it will "discover" motions that do not exist. The value stated with flicker noise is right: 300 series determine the true scatter only to about 4 %, and 0.56 and 0.61 differ by two such units. (Computed exactly from the covariance matrix, the standard deviations are 0.65 mm per year for ordinary least squares and 0.61 for the correct weights.) If one lets the noise begin with the first position, as in (24.19), 0.54 is stated.

![Distribution of 300 estimated velocities compared with the stated uncertainty](figures/ch24-velocities.svg)

*Simulated: velocities of the 300 series (true value 12 mm per year). Orange: the distribution that least squares with white noise promises. Blue: the one with flicker noise.*

The factor depends on the sampling and on the model. With monthly positions white noise alone is less wrong, about a factor of 1.5, because there are fewer positions whose independence is claimed.

## 24.8 Estimating the noise: maximum likelihood

In the test we knew the noise. In reality we must find out from the series itself how large the share of the flicker noise is ([Zhang et al., 1997][zhang-1997]; [Bos et al., 2008][bos-2008]). We write the covariance matrix as

```math
\mathbf R=\sigma^2\,\mathbf R_p,\qquad \mathbf R_p=(1-p)\,\mathbf I+p\,\mathbf J' \tag{24.23}
```

$\mathbf J'$ is $\mathbf J$ scaled to a mean variance of 1 (about the mean value of the series, as in the program above). $p$ is the *share of flicker noise* in the variance, a number between 0 and 1. The only additional unknowns are $\sigma^2$ and $p$.

**The likelihood.** Which $p$ fits best? We ask the question the other way round: for a given $p$, how probable are the data that we have? For normally distributed noise the probability density of the observations is

```math
L=\frac{1}{(2\pi)^{n/2}\sqrt{\det\mathbf R}}\,\exp\left(-\tfrac12\,\mathbf v^\top\mathbf R^{-1}\mathbf v\right),\qquad \mathbf v=\mathbf y-\mathbf A\mathbf x \tag{24.24}
```

The *maximum likelihood* method takes the parameters that make $L$ largest. For a fixed $\mathbf R$ this means that $\mathbf v^\top\mathbf R^{-1}\mathbf v$ must be smallest: least squares. In addition, $L$ now compares different matrices $\mathbf R$. We take the logarithm and use $\det(\sigma^2\mathbf R_p)=\sigma^{2n}\det\mathbf R_p$:

```math
\ln L=-\tfrac12\left(n\ln\sigma^2+\ln\det\mathbf R_p+\frac{\mathbf v^\top\mathbf R_p^{-1}\mathbf v}{\sigma^2}\right)+\text{const} \tag{24.25}
```

The derivative with respect to $\sigma^2$ is zero for $\hat\sigma^2=\mathbf v^\top\mathbf R_p^{-1}\mathbf v/n$. The last term is then the constant $n$, and only the first two remain. The two compete: $\ln\sigma^2$ becomes small if $\mathbf R_p$ explains the residuals well, and the determinant is the price for a matrix that would allow everything.

One improvement is needed for short series. The residuals are too small, because the $u$ unknowns of the motion model have been fitted to the same data. We know this from chapter 4, where we divided by $n-u$ and not by $n$. The corresponding correction of (24.25) is the *restricted* likelihood ([Patterson and Thompson, 1971][patterson-thompson-1971]), which we state without derivation:

```math
\ln L_r=-\tfrac12\left((n-u)\ln\hat\sigma^2+\ln\det\mathbf R_p+\ln\det(\mathbf A^\top\mathbf R_p^{-1}\mathbf A)\right),\qquad \hat\sigma^2=\frac{\hat{\mathbf v}^\top\mathbf R_p^{-1}\hat{\mathbf v}}{n-u} \tag{24.26}
```

**A trick saves the computing time.** (24.26) has to be evaluated for many values of $p$, each time with the inverse of a large matrix. We decompose $\mathbf J'$ once into its eigenvectors and eigenvalues, $\mathbf J'=\mathbf V\boldsymbol\Lambda\mathbf V^\top$. Because $\mathbf V\mathbf V^\top=\mathbf I$,

```math
\mathbf R_p=\mathbf V\bigl((1-p)\,\mathbf I+p\,\boldsymbol\Lambda\bigr)\mathbf V^\top \tag{24.27}
```

for *every* $p$. The transformed observations $\mathbf V^\top\mathbf y$ with the design matrix $\mathbf V^\top\mathbf A$ are independent. Their variances are $1-p+p\lambda_i$. For each $p$ only a simple weighted least squares is left.

**Which $p$ should we take?** A series of 48 monthly values determines $p$ badly. The likelihood is flat, and its maximum may lie at 0 or at 0.9 by chance. If one takes the maximum and treats it as the truth, the uncertainty of the velocity is sometimes far too small. It is better to use *all* values of $p$, each with a weight according to its likelihood (*model averaging*; [Hoeting et al., 1999][hoeting-1999]):

```math
w_k=\frac{L_r(p_k)}{\sum_jL_r(p_j)},\qquad \hat{\mathbf x}=\sum_kw_k\hat{\mathbf x}_k,\qquad
\mathbf Q=\sum_kw_k\left(\mathbf Q_k+(\hat{\mathbf x}_k-\hat{\mathbf x})(\hat{\mathbf x}_k-\hat{\mathbf x})^\top\right) \tag{24.28}
```

The covariance matrix has two parts: the mean of the matrices, and the scatter of the solutions among themselves. (In statistics this is called the law of total variance: the variance of a quantity is the mean of its variances in all cases plus the variance of its means.)

Here is the whole estimator, compared with that of pygnsslab, for one weekly series:

```python
def fit(t, y, steps=(), shares=np.linspace(0, 0.95, 20)):
    """Motion model with an unknown share of flicker noise."""
    A = design(t, steps)
    n, u = A.shape
    lam, V = np.linalg.eigh(covariance(1, np.round((t - t[0]) * 365.25).astype(int)))
    A_, y_ = V.T @ A, V.T @ y
    x, Q, logl = [], [], []
    for p in shares:
        w = 1 / (1 - p + p * lam)
        N = A_.T @ (w[:, None] * A_)
        x.append(np.linalg.solve(N, A_.T @ (w * y_)))
        s2 = np.sum(w * (y_ - A_ @ x[-1]) ** 2) / (n - u)
        Q.append(s2 * np.linalg.inv(N))
        logl.append(-0.5 * ((n - u) * np.log(s2) - np.log(w).sum() + np.linalg.slogdet(N)[1]))
    weight = np.exp(np.array(logl) - max(logl))
    weight /= weight.sum()
    x = np.array(x)
    mean = weight @ x
    Q = sum(w * (q + np.outer(z - mean, z - mean)) for w, q, z in zip(weight, Q, x))
    return mean, np.sqrt(np.diag(Q)), weight @ shares, weight

from pygnsslab.timeseries import fit_component

n = 208                                                         # four years, one position per week
t = 20 + 7 * np.arange(n) / 365.25
y = design(t) @ truth + 1.5 * flicker(7 * n)[::7] + rng.normal(0, 2.0, n)
x, sigma, share, weight = fit(t, y)
print(f"velocity {x[1]:.3f} +- {sigma[1]:.3f} mm/yr, share of flicker noise {share:.2f}")
print("weights of the shares 0.0, 0.1, ... 0.9:", np.round(weight[::2], 2))
c = fit_component(t, y)
print(f"pygnsslab {c.velocity:.3f} +- {c.velocity_sigma:.3f} mm/yr, share {c.flicker:.2f}")
c = fit_component(t, y, flicker=0.0)
print(f"white     {c.velocity:.3f} +- {c.velocity_sigma:.3f} mm/yr")
```

```text
velocity 11.259 +- 0.660 mm/yr, share of flicker noise 0.56
weights of the shares 0.0, 0.1, ... 0.9: [0.   0.01 0.02 0.05 0.07 0.09 0.09 0.08 0.06 0.04]
pygnsslab 11.259 +- 0.660 mm/yr, share 0.56
white     11.312 +- 0.185 mm/yr
```

Our few lines and the software agree. Look at the weights: even with 208 positions the share is known only roughly. (The noise was simulated with a share of 0.58.) And compare the uncertainties. The velocity is wrong by 0.7 mm per year, which is one standard deviation of the solution with flicker noise. The solution with white noise is wrong by the same amount, but claims an accuracy of 0.2 mm
per year and misses by nearly four times this value.

## 24.9 A velocity without a model: the median of slopes

Models can be wrong. A step that nobody noticed, an outlier, seasons that change: all of them go into the velocity. A second estimate that relies on other assumptions is a good test. [Blewitt et al. (2016)][blewitt-2016] proposed one that is as simple as it is robust. They call it MIDAS.

Take all pairs of positions that are *one year* apart, and compute the slope of each pair:

```math
s_{ij}=\frac{y_j-y_i}{t_j-t_i},\qquad t_j-t_i\approx1\ \text{year} \tag{24.29}
```

A motion with the period of a year, or half a year, has the same value at both ends and cancels, whatever its shape. The estimate of the velocity is the **median** of all slopes, the value in the middle.

The median hardly reacts to wrong values. An outlier in one position spoils only the pairs that contain it. A step of any size at the time $\tau$ spoils only the pairs that lie across it: those that begin in the year before $\tau$. In a series of the length $T$ this is the share $1/(T-1)$ of all pairs, a third for $T=4$ years. As long as fewer than half are spoilt, the median remains among the good ones.
It is shifted a little, since the spoilt slopes all lie on the same side. To reduce this, one leaves out all slopes that are farther than two standard deviations from the median (with $\sigma$ from (24.6)) and computes the median again.

**The uncertainty.** For $n$ independent, normally distributed values the median has the standard deviation $\sqrt{\pi/2}\sigma/\sqrt n=1.2533\sigma/\sqrt n$. It is 25 % less accurate than the mean; this is the price for robustness. (The variance of a median is $1/(4nf^2)$, where $f=1/(\sigma\sqrt{2\pi})$ is the density in the middle.) But the slopes are not independent:
each position occurs in about two pairs, once at the beginning and once at the end. If every pair is counted in both directions of time, as [Blewitt et al. (2016)][blewitt-2016] do, each position occurs in four, so they divide the number of slopes by 4. And as the positions have a memory, they multiply the result by 3, a factor found by experience:

```math
\sigma_v=3\cdot1.2533\,\frac{\hat\sigma_s}{\sqrt{n/4}} \tag{24.30}
```

This rule was made for daily positions. For monthly ones, whose errors are less dependent, it is too pessimistic.

An example with all difficulties at once: a step of 10 mm that nobody has noticed, and five outliers.

```python
def median_of_slopes(t, y, tolerance=0.05):
    s = []
    for i in range(t.size):
        j = np.argmin(np.abs(t - t[i] - 1.0))
        if abs(t[j] - t[i] - 1.0) <= tolerance:
            s.append((y[j] - y[i]) / (t[j] - t[i]))
    s = np.array(s)
    spread = lambda s: 1.4826 * np.median(np.abs(s - np.median(s)))
    for _ in range(2):
        s = s[np.abs(s - np.median(s)) <= 2 * spread(s)]
    return np.median(s), 3 * np.sqrt(np.pi / 2) * spread(s) / np.sqrt(s.size / 2)       # every pair counted once

rng = np.random.default_rng(7)
y = design(t) @ truth + 0.5 * flicker(n) + rng.normal(0, 1.0, n)
bad = y + 10.0 * (t >= 21.9)
bad[rng.choice(n, 5, replace=False)] += 60.0
for name, series in (("clean series        ", y), ("step and outliers   ", bad)):
    line = np.linalg.lstsq(design(t), series, rcond=None)[0][1]
    print(f"{name} true 12.0, least squares {line:5.2f}, median of slopes {median_of_slopes(t, series)[0]:5.2f} mm/yr")
```

```text
clean series         true 12.0, least squares 12.43, median of slopes 12.41 mm/yr
step and outliers    true 12.0, least squares 15.41, median of slopes 12.15 mm/yr
```

## 24.10 Steps

A forgotten step is the most common reason for a wrong velocity. How wrong? Let a step of the size $g$ happen when the fraction $q$ of the series has passed. We fit a straight line and use (24.9) with the step in place of the sine. Counted from the middle, the step is at $\tau=(q-\frac12)T$:

```math
\delta v=\frac{12}{T^3}\int_{\tau}^{T/2}t\,g\,dt=\frac{6g}{T^3}\left(\frac{T^2}{4}-\tau^2\right)=\frac{6g}{T}\,q\,(1-q) \tag{24.31}
```

In the middle of the series, $q=\frac12$, this is $1.5g/T$. A step of 10 mm in a series of four years falsifies the velocity by 3.8 mm per year, more than most tectonic motions inside a plate.

**Known steps.** The observation files name the type of the antenna. If it changes, a step must be expected, because no calibration is perfect ([chapter 11](11-antennas.md)). Earthquakes are listed in catalogues. In (24.2) each such date gets its own unknown. This costs accuracy: with white noise a step in the middle doubles the uncertainty of the velocity, since the two halves can then only
agree on a common slope. So steps should not be introduced without need.

**Unknown steps.** One can search for them. Put a trial step into every gap between two positions, fit the model, and note by how much the scatter of the residuals decreases, for example the geometric mean of the three components:

```math
F(\tau)=\left(\prod_{c=e,n,u}\frac{\hat\sigma_c(\text{without step})}{\hat\sigma_c(\text{step at }\tau)}\right)^{1/3} \tag{24.32}
```

If the largest $F$ is well above 1, say above 1.5, something happened there. Flicker noise and random walk also produce small apparent steps, so the limit must not be too low. And a change of the velocity looks like a step to this test. It is a hint. A person must look at the series and find the cause. In a blind test the steps found by experts nearly always gave better velocities than those of programs ([Gazeaux et al., 2013][gazeaux-2013]).

```python
def step_search(t, y):
    def spread(steps):
        A = design(t, steps)
        v = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
        return np.sqrt(v @ v / (t.size - A.shape[1]))
    trial = 0.5 * (t[1:] + t[:-1])[3:-3]
    factor = [spread([]) / spread([s]) for s in trial]
    return trial[np.argmax(factor)], max(factor)

when, factor = step_search(t, y + 10.0 * (t >= 21.9))
print(f"with a step at 21.90: found at {when:.2f}, scatter smaller by the factor {factor:.2f}")
when, factor = step_search(t, y)
print(f"without a step:       best at  {when:.2f}, scatter smaller by the factor {factor:.2f}")
```

```text
with a step at 21.90: found at 21.91, scatter smaller by the factor 2.44
without a step:       best at  22.96, scatter smaller by the factor 1.09
```

**After an earthquake** the ground continues to move, fast at first and then ever more slowly, for months or years. The velocity before and after are not the same either. The model (24.2) does not contain this. Logarithmic or exponential terms would be needed ([Altamimi et al., 2023a][altamimi-2023a]), or simply separate series for the time before and long after the event.

## 24.11 Velocity relative to what?

A velocity needs a reference, like a position. Daily positions from PPP are in the reference frame of the satellite orbits and clocks, for example IGS20, which follows ITRF2020 ([chapter 3](03-coordinates.md)). In this frame no plate is at rest.

**Horizontal motion** is mostly plate motion, $\mathbf v=\boldsymbol\omega\times\mathbf r$. The table compares velocities measured with pygnsslab (one position per month, 2022 to 2026) with those of the plate motion model of ITRF2020 ([Altamimi et al., 2023b][altamimi-2023b]), in mm per year:

| station | plate | measured east, north, up | plate model east, north |
|---|---|---|---|
| Potsdam, Germany | Eurasia | 19.6, 15.0, 0.5 | 19.1, 15.0 |
| Kiruna, Sweden | Eurasia | 16.2, 14.5, 6.8 | 16.4, 14.0 |
| Matera, Italy | near the southern edge of Eurasia | 23.8, 18.9, 1.2 | 22.3, 14.6 |
| Kourou, French Guiana | South America | $-5.3$, 11.7, $-1.2$ | $-5.0$, 11.7 |
| Libreville, Gabon | Africa (Nubia) | 22.2, 18.9, 0.0 | 22.2, 18.3 |
| Cocos Islands | Australia | 43.4, 51.2, $-1.6$ | 43.4, 50.0 |
| Port Vila, Vanuatu | at the edge of the Pacific plate | $-59.2$, 6.8, $-3.0$ | $-57.8$, 28.4 |

In the interior of the plates measurement and model agree within about a millimetre per year. At the edges they do not: there the plates are deformed, and this difference is what geophysicists look for. For a map or a construction site one would rather have coordinates that stay the same. Regional frames such as ETRS89 move with their plate for this purpose ([Altamimi and Collilieux, 2024][altamimi-collilieux-2024]).

**Vertical motion** is small and has many causes. The land of Scandinavia still rises after the ice age ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 37); Kiruna rises by 7 mm per year. Iceland rises because its glaciers lose mass: at Höfn we measured 16 mm per year for 2022 to 2026, while the official velocity, from data before 2021, is 10 mm per year. Ground sinks where water, oil or gas is taken from it, or where young sediments are compacted.
Volcanoes move the ground up and down. The height is also the least accurate component, because satellites are only above us and because the height is correlated with the troposphere ([chapter 9](09-troposphere.md)).

**Seasonal motion** is mostly the elastic answer of the crust to changing loads: air pressure, soil water, snow, the water level of large rivers ([van Dam et al., 2001][van-dam-2001]). We found annual amplitudes of the height between 1 and 5 mm at most stations, and 8 mm at Kourou, not far from the Amazon basin with its great seasonal masses of water. The loading by ocean *tides* is corrected in the daily solution
([chapter 12](12-tides.md)). Loads of air and water usually are not, and stay in the series ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7). A part of the apparent seasonal motion is not motion at all: errors of the troposphere and of the orbits also follow the year. [Ray et al. (2008)][ray-2008] found periods that belong to the satellites. The orbital planes of GPS need 351 days to return to the same position relative to the Sun, and the
spectra of many series show this period and its fractions.

**The frame itself changes.** When the analysis centres go over to a new reference frame, all coordinates jump, for example those of CODE at the change to IGS20 on 27 November 2022. If a series crosses such a date, one must transform the older part, process it again with new products, or introduce a step.

## 24.12 What was measured

**How many days?** Simulated series of four years with white and flicker noise and a known step, analysed as in section 24.8:

| positions | true error of the velocity | stated | error of the step |
|---|---:|---:|---:|
| one per month | 1.06 mm/yr | 0.99 mm/yr | 2.3 mm |
| one per week | 0.84 mm/yr | 0.81 mm/yr | 1.6 mm |
| one per day | 0.72 mm/yr | 0.71 mm/yr | 1.1 mm |

(1200, 600 and 160 simulated series.) The stated accuracy is right to better than a tenth. For daily positions, which determine the noise well, it is right within the accuracy of the simulation. For monthly positions the share of flicker noise remains uncertain. The mean over all shares is then a compromise: with much flicker noise the stated value is too small, by up to 20 % in our simulations,
and with little flicker noise it is too large. Thirty times more computing time improves the velocity by a third. For the date and the size of a step daily positions are worth more.

**Real stations.** Twelve stations with one day per month from December 2022 to November 2026, compared with the coordinates of an analysis centre that uses all days (CODE; [Dach et al., 2026][dach-2026]):

| | east | north | up |
|---|---:|---:|---:|
| difference of the velocities, RMS [mm/yr] | 0.12 | 0.24 | 0.61 |
| difference of the daily positions, scatter [mm] | 1.1 | 1.1 | 3.7 |

The two are not independent, as they use the same orbits and clocks. The velocities of the frame IGS20 are independent, but were determined from data before 2021 ([Altamimi et al., 2023a][altamimi-2023a]). The differences to them were 0.5, 0.5 and 0.8 mm per year (median of the absolute values), in the horizontal components one and a half times the stated uncertainties. Three stations deviated by more than 4 mm per year. All three have reasons in the ground: Port Vila (earthquakes),
Reykjavik (volcanic unrest on the peninsula in the west) and Höfn (faster uplift).

**A model error can look like motion.** At stations near the equator the north component was 3 to 5 mm too far north. The cause was the second-order effect of the ionosphere ([chapter 10](10-ionosphere.md)), which had not been corrected. As the activity of the Sun changes over the years, such an error changes, too, and becomes a false velocity, here up to 0.4 mm per year.

## 24.13 Common mistakes

* **Believing the standard deviation of a straight-line fit.** For daily positions it is five to ten times too small.
* **Publishing a velocity from one year of data.**
* **Processing all days of ten years where one per week would do**, and then having no time for the inspection of the residuals.
* **Mixing solutions** made with different settings, products or reference frames in one series. Every change is a step or a trend.
* **Extending the model until the residuals look nice.** Each step and each additional period also takes something from the velocity.
* **Interpreting slow waves in the residuals.** Flicker noise always has them.
* **Comparing velocities in different frames.** 25 mm per year of difference is the motion of Europe.
* **Extrapolating over an earthquake**, or assuming that the velocity before and after is the same.

## Summary

* Daily positions, rotated into east, north and up, are described by offset, velocity, annual and semi-annual oscillation and steps. The model is linear.
* With white noise $\sigma_v=\sqrt{12}\sigma/(T\sqrt N)$. Real coordinates contain flicker noise. Then the length of the series decides, and the number of positions matters little.
* A seasonal motion of the amplitude $C$ can falsify the velocity by up to $6C/(\pi T^2)$. Series should be longer than 2.5 years.
* Power-law noise is white noise passed through $(1-B)^{-\kappa/2}$. Its coefficients follow from $h_i=h_{i-1}(i-1+\kappa/2)/i$, its covariance matrix is $\mathbf J=\mathbf U\mathbf U^\top$. For flicker noise that began long ago the matrix follows from the variance of differences, (24.21).
* The share of flicker noise is estimated by maximum likelihood; for short series one averages over all shares, weighted with their likelihood.
* The median of the slopes of pairs one year apart is a robust second estimate. It needs no model of the seasons and tolerates outliers and single steps.
* A forgotten step $g$ falsifies the velocity by up to $1.5g/T$.
* A velocity refers to a frame. In the ITRF every plate moves; vertical motion has many causes.

## Exercises

**24.1** An adjustment gives $c_1=-2.1$ mm and $s_1=1.4$ mm for the annual motion. Compute the amplitude and the date of the maximum. (The time is counted from 1 January.)

**24.2** Weekly heights have white noise with $\sigma=5$ mm. Which $\sigma_v$ does (24.8) promise after 3 and after 10 years? How long must one observe, according to this formula, for 0.1 mm per year? Which answers would you give for flicker noise? Use the table of section 24.6, scaled to 5 mm.

**24.3** A station has an annual height signal with an amplitude of 6 mm. How wrong can the velocity become if a straight line is fitted to 1 year, 1.5 years, 2 years, and 4 years of data? Which of the four lengths would you choose if you could not observe longer than two years?

**24.4** (Proof) Derive (24.31) without integrals, for $N$ equally spaced positions, a step in the middle and large $N$: compute the slope of the straight line from $\sum(t_i-\bar t)y_i/\sum(t_i-\bar t)^2$.

**24.5** (Proof) Compute the covariance matrix $\mathbf J$ of flicker noise for three epochs by hand from (24.17) and (24.19). Then show that for random walk the element $J_{ij}$ is the smaller one of $i$ and $j$.

**24.6** A forgotten step of 8 mm lies in a series of (a) 3 years, (b) 10 years, in both cases in the middle. How large is the error of the velocity of a straight line? Which share of the slopes of section 24.9 is spoilt?

**24.7** (Computer) Repeat the test of section 24.7 with a series of eight years with one position per week. By which factor is the uncertainty with white noise too small now? (The flicker coefficients refer to steps of one week. Choose $\sigma_w=2.5$ mm.)

**24.8** (Computer) Add a second forgotten step in the opposite direction to the example of section 24.9, one year after the first. What happens to both estimates? Explain it.

## Where this is used

* `timeseries.CoordinateSeries` holds the positions; `enu` is (24.1), `equipment_changes` lists the changes of antenna and receiver, `suggest_step` is the search (24.32) with the limit 1.5.
* `timeseries.fit_component` estimates the motion model of one component: outliers (24.6) with a limit of 5, the shares $p=0, 0.05, \dots, 0.95$, the restricted likelihood (24.26) and the mean (24.28). `_flicker` computes $\mathbf J'$ from (24.21) and (24.22) for the days that exist; `_solve` one weighted adjustment.
* `timeseries.robust_velocity` is section 24.9, with every pair in both directions and a tolerance of 0.05 years.
* `pipeline.coordinate_series` and the command `pygnsslab series` compute the daily positions, by default with a step at each change of the antenna. `frames.plate_velocity` gives the motion of a plate.

Simplifications of the software: only white and flicker noise, no random walk; the three components are independent; the seasonal motion is the same every year; no motion after earthquakes; loading by air and water is not corrected.

## Further reading

* [Blewitt and Lavallée (2002)][blewitt-lavallee-2002]: annual signals and velocities; the reason for 2.5 years.
* [Zhang et al. (1997)][zhang-1997]: the noise in daily positions.
* [Williams (2003)][williams-2003]: uncertainties of rates for every kind of power-law noise.
* [Hosking (1981)][hosking-1981]: fractional differencing.
* [Bos et al. (2008)][bos-2008]: fast maximum likelihood estimation for long series.
* [Blewitt et al. (2016)][blewitt-2016]: the median of slopes (MIDAS).
* [Ray et al. (2008)][ray-2008]: periods in the series that come from the satellites.
* [Altamimi et al. (2023a)][altamimi-2023a], [Altamimi et al. (2023b)][altamimi-2023b]: the reference frame ITRF2020 and its plate motion model.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[altamimi-collilieux-2024]: appendix-e-bibliography.md#altamimi-collilieux-2024
[bevis-brown-2014]: appendix-e-bibliography.md#bevis-brown-2014
[blewitt-2016]: appendix-e-bibliography.md#blewitt-2016
[blewitt-lavallee-2002]: appendix-e-bibliography.md#blewitt-lavallee-2002
[bos-2008]: appendix-e-bibliography.md#bos-2008
[dach-2026]: appendix-e-bibliography.md#dach-2026
[gazeaux-2013]: appendix-e-bibliography.md#gazeaux-2013
[hoeting-1999]: appendix-e-bibliography.md#hoeting-1999
[hosking-1981]: appendix-e-bibliography.md#hosking-1981
[patterson-thompson-1971]: appendix-e-bibliography.md#patterson-thompson-1971
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[ray-2008]: appendix-e-bibliography.md#ray-2008
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dam-2001]: appendix-e-bibliography.md#van-dam-2001
[williams-2003]: appendix-e-bibliography.md#williams-2003
[williams-2004]: appendix-e-bibliography.md#williams-2004
[zhang-1997]: appendix-e-bibliography.md#zhang-1997
