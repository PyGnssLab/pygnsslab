# 5. Filtering and smoothing

Observations arrive epoch after epoch, and some of the unknowns change in the meantime: the receiver moves, its clock runs, the atmosphere
varies. How do we use everything that was observed before without pretending that nothing has changed? And once all data are there, how do later observations
improve earlier results? The first question leads to the *Kalman filter* ([Kalman, 1960][kalman-1960]), the second to the *smoother*. The chapter continues where section 4.12 of
[chapter 4](04-least-squares.md) ended, and uses the propagation of covariances from [appendix A](appendix-a-mathematics.md).

## 5.1 A mean that forgets

The mean of $k$ observations can be computed step by step. From $\hat x_k=\frac1k\sum y_i$ and $\sum_{i<k}y_i=(k-1)\hat x_{k-1}$ follows

```math
\hat x_k=\frac{(k-1)\hat x_{k-1}+y_k}{k}=\hat x_{k-1}+\frac1k\,(y_k-\hat x_{k-1}). \tag{5.1}
```

New value = old value + gain times (observation minus expectation). Nothing has to be stored but the last mean and the number $k$. The gain $1/k$ becomes smaller and smaller. After 1000 observations a new one has hardly any influence. This is right
if the quantity is constant. If it changes slowly, it is wrong: the mean lags behind and finally stands still, while its computed standard deviation $\sigma/\sqrt k$ promises an ever better result.

The remedy is simple. Between two observations we admit that the quantity may have changed, and *increase its variance* a little. The old knowledge loses weight, the gain does not go to zero, and the estimate follows the changes. That is the whole idea of the Kalman filter. What remains is to do it for many unknowns at once, with the right gain.

## 5.2 The model: state, transition, process noise

The vector of unknowns at epoch $k$ is called the **state** $\mathbf x_k$. Two equations describe the problem ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22):

```math
\mathbf x_k=\boldsymbol\Phi_k\,\mathbf x_{k-1}+\mathbf w_k,\qquad \mathbf w_k\sim(\mathbf 0,\ \mathbf S_k) \tag{5.2}
```

```math
\mathbf y_k=\mathbf A_k\,\mathbf x_k+\mathbf e_k,\qquad\quad\ \mathbf e_k\sim(\mathbf 0,\ \mathbf R_k) \tag{5.3}
```

The notation $(\mathbf 0,\mathbf S)$ means a random vector with mean zero and covariance $\mathbf S$. The second equation is the linear model of chapter 4. The first one is new. The **transition matrix** $\boldsymbol\Phi_k$ says how the state continues
if nothing unexpected happens; for constant unknowns it is the identity. The **process noise** $\mathbf w_k$ is the unpredictable part of the change. We do not know its value, but we have to say how large it typically is: that is $\mathbf S_k$. We assume that all $\mathbf w_k$ and $\mathbf e_k$ are independent of each other and of the initial state.

We distinguish two estimates per epoch. $\hat{\mathbf x}_k^-$ with the covariance $\mathbf Q_k^-$ is the *prediction*, before the observations of epoch $k$ are used. $\hat{\mathbf x}_k$ with $\mathbf Q_k$ is the *filtered* state, after they are used.

## 5.3 Prediction

Let $\hat{\mathbf x}_{k-1}$ and $\mathbf Q_{k-1}$ be known. The best guess for $\mathbf w_k$ is zero, hence

```math
\hat{\mathbf x}_k^-=\boldsymbol\Phi_k\,\hat{\mathbf x}_{k-1}. \tag{5.4}
```

The error of this prediction is $\mathbf x_k-\hat{\mathbf x}_k^-=\boldsymbol\Phi_k(\mathbf x_{k-1}-\hat{\mathbf x}_{k-1})+\mathbf w_k$. Both terms are independent, because $\mathbf w_k$ belongs to the future of everything that went into $\hat{\mathbf x}_{k-1}$. Their covariances add up:

```math
\mathbf Q_k^-=\boldsymbol\Phi_k\mathbf Q_{k-1}\boldsymbol\Phi_k^\top+\mathbf S_k . \tag{5.5}
```

This step adds no information. Time passes, and in general the uncertainty grows.

## 5.4 Update

Now the observations $\mathbf y_k$ arrive. We drop the index $k$ in this section. There are two sources of information about $\mathbf x$, the prediction $\hat{\mathbf x}^-$ with $\mathbf Q^-$ and the observations $\mathbf y$ with $\mathbf R$.

**First derivation: a weighted mean.** The prediction can be written as an observation of the state itself: $\hat{\mathbf x}^-=\mathbf x+\text{error}$, with the covariance $\mathbf Q^-$. Together with (5.3) this is a least-squares problem with the normal equations

```math
\bigl((\mathbf Q^-)^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A\bigr)\,\hat{\mathbf x}=(\mathbf Q^-)^{-1}\hat{\mathbf x}^-+\mathbf A^\top\mathbf R^{-1}\mathbf y . \tag{5.6}
```

It is the matrix form of the weighted mean (4.4): weights add up, and every source contributes in proportion to its weight. In section 4.12 we have already transformed this equation. The result is

```math
\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-),\qquad \mathbf K=\mathbf Q^-\mathbf A^\top(\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R)^{-1} \tag{5.7}
```

```math
\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\,\mathbf Q^- . \tag{5.8}
```

**Second derivation: the smallest variance.** Suppose we only know that the correction shall be linear in the difference between observation and prediction, $\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-)$, and look for the best $\mathbf K$. With $\boldsymbol\delta^-=\mathbf x-\hat{\mathbf x}^-$ the error after the update is

```math
\mathbf x-\hat{\mathbf x}=\boldsymbol\delta^--\mathbf K(\mathbf A\mathbf x+\mathbf e-\mathbf A\hat{\mathbf x}^-)=(\mathbf I-\mathbf K\mathbf A)\,\boldsymbol\delta^--\mathbf K\mathbf e .
```

The two terms are independent. Therefore, for *any* matrix $\mathbf K$,

```math
\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\,\mathbf Q^-(\mathbf I-\mathbf K\mathbf A)^\top+\mathbf K\mathbf R\mathbf K^\top . \tag{5.9}
```

This is the *Joseph form* ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22). We multiply out and abbreviate $\mathbf D=\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R$ and $\mathbf K_0=\mathbf Q^-\mathbf A^\top\mathbf D^{-1}$:

```math
\begin{aligned}
\mathbf Q&=\mathbf Q^--\mathbf K\mathbf A\mathbf Q^--\mathbf Q^-\mathbf A^\top\mathbf K^\top+\mathbf K\mathbf D\mathbf K^\top\\
&=\mathbf Q^--\mathbf K_0\mathbf D\mathbf K_0^\top+(\mathbf K-\mathbf K_0)\,\mathbf D\,(\mathbf K-\mathbf K_0)^\top .
\end{aligned} \tag{5.10}
```

The second line is checked by multiplying out again with $\mathbf K_0\mathbf D=\mathbf Q^-\mathbf A^\top$. Only the last term depends on $\mathbf K$. Its diagonal elements are sums of weighted squares and never negative. The variance of every single unknown, and hence the sum of all variances (the trace of $\mathbf Q$), is smallest if the
term vanishes: $\mathbf K=\mathbf K_0$. This is the gain in (5.7). With it $\mathbf Q=\mathbf Q^--\mathbf K\mathbf D\mathbf K^\top=(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$, which is (5.8).

Equation (5.10) teaches something else. A small error of the gain increases the variance only in second order. The filter forgives moderately wrong assumptions about $\mathbf R$ and $\mathbf S$, as far as the *estimate* is concerned. The *computed* covariance (5.8), however, is right only if the assumptions are.

**Which form to compute?** Equation (5.8) is short, but rounding errors can make $\mathbf Q$ unsymmetric or even produce negative variances when a very uncertain state meets a very accurate observation. The Joseph form is a sum of two matrices that are positive by construction. It is safer and costs more operations. A common compromise is (5.8) followed by
$\mathbf Q\leftarrow\frac12(\mathbf Q+\mathbf Q^\top)$.

**What the gain does.** For a single directly observed unknown ($A=1$)

```math
K=\frac{Q^-}{Q^-+R},\qquad Q=\frac{Q^-R}{Q^-+R} . \tag{5.11}
```

If the prediction is much worse than the observation, $K\approx1$ and the observation is taken over. If it is much better, $K\approx0$ and the observation is nearly ignored. States that are not observed at all are corrected as well, through the off-diagonal elements of $\mathbf Q^-$. This happens constantly in GNSS: no observation contains the troposphere alone, but its correlation with the height lets it learn.

**An example by hand.** The height of a boat is predicted as 10 m with $\sigma=2$ m. We observe 13 m with $\sigma=1$ m. Then $K=4/(4+1)=0.8$, the new height is $10+0.8\cdot3=12.4$ m and the variance is $4\cdot1/5=0.8$ m², a standard deviation of 0.89 m. Until the next epoch the height may change by about 0.45 m, a variance of 0.2 m². The prediction is 12.4 m with the variance
1.0 m². A second observation of 12 m gives $K=0.5$, the height 12.2 m and the variance 0.5 m². Without the process noise it would have been $K=0.8/1.8=0.44$, 12.22 m and 0.44 m².

In Python the filter consists of two short functions. We use them throughout this chapter.

```python
import numpy as np


def predict(x, Q, Phi, S):
    return Phi @ x, Phi @ Q @ Phi.T + S


def update(x, Q, y, A, R):
    """Filtered state, its covariance, innovation and its covariance."""
    innovation = y - A @ x
    D = A @ Q @ A.T + R
    K = np.linalg.solve(D, A @ Q).T               # Q A' D^-1
    Q = Q - K @ D @ K.T
    return x + K @ innovation, 0.5 * (Q + Q.T), innovation, D


one = np.eye(1)
x, Q = np.array([10.0]), 4.0 * one
for y, S in ((13.0, 0.0), (12.0, 0.2)):
    x, Q = predict(x, Q, one, S * one)
    x, Q, _, _ = update(x, Q, np.array([y]), one, 1.0 * one)
    print(f"height {x[0]:.2f} m, variance {Q[0, 0]:.2f} m^2")
```

```text
height 12.40 m, variance 0.80 m^2
height 12.20 m, variance 0.50 m^2
```

## 5.5 How states behave in time

The art of filtering is to describe for every state how it changes. Four kinds are enough for GNSS.

![Simulated white noise, random walk and Gauss-Markov process](figures/ch05-processes.svg)

*Figure 5.1. Simulated examples of three processes, five realisations each. White noise has no memory. A random walk drifts away without limit; its standard deviation (dashed) grows with the square root of the time. A Gauss-Markov process with a correlation time of 300 s
stays within its standard deviation and forgets its value after some correlation times.*

**Constant.** $\Phi=1$, $S=0$. The position of a station at rest, the ambiguity of an uninterrupted phase observation, a hardware delay.

**White noise.** The new value has nothing to do with the old one. The clock of an ordinary receiver is treated like this, because it can jump and drift at any time. This case is the subject of section 5.6.

**Random walk.** The state changes by independent random steps. After $n$ steps with the variance $s$ each, the variance of the total change is $n s$. It grows in proportion to the time. To be independent of the interval of the data one states the noise per second:

```math
\Phi=1,\qquad S=q^2\,\Delta t . \tag{5.12}
```

Because $S$ is a variance in m², the unit of $q$ is $\mathrm m/\sqrt{\mathrm s}$. The standard deviation of the change after the time $t$ is $q\sqrt t$. This definition is consistent: two steps of 15 s give $q^2\cdot15+q^2\cdot15=q^2\cdot30$, the same as one step of 30 s. The result of the filter does not depend on how the time between two observations is divided. Some values:

| $q$ | example | after 30 s | after 1 h | after 1 day |
|---|---|---|---|---|
| $10^{-4}\ \mathrm m/\sqrt{\mathrm s}$ | zenith wet delay ([Kouba, 2015][kouba-2015], section 4.2) | 0.5 mm | 6 mm | 29 mm |
| $10^{-5}\ \mathrm m/\sqrt{\mathrm s}$ | troposphere gradient | 0.05 mm | 0.6 mm | 2.9 mm |
| $10^{-3}\ \mathrm m/\sqrt{\mathrm s}$ | bias between two satellite systems | 5.5 mm | 6 cm | 29 cm |
| $2\times10^{-2}\ \mathrm m/\sqrt{\mathrm s}$ | ionospheric delay of one satellite | 11 cm | 1.2 m | |

(The quantities themselves are the subject of [chapter 9](09-troposphere.md), [chapter 10](10-ionosphere.md) and [chapter 13](13-single-point-positioning.md). The *zenith wet delay* is the delay of a vertical signal by water vapour, a
*gradient* describes how the delay of the air differs from one side of the sky to the other.)

**First-order Gauss-Markov process.** A random walk drifts away without limit. Many quantities do not: the ionospheric delay between two receivers varies around zero with a typical size. We want a process with a constant variance $\sigma^2$ that slowly forgets its value. The ansatz is

```math
x_k=\varphi\,x_{k-1}+w_k,\qquad 0<\varphi<1 . \tag{5.13}
```

(In this chapter $\varphi$ is this factor and not the latitude.)

*Variance.* Both terms are independent, so $\mathrm{Var}(x_k)=\varphi^2 \mathrm{Var}(x_{k-1})+S$. If the variance shall remain $\sigma^2$, then $\sigma^2=\varphi^2\sigma^2+S$, therefore

```math
S=(1-\varphi^2)\,\sigma^2 . \tag{5.14}
```

*Autocorrelation.* We multiply (5.13) by $x_{k-1}$ and take the expectation. $w_k$ is independent of $x_{k-1}$, so $E(x_kx_{k-1})=\varphi\sigma^2$. Repeating this $n$ times gives $E(x_{k+n}x_k)=\varphi^n\sigma^2$. The correlation between two epochs falls geometrically with their distance.

*Dependence on the interval.* The value of $\varphi$ belongs to a certain $\Delta t$. As for the random walk, two steps must give the same as one long step: $\varphi(\Delta t_1+\Delta t_2)=\varphi(\Delta t_1) \varphi(\Delta t_2)$. The continuous functions with this property that start at $\varphi(0)=1$ and fall are the exponential functions,

```math
\varphi=e^{-\Delta t/\tau},\qquad E\bigl(x(t+\Delta t)\,x(t)\bigr)=\sigma^2e^{-\Delta t/\tau} . \tag{5.15}
```

The constant $\tau$ is the **correlation time**. After $\tau$ the correlation has fallen to $e^{-1}=37$ %, after $3\tau$ to 5 %. The noise (5.14) also fulfils the condition: two steps give $\varphi_2^2(1-\varphi_1^2)\sigma^2+(1-\varphi_2^2)\sigma^2=(1-\varphi_1^2\varphi_2^2)\sigma^2$.

*Transient.* If the process starts with another variance $V_0$, applying the variance formula repeatedly gives $V(t)=\sigma^2+(V_0-\sigma^2)e^{-2t/\tau}$. After a long outage the filter knows nothing but the general size $\sigma$ of the quantity. The variance of a random walk would go on growing without limit.

*Limits.* For $\Delta t\ll\tau$ we have $\varphi\approx1-\Delta t/\tau$ and $S\approx2\sigma^2\Delta t/\tau$. The process is then nearly a random walk with

```math
q=\sigma\sqrt{2/\tau} . \tag{5.16}
```

For $\Delta t\gg\tau$, $\varphi\approx0$ and $S\approx\sigma^2$: white noise. The Gauss-Markov process connects the two. Example: with $\sigma=6$ cm (3 mm per km of distance and 20 km) and $\tau=300$ s, (5.16) gives $q=4.9\ \mathrm{mm}/\sqrt{\mathrm s}$.

*Around a known curve.* If a model $m(t)$ gives an approximate value, e.g. a map of the ionosphere, the *difference* to the model is the process. The prediction is then

```math
\hat x_k^-=m_k+\varphi\,(\hat x_{k-1}-m_{k-1}) . \tag{5.17}
```

The state follows the changes of the model, and the difference fades away with the correlation time.

A short simulation confirms the variances:

```python
rng = np.random.default_rng(5)
dt, steps, paths = 30.0, 120, 20000                # one hour
q, sigma, tau = 1e-4, 0.06, 300.0
walk = np.cumsum(q * np.sqrt(dt) * rng.normal(size=(steps, paths)), axis=0)
phi = np.exp(-dt / tau)
gm = np.empty((steps, paths))
gm[0] = sigma * rng.normal(size=paths)
for k in range(1, steps):
    gm[k] = phi * gm[k - 1] + sigma * np.sqrt(1 - phi**2) * rng.normal(size=paths)
print(f"random walk after 1 h : {1e3 * walk[-1].std():.2f} mm, formula {1e3 * q * np.sqrt(3600):.2f} mm")
print(f"Gauss-Markov          : {1e3 * gm[-1].std():.1f} mm, formula {1e3 * sigma:.1f} mm")
print(f"correlation over 300 s: {np.mean(gm[-1] * gm[-11]) / sigma**2:.3f}, formula {np.exp(-1):.3f}")
```

```text
random walk after 1 h : 5.96 mm, formula 6.00 mm
Gauss-Markov          : 60.1 mm, formula 60.0 mm
correlation over 300 s: 0.366, formula 0.368
```

*Other models.* If the velocity is a state of its own, the transition for (position, velocity) is $\boldsymbol\Phi=\begin{pmatrix}1&\Delta t\cr0&1\end{pmatrix}$, and the process noise describes unpredictable accelerations (exercise 5.6). This is useful for vehicles with known dynamics. It is dangerous when the vehicle does what the model does not expect.

## 5.6 States that are set up anew

The receiver clock gets no information from its past. The same is true for the position of a moving receiver if we do not want to assume anything about its motion, and for the ambiguity of a satellite after an interruption of the phase. Such a state $i$ is *set up anew*: before the update

* its value is replaced by an approximate value,
* its variance is set to a large number $V$,
* its covariances with all other states are set to zero.

In the language of (5.2) row $i$ of $\boldsymbol\Phi$ is zero and $S_{ii}=V$. Then (5.5) gives exactly this: row and column $i$ of $\boldsymbol\Phi\mathbf Q\boldsymbol\Phi^\top$ are zero, and $V$ is added on the diagonal.

**Does the approximate value matter?** The value enters as an observation with the weight $1/V$. If the data determine the state with the standard deviation $\sigma_d$, the fraction $\sigma_d^2/V$ of its error remains in the result. A clock with $V=(100\ \mathrm m)^2$ that the data determine to 1 m takes over $10^{-4}$ of the error of the approximate value. If the approximate value comes from the same data (e.g. the median of the
code observations of the epoch), it is wrong by some metres at most, and less than a millimetre is left. Strictly speaking the data are then used twice. With such a small weight this does not matter.

**Relation to elimination.** For $V\to\infty$ the state is a free unknown of this epoch. The update of the other states is then the same as if this unknown had been eliminated from the normal equations of the epoch (section 4.11), or as if differences between satellites had been formed. One new unknown costs one observation. A kinematic epoch with five new unknowns
(three coordinates, one clock, one ambiguity) needs more than five observations to teach the remaining states anything.

**How large should $V$ be?** Large compared with the error of the approximate value and small enough for the arithmetic: with $V=10^4$ m² and phase observations of $10^{-5}$ m², the numbers differ by nine powers of ten, and 16 digits are available. Values like $10^{12}$ would leave no room.

The way of computing matters too. In the following example a new position ($V=10^4$ m²) and a quantity known to 2 cm are observed by two codes (0.3 m) and two phases (3 mm). The matrix $\mathbf D$ of the gain is nearly singular, because all four observations share the huge uncertainty of the position.

```python
A2 = np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 0.0], [1.0, 1.0]])
R2, Q0 = np.diag([0.09, 9e-6, 0.09, 9e-6]), np.diag([1e4, 4e-4])
D2, I2 = A2 @ Q0 @ A2.T + R2, np.eye(2)
exact = np.linalg.inv(np.linalg.inv(Q0) + A2.T @ np.linalg.inv(R2) @ A2)       # (5.6)
gains = {"gain with the inverse of D": Q0 @ A2.T @ np.linalg.inv(D2), "gain with solve           ": np.linalg.solve(D2, A2 @ Q0).T}


def judge(Q):
    error = abs(Q[0, 0] / exact[0, 0] - 1)                                     # variance of the position
    return "right to 6 digits" if error < 1e-6 else "useless" if error > 0.1 else "inaccurate"


for name, K in gains.items():
    short = Q0 - K @ (A2 @ Q0)                                                 # (5.8)
    joseph = (I2 - K @ A2) @ Q0 @ (I2 - K @ A2).T + K @ R2 @ K.T               # (5.9)
    print(f"{name}: short form {judge(short)}, Joseph form {judge(joseph)}")
```

```text
gain with the inverse of D: short form useless, Joseph form right to 6 digits
gain with solve           : short form right to 6 digits, Joseph form right to 6 digits
```

With an explicitly inverted $\mathbf D$ the short form gives a useless variance of the position (wrong by 150 % when this was written; the value depends on the rounding of the computer). Solving the system of equations instead of inverting is enough to avoid this. The Joseph form is good even then, because an error of the gain enters only in second order, as (5.10) has shown.

**States that are no longer observed.** The ambiguity of a satellite that has set may stay in the state vector. It costs memory and time, but it remains correlated with the others, and its value can still improve when they improve.

## 5.7 The innovations

The difference between observation and prediction is called the **innovation**, because it is what is new in the observation ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 24):

```math
\mathbf d_k=\mathbf y_k-\mathbf A_k\hat{\mathbf x}_k^-,\qquad \mathbf D_k=\mathbf A_k\mathbf Q_k^-\mathbf A_k^\top+\mathbf R_k . \tag{5.18}
```

$\mathbf D_k$ is its covariance: the error of the prediction, transferred to the observations, plus the noise of the observation. It is the matrix that is inverted in the gain anyway.

If the model is right, innovations of different epochs are uncorrelated. The reason: $\mathbf d_k$ consists of the errors $\mathbf A_k(\mathbf x_k-\hat{\mathbf x}_k^-)$ and $\mathbf e_k$. The best estimate has an error that is uncorrelated with everything that was used for it (this is the right angle of figure 4.1), otherwise it could be improved. So $\mathbf d_k$ is uncorrelated with all earlier observations and hence with all earlier
innovations. A sequence of innovations with a drift or with long waves tells us that the model is wrong.

The normalised square, in English texts *normalised innovation squared*,

```math
\mathrm{NIS}_k=\mathbf d_k^\top\mathbf D_k^{-1}\mathbf d_k \tag{5.19}
```

follows a chi-square distribution with as many degrees of freedom as there are observations (section 4.7). Its mean over many epochs, divided by the number of observations per epoch, should be 1. This is the variance factor of the filter. (The approximate values of states that are set up anew
must then really be as uncertain as $V$ says; section 5.13 shows a case where they are not.) Values much larger than 1 mean that the assumed noise is too small, or that something is not modelled.

**Tests.** A single observation can be tested *before* the update with $d_i/\sqrt{D_{ii}}$, or *after* it with the residual

```math
\hat{\mathbf v}_k=\mathbf y_k-\mathbf A_k\hat{\mathbf x}_k=(\mathbf I-\mathbf A_k\mathbf K_k)\,\mathbf d_k=\mathbf R_k\mathbf D_k^{-1}\mathbf d_k . \tag{5.20}
```

The test before the update protects the state, but it needs an accurate prediction. If clock and position are set up anew at every epoch, the prediction of a single observation is uncertain by many metres, and $\sqrt{D_{ii}}$ is so large that a jump of 20 cm in the phase remains invisible. The information is still there, in the correlations of $\mathbf D$: all satellites share the clock. It becomes visible after the update. Programs that set up the
position anew therefore test the residuals after the update. If one is too large, the update is undone, the observation is removed (or its ambiguity set up anew), and the update is repeated. [Chapter 14](14-data-quality.md) discusses this in detail.

## 5.8 Nonlinear observations: the extended filter

As in section 4.9 the observation equation $\mathbf y=\mathbf f(\mathbf x)+\mathbf e$ is replaced by its tangent, now at the prediction:

```math
\mathbf d_k=\mathbf y_k-\mathbf f(\hat{\mathbf x}_k^-),\qquad \mathbf A_k=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_{\hat{\mathbf x}_k^-},\qquad \hat{\mathbf x}_k=\hat{\mathbf x}_k^-+\mathbf K_k\mathbf d_k . \tag{5.21}
```

This is the *extended Kalman filter* ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22). The innovation is computed with the full model, only the gain and the covariance use the tangent. In general problems the extended filter can fail, because there is no iteration within an epoch. In GNSS the distances are so long that the error of the tangent is $d^2/(2\rho)$. With an error of the predicted position of 1 m this is $2.5\times10^{-8}$ m; with 100 m it is 0.25 mm. A start from single point positioning is good enough. When the position is set up anew, its approximate
value should be the code solution of the same epoch and not the position of an epoch long ago, from which a fast vehicle is far away.

## 5.9 How to choose the process noise

Too little process noise and too much are both harmful, in different ways. The simplest case shows it: one state, a random walk with the variance $s$ per epoch, directly observed with the variance $r$. After some time the filter reaches a **steady state** in which the variance added by the prediction equals what the update removes. With (5.11) and $Q^-=Q+s$

```math
Q=\frac{(Q+s)\,r}{Q+s+r}\quad\Rightarrow\quad Q^2+sQ-sr=0\quad\Rightarrow\quad Q=\frac{-s+\sqrt{s^2+4sr}}{2} . \tag{5.22}
```

The gain is $K=Q/r$ (this follows from (5.11), $K=Q^-/(Q^-+r)=Q/r$). For $s\ll r$, the usual case, $Q\approx\sqrt{sr}$ and

```math
K\approx\sqrt{s/r} . \tag{5.23}
```

Each epoch the estimate moves the fraction $K$ towards the observation. The filter averages over about $1/K$ epochs. A process noise that is 100 times larger in variance shortens this memory by a factor of 10.

**The price of too little noise: lag.** Let the true state move steadily by $g$ per epoch, which a random walk does not expect. With the error $\varepsilon$ (truth minus estimate) after an update, the error before the next one is $\varepsilon+g$, and the update leaves the fraction $1-K$ of it: $\varepsilon'=(1-K)(\varepsilon+g)$. In the long run $\varepsilon'=\varepsilon$, so that

```math
\varepsilon=\frac{1-K}{K}\,g . \tag{5.24}
```

With $K=0.05$ the estimate is 19 epochs behind. The computed standard deviation knows nothing about it.

![Simulated filter estimates of a slowly changing quantity with three different process noises](figures/ch05-process-noise.svg)

*Figure 5.2. Simulation: a quantity rises steadily and then stays constant. Too little process noise: smooth, but far behind. Too much: the estimate is little more than a copy of the noisy observations. In between lies a reasonable compromise.*

```python
def steady(s, r, epochs, rate):
    """Lag, variance and gain of a filter with random-walk noise for a steady motion."""
    x, Q, truth = 0.0, r, 0.0
    for _ in range(epochs):
        truth += rate
        Q = Q + s
        K = Q / (Q + r)
        x, Q = x + K * (truth - x), (1 - K) * Q
    return truth - x, Q, K


r = 0.01**2                                         # observation: 1 cm
rate = 0.0002                                       # 0.2 mm per epoch, 24 mm per hour
for q in (1e-5, 1e-4, 1e-3):
    s = q**2 * 30.0                                 # 30 s sampling
    lag, Q, K = steady(s, r, 4000, rate)
    formula = (-s + np.sqrt(s**2 + 4 * s * r)) / 2
    print(f"q = {q:.0e}: gain {K:.4f}, sigma {1e3 * np.sqrt(Q):.2f} mm (formula {1e3 * np.sqrt(formula):.2f}), "
          f"lag {1e3 * lag:.2f} mm (formula {1e3 * rate * (1 - K) / K:.2f})")
```

```text
q = 1e-05: gain 0.0055, sigma 0.74 mm (formula 0.74), lag 36.41 mm (formula 36.41)
q = 1e-04: gain 0.0533, sigma 2.31 mm (formula 2.31), lag 3.55 mm (formula 3.55)
q = 1e-03: gain 0.4179, sigma 6.46 mm (formula 6.46), lag 0.28 mm (formula 0.28)
```

**Practical advice.** Choose $q$ from what is known about the quantity: by how much does it change in an hour? A quantity that changes steadily, such as the ionospheric delay of a rising satellite, needs a noise that covers the *steady* change over the memory of the filter, although such a motion is no random walk at all. In case of doubt, choose the noise rather too large. The estimate then
becomes a little noisier, but it is not pressed into a wrong form, and the error does not leak into other states.

This is not a theoretical danger. Measured with pygnsslab: in uncombined positioning over 24 hours the noise of the slant ionospheric delays was raised from 4 to 20 $\mathrm{mm}/\sqrt{\mathrm s}$. The height error of eight stations (RMS) fell from 6.4 to 4.7 mm on one day, and from 11.9 to 6.6 mm on a day with high solar activity. The smaller value allows a change of only 7 cm in five minutes. Real
delays change by several centimetres to decimetres in this time, and the rest had gone into height and troposphere (study `ppp_ar_convergence` of the repository).

## 5.10 A complete example: code, phase and an unknown constant

The following small model contains the essence of precise positioning. One coordinate $h$ of a moving receiver is observed at every epoch in two ways: directly but inaccurately by the *code*, and accurately by the *phase*, which however contains an unknown constant $A$, the ambiguity:

```math
\begin{aligned} P_k&=h_k+e_{P,k}, & \sigma_P&=0.5\ \mathrm m\\ L_k&=h_k+A+e_{L,k}, & \sigma_L&=0.005\ \mathrm m\end{aligned} \tag{5.25}
```

About the motion we assume nothing, so $h$ is set up anew at every epoch. $A$ is constant. What can we expect? The difference $L_k-P_k=A+e_{L,k}-e_{P,k}$ does not contain $h$, and each epoch gives one observation of $A$ with the accuracy of the code. After $k$ epochs

```math
\sigma_A(k)\approx\frac{\sigma_P}{\sqrt k},\qquad \sigma_h(k)\approx\frac{\sigma_P}{\sqrt k}, \tag{5.26}
```

because $h_k=L_k-A$ is as uncertain as $A$. This is **convergence**: the position gets better from epoch to epoch although it is completely new each time, because the *constant* is known better and better. The relative motion between epochs is accurate from the beginning, since $h_k-h_j$ is the difference of two phases.

```python
n, sp, sl, A_true = 120, 0.5, 0.005, 7.3
time = np.arange(n)
h_true = 2.0 * np.sin(time / 8.0)                  # the receiver moves up and down
rng = np.random.default_rng(28)
P = h_true + sp * rng.normal(size=n)
L = h_true + A_true + sl * rng.normal(size=n)
A = np.array([[1.0, 0.0], [1.0, 1.0]])             # code and phase; states h and A
R = np.diag([sp**2, sl**2])
V = 100.0**2


def run_filter(P, L, q=0.0):
    """Forward filter; stores prediction and filtered state of every epoch."""
    x, Q = np.array([P[0], L[0] - P[0]]), np.diag([V, V])
    store, nis = [], []
    for k in range(len(P)):
        if k:
            Q[1, 1] += q**2                         # process noise of the ambiguity
            x[0], Q[0, :], Q[:, 0], Q[0, 0] = P[k], 0.0, 0.0, V      # position set up anew
        x_pred, Q_pred = x.copy(), Q.copy()
        x, Q, d, D = update(x, Q, np.array([P[k], L[k]]), A, R)
        store.append((x_pred, Q_pred, x.copy(), Q.copy()))
        nis.append(d @ np.linalg.solve(D, d))
    return store, np.array(nis)


store, nis = run_filter(P, L)
print("epoch  error of h [m]  sigma of h [m]  formula (5.26)")
for k in (0, 3, 15, 63, 119):
    x, Q = store[k][2:]
    print(f"{k + 1:5d}  {x[0] - h_true[k]:14.3f}  {np.sqrt(Q[0, 0]):14.3f}  {sp / np.sqrt(k + 1):14.3f}")
moved = (store[100][2][0] - store[99][2][0]) - (h_true[100] - h_true[99])
print(f"error of the change of h from epoch 100 to 101: {1e3 * moved:.1f} mm")
```

```text
epoch  error of h [m]  sigma of h [m]  formula (5.26)
    1          -0.603           0.500           0.500
    4          -0.235           0.250           0.250
   16          -0.018           0.125           0.125
   64           0.004           0.063           0.062
  120           0.019           0.046           0.046
error of the change of h from epoch 100 to 101: 1.3 mm
```

A static receiver behaves differently: its position is constant as well, all epochs contribute directly, and in the real case with many satellites the changing geometry separates position and ambiguities. This is why static solutions are more accurate ([chapter 15](15-precise-point-positioning.md)).

## 5.11 Smoothing: using the future

After the last epoch of the example the ambiguity is known ten times better than after the first one. The position of the first epoch would profit from it: $h_1=L_1-A$. But the filter does not look back. A **smoother** runs backwards through the stored results and brings the later information to every earlier epoch.

**A tool.** Let $\mathbf a$ and $\mathbf b$ be jointly normally distributed with the means $\boldsymbol\mu_a,\boldsymbol\mu_b$ and the covariances $\mathbf C_{aa},\mathbf C_{ab},\mathbf C_{bb}$. What do we know about $\mathbf a$ if $\mathbf b$ becomes known? We form $\mathbf a'=\mathbf a-\mathbf G\mathbf b$ with $\mathbf G=\mathbf C_{ab}\mathbf C_{bb}^{-1}$. Its covariance with $\mathbf b$ is
$\mathbf C_{ab}-\mathbf G\mathbf C_{bb}=\mathbf 0$. For jointly normal quantities uncorrelated means independent, so $\mathbf b$ tells nothing about $\mathbf a'$. From $\mathbf a=\mathbf a'+\mathbf G\mathbf b$ follows

```math
E(\mathbf a\mid\mathbf b)=\boldsymbol\mu_a+\mathbf G(\mathbf b-\boldsymbol\mu_b),\qquad \mathrm{Cov}(\mathbf a\mid\mathbf b)=\mathbf C_{aa}-\mathbf G\mathbf C_{bb}\mathbf G^\top . \tag{5.27}
```

**Two consecutive states.** Given all observations up to epoch $k$, the state $\mathbf x_k$ has the mean $\hat{\mathbf x}_k$ and the covariance $\mathbf Q_k$. The next state is $\mathbf x_{k+1}=\boldsymbol\Phi\mathbf x_k+\mathbf w$. Together they have

```math
\text{mean}\ \begin{pmatrix}\hat{\mathbf x}_k\\ \hat{\mathbf x}_{k+1}^-\end{pmatrix},\qquad \text{covariance}\ \begin{pmatrix}\mathbf Q_k&\mathbf Q_k\boldsymbol\Phi^\top\\ \boldsymbol\Phi\mathbf Q_k&\mathbf Q_{k+1}^-\end{pmatrix}. \tag{5.28}
```

**If the next state were known.** By (5.27), with $\mathbf a=\mathbf x_k$ and $\mathbf b=\mathbf x_{k+1}$,

```math
E(\mathbf x_k\mid\mathbf x_{k+1})=\hat{\mathbf x}_k+\mathbf G_k(\mathbf x_{k+1}-\hat{\mathbf x}_{k+1}^-),\qquad \mathbf G_k=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}, \tag{5.29}
```

with the covariance $\mathbf Q_k-\mathbf G_k\mathbf Q_{k+1}^-\mathbf G_k^\top$. The observations of the epochs $k+1,k+2,\dots$ would not add anything to this: they depend on $\mathbf x_k$ only through $\mathbf x_{k+1}$.

**But it is only estimated.** From all observations the next state has the smoothed estimate $\hat{\mathbf x}_{k+1}^{s}$ with the covariance $\mathbf Q_{k+1}^{s}$. We average (5.29) over this distribution. The mean is obtained by inserting $\hat{\mathbf x}_{k+1}^s$. The covariance consists of the part that remains when $\mathbf x_{k+1}$ is known, plus the uncertainty of $\mathbf x_{k+1}$ transferred by $\mathbf G_k$:

```math
\begin{aligned}
\hat{\mathbf x}_k^{s}&=\hat{\mathbf x}_k+\mathbf G_k\,(\hat{\mathbf x}_{k+1}^{s}-\hat{\mathbf x}_{k+1}^{-})\\
\mathbf Q_k^{s}&=\mathbf Q_k+\mathbf G_k\,(\mathbf Q_{k+1}^{s}-\mathbf Q_{k+1}^{-})\,\mathbf G_k^\top
\end{aligned} \tag{5.30}
```

This is the recursion of Rauch, Tung and Striebel ([Rauch et al., 1965][rauch-1965]). It starts at the last epoch, where the smoothed state is the filtered one, and runs back to the first. No observation is touched again. Only the stored predictions and filtered states are needed. The bracket in the first line is what the future has taught us about epoch $k+1$ beyond the prediction; $\mathbf G_k$ translates it to epoch $k$. Because $\mathbf Q_{k+1}^s$ is
never larger than $\mathbf Q_{k+1}^-$, smoothing never increases a variance.

**Two special cases.** For a state without process noise ($\boldsymbol\Phi=\mathbf I$, $\mathbf S=\mathbf 0$) $\mathbf G_k=\mathbf Q_k\mathbf Q_k^{-1}=\mathbf I$, and the smoothed state is the same at all epochs, namely the last filtered one. For white noise $\boldsymbol\Phi=\mathbf 0$ and $\mathbf G_k=\mathbf 0$: nothing passes from one epoch to the other.

## 5.12 Smoothing with states that are set up anew

In positioning both cases occur together in one state vector. The clock and a kinematic position are set up anew, the ambiguities and the troposphere are carried on. Let us sort the states of epoch $k+1$ into carried ones ($c$) and new ones ($n$). Then

```math
\boldsymbol\Phi=\begin{pmatrix}\boldsymbol\Phi_c\\\mathbf 0\end{pmatrix},\qquad
\mathbf Q_{k+1}^-=\begin{pmatrix}\mathbf Q_{cc}^-&\mathbf 0\\\mathbf 0&\mathbf V\end{pmatrix},\qquad
(\mathbf Q_{k+1}^-)^{-1}=\begin{pmatrix}(\mathbf Q_{cc}^-)^{-1}&\mathbf 0\\\mathbf 0&\mathbf V^{-1}\end{pmatrix}. \tag{5.31}
```

The new states have zero covariance with the carried ones *in the prediction*, before the update of epoch $k+1$. Inserting this in (5.29) gives

```math
\mathbf G_k=\bigl(\mathbf Q_k\boldsymbol\Phi_c^\top(\mathbf Q_{cc}^-)^{-1}\quad\mathbf 0\bigr). \tag{5.32}
```

The columns of the new states are zero. This is what we expect: how the clock turned out at epoch $k+1$ says nothing about epoch $k$. Therefore only the carried states have to be compared,

```math
\hat{\mathbf x}_k^{s}=\hat{\mathbf x}_k+\mathbf G_c\,(\hat{\mathbf x}_{c,k+1}^{s}-\hat{\mathbf x}_{c,k+1}^{-}),\qquad \mathbf G_c=\mathbf Q_k\boldsymbol\Phi_c^\top(\mathbf Q_{cc}^-)^{-1}, \tag{5.33}
```

and likewise for the covariance. Note that $\mathbf G_c$ has rows for *all* states of epoch $k$. The position of epoch $k$ is corrected as well, although it is not carried on: through its correlation with the ambiguities in $\mathbf Q_k$, after the update. If the ambiguity turns out to be 30 cm larger than believed at epoch $k$, the position moves by 30 cm.

Three remarks for the implementation.

* *Leave the new states out* instead of trusting that they cancel. With variances of $10^4$ m² for the new states and $10^{-6}$ m² for the ambiguities in one matrix, the inversion loses digits, and after thousands of steps the covariance of the ambiguities is ruined.
* *The set of states changes.* Satellites rise and set, so the matrices of two epochs have different sizes. Only the states that exist in both and were carried over enter (5.33).
* *Memory.* For every epoch prediction and filtered state are stored, each with an $n\times n$ covariance matrix. With 8 bytes per number this is $16n^2$ bytes. With 25 states that is 10 kB per epoch and 29 MB for a day with 2880 epochs; at one epoch per second it would be 0.9 GB.

The example continues. The function follows (5.33), with the ambiguity as the only carried state:

```python
def smooth(store):
    xs, Qs = store[-1][2:]
    out = [(xs, Qs)]
    for k in range(len(store) - 2, -1, -1):
        x_pred, Q_pred = store[k + 1][:2]             # prediction of the later epoch
        x, Q = store[k][2:]
        G = Q[:, 1:] @ np.linalg.inv(Q_pred[1:, 1:])  # carried state: the ambiguity (index 1)
        Qs = Q + G @ (Qs[1:, 1:] - Q_pred[1:, 1:]) @ G.T
        xs = x + G @ (xs[1:] - x_pred[1:])
        out.append((xs, Qs))
    return out[::-1]


smoothed = smooth(store)
print("epoch   filter: error, sigma [m]   smoother: error, sigma [m]")
for k in (0, 3, 15, 63, 119):
    (x, Q), (xs, Qs) = store[k][2:], smoothed[k]
    print(f"{k + 1:5d}   {x[0] - h_true[k]:13.3f} {np.sqrt(Q[0, 0]):6.3f}    {xs[0] - h_true[k]:15.3f} {np.sqrt(Qs[0, 0]):6.3f}")
```

```text
epoch   filter: error, sigma [m]   smoother: error, sigma [m]
    1          -0.603  0.500              0.016  0.046
    4          -0.235  0.250              0.011  0.046
   16          -0.018  0.125              0.020  0.046
   64           0.004  0.063              0.024  0.046
  120           0.019  0.046              0.019  0.046
```

![Error of the filtered and of the smoothed coordinate over the epochs, with their standard deviations](figures/ch05-smoother.svg)

*Figure 5.3. The simulated example of section 5.10. The filter converges with $\sigma_P/\sqrt k$ (shaded: its standard deviation). The smoothed solution has the accuracy of the last epoch everywhere. Its remaining error is nearly constant, because it is the error of the one ambiguity.*

The smoothed solution has no convergence phase. All epochs are as good as the last one.

## 5.13 The filter is least squares

Nothing in this chapter goes beyond least squares ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22). We can also put *all* states of *all* epochs into one big vector and write the transition (5.2) as pseudo-observations (section 4.10):

```math
\mathbf 0=\mathbf x_{k+1}-\boldsymbol\Phi\mathbf x_k-\mathbf w_{k+1},\qquad \text{covariance}\ \mathbf S_{k+1} . \tag{5.34}
```

Together with the observations of all epochs and the initial values this is an ordinary adjustment. Its solution is the *smoothed* state of all epochs, since every state then uses all observations. The state of the last epoch in this solution is the *filtered* one, because the last epoch has no future. The filter eliminates the states of the past one after the other (section 4.11), and the smoother
inserts the results backwards. The numerical proof, this time with some process noise for the ambiguity:

```python
m, q = 40, 0.02
fs, _ = run_filter(P[:m], L[:m], q)
sm = smooth(fs)

rows, rhs, weights = [], [], []
def add(columns, value, sigma):
    row = np.zeros(2 * m)
    for c, f in columns:
        row[c] = f
    rows.append(row); rhs.append(value); weights.append(1 / sigma**2)

for k in range(m):                                  # unknowns: h_k in column 2k, A_k in column 2k + 1
    add([(2 * k, 1.0)], P[k], sp)                   # code
    add([(2 * k, 1.0), (2 * k + 1, 1.0)], L[k], sl) # phase
    add([(2 * k, 1.0)], P[k], 100.0)                # approximate value of the new position
    if k:
        add([(2 * k + 1, 1.0), (2 * k - 1, -1.0)], 0.0, q)            # process noise of the ambiguity
add([(1, 1.0)], L[0] - P[0], 100.0)                 # initial ambiguity
B, W = np.array(rows), np.array(weights)
Qb = np.linalg.inv((B.T * W) @ B)
batch = (Qb @ (B.T * W) @ np.array(rhs)).reshape(m, 2)
print("batch and smoother differ by less than 1 nm:", np.abs(batch - np.array([s[0] for s in sm])).max() < 1e-9)
print("batch and filter at the last epoch, too    :", np.abs(batch[-1] - fs[-1][2]).max() < 1e-9)
print(f"sigma of h at epoch 10: batch {np.sqrt(Qb[18, 18]):.5f}, smoother {np.sqrt(sm[9][1][0, 0]):.5f}, filter {np.sqrt(fs[9][3][0, 0]):.5f} m")
```

```text
batch and smoother differ by less than 1 nm: True
batch and filter at the last epoch, too    : True
sigma of h at epoch 10: batch 0.09132, smoother 0.09132, filter 0.16170 m
```

The adjustment had to solve 80 equations at once, and for a real day it would be hundreds of thousands. The filter never had more than two. This is the reason for its success.

What about the innovations? For the example above

```python
print(f"mean of NIS / number of observations: {nis[1:].mean() / 2:.2f}")
wrong = run_filter(P + 0.5 * np.sin(time / 15.0), L)[1]       # code errors that vary slowly
print(f"with slow code errors of 0.5 m      : {wrong[1:].mean() / 2:.2f}")
```

```text
mean of NIS / number of observations: 0.51
with slow code errors of 0.5 m      : 0.68
```

The first number is compatible with 1/2. Why not 1? The approximate value of the new position is the code observation of the same epoch. It is much better than $V$ claims, and the innovation of the code is exactly zero. So this part of the innovation counts nothing,
and of the two observations per epoch only one is tested. With approximate values that really scatter by 100 m the mean would be 1. With slowly varying additional errors, as reflections cause them, the number is larger. In this case the filter *sees* that its assumptions are wrong. If the slow errors had been constant, they would have disappeared in the ambiguity without a trace.

## 5.14 Forward or smoothed?

* **In real time** only the filter is possible. Its results are good after convergence, and after every interruption of all satellites it starts again.
* **Afterwards** the smoother is almost always the better choice for a moving receiver.
* **For a receiver at rest** the final position is the last state of the filter, which has used all data. A smoother does not improve it.

Measured with pygnsslab (study `baselines`): four stations at known positions were processed as if they moved, relative to a base 23 to 71 km away, in windows of two hours that start without any information. RMS over all epochs, with integer ambiguities where they could be found:

| | east | north | up | epochs with integer ambiguities |
|---|---|---|---|---|
| filter | 25.5 mm | 20.6 mm | 57.3 mm | 87.8 % |
| smoothed | 4.2 mm | 5.7 mm | 13.6 mm | 100.0 % |

The difference comes almost entirely from the first minutes of each window, in which the filter does not yet know the ambiguities. Epochs that were already good improve only a little.

**A warning.** The smoother takes every state at its word. If a jump of the phase was not detected at epoch 500, the wrong ambiguity spreads to all earlier epochs. And smoothed results of neighbouring epochs are strongly correlated: their scatter is small even if all are shifted by the same error.

## 5.15 Common mistakes

* **To give the process noise per epoch.** Then the result depends on the sampling interval. Use $\mathrm m/\sqrt{\mathrm s}$ and multiply the variance by $\Delta t$.
* **To add $(q \Delta t)^2$ instead of $q^2\Delta t$ to the variance**, or to confuse $q$ with $q^2$.
* **To forget the covariances when a state is set up anew.** If only the diagonal element is changed, old correlations pull the other states.
* **To take the computed standard deviations of a long filter run literally.** The errors of the code last for minutes. After hours the filter believes that it knows the ambiguities to a millimetre, which is not true (section 4.8).
* **To smooth twice**, that is to feed smoothed positions into another filter as if they were independent observations.
* **To give a constant a "small" process noise for safety.** It is then no longer a constant; an ambiguity with a noise of $1\ \mathrm{mm}/\sqrt{\mathrm s}$ can move by 6 cm in an hour.

## Summary

* The state continues with $\mathbf x_k=\boldsymbol\Phi_k\mathbf x_{k-1}+\mathbf w_k$. Prediction: $\hat{\mathbf x}^-_k=\boldsymbol\Phi_k\hat{\mathbf x}_{k-1}$, $\mathbf Q_k^-=\boldsymbol\Phi_k\mathbf Q_{k-1}\boldsymbol\Phi_k^\top+\mathbf S_k$.
* Update: $\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K(\mathbf y-\mathbf A\hat{\mathbf x}^-)$ with $\mathbf K=\mathbf Q^-\mathbf A^\top(\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R)^{-1}$ and $\mathbf Q=(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$. It is a weighted mean of prediction and observation, and the correction with the smallest variance.
* Random walk: $S=q^2\Delta t$, with $q$ in $\mathrm m/\sqrt{\mathrm s}$. Gauss-Markov process: $\varphi=e^{-\Delta t/\tau}$, $S=(1-\varphi^2)\sigma^2$.
* White-noise states are set up anew at every epoch: approximate value, large variance, no covariances. This is practically the same as eliminating them epoch by epoch.
* Innovations have the covariance $\mathbf D=\mathbf A\mathbf Q^-\mathbf A^\top+\mathbf R$ and are uncorrelated in time if the model is right.
* Too little process noise causes a lag that the standard deviations do not show; too much wastes accuracy.
* The smoother (5.30) carries later information backwards. Only the carried states transport it, and through the correlations all states of an epoch profit.
* Filter and smoother give the same as one large adjustment of all epochs.

## Exercises

**5.1** A thermometer shows 20.0 °C with $\sigma=0.5$ °C. You believed 18 °C with $\sigma=1$ °C. Compute gain, new estimate and variance. An hour later the temperature may have changed by 1 °C (standard deviation), and you read 21 °C. Continue.

**5.2** The zenith wet delay is a random walk with $q=10^{-4}\ \mathrm m/\sqrt{\mathrm s}$. How large is the standard deviation of its change over 5 min, 3 h and 12 h? The data are thinned from 30 s to 5 min. Which value of $q$ must be used?

**5.3** Show that (5.8) is a special case of (5.9): insert the gain (5.7) into the Joseph form.

**5.4** A Gauss-Markov process has $\sigma=10$ cm and $\tau=10$ min. It was known to 1 cm when the signal was interrupted. What is its standard deviation after 1, 10 and 60 min? Compare with the random walk that has the same behaviour at short times.

**5.5** Show with (5.30) that for a purely constant state the smoothed estimate of all epochs is the last filtered one. What does this mean for the smoothing of a static position?

**5.6** The state consists of position and velocity. In every short time $d\tau$ the velocity receives an independent random change with the variance $q_a^2 d\tau$. Show that the process noise over the interval $\Delta t$ is

```math
\mathbf S=q_a^2\begin{pmatrix}\Delta t^3/3&\Delta t^2/2\\\Delta t^2/2&\Delta t\end{pmatrix} .
```

What is the unit of $q_a$?

**5.7** (computer) Take the example of section 5.10 and let the phase jump by 0.2 m at epoch 60 without telling the filter. Compare the errors of the filtered and of the smoothed coordinate before and after the jump. Then set up the ambiguity anew at this epoch and repeat both. What does the smoother know about the epochs 1 to 59 now?

**5.8** (computer) Show that the *order* of independent observations within an epoch does not matter: process the code and the phase of each epoch one after the other with two updates instead of one with both. Which operation becomes trivial then?

## Where this is used

* `positioning/ppp.py`: extended Kalman filter with (5.4), (5.5), (5.7) and (5.8), made symmetric after each update. Constant: static position and ambiguities. Random walk: zenith wet delay ($10^{-4}\ \mathrm m/\sqrt{\mathrm s}$), gradients ($10^{-5}$), inter-system biases ($10^{-3}$) and, on request, the kinematic position. Set up anew: receiver clock, kinematic position, new ambiguities (`_reset`), with standard deviations of
  100, 100 and 60 m.
* `positioning/ppp_uc.py`: in addition the ionospheric delays as random walk ($2\times10^{-2}\ \mathrm m/\sqrt{\mathrm s}$), and with one frequency as a Gauss-Markov process around the ionosphere map, (5.17), with a correlation time of one hour. This engine has no smoother.
* `positioning/relative.py`: ionospheric delays between two receivers as Gauss-Markov process with $\tau=300$ s; its $\sigma$ follows the current length of the baseline.
* `_rts_smooth` in `ppp.py` (also used by `relative.py`): (5.33) with the carried states only, and with the factors $\varphi$ where states decay. By default it runs in kinematic PPP, for kinematic baselines on request; it is skipped if it would need more than 2 GB.
* The residuals are tested after the update, not the innovations ([chapter 14](14-data-quality.md)).
* Integers are resolved from the filtered or smoothed state and never fed back ([chapter 17](17-integer-ambiguities.md)).

## Further reading

* [Kalman (1960)][kalman-1960], the original paper on the filter.
* [Rauch et al. (1965)][rauch-1965], the original paper on the smoother.
* [Koch (1999)][koch-1999], estimation in linear models, for the relation to least squares.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017], handbook with the use of the filter in GNSS.

[kalman-1960]: appendix-e-bibliography.md#kalman-1960
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[rauch-1965]: appendix-e-bibliography.md#rauch-1965
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
