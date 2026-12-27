# 17. Integer ambiguities

The phase of a carrier wave can be read to a few millimetres, but the receiver does not know how many whole waves lie between the satellite
and itself. This number is an integer. Up to now we have treated it like any other real-valued unknown. This chapter answers three
questions: why is it worth so much to use that the number is an integer, how do we find the right one, and how sure can we be that it *is*
the right one? You need least squares and covariance matrices ([chapter 4](04-least-squares.md)) and the observation equations
([chapter 8](08-observation-equations.md)). The methods of this chapter are used by all the following ones: for baselines
([chapter 18](18-baselines.md)), PPP ([chapter 19](19-ppp-ar.md)), GLONASS ([chapter 20](20-glonass.md)) and network RTK
([chapter 21](21-network-rtk.md)).

## 17.1 What an integer is worth

Imagine a folding rule on which the numbers of the metres are worn off. The millimetre marks are perfect. You read "something and 437 mm". A
friend estimates the length by eye: about 6.5 m, not better than 0.2 m. Together the two of you know the length to a millimetre, because the
only value that ends in 437 mm and agrees with the estimate is 6.437 m. A third person who estimates to 0.8 m is of no help: 5.437 m, 6.437
m and 7.437 m would all be possible.

The code observation is the estimate by eye. The phase observation is the rule. Its marks repeat after one wavelength, 19 cm on GPS L1.

**One distance, with numbers.** We observe a distance $b$ with the code, $P=b$, and with the phase, $L=b+\lambda a$. All other terms of the
observation equation are assumed to be known and removed. The standard deviations are $\sigma_P=0.30$ m and $\sigma_L=0.003$ m, and
$\lambda=0.19029$ m. There are two observations and two unknowns, so the solution with a real-valued ambiguity is

```math
\hat b = P,\qquad \hat a=\frac{L-P}{\lambda},\qquad \sigma_{\hat a}=\frac{\sqrt{\sigma_L^2+\sigma_P^2}}{\lambda}=1.58\ \text{cycles}. \tag{17.1}
```

Look at $\hat b=P$: the precise phase has contributed nothing. It gave one equation, and it brought one new unknown with it. Let the
observed values be $P=23.41$ m and $L=15.160$ m. Then $\hat a=-43.35$, with an uncertainty of 1.58. The integers from $-41$ to $-46$ are all
plausible. We cannot decide.

Now we observe 100 times. The mean of the code is $23.163$ m with $\sigma=0.03$ m (if the errors are independent, a condition that will
occupy us in section 17.10). The ambiguity becomes $\hat a=-42.06\pm0.16$. Only one integer is near: $\check a=-42$. We insert it:

```math
\check b=L-\lambda\check a=15.160+42\times0.19029=23.152\ \text{m},\qquad \sigma_{\check b}\approx\sigma_L=0.003\ \text{m}.
```

At the moment when the integer is known, the standard deviation falls from 30 mm to 3 mm. The phase has become a distance that is a hundred
times more precise than a single code observation.

The solution with real-valued ambiguities is called the **float solution** and marked with a hat, $\hat a$. The solution with integers is
the **fixed solution**, marked with a check, $\check a$.

**A whole position.** Two receivers stand near each other and observe eight satellites for *one single epoch* on two frequencies. Their
distance is so small that everything but the geometry and the noise cancels ([chapter 18](18-baselines.md) derives this). We take
differences to the first satellite, so that the clocks of the receivers cancel as well. The unknowns are three coordinates and $2\times7$
integers. The following program sets up the design matrices and computes the covariance matrix of the unknowns. No observations are needed
for this ([chapter 4](04-least-squares.md)).

```python
import numpy as np
from math import erf, sqrt

lam = 299792458.0 / np.array([1575.42e6, 1227.60e6])              # GPS L1 and L2 [m]
az = np.radians([20, 75, 130, 185, 230, 290, 330, 60])
el = np.radians([35, 62, 25, 48, 15, 70, 30, 12])
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)   # east, north, up
D = np.hstack([-np.ones((7, 1)), np.eye(7)])                       # differences to the first satellite


def model(lam, sigma_code=0.3, sigma_phase=0.003):
    """Design matrices of position and ambiguities, and covariance of the observations of one epoch."""
    n, nf = 7, len(lam)
    C = D @ np.diag(2.0 * (1.0 + 1.0 / u[:, 2] ** 2)) @ D.T         # two receivers, weights by elevation
    Ab = np.vstack([-D @ u] * (2 * nf))                             # code and phase see the same geometry
    Aa = np.vstack([np.zeros((nf * n, nf * n)), np.kron(np.diag(lam), np.eye(n))])
    R = np.kron(np.diag([sigma_code ** 2] * nf + [sigma_phase ** 2] * nf), C)
    return Ab, Aa, R


def covariance(Ab, Aa, R):
    """Covariance matrices of the float solution: position, position-ambiguities, ambiguities."""
    A = np.hstack([Ab, Aa])
    Q = np.linalg.inv(A.T @ np.linalg.inv(R) @ A)
    return Q[:3, :3], Q[:3, 3:], Q[3:, 3:]


Qb, Qba, Qa = covariance(*model(lam))
Qb_fixed = Qb - Qba @ np.linalg.inv(Qa) @ Qba.T                     # equation (17.10)
print("position, float [m]   east, north, up:", np.sqrt(np.diag(Qb)).round(3))
print("position, fixed [m]   east, north, up:", np.sqrt(np.diag(Qb_fixed)).round(4))
print("float ambiguities [cycles]:", np.sqrt(np.diag(Qa)).round(1))
```

```text
position, float [m]   east, north, up: [0.528 0.421 1.026]
position, fixed [m]   east, north, up: [0.0053 0.0042 0.0103]
float ambiguities [cycles]: [2.2 3.3 3.4 4.8 2.8 2.1 2.5 1.7 2.6 2.6 3.7 2.2 1.6 1.9]
```

The position of the float solution is that of the code: half a metre horizontally, one metre in height. With the integers it is 5 mm and 10
mm, from a single epoch. The factor is $\sigma_P/\sigma_L=100$, and exercise 17.1 asks you to prove it. Note the last line: every single
ambiguity is uncertain by two to five cycles. It looks hopeless to find 14 integers from these numbers. It is not. Seeing why is the main
point of this chapter.

**With time.** If we continue to observe, the satellites move, and the float solution improves by itself. The figure shows the formal
standard deviation over one hour.

![Standard deviation of the float and of the fixed position over the observation time](figures/ch17-float-fixed.svg)

*Formal precision of a short static baseline with nine satellites of a simulated GPS-like constellation on two frequencies, one observation
every 30 s. The fixed solution is at the centimetre from the first epoch. The float solution needs many minutes, because it has to wait
until the satellites have moved.*

Integers buy time. After many hours the float solution of a receiver at rest becomes nearly as good as the fixed one, and resolving the
ambiguities brings little. For a moving receiver, or for a session of minutes, it is the difference between decimetres and centimetres.

## 17.2 The model, and a sum of three squares

We write the observation equations in a form that separates the integers from all other unknowns:

```math
\mathbf y=\mathbf A_b\,\mathbf b+\mathbf A_a\,\mathbf a+\boldsymbol\varepsilon,\qquad \mathbf a\in\mathbb Z^n,\ \mathbf b\in\mathbb R^p. \tag{17.2}
```

$\mathbf a$ contains the $n$ integer ambiguities *in cycles*, $\mathbf b$ all real-valued unknowns: coordinates, clocks, delays. (This
$\mathbf b$ has nothing to do with the code biases $b_{r,j}$.) $\mathbb Z$ is the set of the integers. The symbol
$\mathbf x=(\mathbf b,\mathbf a)$ still stands for all unknowns, $\mathbf A=(\mathbf A_b,\mathbf A_a)$ for the complete design matrix, and
$\mathbf R$ for the covariance matrix of $\mathbf y$.

Least squares asks for the $\mathbf x$ that minimises

```math
F(\mathbf a,\mathbf b)=\lVert\mathbf y-\mathbf A_b\mathbf b-\mathbf A_a\mathbf a\rVert^2_{\mathbf R},\qquad \lVert\mathbf v\rVert^2_{\mathbf R}=\mathbf v^\top\mathbf R^{-1}\mathbf v . \tag{17.3}
```

The short notation $\lVert\cdot\rVert_{\mathbf R}$ is a length in which every direction is measured in units of its own standard deviation.
With integers we cannot simply set a derivative to zero. But we can split $F$ into three parts that can be treated one after the other. The
derivation has two steps.

**Step 1: split off the residuals.** Let $\hat{\mathbf x}$ be the ordinary least-squares solution, without any regard to integers, with
covariance matrix $\mathbf Q=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}$ and residuals
$\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$. For any other $\mathbf x$ we have
$\mathbf y-\mathbf A\mathbf x=\hat{\mathbf v}+\mathbf A(\hat{\mathbf x}-\mathbf x)$. The normal equations say
$\mathbf A^\top\mathbf R^{-1}\hat{\mathbf v}=\mathbf 0$, so the mixed terms vanish:

```math
\lVert\mathbf y-\mathbf A\mathbf x\rVert^2_{\mathbf R}=\lVert\hat{\mathbf v}\rVert^2_{\mathbf R}+(\hat{\mathbf x}-\mathbf x)^\top\mathbf Q^{-1}(\hat{\mathbf x}-\mathbf x). \tag{17.4}
```

This is Pythagoras' theorem: the residuals are perpendicular to everything that the unknowns can change.

**Step 2: separate $\mathbf a$ and $\mathbf b$.** We partition the covariance matrix,

```math
\mathbf Q=\begin{pmatrix}\mathbf Q_{\hat b}&\mathbf Q_{\hat b\hat a}\\ \mathbf Q_{\hat a\hat b}&\mathbf Q_{\hat a}\end{pmatrix},\qquad
\mathbf T=\begin{pmatrix}\mathbf I&-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\\ \mathbf 0&\mathbf I\end{pmatrix}. \tag{17.5}
```

The matrix $\mathbf T$ subtracts from $\hat{\mathbf b}$ the part that is correlated with $\hat{\mathbf a}$. Multiply it out and you find
that it makes the covariance matrix block diagonal:

```math
\mathbf T\,\mathbf Q\,\mathbf T^\top=\begin{pmatrix}\mathbf Q_{\hat b|\hat a}&\mathbf 0\\ \mathbf 0&\mathbf Q_{\hat a}\end{pmatrix},\qquad
\mathbf Q_{\hat b|\hat a}=\mathbf Q_{\hat b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\mathbf Q_{\hat a\hat b}. \tag{17.6}
```

We invert this equation and solve it for $\mathbf Q^{-1}=\mathbf T^\top(\mathbf T\mathbf Q\mathbf T^\top)^{-1}\mathbf T$. The quadratic form
in (17.4) then needs only the vector $\mathbf T(\hat{\mathbf x}-\mathbf x)$. Its lower part is $\hat{\mathbf a}-\mathbf a$. Its upper part
is $\hat{\mathbf b}-\mathbf b-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$, which we write as
$\hat{\mathbf b}(\mathbf a)-\mathbf b$ with

```math
\hat{\mathbf b}(\mathbf a)=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a). \tag{17.7}
```

The result is the **decomposition into three squares** on which the whole theory rests ([Teunissen, 1995][teunissen-1995]):

```math
F(\mathbf a,\mathbf b)=\underbrace{\lVert\hat{\mathbf v}\rVert^2_{\mathbf R}}_{\text{residuals}}
+\underbrace{\lVert\hat{\mathbf a}-\mathbf a\rVert^2_{\mathbf Q_{\hat a}}}_{\text{ambiguities}}
+\underbrace{\lVert\hat{\mathbf b}(\mathbf a)-\mathbf b\rVert^2_{\mathbf Q_{\hat b|\hat a}}}_{\text{the rest}} . \tag{17.8}
```

Now the minimum is easy to discuss. The first part does not depend on the unknowns. The third part can always be made zero: whatever
$\mathbf a$ is, we choose $\mathbf b=\hat{\mathbf b}(\mathbf a)$. So the integers have to minimise the second part alone, and the
observations are no longer needed for it. This gives a recipe of three steps.

1. **Float solution.** Ordinary least squares or a filter gives $\hat{\mathbf a}$, $\hat{\mathbf b}$ and $\mathbf Q$.
2. **Integer estimation.** Find the integer vector that is nearest to $\hat{\mathbf a}$ in the metric of $\mathbf Q_{\hat a}$:

```math
\check{\mathbf a}=\arg\min_{\mathbf z\in\mathbb Z^n}\ (\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z). \tag{17.9}
```

3. **Fixed solution.** Correct the other unknowns with (17.7):

```math
\check{\mathbf b}=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}),\qquad
\mathbf Q_{\check b}=\mathbf Q_{\hat b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\mathbf Q_{\hat a\hat b}. \tag{17.10}
```

The covariance matrix follows because (17.6) shows that $\hat{\mathbf b}(\mathbf a)$, with a constant $\mathbf a$, is uncorrelated with
$\hat{\mathbf a}$. Something is always subtracted, so the fixed solution is never less precise than the float one. There is a condition,
however, and it is easy to forget: $\check{\mathbf a}$ is treated as a *known constant*. This is allowed only if it is correct with
practical certainty.

**The same in the language of filters.** Equation (17.10) is the measurement update of a Kalman filter ([chapter 5](05-kalman-filter.md))
with the pseudo-observation "$\mathbf a$ is equal to $\check{\mathbf a}$" and zero noise. If the state is $\mathbf x$ with covariance
$\mathbf Q$ and we know the integers of some combinations $\mathbf C\mathbf x$ of the state, namely $\mathbf C\mathbf x=\mathbf c$, then

```math
\check{\mathbf x}=\hat{\mathbf x}-\mathbf K(\mathbf C\hat{\mathbf x}-\mathbf c),\qquad \mathbf K=\mathbf Q\mathbf C^\top(\mathbf C\mathbf Q\mathbf C^\top)^{-1},\qquad \check{\mathbf Q}=\mathbf Q-\mathbf K\mathbf C\mathbf Q. \tag{17.11}
```

This form is practical: it needs no reordering of the state, and it works with differences of ambiguities and with any other combination.

## 17.3 Three ways to choose the integers

Any rule that assigns an integer vector to every real vector is an integer estimator ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 23). We look at three of them, in the order of their
quality.

### Rounding

Round every component of $\hat{\mathbf a}$ to the nearest integer. This is fast, and it ignores the correlations completely.

### Bootstrapping: rounding in sequence

Bootstrapping uses the correlation in a simple way. Round *one* ambiguity. If this integer is right, one unknown is now known exactly, and
all others can be improved with (17.7). Then round the next one, improve the remaining ones, and so on.

To see the structure we factorise the covariance matrix into

```math
\mathbf Q_{\hat a}=\mathbf L^\top\mathbf D\,\mathbf L, \tag{17.12}
```

where $\mathbf L$ is lower triangular with ones on the diagonal, and $\mathbf D$ is diagonal with elements $d_1,\dots,d_n$. For two
ambiguities you can check by multiplication that

```math
\mathbf L=\begin{pmatrix}1&0\\ \ell&1\end{pmatrix},\qquad \ell=\frac{q_{12}}{q_{22}},\qquad d_2=q_{22},\qquad d_1=q_{11}-\frac{q_{12}^2}{q_{22}}. \tag{17.13}
```

For $n$ ambiguities the same step is repeated from the last one to the first.

What do $d_i$ and $\ell_{ij}$ mean? Define $\mathbf w$ by $\hat{\mathbf a}-\mathbf a=\mathbf L^\top\mathbf w$. By the propagation of
variances $\mathbf w$ has the covariance matrix $\mathbf L^{-\top}\mathbf Q_{\hat a}\mathbf L^{-1}=\mathbf D$. Its components are therefore
uncorrelated. Written out row by row, from below:

```math
\begin{aligned}
\hat a_n-a_n&=w_n,\\
\hat a_{n-1}-a_{n-1}&=w_{n-1}+\ell_{n,n-1}\,w_n,\\
\hat a_i-a_i&=w_i+\sum_{j>i}\ell_{ji}\,w_j .
\end{aligned} \tag{17.14}
```

The last line says: the error of ambiguity $i$ consists of a new part $w_i$ and of a part that is known as soon as the errors of the later
ambiguities are known. If we know the later integers, we can subtract the second part. What is left is the **conditional estimate**

```math
\hat a_{i|I}=\hat a_i-\sum_{j>i}\ell_{ji}\,(\hat a_{j|J}-\check a_j), \tag{17.15}
```

where $I$ stands for "given all ambiguities after $i$". Its error is $w_i$ and its variance is $d_i$. So *the diagonal elements of
$\mathbf D$ are the conditional variances*. Bootstrapping computes (17.15) for $i=n,n-1,\dots,1$ and rounds each time:
$\check a_i=\mathrm{round}(\hat a_{i|I})$.

### Integer least squares

Bootstrapping decides one ambiguity after the other and never looks back. The estimator (17.9) looks at all of them together. It is called
**integer least squares** (ILS). There is no formula for its solution; one has to search. The factorisation helps here too. With (17.14) the
quadratic form becomes a sum of independent terms:

```math
(\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)=\sum_{i=1}^n\frac{(\hat a_{i|I}-z_i)^2}{d_i}, \tag{17.16}
```

where the conditional estimates are now conditioned on the trial values $z_j$. Bootstrapping makes the terms small one by one, starting with
the last. Integer least squares makes the *sum* small. It may accept a larger term now for smaller ones later.

## 17.4 Pull-in regions

With two ambiguities we can draw the three rules. All float vectors that are assigned to the same integer vector $\mathbf z$ form the
**pull-in region** of $\mathbf z$. Three things are common to all sensible rules: the regions fill the plane without gaps, they do not
overlap, and they are copies of each other, shifted by integers ([Teunissen, 1999][teunissen-1999]).

* **Rounding:** $|\hat a_i-z_i|\le\frac12$ for every $i$. The regions are unit squares.
* **Bootstrapping:** $|\hat a_{i|I}-z_i|\le\frac12$. The second ambiguity has fixed limits, those of the first are shifted by
  $\ell(\hat a_2-z_2)$. The regions are parallelograms.
* **Integer least squares:** $\hat{\mathbf a}$ belongs to $\mathbf z$ if it is nearer to $\mathbf z$ than to any other integer vector
  $\mathbf z+\mathbf n$. We compare the two squared distances, the squares of $\hat{\mathbf a}-\mathbf z$ cancel, and

```math
\left|\mathbf n^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)\right|\le\tfrac12\,\mathbf n^\top\mathbf Q_{\hat a}^{-1}\mathbf n\qquad\text{for all integer vectors }\mathbf n\neq\mathbf 0. \tag{17.17}
```

Each $\mathbf n$ gives a strip bounded by two parallel lines. In the plane three strips are enough, so the regions are hexagons (or squares,
if there is no correlation).

![Pull-in regions of rounding, bootstrapping and integer least squares with simulated float ambiguities](figures/ch17-pull-in-regions.svg)

*Simulated float solutions of two correlated ambiguities whose true values are zero. Blue: the rule returns the right integers. Red: it does
not. All three shaded regions have the area 1. The hexagon follows the shape of the cloud best.*

All regions have the same area, one square cycle, because there is one of them per integer vector. An estimator is good if its region covers
the places where the float solution is most likely to be. The figure shows that the shape matters, and that integer least squares wins. This
is not an accident of the example. [Teunissen (1999)][teunissen-1999] proved that no other estimator of this kind has a higher probability of being right. The
idea of the proof fits into a few lines. Let $f(\mathbf a)$ be the probability density of the error $\hat{\mathbf a}-\mathbf a$. We cut the
space into unit cells. The estimate is right if the error falls into the region of zero, and since the region consists of pieces of cells
shifted by integers, the probability is

```math
P(\check{\mathbf a}=\mathbf a)=\int_{\text{unit cell}}f(\mathbf e-\mathbf z(\mathbf e))\,d\mathbf e ,
```

where $\mathbf z(\mathbf e)$ is the shift that the rule selects at the place $\mathbf e$ of the cell. At every place we may choose one
shift. The integral is largest if we choose everywhere the one for which $f$ is largest. For the normal distribution $f$ is large where the
quadratic form (17.9) is small. That is integer least squares.

## 17.5 Why correlation makes rounding fail

In the first example the 14 ambiguities had standard deviations of two to five cycles. Rounding them is a lottery. Where does this
uncertainty come from? Not from the phases. It comes from the position: if the position moves by one metre, *all* ambiguities change
together, by up to nine cycles in this geometry (they belong to differences between two satellites, and a metre is 5.3 wavelengths of L1). There are only three coordinates, but 14 ambiguities. So 14 uncertain numbers contain only three uncertain
quantities. In the $n$-dimensional space the cloud of possible float solutions is not a ball but an ellipsoid that is very long in three
directions and very thin in all others. In the plane it looks like a needle.

The simplest case has one distance and two frequencies. The code gives the distance with $\sigma_P$. Then

```math
\hat a_1=\frac{L_1-\hat b}{\lambda_1},\quad \hat a_2=\frac{L_2-\hat b}{\lambda_2},\qquad
\mathbf Q_{\hat a}=\sigma_P^2\begin{pmatrix}\lambda_1^{-2}&\lambda_1^{-1}\lambda_2^{-1}\\ \lambda_1^{-1}\lambda_2^{-1}&\lambda_2^{-2}\end{pmatrix}+\sigma_L^2\begin{pmatrix}\lambda_1^{-2}&0\\0&\lambda_2^{-2}\end{pmatrix}. \tag{17.18}
```

With $\sigma_P=0.3$ m and $\sigma_L=0.003$ m the standard deviations are 1.58 and 1.23 cycles and the correlation is 0.9999. Now look at the
*difference* of the two ambiguities. The error of $\hat b$ enters it only with $1/\lambda_1-1/\lambda_2$, that is with 1.16 cycles per metre
instead of 5.26. Its standard deviation is 0.35 cycles, although neither of the two is known to better than a cycle. You know this
combination from [chapter 8](08-observation-equations.md): it is the wide lane $N_1-N_2$ with its wavelength of 86 cm.

This is the key. The difference of two integers is an integer. If the original ambiguities are hard to round, we look for *combinations*
that are easier, and that carry the same information. The wide lane is one such combination that people found by thinking about wavelengths.
The method of the next section finds the best ones by calculation, for any number of satellites and frequencies.

## 17.6 The Z-transformation

### Which transformations are allowed?

We go over to new ambiguities ([Teunissen, 1995][teunissen-1995])

```math
\mathbf z=\mathbf Z^\top\mathbf a,\qquad \hat{\mathbf z}=\mathbf Z^\top\hat{\mathbf a},\qquad \mathbf Q_{\hat z}=\mathbf Z^\top\mathbf Q_{\hat a}\mathbf Z. \tag{17.19}
```

The transformation has to work in both directions: integers must become integers, and every integer vector $\mathbf z$ must come from an
integer vector $\mathbf a$. So $\mathbf Z$ and $\mathbf Z^{-1}$ must both have integer elements. The determinant of an integer matrix is an
integer, and $\det\mathbf Z\cdot\det\mathbf Z^{-1}=1$. Hence $\det\mathbf Z=\pm1$. The converse is also true, because Cramer's rule gives
the inverse as a matrix of subdeterminants, which are integers, divided by the determinant $\pm1$. Such matrices are called *unimodular*.

Example: $(N_1-N_2, N_2)$ is allowed, its determinant is 1. The pair $(N_1-N_2, N_1+N_2)$ is not, its determinant is 2. The two numbers
would always be both even or both odd, and an estimator that ignores this could return $(1,0)$, for which there is no integer $N_1$.

Two properties follow at once. The least-squares norm does not change,
$(\hat{\mathbf z}-\mathbf z)^\top\mathbf Q_{\hat z}^{-1}(\hat{\mathbf z}-\mathbf z)=(\hat{\mathbf a}-\mathbf a)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$,
so the ILS solution is the same in both spaces. And $\det\mathbf Q_{\hat z}=\det\mathbf Q_{\hat a}$: the volume of the ellipsoid stays the
same, only its shape changes. We want to make it as round as possible.

Every unimodular matrix that we need can be built from two elementary steps.

**Integer Gauss transformation.** Subtract an integer multiple of one ambiguity from another, $a_i\leftarrow a_i-\mu a_j$. The best $\mu$
would be the element $\ell_{ji}$ of $\mathbf L$, which would remove the correlation completely; but it must be an integer, so we take
$\mu=\mathrm{round}(\ell_{ji})$. Afterwards $|\ell_{ji}|\le\frac12$. The conditional variances $d_i$ do not change, because an ambiguity
that is already known has been subtracted.

**Permutation.** Exchange two neighbours, that is change the order in which they are fixed. Let the pair $(i,i+1)$ have the conditional
variances $d_1,d_2$ and the element $\ell$. The variance of the first one *without* fixing the second is, from (17.13),

```math
d_2'=d_1+\ell^2d_2. \tag{17.20}
```

After the exchange this ambiguity is fixed first, so $d_2'$ is its new conditional variance. The determinant $d_1d_2$ does not change, and
the off-diagonal element of the matrix is still $\ell d_2$. Therefore

```math
d_1'=\frac{d_1d_2}{d_2'},\qquad \ell'=\frac{\ell\,d_2}{d_2'} . \tag{17.21}
```

The exchange is useful if $d_2'<d_2$: then the ambiguity that is fixed first becomes more precise, and the two variances move closer
together. A permutation usually makes a new Gauss transformation possible, because $\ell'$ is large if $d_2'$ is small.

### An example by hand

Take two ambiguities with

```math
\hat{\mathbf a}=\begin{pmatrix}5.72\\3.56\end{pmatrix},\qquad \mathbf Q_{\hat a}=\begin{pmatrix}0.173&0.130\\0.130&0.100\end{pmatrix}.
```

Their standard deviations are 0.42 and 0.32 cycles, their correlation is 0.99. Rounding gives $(6,4)$.

*Factorisation* with (17.13): $\ell=0.130/0.100=1.3$, $d_2=0.100$, $d_1=0.173-0.130^2/0.100=0.004$. The first ambiguity is extremely well
known once the second is known. The second one has a poor start with $\sqrt{0.1}=0.32$ cycles.

*Bootstrapping:* $\check a_2=\mathrm{round}(3.56)=4$. Then $\hat a_{1|2}=5.72-1.3(3.56-4)=6.292$, so $\check a_1=6$. The result is again
$(6,4)$.

*Step 1, Gauss:* $\mu=\mathrm{round}(1.3)=1$. The new pair is $(a_1-a_2, a_2)$ with $\ell=0.3$.

*Step 2, exchange?* $d_2'=0.004+0.3^2\times0.100=0.013$. This is less than $0.100$, so yes. The order is now $(a_2, a_1-a_2)$, and (17.21)
gives $d_1'=0.004\times0.100/0.013=0.0308$ and $\ell'=0.3\times0.100/0.013=2.308$.

*Step 3, Gauss:* $\mu=\mathrm{round}(2.308)=2$. The new first ambiguity is $a_2-2(a_1-a_2)=-2a_1+3a_2$, and $\ell=0.308$.

*Step 4, exchange?* $0.0308+0.308^2\times0.013=0.032$ is larger than $0.013$. No. We are finished:

```math
\mathbf Z^\top=\begin{pmatrix}-2&3\\1&-1\end{pmatrix},\qquad \hat{\mathbf z}=\begin{pmatrix}-0.76\\2.16\end{pmatrix},\qquad \mathbf Q_{\hat z}=\begin{pmatrix}0.032&0.004\\0.004&0.013\end{pmatrix}.
```

The correlation has fallen from 0.99 to 0.20, and the standard deviations to 0.18 and 0.11 cycles. Now both rounding and bootstrapping give
$\check{\mathbf z}=(-1,2)$. We transform back: $a_1-a_2=2$ and $-2a_1+3a_2=-1$ give $a_2=3$ and $a_1=5$. The answer is $(5,3)$, not $(6,4)$.

Which one is better? Formula (17.16) gives for $(5,3)$: $0.56^2/0.1+(5.72-1.3\times0.56-5)^2/0.004=3.14+0.02=3.15$. For $(6,4)$:
$0.44^2/0.1+0.292^2/0.004=1.94+21.32=23.25$. The nearest grid point on the paper is not the nearest one in the metric of the covariance
matrix.

![The ellipse of the example before and after the Z-transformation](figures/ch17-decorrelation.svg)

*The example calculated by hand. The cross is the float solution, the ellipse a line of equal distance in the metric of the covariance
matrix. Left: original ambiguities. The red square lies nearer on the paper, but the green point is far nearer in the metric. Right: after
the transformation the same two candidates are seen in an almost round ellipse, and rounding gives the right one.*

### The general algorithm

For $n$ ambiguities the two steps are applied to neighbouring pairs until no exchange helps any more.

```text
factorise Q = L' D L;  Z = identity;  j = n - 1
while j >= 1:
    for i = j+1 ... n:  subtract round(L[i,j]) times ambiguity i from ambiguity j   (update L and Z)
    d_new = d[j] + L[j+1,j]^2 * d[j+1]
    if d_new < d[j+1]:
        exchange the ambiguities j and j+1   (update L, D and Z);   j = min(j+1, n-1)
    else:
        j = j - 1
```

The loop ends, because each exchange reduces the conditional variance of the ambiguity that is fixed earlier by a finite amount. The result
is the **decorrelated** set. This is the *least-squares ambiguity decorrelation adjustment*, LAMBDA ([Teunissen, 1995][teunissen-1995]). For large $n$ the
order of the operations decides about the computing time. [Chang et al. (2005)][chang-2005] published a faster variant, MLAMBDA, that is widely used.

What does it do with the 14 ambiguities of our first example? Their conditional standard deviations, in the original order, are 0.04, 0.07,
0.05, ... and for the last three 1.5, 1.5 and 1.9 cycles. This is the needle: three directions are free, since the position has three
coordinates, and all others are determined as soon as these three are known. After the transformation all 14 values lie between 0.13 and
0.16 cycles. The uncertainty of the three bad ones has been spread evenly over all.

## 17.7 The search

After the decorrelation the bootstrapped solution is usually already the best one. "Usually" is not enough, and we also need the *second*
best for the validation. So we search all integer vectors in the ellipsoid ([de Jonge and Tiberius, 1996][de-jonge-tiberius-1996])

```math
\sum_{i=1}^n\frac{(\hat a_{i|I}-z_i)^2}{d_i}\le\chi^2 . \tag{17.22}
```

All terms are positive. If we choose the integers from the last to the first, a partial sum that already exceeds $\chi^2$ can never lead to
a valid vector. We can abandon this branch with all its continuations. For level $k$ this means

```math
(\hat a_{k|K}-z_k)^2\le d_k\left(\chi^2-\sum_{i>k}\frac{(\hat a_{i|I}-z_i)^2}{d_i}\right), \tag{17.23}
```

an interval around the conditional estimate. The search is a walk through a tree. It goes down one level by choosing an integer, and it goes
back up when the interval is exhausted. Two ideas make it fast ([Chang et al., 2005][chang-2005]).

* **Nearest first.** At each level we try the integers in the order of their distance from the conditional estimate: for 3.3 this is 3, 4,
  2, 5, 1, ... a zigzag. The first complete vector is then the bootstrapped solution. And when one integer is outside the interval, all
  further ones are outside too.
* **Shrinking.** We begin with an infinite $\chi^2$. As soon as we have as many complete vectors as we want (two, for the best and the
  second best), $\chi^2$ is set to the distance of the worst of them. Each better vector makes the ellipsoid smaller.

```text
level k, given the integers above it and their sum S:
    c = conditional estimate (17.15);  z = round(c)
    repeat
        T = S + (c - z)^2 / d[k]
        if T >= chi2:  return                      (all further integers are worse)
        if k > 1:      do level k-1 with the sum T
        else:          store the vector; keep the best two; chi2 = distance of the second
        z = next nearest integer to c
```

*By hand.* In our example, in the transformed space, $\hat z_2=2.16$, so level 2 begins with 2 and the sum $0.16^2/0.013=1.97$. Level 1:
$\hat z_{1|2}=-0.76-0.308\times0.16=-0.809$, first integer $-1$, sum $1.97+0.191^2/0.0308=3.15$. The next integer, 0, gives
$1.97+21.28=23.25$. We have two candidates, so $\chi^2=23.25$. The next one on level 1, $-2$, gives 48. Back to level 2: the next integer is
3 with $0.84^2/0.013=54.3$. This is outside, and the search ends. The best is $(-1,2)$, that is $(5,3)$, the second best is $(0,2)$, that is
$(6,4)$.

### LAMBDA in 60 lines

The following program contains everything of the last two sections. It is written to be read, not to be fast: after each exchange it
computes the factorisation anew instead of using (17.21).

```python
def factor(Q):
    """Q = L' diag(d) L with L unit lower triangular, equation (17.12)."""
    Q, n = Q.copy(), len(Q)
    L, d = np.zeros((n, n)), np.zeros(n)
    for i in range(n - 1, -1, -1):
        d[i] = Q[i, i]
        L[i, :i + 1] = Q[i, :i + 1] / d[i]
        Q[:i, :i] -= d[i] * np.outer(L[i, :i], L[i, :i])
    return L, d


def decorrelate(Q):
    """Integer matrix Z that makes Z'QZ = L' diag(d) L nearly diagonal."""
    n = len(Q)
    L, d = factor(Q)
    Z = np.eye(n)
    j = n - 2
    while j >= 0:
        for i in range(j + 1, n):                       # integer Gauss transformations
            m = np.round(L[i, j])
            L[i:, j] -= m * L[i:, i]
            Z[:, j] -= m * Z[:, i]
        new = d[j] + L[j + 1, j] ** 2 * d[j + 1]        # equation (17.20)
        if new < 0.999999 * d[j + 1]:                   # exchange the ambiguities j and j + 1
            Z[:, [j, j + 1]] = Z[:, [j + 1, j]]
            L, d = factor(Z.T @ Q @ Z)
            j = min(j + 1, n - 2)
        else:
            j -= 1
    return Z, L, d


def search(L, d, z_float, count=2):
    """The `count` nearest integer vectors, their squared distances and the number of tried integers."""
    best, z, tried = [], np.zeros(len(d)), [0]

    def level(k, total, shift):
        centre = z_float[k] + shift[k]                  # conditional estimate, equation (17.15)
        zk = np.round(centre)
        step = 1.0 if centre >= zk else -1.0
        while True:
            tried[0] += 1
            t = total + (centre - zk) ** 2 / d[k]
            if len(best) == count and t >= best[-1][0]:
                return
            z[k] = zk
            if k > 0:
                level(k - 1, t, shift + (zk - centre) * L[k])
            else:
                best.append((t, z.copy()))
                best.sort(key=lambda b: b[0])
                del best[count:]
            zk += step                                  # zigzag: the next nearest integer
            step = -step - np.sign(step)

    level(len(d) - 1, 0.0, np.zeros(len(d)))
    return np.array([b[1] for b in best]), np.array([b[0] for b in best]), tried[0]


def integer_least_squares(a, Q):
    """The two best integer vectors for the float ambiguities a, and their squared distances."""
    Z, L, d = decorrelate(Q)
    whole = np.round(a)
    z, dist, _ = search(L, d, Z.T @ (a - whole))
    return np.round(np.linalg.solve(Z.T, z.T)).T + whole, dist
```

Three tests: the example calculated by hand, 300 random problems compared with the implementation in pygnsslab, and the 14 ambiguities of
the first section.

```python
from pygnsslab.positioning import lambda_ar

Q2 = np.array([[0.173, 0.130], [0.130, 0.100]])
print("by hand:", *integer_least_squares(np.array([5.72, 3.56]), Q2))

rng = np.random.default_rng(1)
same = 0
for _ in range(300):
    n = rng.integers(2, 13)
    G = rng.normal(size=(n, 3))                          # n ambiguities that share three unknowns
    Q = 0.5 * G @ G.T + 0.01 * np.eye(n)
    a = rng.normal(scale=5.0, size=n)
    (z1, s1), (z2, s2) = integer_least_squares(a, Q), lambda_ar.lambda_search(a, Q)
    same += np.array_equal(z1, z2) and np.allclose(s1, s2)
print("identical results in", same, "of 300 random problems")

Z, L, d = decorrelate(Qa)
a = np.linalg.cholesky(Qa) @ rng.normal(size=14)          # float ambiguities; the true integers are zero
print("conditional sigma, original    :", np.sqrt(factor(Qa)[1]).round(2))
print("conditional sigma, decorrelated:", np.sqrt(d).round(2))
print("integers tried without decorrelation:", search(*factor(Qa), a)[2], " with:", search(L, d, a @ Z)[2])
```

```text
by hand: [[5. 3.]
 [6. 4.]] [ 3.152 23.252]
identical results in 300 of 300 random problems
conditional sigma, original    : [0.04 0.07 0.05 0.11 0.06 0.07 0.12 0.04 0.07 0.07 0.23 1.52 1.5  1.92]
conditional sigma, decorrelated: [0.15 0.15 0.15 0.14 0.15 0.13 0.13 0.15 0.15 0.16 0.15 0.14 0.15 0.14]
integers tried without decorrelation: 32788  with: 54
```

The transformation shortens this search from 33 thousand trials to 54. Without it, the search first tries many combinations of the three bad
ambiguities, because the limits (17.23) for them are wide. Only on the fourth level, where the conditional standard deviation falls from 1.5
to 0.2 cycles, does it find out that almost all of them are wrong. The number depends on the errors of the simulated float solution, but the
pattern does not. With 30 or 40 ambiguities the search is practically impossible without the transformation.

## 17.8 How probable is it that the integers are right?

The probability that the estimated integers are the true ones is called the **success rate**. It depends on the covariance matrix only. So
it can be computed before any observation is made.

**Bootstrapping.** Here an exact formula exists ([Teunissen, 1998][teunissen-1998]). If all integers after $i$ are right, the error of the conditional
estimate is $w_i$, and rounding is right if $|w_i|<\frac12$. For $w_i$ with the normal distribution and the variance $d_i$ this has the
probability

```math
P\left(|w_i|<\tfrac12\right)=2\,\Phi\left(\frac{1}{2\sqrt{d_i}}\right)-1=\mathrm{erf}\left(\frac{1}{2\sqrt{2d_i}}\right), \tag{17.24}
```

where $\Phi$ is the cumulative normal distribution and erf the error function ([appendix A](appendix-a-mathematics.md)). The $w_i$ are
uncorrelated and normally distributed, hence independent. The probabilities multiply:

```math
P_{\mathrm{B}}=\prod_{i=1}^n\left[2\,\Phi\left(\frac{1}{2\sqrt{d_i}}\right)-1\right]. \tag{17.25}
```

It is good to have a feeling for one factor:

| $\sqrt{d_i}$ [cycles] | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.40 | 0.50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| probability of the right integer | 0.9999994 | 0.9991 | 0.988 | 0.954 | 0.904 | 0.789 | 0.683 |

A conditional standard deviation of 0.1 cycles is practically certain. With 0.25 cycles one in twenty is wrong, and with 14 such ambiguities
half of the vectors would contain an error.

**Rounding** has no such formula, because the components are correlated. **Integer least squares** has none either: one would have to
integrate over the regions (17.17). But section 17.4 has shown that it is the best estimator, so

```math
P_{\mathrm{ILS}}\ \ge\ P_{\mathrm{B}} . \tag{17.26}
```

The bootstrapped success rate, computed *after the decorrelation*, is a lower bound for integer least squares, and in practice a close one ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 23).
Before the decorrelation it is a very pessimistic one.

A single number that describes the strength of a model is the geometric mean of the conditional standard deviations,
$\mathrm{ADOP}=(\prod\sqrt{d_i})^{1/n}=(\det\mathbf Q_{\hat a})^{1/(2n)}$, the *ambiguity dilution of precision*. It does not depend on the
parametrisation, since a Z-transformation does not change the determinant. For our example it is 0.145 cycles. [Odijk and Teunissen (2008)][odijk-teunissen-2008]
give formulas for it for many kinds of baselines.

We check all this by simulation: errors are drawn from the covariance matrix, and we count.

```python
def success(d):
    """Bootstrapped success rate, equation (17.25)."""
    return float(np.prod([erf(1.0 / (2.0 * sqrt(2.0 * v))) for v in d]))


def bootstrap(a, L):
    """Sequential rounding of many float vectors (rows of a), equation (17.15)."""
    z, w = np.zeros_like(a), np.zeros_like(a)
    for i in range(a.shape[1] - 1, -1, -1):
        conditional = a[:, i] - w[:, i + 1:] @ L[i + 1:, i]
        z[:, i] = np.round(conditional)
        w[:, i] = conditional - z[:, i]
    return z


rng = np.random.default_rng(3)
a = rng.multivariate_normal([0, 0], Q2, 20000)             # float solutions; the truth is (0, 0)
Z, L, d = decorrelate(Q2)
right = lambda z: np.mean(~z.any(axis=1))
print("                 rounding  bootstrapping  formula")
print(f"original         {right(np.round(a)):8.4f}  {right(bootstrap(a, factor(Q2)[0])):13.4f}  {success(factor(Q2)[1]):7.4f}")
print(f"decorrelated     {right(np.round(a @ Z)):8.4f}  {right(bootstrap(a @ Z, L)):13.4f}  {success(d):7.4f}")
ils = np.array([search(L, d, v)[0][0] for v in a @ Z])
print(f"integer least squares  {right(ils):.4f}")
print(f"14 ambiguities: formula {success(factor(Qa)[1]):.4f} before and {success(decorrelate(Qa)[2]):.4f} after decorrelation")
```

```text
                 rounding  bootstrapping  formula
original           0.7726         0.8886   0.8862
decorrelated       0.9955         0.9959   0.9956
integer least squares  0.9959
14 ambiguities: formula 0.0134 before and 0.9907 after decorrelation
```

The simulated and the calculated values agree. With 14 ambiguities, one epoch and a code precision of 0.3 m the integers are right with at
least 99 %, although each of them was uncertain by several cycles.

## 17.9 Validation: is the best one good enough?

Integer least squares always returns an answer. Give it pure noise, and it returns the integers that fit the noise best. So we need a rule
that decides whether to *accept* the integers or to stay with the float solution.

### The ratio test

The most common rule compares the best candidate with the second best ([Euler and Schaffrin, 1991][euler-schaffrin-1991]; [Verhagen and Teunissen, 2013][verhagen-teunissen-2013]). With the squared distances $R_1$ of the best and $R_2$ of the
second-best integer vector, accept if

```math
\frac{R_2}{R_1}\ge k,\qquad R_i=(\hat{\mathbf a}-\check{\mathbf a}_i)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}_i), \tag{17.27}
```

with a constant such as $k=3$. In our hand calculation the ratio is $23.25/3.15=7.4$, and we accept. The idea is sound: if two candidates
are nearly equally good, we should not trust either.

What does the test do geometrically? With one ambiguity and $x=\hat a-\check a$, the second-best integer has the distance $1-|x|$, and the
test accepts if $(1-|x|)/|x|\ge\sqrt k$, that is

```math
|x|\le\frac{1}{1+\sqrt k}=0.366\quad\text{for }k=3. \tag{17.28}
```

So the ratio test accepts a float value that lies *near an integer*. In several dimensions it is the same: around every integer vector there
is an acceptance region. It lies inside the pull-in region and resembles it, but its sides are curved, because the points with a constant
ratio of the distances from two integer vectors form an ellipse in the plane, not a straight line.

![Acceptance regions of the ratio test with float solutions of a strong and of a weak model](figures/ch17-ratio-regions.svg)

*The ratio test with the threshold 3 (simulation). The regions are the same in both pictures, because the test does not depend on the scale
of the covariance matrix. Left, a precise float solution: the accepted ones (green) are right. Right, an imprecise float solution: half of
the accepted ones (red) lie near a wrong integer vector.*

The picture shows what the test says and what it does not say.

* It says that the float solution lies clearly nearer to one integer vector than to all others.
* It does **not** say that this vector is probably the right one. A float solution with an error of many cycles comes near *some* integer
  vector now and then, and then the ratio is large.
* The ratio of two distances does not change if $\mathbf Q_{\hat a}$ is multiplied by a constant. The test therefore knows nothing of the
  precision of the model. The success rate (17.25) knows only the precision, and nothing of the actual data. The two complement each other,
  and both are needed.

Let us count. We simulate models of different strength: one or two frequencies, more or less precise code.

```python
def simulate(Qa, trials, seed=5):
    """Ratios R2/R1 and correctness of the integers for simulated float ambiguities."""
    _, L, d = decorrelate(Qa)
    w = np.random.default_rng(seed).normal(size=(trials, len(d))) * np.sqrt(d)
    ratio, right = np.zeros(trials), np.zeros(trials, bool)
    for i, a in enumerate(w @ L):                           # rows of L'w, equation (17.14)
        z, dist, _ = search(L, d, a)
        ratio[i], right[i] = dist[1] / dist[0], not z[0].any()
    return ratio, right, success(d)


print("                          formula   right   ratio >= 3   wrong among these   threshold for 0.1 %")
for name, frequencies, sigma in [("1 frequency,  code 0.30 m", 1, 0.30), ("1 frequency,  code 0.05 m", 1, 0.05),
                                 ("2 frequencies, code 1.0 m", 2, 1.00), ("2 frequencies, code 0.3 m", 2, 0.30)]:
    ratio, right, p = simulate(covariance(*model(lam[:frequencies], sigma))[2], 6000)
    accepted = ratio >= 3.0
    wrong = np.sort(ratio[~right])[::-1]
    critical = max(wrong[int(0.001 * ratio.size)], 1.0) if wrong.size > 0.001 * ratio.size else 1.0
    share = (accepted & ~right).sum() / accepted.sum()
    print(f"{name}  {p:6.3f}  {right.mean():6.3f}  {accepted.mean():8.1%}  {share:14.1%}  {critical:20.2f}")
```

```text
                          formula   right   ratio >= 3   wrong among these   threshold for 0.1 %
1 frequency,  code 0.30 m   0.102   0.101      3.1%           81.2%                  7.01
1 frequency,  code 0.05 m   0.861   0.883     28.2%            1.2%                  4.11
2 frequencies, code 1.0 m   0.894   0.962     17.3%            0.0%                  1.62
2 frequencies, code 0.3 m   0.991   0.998     55.0%            0.0%                  1.08
```

Read the table line by line. With one frequency and a code precision of 0.3 m, one epoch is not enough: the integers are right in one case
of ten. (The simulated 0.101 is not below the bound 0.102 in any meaningful way: with 6000 trials the simulation itself scatters by 0.004.)
Three per cent of the solutions pass the ratio test nevertheless, and *most of these are wrong*. With two frequencies the opposite happens.
The integers are nearly always right, but almost half of them are rejected. The same number 3 is far too weak for the first model and much
too strict for the last.

### A fixed failure rate

The remedy is to choose the threshold according to the model. We fix the probability of accepting wrong integers, for example 0.1 %, and
determine by simulation which threshold achieves it. This is the *ratio test with fixed failure rate* ([Verhagen and Teunissen, 2013][verhagen-teunissen-2013]). The
last column of the table contains such thresholds. The threshold depends on the number of ambiguities and on the success rate. For a strong
model with many ambiguities it approaches 1: then the integers are certain enough without a test.

Two warnings. The simulated threshold holds if the covariance matrix is right. In practice it is too optimistic (section 17.10), so one uses
a larger threshold than the simulation gives. And a low failure rate over *all* epochs is not the same as a low error rate among the
*accepted* ones. In a weak model, where little is accepted, the second can be large.

Other tests exist. The *difference test*, for example, accepts if $R_2-R_1$ exceeds a limit. It uses the scale of the covariance matrix,
which the ratio test does not, and therefore depends on it being right. The choice between such tests is less important than the choice of
the threshold.

### Partial ambiguity resolution

It is not necessary to fix all ambiguities. One badly determined satellite that has just risen should not prevent the others from being
fixed. After the decorrelation the ambiguities are roughly ordered: the last ones have the smallest conditional variances. So we take the
largest set of the *last* transformed ambiguities whose success rate (17.25) reaches a limit such as 99 %, search only this set, and test
it. If the test fails, we leave out one more. The fixed solution follows from (17.11) with the corresponding rows of $\mathbf Z^\top$ as
$\mathbf C$. This is **partial ambiguity resolution** ([Teunissen et al., 1999][teunissen-joosten-tiberius-1999]; [Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 23).

It has a weakness that is easy to overlook. The precision of the position does not come gradually.

```python
Qb, Qba, Qa = covariance(*model(lam, sigma_code=0.5))
Z, L, d = decorrelate(Qa)
print("fixed   success rate   sigma of the position (3D) [m]")
for k in (0, 3, 8, 12, 13, 14):
    C = Z[:, 14 - k:].T                                     # the k most precise combinations
    Q = Qb if k == 0 else Qb - Qba @ C.T @ np.linalg.solve(C @ Qa @ C.T, C @ Qba.T)
    print(f"{k:3d} {success(d[14 - k:]):13.4f} {np.sqrt(np.trace(Q)):18.3f}")
```

```text
fixed   success rate   sigma of the position (3D) [m]
  0        1.0000              2.048
  3        0.9909              1.503
  8        0.9785              0.972
 12        0.9735              0.310
 13        0.9722              0.220
 14        0.9701              0.012
```

With 13 of 14 integers fixed, the position of this single epoch is still uncertain by 22 cm. The one direction of the needle that is left
open is enough. Only the last integer brings the centimetre. So "some ambiguities are fixed" and "the position is precise" are different
statements, and a program must check the second one separately.

A related method fixes ambiguities that are certain *on their own*. If the float value has the distance $x$ from the nearest integer and the
standard deviation $\sigma$, the odds of the nearest against the second-nearest integer are the ratio of the two values of the normal
density,

```math
\frac{p_1}{p_2}=\exp\left(\frac{(1-|x|)^2-x^2}{2\sigma^2}\right)=\exp\left(\frac{1-2|x|}{2\sigma^2}\right). \tag{17.29}
```

After long sessions most ambiguities reach overwhelming odds. They can be fixed one after the other, each time improving the rest by
conditioning, and the search is left with the few difficult ones.

## 17.10 The wrong integers

### What a wrong integer does

If $\check{\mathbf a}$ differs from the truth by $\Delta\mathbf a$, the fixed position differs by

```math
\Delta\mathbf b=\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}\Delta\mathbf a , \tag{17.30}
```

and the covariance matrix (17.10) says nothing about it. It still promises millimetres. This is what makes wrong integers dangerous: *a
wrong fix looks exactly as precise as a right one.* A float solution of poor quality at least has a large standard deviation as a warning.

```python
Qb, Qba, Qa = covariance(*model(lam))
K = Qba @ np.linalg.inv(Qa)
Z, L, d = decorrelate(Qa)
print("one ambiguity wrong by 1 cycle: shift of the position [m]  squared distance")
for i in (0, 1, 11):
    e = np.eye(14)[i]
    print(f"   number {i:2d}                  {np.array2string(K @ e, precision=3, suppress_small=True):24s} {e @ np.linalg.solve(Qa, e):8.0f}")
z, dist, _ = search(L, d, np.zeros(14))
e = np.round(np.linalg.solve(Z.T, z[1])).astype(int)
print("nearest wrong vector:", e, "shift", (K @ e).round(2), " squared distance", dist[1].round(0))
```

```text
one ambiguity wrong by 1 cycle: shift of the position [m]  squared distance
   number  0                  [0.057 0.009 0.091]           509
   number  1                  [ 0.025 -0.019 -0.047]        215
   number 11                  [-0.057  0.009  0.13 ]        866
nearest wrong vector: [ 5  9 10  9  5  0  1  4  7  8  7  4  0  1] shift [ 0.01 -1.3   0.35]  squared distance 44.0
```

A single wrong ambiguity shifts the position by centimetres to decimetres, but it contradicts the other satellites strongly: a squared
distance of 200 to 900. The search will hardly choose it. The dangerous candidate is the nearest one. It differs from the truth in almost
*all* ambiguities, and they are wrong in such a way that together they fit to a shifted position, here by 1.3 m. This also explains why a
wrong fix often stays wrong for a while: all satellites agree with each other.

### Too much confidence

Everything so far rests on $\mathbf Q_{\hat a}$. If the covariance matrix is too optimistic, the success rate is too high, the partial set
is too large, and the ellipsoid does not contain the truth. After some time of observation it nearly always is too optimistic, for one
reason: the errors of successive epochs are *correlated* ([chapter 4](04-least-squares.md), section 4.8). The reflections that disturb the
code change over minutes, not from second to second. The same holds for the troposphere and the ionosphere. A filter that assumes
independent errors believes after 100 epochs that the mean code is ten times better than a single one (section 17.1). If the error was the
same in all 100 epochs, it is not better at all.

We simulate this: the covariance matrix assumes a code error of 0.05 m (0.3 m averaged over 36 epochs), but the real error did not average
out and is still 0.3 m.

```python
def overconfident(frequencies, assumed, real, trials=4000):
    Ab, Aa, R = model(lam[:frequencies], assumed)
    A, W = np.hstack([Ab, Aa]), np.linalg.inv(R)
    Q = np.linalg.inv(A.T @ W @ A)
    estimator = (Q @ A.T @ W)[3:]                          # float ambiguities from the observations
    Z, L, d = decorrelate(Q[3:, 3:])
    root = np.linalg.cholesky(model(lam[:frequencies], real)[2])
    noise = np.random.default_rng(1).normal(size=(trials, len(R)))
    results = [search(L, d, a) for a in noise @ root.T @ estimator.T @ Z]
    right = np.array([not z[0].any() for z, _, _ in results])
    ratio = np.array([s[1] / s[0] for _, s, _ in results])
    misfit = np.array([s[0] / len(d) for _, s, _ in results])
    ok = ratio >= 3.0
    print(f"{frequencies}      {assumed:.2f}  {real:.2f}   {success(d):6.3f}  {right.mean():6.3f}  {ok.mean():8.1%}"
          f"  {(ok & ~right).sum() / ok.sum():12.1%}   {np.median(misfit):8.1f}")


print("freq.  assumed  real  formula   right  accepted  wrong of these   median of R1/n")
overconfident(1, 0.05, 0.05)
overconfident(1, 0.05, 0.30)
overconfident(2, 0.30, 0.30)
overconfident(2, 0.10, 1.00)
```

```text
freq.  assumed  real  formula   right  accepted  wrong of these   median of R1/n
1      0.05  0.05    0.861   0.876     29.8%          0.9%        0.9
1      0.05  0.30    0.861   0.040      2.8%         86.5%        1.8
2      0.30  0.30    0.991   0.999     55.6%          0.0%        1.0
2      0.10  1.00    1.000   0.109      1.6%          3.2%        5.4
```

In the second line the formula still promises 86 %. In reality 4 % are right, and of the solutions that pass the ratio test nearly nine out
of ten are wrong. With two frequencies the test is a much better guard, because wrong candidates rarely fit all 14 observations; but the few
that it lets through are no longer certain. The remedies are:

* a realistic standard deviation of the code, larger for a moving antenna among buildings than for an open roof;
* longer correlation times in the model, or fewer observations (one epoch per 30 s has nearly the same information about the reflections as
  30 epochs per 30 s);
* a safety factor on the standard deviations when success rates are computed;
* a look at the result: does the fixed solution agree with the float one, with the previous epochs, with another set of satellites?

### Do the integers fit the float solution?

The last column of the table points to a test that costs nothing. The squared distance of the accepted integers, divided by their number,

```math
\frac{R_1}{n}=\frac1n(\hat{\mathbf a}-\check{\mathbf a})^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a}), \tag{17.31}
```

should be about 1 if the covariance matrix is right and the integers are correct, because
$(\hat{\mathbf a}-\mathbf a)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf a)$ is a sum of $n$ squares of standard normal variables: a
chi-square distribution with the mean $n$ ([appendix A](appendix-a-mathematics.md)). We call it the **misfit**. If the errors are $s$ times
larger than assumed, the misfit of the right integers is about $s^2$.

The misfit finds a kind of error that the ratio test cannot see. Suppose a filter has run for hours, and its formal standard deviations are
0.01 cycles. One ambiguity has a bias, say it is 0.8 cycles away from its true integer. It is 0.2 cycles from the next integer. With the
tiny formal sigma the odds (17.29) are overwhelming, so it is fixed on its own, to the wrong integer. All other ambiguities are then
conditioned on this wrong value and pulled along. Among themselves they agree again, so the second-best vector is much worse than the best
one and the ratio is excellent. But the wrong step itself cost $(0.2/0.01)^2=400$ in the squared distance, and this sum remains. With
20 ambiguities the misfit is then at least 20 instead of 1.

Where should the limit be? In theory near 2. In practice the formal covariance matrices after hours of filtering are so optimistic that the
limit has to be found by experience. Measured with pygnsslab in PPP: the misfit of right fixes reached up to 87, which corresponds to errors
nine times larger than the formal ones, while wrong ones of the kind just described had 476 and more. The software rejects above 200, but
first repeats the search with all ambiguities together, which often finds the right integers. The same study also shows the limit of the
method: 57 wrong epochs that remained had misfits of at most 15. They did not contradict the float solution, and no test of this kind can
find them.

## 17.11 Common mistakes

* **"The ratio is 10, so the integers are right."** The ratio compares two candidates. In a weak model it can be large by chance, and with a
  systematic error it can be large for a wrong vector.
* **Rounding correlated ambiguities.** The size of the individual standard deviations says little. Neither do small fractional parts of the
  original ambiguities.
* **Using a transformation with a determinant other than $\pm1$.** Pairs such as $N_1+N_2$ and $N_1-N_2$ allow solutions to which no integers
  $N_1$, $N_2$ belong.
* **Computing the success rate from the original order.** The bound (17.26) is useful only after the decorrelation.
* **Reporting $\mathbf Q_{\check b}$ as accuracy.** It is conditional on the right integers and on the right model.
* **Forgetting that the ambiguities must be integers in the first place.** Phase biases of satellites and receivers, a wrong antenna model
  or an unmodelled wind-up make them fractional. No search can repair that. How the integer property is restored is the subject of the next
  two chapters.

## Summary

* The phase is precise but ambiguous. With known integers it becomes a distance with a precision of millimetres. In one epoch the position
  improves by the factor $\sigma_P/\sigma_L\approx100$.
* The least-squares norm splits into residuals, ambiguities and the rest, equation (17.8). Therefore: float solution, integer estimation
  $\min(\hat{\mathbf a}-\mathbf z)^\top\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\mathbf z)$, fixed solution
  $\check{\mathbf b}=\hat{\mathbf b}-\mathbf Q_{\hat b\hat a}\mathbf Q_{\hat a}^{-1}(\hat{\mathbf a}-\check{\mathbf a})$.
* The factorisation $\mathbf Q_{\hat a}=\mathbf L^\top\mathbf D\mathbf L$ contains the conditional variances. Bootstrapping rounds in
  sequence; its success rate is $\prod(2\Phi(\frac{1}{2\sqrt{d_i}})-1)$.
* Integer least squares has the highest success rate of all such estimators. The bootstrapped success rate after decorrelation is its lower
  bound.
* The Z-transformation replaces the ambiguities by integer combinations with a determinant of $\pm1$. Integer Gauss steps and exchanges of
  neighbours make the ellipsoid round, and the search short.
* The ratio test measures how clear the decision is, not how probable it is to be right. A constant threshold is too weak for weak models
  and too strict for strong ones.
* A partly fixed solution can still have a float position.
* Covariance matrices are too optimistic because errors are correlated in time. Compare the integers with the float solution (misfit), and
  choose realistic standard deviations.

## Exercises

**17.1** One epoch, code and phase on $f$ frequencies, no ionosphere, every phase with its own ambiguity. The observations of all satellites
have the covariance matrices $\sigma_P^2\mathbf C$ (code) and $\sigma_L^2\mathbf C$ (phase). Show that the covariance matrix of the float
position is $\sigma_P^2/f\cdot(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}$, and that the fixed position is more precise by the factor
$\sqrt{1+\sigma_P^2/\sigma_L^2}$.

**17.2** An ambiguity has the float value 7.31 with $\sigma=0.12$ cycles. What are the odds of 7 against 8? What is the probability that
rounding is right in general with this $\sigma$? Repeat with $\sigma=0.4$.

**17.3** Two ambiguities have the variances 0.101 and 0.050 and the covariance 0.070 (in cycles squared). Decorrelate them by hand. Give
$\mathbf Z^\top$, the new covariance matrix, the correlation before and after, and the bootstrapped success rates before and after.

**17.4** Is $\mathbf z=(4N_1-5N_2, N_1-N_2)$ an admissible transformation? Find the inverse. Which wavelengths belong to the two
combinations if the phases are GPS L1 and L2? (The wavelength of $iN_1+jN_2$ is $c/(if_1+jf_2)$.)

**17.5** One ambiguity, true value 0, $\sigma=0.5$ cycles, ratio test with $k=3$. Calculate the probability that the test accepts, and the
probability that an accepted integer is wrong. Repeat with $\sigma=0.1$. (Use (17.28) and sum over the integers $\pm1$, $\pm2$.)

**17.6** Show that the result of bootstrapping depends on the order of the ambiguities, but that of integer least squares does not. Use the
covariance matrix of section 17.6 with $\hat{\mathbf a}=(5.55, 3.42)$, once beginning with the second and once with the first ambiguity.

**17.7** (Computer) Use the functions of this chapter to find how the success rate of one epoch depends on the number of satellites. Take
the first 5, 6, 7 and 8 satellites, one and two frequencies, $\sigma_P=0.3$ m. Which helps more, the second frequency or three more
satellites?

**17.8** (Computer) Replace the position in the first example by a position that is already known to 2 cm in each coordinate (add this
information to the normal equations). How do the standard deviations of the original ambiguities and the success rate with *one* frequency
change? What does this mean for a receiver that loses the signals for a moment?

## Where this is used

* `positioning/lambda_ar.py`: `_ltdl` (17.12), `decorrelate` with the updates (17.20) and (17.21), `_search` (depth first, zigzag,
  shrinking), `lambda_search`, `bootstrap_success_rate` (17.25), `partial_lambda` (partial resolution), `ratio_test` and
  `fixed_failure_ratio` (thresholds for a failure rate of 0.1 %, simulated with covariance matrices of real PPP epochs). The start value of
  the ellipsoid comes from the bootstrapped solution and its neighbours, and the search for the ratio test is limited to candidates below a
  multiple of the best distance.
* `positioning/ambiguity.py`: `Resolver.fix_direct` and `Resolver.fix` form differences between satellites, `_sequential_rounding` fixes the
  certain ones with (17.29) (probability 0.9999 with a threefold sigma), `_condition` applies (17.11). `ARConfig` holds the rules: `ratio` =
  3 or `"ffrt"`, `success_rate` = 0.99, `min_fixed` = 4, `max_sigma_factor` (a partial fix must bring the position near the precision of a
  full one), `max_misfit` = 200 in PPP (17.31).
* Simplifications: the fixed covariance matrix assumes certain integers. The thresholds of `"ffrt"` are used with at least 1.5, since real
  errors are larger than the formal ones. Details and tests are in `studies/ppp_ar_convergence`.

## Further reading

* [Teunissen (1995)][teunissen-1995]: the LAMBDA method, the decomposition of the norm and the decorrelation.
* [Chang et al. (2005)][chang-2005]: MLAMBDA, the faster reduction and the search with shrinking.
* [Teunissen (1998)][teunissen-1998]: success probability of rounding and bootstrapping.
* [Teunissen (1999)][teunissen-1999]: integer least squares is optimal.
* [Odijk and Teunissen (2008)][odijk-teunissen-2008]: the ADOP of baseline models.
* [Verhagen and Teunissen (2013)][verhagen-teunissen-2013]: the ratio test and the fixed failure rate.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: handbook with chapters on all subjects of this book.

[chang-2005]: appendix-e-bibliography.md#chang-2005
[de-jonge-tiberius-1996]: appendix-e-bibliography.md#de-jonge-tiberius-1996
[euler-schaffrin-1991]: appendix-e-bibliography.md#euler-schaffrin-1991
[odijk-teunissen-2008]: appendix-e-bibliography.md#odijk-teunissen-2008
[teunissen-1995]: appendix-e-bibliography.md#teunissen-1995
[teunissen-1998]: appendix-e-bibliography.md#teunissen-1998
[teunissen-1999]: appendix-e-bibliography.md#teunissen-1999
[teunissen-joosten-tiberius-1999]: appendix-e-bibliography.md#teunissen-joosten-tiberius-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[verhagen-teunissen-2013]: appendix-e-bibliography.md#verhagen-teunissen-2013
