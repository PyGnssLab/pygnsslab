# 4. Least squares

We observe more than we need, and the observations contradict each other by small amounts. Which position do we
report, how accurate is it, and how do we notice that one observation is wrong? This chapter answers these three questions.
It needs the idea of positioning from [chapter 1](01-the-idea.md) and the matrix rules and the little statistics
of [appendix A](appendix-a-mathematics.md). Everything that is computed later in this book rests on it: the filter of
[chapter 5](05-kalman-filter.md) is least squares in another form.

## 4.1 Why we observe more than we need

A receiver has four unknowns, three coordinates and its clock error. Four satellites give four equations, and four
equations determine four unknowns. Today a receiver sees 10 to 40 satellites at the same time. Why use them all?

* **Accuracy.** Every observation has a random error. The errors of many observations partly cancel.
* **Control.** With four observations the solution fits perfectly, whatever they are. If one of them is wrong by 100 m, the
  position is wrong and nothing tells us. The fifth observation is the first one that can contradict the others.
* **Uncertainty.** The size of the contradictions shows how good the observations are.

The number of observations minus the number of unknowns is called the **redundancy** (or the *degrees of freedom*). It is
the most useful number of an adjustment, because everything that we learn about the quality comes from it.

Errors are usually divided into three kinds. *Random errors* (noise) change from one observation to the next without a
pattern. *Systematic errors* are the same for many observations, for example an antenna height that was written down wrongly,
or a delay in the atmosphere that we did not model. *Blunders* or *outliers* are large errors of single observations.
Least squares is made for the first kind. The second kind has to be modelled, that is described by a formula
or by an additional unknown. The third kind has to be found and removed (section 4.14).

## 4.2 The simplest case: the mean

We measure a distance $x$ five times and get, in metres,

```math
y_1=100.012,\quad y_2=100.018,\quad y_3=100.009,\quad y_4=100.015,\quad y_5=100.016 .
```

No value of $x$ agrees with all five. For any candidate $x$ the disagreements are $v_i=y_i-x$, the **residuals**. The
**principle of least squares** says: choose the $x$ for which the sum of the squares of the residuals is smallest ([Ghilani, 2017][ghilani-2017], chapter 11),

```math
\Omega(x)=\sum_{i=1}^{m}(y_i-x)^2\ \rightarrow\ \min . \tag{4.1}
```

At the minimum the derivative is zero:

```math
\frac{d\Omega}{dx}=-2\sum_i (y_i-x)=0\quad\Rightarrow\quad \hat x=\frac1m\sum_i y_i . \tag{4.2}
```

The hat marks an estimated quantity. The least-squares solution is the ordinary mean, here $\hat x=100.014$ m. So we have used least squares all
our life. Note also what (4.2) says about the residuals: their sum is zero.

How accurate is the mean? Let every observation have the standard deviation $\sigma$, and let the errors be independent of
each other. The variance of a sum of independent quantities is the sum of the variances (appendix A), and a factor
enters with its square:

```math
\sigma_{\hat x}^2=\frac{1}{m^2}\,(\sigma^2+\dots+\sigma^2)=\frac{\sigma^2}{m},\qquad \sigma_{\hat x}=\frac{\sigma}{\sqrt m}. \tag{4.3}
```

Four times as many observations halve the error. The word *independent* is essential, and section 4.8 shows what happens
without it.

**Observations of different quality.** Now let the first observation have the standard deviation $\sigma_1$ and the second
$\sigma_2$. We look for the best combination $\hat x=a y_1+(1-a) y_2$. The two factors must add up to 1, otherwise the
result would be wrong even without errors. Its variance is $a^2\sigma_1^2+(1-a)^2\sigma_2^2$. Setting the derivative with respect
to $a$ to zero gives $2a\sigma_1^2-2(1-a)\sigma_2^2=0$, therefore

```math
a=\frac{\sigma_2^2}{\sigma_1^2+\sigma_2^2}=\frac{1/\sigma_1^2}{1/\sigma_1^2+1/\sigma_2^2},\qquad
\sigma_{\hat x}^2=\frac{1}{1/\sigma_1^2+1/\sigma_2^2}. \tag{4.4}
```

The best factors are proportional to $w_i=1/\sigma_i^2$. These numbers are the **weights**. An observation that is
three times less accurate gets a ninth of the weight. The second formula says: weights add up, and the variance of the
result is the inverse of the total weight. A bad observation never makes the result worse, as long as its weight is right.
Keep this formula in mind: with matrices instead of numbers it is the whole of chapter 5.

## 4.3 The linear model

Few problems have one unknown. We write all observations in one column vector $\mathbf y$ with $m$ elements and all unknowns in the
vector $\mathbf x$ with $n$ elements. If every observation is a linear function of the unknowns, we can write

```math
\mathbf y=\mathbf A\mathbf x+\mathbf e,\qquad E(\mathbf e)=\mathbf 0,\qquad \mathrm{Cov}(\mathbf e)=\mathbf R . \tag{4.5}
```

Row $i$ of the **design matrix** $\mathbf A$ belongs to observation $i$; column $j$ belongs to unknown $j$. The element
$A_{ij}$ tells by how much observation $i$ changes if unknown $j$ grows by one unit, $A_{ij}=\partial y_i/\partial x_j$.
The vector $\mathbf e$ holds the true errors, which we never get to know. $E$ is the expectation, the mean over
imagined repetitions: the errors are zero on average. $\mathbf R$ is their covariance matrix: the variances $\sigma_i^2$ on the diagonal, the
covariances beside it. For independent observations $\mathbf R$ is diagonal. The first equation is called the *functional model*, the
statement about $\mathbf R$ the *stochastic model* ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22). Both have to be right for a good result.

**An example for the whole chapter.** The clock of a receiver is compared with GPS time once per minute. Multiplied by
the speed of light the clock error is, in metres,

| $t$ [min] | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| $y$ [m] | 3 | 5 | 6 | 10 |

We assume that the clock error grows linearly, $y=x_1+x_2t$. The unknowns are the offset $x_1$ [m] and the drift $x_2$ [m/min]. The
derivative with respect to $x_1$ is 1, with respect to $x_2$ it is $t$:

```math
\mathbf y=\begin{pmatrix}3\\5\\6\\10\end{pmatrix},\qquad
\mathbf A=\begin{pmatrix}1&0\\1&1\\1&2\\1&3\end{pmatrix},\qquad
\mathbf x=\begin{pmatrix}x_1\\x_2\end{pmatrix}.
```

There are four observations, two unknowns and a redundancy of two.

## 4.4 The normal equations

We allow different weights from the beginning. $\mathbf W$ is a symmetric matrix of weights; for independent observations it is
diagonal with the elements $w_i$. We minimise the weighted sum of squares

```math
\Omega(\mathbf x)=(\mathbf y-\mathbf A\mathbf x)^\top\mathbf W(\mathbf y-\mathbf A\mathbf x). \tag{4.6}
```

**Derivation with derivatives.** We multiply out. The two mixed terms are numbers, a number equals its transpose, so they
are equal:

```math
\Omega=\mathbf y^\top\mathbf W\mathbf y-2\,\mathbf x^\top\mathbf A^\top\mathbf W\mathbf y+\mathbf x^\top\mathbf A^\top\mathbf W\mathbf A\,\mathbf x .
```

The derivative of $\mathbf x^\top\mathbf b$ with respect to all elements of $\mathbf x$ is $\mathbf b$, and that of
$\mathbf x^\top\mathbf N\mathbf x$ with a symmetric $\mathbf N$ is $2\mathbf N\mathbf x$ (appendix A). At the minimum

```math
-2\,\mathbf A^\top\mathbf W\mathbf y+2\,\mathbf A^\top\mathbf W\mathbf A\,\hat{\mathbf x}=\mathbf 0 ,
```

and this gives the **normal equations**

```math
\mathbf N\hat{\mathbf x}=\mathbf b,\qquad \mathbf N=\mathbf A^\top\mathbf W\mathbf A,\quad \mathbf b=\mathbf A^\top\mathbf W\mathbf y,\qquad
\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf y . \tag{4.7}
```

However many observations there are, only $n$ equations remain. The bold $\mathbf N$ has nothing to do with the integer ambiguities $N_j$ of later
chapters; both names are customary.

**It is a minimum.** Put $\mathbf x=\hat{\mathbf x}+\mathbf d$ into (4.6). Using (4.7) the terms that are linear in $\mathbf d$ vanish and

```math
\Omega(\hat{\mathbf x}+\mathbf d)=\Omega(\hat{\mathbf x})+\mathbf d^\top\mathbf N\,\mathbf d . \tag{4.8}
```

The last term is a sum of weighted squares, $(\mathbf A\mathbf d)^\top\mathbf W(\mathbf A\mathbf d)\ge0$. Every step away from $\hat{\mathbf x}$ makes the
sum larger, unless $\mathbf A\mathbf d=\mathbf 0$ for some $\mathbf d\neq\mathbf 0$. This exception, a *rank defect*, is the subject of section 4.10.

**Derivation with geometry.** The columns of $\mathbf A$ are vectors in a space with $m$ dimensions. All observations that would
be free of contradictions have the form $\mathbf A\mathbf x$, so they lie in the plane (in general the subspace) spanned by these columns. The real
$\mathbf y$ lies outside, because of its errors. Which point of the plane is nearest to $\mathbf y$? The foot of the perpendicular. The residual vector
$\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$ must therefore be perpendicular to every column of $\mathbf A$:

```math
\mathbf A^\top\mathbf W\hat{\mathbf v}=\mathbf 0 . \tag{4.9}
```

![The observations as a vector outside of the plane of the possible model values, the adjusted observations as the foot of the perpendicular](figures/ch04-projection.svg)

*Figure 4.1. Least squares as a projection. The plane contains all values that the model can produce. The adjusted
observations are the point of the plane that is nearest to the observations, and the residuals are perpendicular to the plane.*

With $\hat{\mathbf v}$ written out this is again (4.7). The matrix $\mathbf W$ defines how lengths and angles are measured in this
space. If all weights are equal, it is the ordinary geometry. The name *normal equations* comes from here: normal means
perpendicular.

**The example by hand.** With equal weights $\mathbf W=\mathbf I$,

```math
\mathbf N=\begin{pmatrix}4&6\\6&14\end{pmatrix},\qquad \mathbf b=\begin{pmatrix}3+5+6+10\\0\cdot3+1\cdot5+2\cdot6+3\cdot10\end{pmatrix}=\begin{pmatrix}24\\47\end{pmatrix}.
```

The determinant is $4\cdot14-6\cdot6=20$, so

```math
\mathbf N^{-1}=\frac1{20}\begin{pmatrix}14&-6\\-6&4\end{pmatrix},\qquad
\hat{\mathbf x}=\frac1{20}\begin{pmatrix}14\cdot24-6\cdot47\\-6\cdot24+4\cdot47\end{pmatrix}=\begin{pmatrix}2.7\\2.2\end{pmatrix}.
```

The clock was 2.7 m ahead at the start and gains 2.2 m per minute. The residuals are $0.3,\ 0.1,\ -1.1,\ 0.7$ m. Their sum is zero and so is
$0\cdot0.3+1\cdot0.1-2\cdot1.1+3\cdot0.7$, as (4.9) demands. This is a useful check of every adjustment by hand.

## 4.5 Which weights are right?

So far $\mathbf W$ was free. We now show that one choice is better than all others:

```math
\mathbf W=\mathbf R^{-1}, \tag{4.10}
```

the inverse of the covariance matrix of the observations. For independent observations this means $w_i=1/\sigma_i^2$ as in (4.4). There
are two reasons, and they do not depend on each other.

**The best linear unbiased estimate.** Consider all estimates of the form $\mathbf x'=\mathbf L\mathbf y$ with some matrix $\mathbf L$. We
demand that the estimate is right on average, *unbiased*: $E(\mathbf x')=\mathbf L\mathbf A\mathbf x=\mathbf x$ for every $\mathbf x$. This requires
$\mathbf L\mathbf A=\mathbf I$. Least squares with (4.10) is one of them, $\mathbf L_0=\mathbf N^{-1}\mathbf A^\top\mathbf R^{-1}$. Every other one can be written as
$\mathbf L=\mathbf L_0+\mathbf D$ with $\mathbf D\mathbf A=\mathbf 0$. By the law of propagation of covariances (appendix A) the covariance of $\mathbf L\mathbf y$ is
$\mathbf L\mathbf R\mathbf L^\top$:

```math
\mathbf L\mathbf R\mathbf L^\top=\mathbf L_0\mathbf R\mathbf L_0^\top+\mathbf D\mathbf R\mathbf D^\top
+\mathbf L_0\mathbf R\mathbf D^\top+(\mathbf L_0\mathbf R\mathbf D^\top)^\top .
```

The mixed term vanishes: $\mathbf L_0\mathbf R\mathbf D^\top=\mathbf N^{-1}\mathbf A^\top\mathbf R^{-1}\mathbf R\mathbf D^\top=\mathbf N^{-1}(\mathbf D\mathbf A)^\top=\mathbf 0$. What remains is

```math
\mathrm{Cov}(\mathbf x')=\mathrm{Cov}(\hat{\mathbf x})+\mathbf D\mathbf R\mathbf D^\top . \tag{4.11}
```

The additional matrix cannot make any variance smaller, because $\mathbf a^\top\mathbf D\mathbf R\mathbf D^\top\mathbf a$ is itself a variance for every vector
$\mathbf a$. So no other linear unbiased estimate has a smaller variance, for no unknown and for no combination of unknowns. This is the
theorem of Gauss and Markov ([Koch, 1999][koch-1999], chapter 3). It assumes nothing about the shape of the distribution of the errors, only that $\mathbf R$ is known.

**The most probable value.** If the errors are normally distributed, the probability density of the observations for a given
$\mathbf x$ is

```math
p(\mathbf y\mid\mathbf x)=\frac{1}{\sqrt{(2\pi)^m\det\mathbf R}}\ \exp\!\Bigl(-\tfrac12(\mathbf y-\mathbf A\mathbf x)^\top\mathbf R^{-1}(\mathbf y-\mathbf A\mathbf x)\Bigr). \tag{4.12}
```

The *maximum likelihood* estimate is the $\mathbf x$ that makes the observed $\mathbf y$ most probable. The exponential function is largest where the
quadratic form in the exponent is smallest, and this form is (4.6) with $\mathbf W=\mathbf R^{-1}$. For normally distributed errors least squares and maximum
likelihood are the same. This also tells where least squares is weak: outliers are far more frequent in reality than
(4.12) allows, and because the residuals are squared, a single one pulls the solution strongly.

**What if the weights are wrong?** The estimate stays unbiased, since $\mathbf L\mathbf A=\mathbf I$ holds for any $\mathbf W$. It is only no longer the best one. The
result therefore depends weakly on moderate errors of the weights. The *covariance* that we compute, however, is then wrong
directly. In general, with weights $\mathbf W$ and true covariance $\mathbf R$,

```math
\mathrm{Cov}(\hat{\mathbf x})=\mathbf N^{-1}\mathbf A^\top\mathbf W\,\mathbf R\,\mathbf W\mathbf A\mathbf N^{-1},\qquad \mathbf N=\mathbf A^\top\mathbf W\mathbf A . \tag{4.13}
```

## 4.6 How accurate are the results?

**The unknowns.** With $\mathbf W=\mathbf R^{-1}$ equation (4.13) becomes $\mathbf N^{-1}\mathbf N\mathbf N^{-1}$, hence

```math
\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}=\mathbf N^{-1}. \tag{4.14}
```

The inverse of the normal matrix, which we have to compute anyway, is the covariance matrix of the result. The observations do not
appear in it. We can compute the accuracy of a measurement before it is made, from the geometry $\mathbf A$ and the assumed accuracy
$\mathbf R$ alone. The *dilution of precision* of [chapter 13](13-single-point-positioning.md) is nothing else.

In the example, let each comparison have $\sigma=1$ m. Then $\mathbf Q_{\hat x}=\mathbf N^{-1}$ has the elements $14/20$, $4/20$ and $-6/20$. The offset has the
standard deviation $\sqrt{0.7}=0.84$ m and the drift $\sqrt{0.2}=0.45$ m/min. The covariance $-0.3$ is negative: if the offset is
estimated too large, the drift is probably too small.

**Functions of the unknowns.** A prediction for $t=5$ is $\hat x_1+5\hat x_2=13.7$ m. With $\mathbf f=(1,\ 5)^\top$ its variance is
$\mathbf f^\top\mathbf Q_{\hat x}\mathbf f=0.7+2\cdot5\cdot(-0.3)+25\cdot0.2=2.7$, a standard deviation of 1.6 m. Without the covariance we would have got $\sqrt{5.7}=2.4$ m.
Covariances are not a detail.

**The residuals.** The adjusted observations are $\hat{\mathbf y}=\mathbf A\hat{\mathbf x}=\mathbf H\mathbf y$ with

```math
\mathbf H=\mathbf A\mathbf N^{-1}\mathbf A^\top\mathbf W . \tag{4.15}
```

This matrix does the projection of figure 4.1. Projecting twice changes nothing: $\mathbf H\mathbf H=\mathbf A\mathbf N^{-1}(\mathbf A^\top\mathbf W\mathbf A)\mathbf N^{-1}\mathbf A^\top\mathbf W=\mathbf H$. The residuals are
$\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf y$, and since $(\mathbf I-\mathbf H)\mathbf A=\mathbf 0$ they are a function of the errors alone, $\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf e$. Their covariance is

```math
\mathbf Q_{\hat v}=(\mathbf I-\mathbf H)\mathbf R(\mathbf I-\mathbf H)^\top=\mathbf R-\mathbf A\mathbf Q_{\hat x}\mathbf A^\top . \tag{4.16}
```

To see the last step, write $\mathbf H\mathbf R=\mathbf A\mathbf Q_{\hat x}\mathbf A^\top$, which is symmetric, and use $\mathbf H\mathbf H=\mathbf H$. On average, residuals are *smaller* than the errors: from the
variance of the observation the variance of the adjusted observation is subtracted. The scatter of the residuals is therefore not the accuracy of the observations, and
even less that of the position.

Estimates and residuals are uncorrelated (exercise 4.4). This is the matrix version of the right angle in figure 4.1.

**Redundancy numbers.** The diagonal elements of $\mathbf I-\mathbf H$ are

```math
r_i=1-H_{ii}. \tag{4.17}
```

If observation $i$ is wrong by $\nabla_i$ (the customary symbol for a gross error, here not a difference between satellites) and the others are right, its residual changes by $r_i\nabla_i$. So $r_i$ is the part of an error that becomes visible in the residual
of the observation itself. For independent observations it lies between 0 and 1, and $\sigma_{\hat v_i}=\sqrt{r_i} \sigma_i$. The sum of all redundancy numbers is the redundancy,

```math
\sum_i r_i=m-\mathrm{tr}(\mathbf H)=m-\mathrm{tr}(\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf A)=m-n , \tag{4.18}
```

because a product may be permuted cyclically under the trace. In the example $H_{ii}=(14-12t+4t^2)/20$, so that $r=(0.3,\ 0.7,\ 0.7,\ 0.3)$ with the sum 2. An error of 10 m in the first
comparison leaves a residual of only 3 m there. The other 7 m go into the estimated line. Observations at the end of the
range are controlled worse than those in the middle, because nothing lies beyond them. With equal weights the same is true for the lowest satellites in GNSS. With the weights of section 4.13,
which give low satellites little influence, it is the other way round: an error of a satellite near the zenith, with its large weight, is then the hardest to see.

![Straight line through four comparisons of a clock, and the reaction of the line to an error of the first one](figures/ch04-line.svg)

*Figure 4.2. The clock example. Left: adjusted line and residuals. Right: the first observation is wrong by 10 m. The line follows it, and only 30 % of the
error remains as a residual, the redundancy number of this observation.*

The same with a few lines of Python:

```python
import numpy as np

t = np.array([0.0, 1.0, 2.0, 3.0])
y = np.array([3.0, 5.0, 6.0, 10.0])
A = np.column_stack([np.ones(4), t])
R = np.eye(4)                               # standard deviation 1 m
W = np.linalg.inv(R)

N = A.T @ W @ A
Qx = np.linalg.inv(N)
x = Qx @ A.T @ W @ y
v = y - A @ x
H = A @ Qx @ A.T @ W
print("estimate          ", x.round(3))
print("standard deviation", np.sqrt(np.diag(Qx)).round(3))
print("residuals         ", v.round(3))
print("redundancy numbers", (1 - np.diag(H)).round(3), " sum", (4 - np.trace(H)).round(3))
```

```text
estimate           [2.7 2.2]
standard deviation [0.837 0.447]
residuals          [ 0.3  0.1 -1.1  0.7]
redundancy numbers [0.3 0.7 0.7 0.3]  sum 2.0
```

## 4.7 The variance factor

Do the residuals fit the accuracy that we have assumed? The weighted sum of squares $\Omega=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}$ measures it with a single number. What
value do we expect? A number is its own trace, and matrices may be permuted cyclically under the trace, so $\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}=\mathrm{tr}(\mathbf W\hat{\mathbf v}\hat{\mathbf v}^\top)$. The expectation of $\hat{\mathbf v}\hat{\mathbf v}^\top$ is the covariance $\mathbf Q_{\hat v}$, because the mean of $\hat{\mathbf v}$ is zero. With (4.16) and (4.18)

```math
E(\Omega)=\mathrm{tr}(\mathbf W\mathbf Q_{\hat v})=\mathrm{tr}(\mathbf I-\mathbf H)=m-n . \tag{4.19}
```

The **estimated variance factor** is therefore defined as ([Koch, 1999][koch-1999], chapter 3)

```math
\hat\sigma_0^2=\frac{\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}}{m-n}. \tag{4.20}
```

Its expected value is 1 if the model is right. For the mean of section 4.2, with $\mathbf W=\mathbf I$, it is the familiar formula with $m-1$ in the denominator. In the clock example $\Omega=0.09+0.01+1.21+0.49=1.8$ and $\hat\sigma_0^2=0.9$.

**Its distribution.** How far from 1 may it be by chance? Let the errors be normally distributed. With $\mathbf W^{1/2}$ (a matrix with
$\mathbf W^{1/2}\mathbf W^{1/2}=\mathbf W$) we form $\tilde{\mathbf v}=\mathbf W^{1/2}\hat{\mathbf v}$ and $\tilde{\mathbf e}=\mathbf W^{1/2}\mathbf e$. The elements of $\tilde{\mathbf e}$ are independent with the standard deviation 1. In
these units figure 4.1 has ordinary geometry: $\tilde{\mathbf v}$ is the part of $\tilde{\mathbf e}$ that is perpendicular to an $n$-dimensional plane. We rotate the axes so that the
first $n$ lie in the plane. A rotation of independent standard normal numbers gives again independent standard normal numbers. The squared length of
$\tilde{\mathbf v}$ is then the sum of the squares of the other $m-n$ of them:

```math
\Omega=z_1^2+z_2^2+\dots+z_{m-n}^2\ \sim\ \chi^2_{m-n}. \tag{4.21}
```

This is the definition of the **chi-square distribution** with $m-n$ degrees of freedom. A single $z^2$ has the mean 1 and the variance 2, so $\Omega$ has the mean
$m-n$ and the variance $2(m-n)$. The standard deviation of the variance factor is

```math
\sigma(\hat\sigma_0^2)=\sqrt{\frac{2}{m-n}} . \tag{4.22}
```

With a redundancy of 2 this is 1: the 0.9 of the example means nothing at all. With a redundancy of 200 it is 0.1. A variance factor says something
only if the redundancy is large.

**What to do with it.** If $\hat\sigma_0^2$ is clearly different from 1, there are three possible reasons: the assumed accuracy is wrong, the functional model is wrong (something was
not modelled), or there are outliers. If only the general level of the accuracy is unknown, that is if $\mathrm{Cov}(\mathbf e)=\sigma_0^2\mathbf R$ with an unknown $\sigma_0^2$, the estimate
$\hat{\mathbf x}$ does not change, because $\sigma_0^2$ cancels in (4.7). The covariance is scaled:

```math
\mathrm{Cov}(\hat{\mathbf x})=\hat\sigma_0^2\,\mathbf Q_{\hat x}. \tag{4.23}
```

Scaling with a factor from a redundancy of two or three is risky, because the factor itself is so uncertain. A cautious compromise is to scale only upwards, with $\max(\hat\sigma_0^2,1)$.

## 4.8 Correlated observations

Two observations are correlated if they share an error. The weight matrix (4.10) is then no longer diagonal, but all formulas remain valid. One can always return to the independent case: with the
Cholesky factor $\mathbf R=\mathbf G\mathbf G^\top$ ($\mathbf G$ a lower triangular matrix) the transformed observations $\mathbf G^{-1}\mathbf y=\mathbf G^{-1}\mathbf A\mathbf x+\mathbf G^{-1}\mathbf e$ have the covariance
$\mathbf G^{-1}\mathbf R\mathbf G^{-\top}=\mathbf I$. This is called *whitening*. Three cases are important for GNSS.

**A common error.** Let $m$ observations of one quantity have independent errors $\sigma$ and in addition one error $\sigma_c$ that is the same for all. The mean contains the common error in full:

```math
\sigma_{\hat x}^2=\frac{\sigma^2}{m}+\sigma_c^2 . \tag{4.24}
```

However long we observe, the result does not get better than $\sigma_c$.

**Differences.** From the observations $y_1,y_2,y_3$ of three satellites we form $d_1=y_1-y_2$ and $d_2=y_1-y_3$. With $\mathbf d=\mathbf D\mathbf y$ the covariance follows from the propagation law,

```math
\mathbf D=\begin{pmatrix}1&-1&0\\1&0&-1\end{pmatrix},\qquad \mathbf D\,\sigma^2\mathbf I\,\mathbf D^\top=\sigma^2\begin{pmatrix}2&1\\1&2\end{pmatrix}. \tag{4.25}
```

Both differences contain $y_1$ and are therefore correlated by 50 %. Whoever forms differences has to carry this matrix along ([chapter 18](18-baselines.md)).

**Errors that last.** The error of the next second is similar to that of this second, because the reflected signals and the atmosphere change slowly. Let neighbouring errors have the correlation $q$, those two steps apart $q^2$, and so on. The variance
of the mean of many such values is found by adding all elements of $\mathbf R$ and dividing by $m^2$. In the long run every row of $\mathbf R$ has the sum $\sigma^2(1+2q+2q^2+\dots)=\sigma^2 \frac{1+q}{1-q}$, so that

```math
\sigma_{\hat x}^2\approx\frac{\sigma^2}{m}\cdot\frac{1+q}{1-q}. \tag{4.26}
```

An example with typical numbers: an error with a correlation time of 100 s, observed every second, has $q=e^{-0.01}=0.990$ and the factor $(1+q)/(1-q)$ is 200. The 3600 observations of one hour are worth
as much as 18 independent ones. If we treat them as independent, the estimate is hardly harmed, but its computed standard deviation is too small by the factor $\sqrt{200}=14$.

This is the most frequent reason for the unrealistically small standard deviations of GNSS results ([Schön and Brunner, 2008][schon-brunner-2008]). The residuals do not warn us, because the slow errors go into the unknowns. The simulation shows it: the mean of an hour of data, many times repeated.

```python
rng = np.random.default_rng(4)
m, sigma, q = 3600, 1.0, np.exp(-1 / 100.0)
means, factors = [], []
for _ in range(400):
    noise = rng.normal(size=m) * sigma * np.sqrt(1 - q**2)
    e = np.empty(m)
    e[0] = rng.normal() * sigma
    for k in range(1, m):
        e[k] = q * e[k - 1] + noise[k]
    means.append(e.mean())
    factors.append(e.var(ddof=1) / sigma**2)
print(f"computed as if independent: {sigma / np.sqrt(m):.3f} m")
print(f"real scatter of the mean  : {np.std(means):.3f} m")
print(f"formula (4.26)            : {sigma * np.sqrt((1 + q) / (1 - q) / m):.3f} m")
print(f"mean variance factor      : {np.mean(factors):.2f}")
```

```text
computed as if independent: 0.017 m
real scatter of the mean  : 0.222 m
formula (4.26)            : 0.236 m
mean variance factor      : 0.96
```

The variance factor stays near 1 although the uncertainty is wrong by an order of magnitude. Only an independent repetition, for example on another day, or a control by other baselines ([chapter 22](22-network-adjustment.md)) reveals it.

**A standard deviation that one can use.** If many sessions with known positions exist, the missing part can be measured. For static PPP with pygnsslab the errors at 36 stations were compared with the computed standard deviations. The errors
of one hour were two to four times as large, those of a whole day four to nine times. One factor for all lengths can therefore not repair the covariance matrix: some errors last for minutes, others for hours. Two terms describe both,

```math
\sigma^2_{\text{real}}=\frac{\tau}{\Delta t}\,\sigma^2_{\text{formal}}+\frac{s^2}{1+T/T_0},\qquad \tau=150\ \text{s},\quad T_0=11\ \text{h} .
```

The first term is (4.26) in a simple form: with the interval $\Delta t$ of the epochs, all $\tau/\Delta t$ observations within the time $\tau$ count as one. The second term contains the slow errors of the troposphere, the orbits and the clocks, with $s=2.1$, 3.4 and
6.4 mm in east, north and height. It falls with the length $T$ of the session, but slowly. For a day $s$ becomes $s/\sqrt{1+24/11}=0.56\,s$, that is 1.2, 1.9 and 3.6 mm, while the formal values are 0.2 to 1 mm.

The five numbers were chosen with some stations and days and tested with others. There the errors of sessions of 1 to 24 hours were 0.6 to 1.2 times as large as $\sigma_{\text{real}}$ (RMS), and 89 to 99 % of them lay within two standard deviations; for a normal distribution we expect 95 %. The
formula describes good antennas at rest and this one program. The same formula failed for the uncombined engine of [chapter 16](16-uncombined-ppp.md). Such a model is an experience in numbers and no law of nature: whoever changes the program, the antenna or the place has to test it again.

## 4.9 Nonlinear problems

The distance between receiver and satellite is a square root and not a linear function of the coordinates. We replace the model by its tangent. Let $\mathbf y=\mathbf f(\mathbf x)+\mathbf e$ and let $\mathbf x_0$ be an approximate value. The
Taylor series (appendix A) gives, with $\mathbf x=\mathbf x_0+\Delta\mathbf x$,

```math
\mathbf f(\mathbf x_0+\Delta\mathbf x)\approx\mathbf f(\mathbf x_0)+\mathbf A\,\Delta\mathbf x,\qquad \mathbf A=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_{\mathbf x_0}. \tag{4.27}
```

The new "observations" are the differences **observed minus computed**, $\Delta\mathbf y=\mathbf y-\mathbf f(\mathbf x_0)$, and the new unknowns are the corrections $\Delta\mathbf x$:

```math
\Delta\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,(\mathbf y-\mathbf f(\mathbf x_0)),\qquad \mathbf x_1=\mathbf x_0+\Delta\hat{\mathbf x}. \tag{4.28}
```

Because the tangent is not the curve, $\mathbf x_1$ is not yet the solution. We take it as the new approximate value and repeat, until the correction is negligible. This is the *Gauss-Newton method* ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22).

**The distance.** With $\rho=\lVert\mathbf r^s-\mathbf r_r\rVert$ the derivative with respect to the first coordinate of the receiver is

```math
\frac{\partial\rho}{\partial x_r}=\frac{\partial}{\partial x_r}\sqrt{(x^s-x_r)^2+(y^s-y_r)^2+(z^s-z_r)^2}=-\frac{x^s-x_r}{\rho}=-u_x . \tag{4.29}
```

The row of the design matrix for the position is $-\mathbf u^\top$, the negative unit vector to the satellite. If the receiver moves towards the satellite, the distance shrinks. For the receiver clock error in
metres the element is $+1$. So a row for a pseudorange is $(-u_x,\ -u_y,\ -u_z,\ 1)$.

**How fast does it converge?** The term that (4.27) neglects is of second order. Moving the receiver by $d$ at a right angle to the line of sight changes the distance by $\sqrt{\rho^2+d^2}-\rho\approx d^2/(2\rho)$. With $\rho\approx2\times10^7$ m an error of 100 km in
the approximate position leaves some $10^{10}/(4\times10^7)=250$ m, and the next step $250^2/(4\times10^7)=1.6$ mm. The number of right digits roughly doubles with every step. In GNSS the problem is almost linear, because the satellites are so far away. Even the centre of the Earth is a sufficient start.

The following example computes a position with simulated satellites in a local system (east, north, up). The start is 360 km wrong.

```python
def satellites(azimuth, elevation, radius=26_560e3, earth=6_371e3):
    """Positions [m] of satellites above a station in the origin."""
    a, e = np.radians(azimuth), np.radians(elevation)
    distance = np.sqrt(radius**2 - (earth * np.cos(e))**2) - earth * np.sin(e)
    return distance[:, None] * np.column_stack([np.cos(e) * np.sin(a), np.cos(e) * np.cos(a), np.sin(e)])


azimuth = np.array([25.0, 80.0, 130.0, 170.0, 215.0, 260.0, 310.0, 350.0])
elevation = np.array([62.0, 18.0, 41.0, 12.0, 55.0, 27.0, 35.0, 15.0])
sat = satellites(azimuth, elevation)
truth = np.array([200e3, -300e3, 1e3])           # position [m]
clock = 90e3                                     # clock error times c [m]
rho = np.linalg.norm(sat - truth, axis=1)
sin_el = (sat - truth)[:, 2] / rho
sigma_p = 0.5 / sin_el                           # low satellites are less accurate
rng = np.random.default_rng(9)
pr = rho + clock + sigma_p * rng.normal(size=8)
W = np.diag(1 / sigma_p**2)

x = np.zeros(4)
for step in range(1, 6):
    d = sat - x[:3]
    r0 = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / r0[:, None], np.ones(8)])
    omc = pr - (r0 + x[3])                       # observed minus computed
    dx = np.linalg.solve(A.T @ W @ A, A.T @ W @ omc)
    x = x + dx
    print(f"step {step}: correction {np.linalg.norm(dx[:3]):14.6f} m, error {np.linalg.norm(x[:3] - truth):12.4f} m")
Qx = np.linalg.inv(A.T @ W @ A)
v = pr - (np.linalg.norm(sat - x[:3], axis=1) + x[3])
print("error E N U clock [m]    ", (x - np.append(truth, clock)).round(2))
print("standard deviations [m]  ", np.sqrt(np.diag(Qx)).round(2))
print("variance factor          ", round(v @ W @ v / (8 - 4), 2))
```

```text
step 1: correction  360581.915386 m, error    3219.0648 m
step 2: correction    3219.407356 m, error       0.9047 m
step 3: correction       0.249769 m, error       0.8413 m
step 4: correction       0.000000 m, error       0.8413 m
step 5: correction       0.000000 m, error       0.8413 m
error E N U clock [m]     [ 0.81  0.15  0.16 -0.03]
standard deviations [m]   [0.64 0.65 1.66 1.22]
variance factor           0.96
```

After three steps the correction is far below the noise. The error that remains comes from the noise of the observations and is of the size of the standard deviations. Height and clock are the
least accurate, which [chapter 13](13-single-point-positioning.md) explains.

Two remarks. Weights, atmospheric delays and the selection of satellites depend on the position as well, so they are recomputed in every step. And a nonlinear problem can have several minima; with ranges from
satellites high above us and a start on or in the Earth this does not cause trouble.

## 4.10 Rank defects, datum and constraints

If two different sets of unknowns explain the observations equally well, no computation can decide between them. Then $\mathbf A\mathbf d=\mathbf 0$ for some $\mathbf d\ne\mathbf 0$, the matrix $\mathbf N$ is singular and has no inverse. There are two kinds.

*Too little information.* Three satellites do not give a position. More observations help.

*A missing reference.* More observations of the same kind never help. An example are height differences between three points,

```math
\begin{aligned} y_1&=h_2-h_1\\ y_2&=h_3-h_2\\ y_3&=h_3-h_1\end{aligned}\qquad
\mathbf A=\begin{pmatrix}-1&1&0\\0&-1&1\\-1&0&1\end{pmatrix},\qquad
\mathbf N=\mathbf A^\top\mathbf A=\begin{pmatrix}2&-1&-1\\-1&2&-1\\-1&-1&2\end{pmatrix}. \tag{4.30}
```

If we add the same number to all heights, no difference changes: $\mathbf A(1,1,1)^\top=\mathbf 0$. The rank of $\mathbf A$ is 2 and not 3. In GNSS the same happens with clocks. Adding one second to all receiver and satellite clocks changes no observation, so one clock has to serve as reference ([Odijk et al., 2016][odijk-2016]). What
is missing is called the **datum**.

**Removing the defect.** We need as many additional statements as the defect is large, here one.

1. *Fix an unknown*, e.g. $h_1=0$: delete its column.
2. *Add a pseudo-observation*, that is an equation that is treated like an observation: $h_1=100.00$ m with the standard deviation $\sigma_h$. It contributes one more row $(1,0,0)$ with the weight $1/\sigma_h^2$. A small $\sigma_h$ has the
   effect of fixing.
3. *A constraint on several unknowns*, e.g. $h_1+h_2+h_3=0$. No point is preferred.

With the smallest possible number of such statements the residuals and all *estimable* quantities, here the height differences, are the same in all three cases, because every solution explains the observations equally well. Only the absolute heights and
their covariances differ. If we give more statements than necessary, they can contradict the observations, and the network is distorted. [Chapter 22](22-network-adjustment.md) continues here.

**Exact constraints.** Let $\mathbf C\mathbf x=\mathbf c$ be demanded exactly. The minimum of (4.6) under a side condition is found with Lagrange multipliers $\mathbf k$: we minimise $\Omega(\mathbf x)+2\mathbf k^\top(\mathbf C\mathbf x-\mathbf c)$ with respect to $\mathbf x$
and $\mathbf k$. The derivatives give

```math
\begin{pmatrix}\mathbf N&\mathbf C^\top\\\mathbf C&\mathbf 0\end{pmatrix}\begin{pmatrix}\hat{\mathbf x}\\\mathbf k\end{pmatrix}=\begin{pmatrix}\mathbf b\\\mathbf c\end{pmatrix}. \tag{4.31}
```

**Pseudo-observations are more than a trick.** They bring in everything that we know besides the measurements: the delay by the water vapour in the air is 10 cm give or take 30 cm; a delay from a map of the ionosphere is accurate to 50 cm; a receiver at rest does not move. Every such statement
is a row of $\mathbf A$, a value of $\mathbf y$ and a variance in $\mathbf R$. If the statement is wrong or its variance too small, it harms the result like any wrong observation.

## 4.11 Unknowns that do not interest us

The receiver clock has a new value at every epoch. A day with 2880 epochs has 2880 clock unknowns, but only a few that we want to know. Such *nuisance parameters* can be removed from the normal equations before these are solved ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22).

Divide the unknowns into $\mathbf x_1$ (to be removed) and $\mathbf x_2$ (wanted):

```math
\begin{aligned}\mathbf N_{11}\hat{\mathbf x}_1+\mathbf N_{12}\hat{\mathbf x}_2&=\mathbf b_1\\ \mathbf N_{21}\hat{\mathbf x}_1+\mathbf N_{22}\hat{\mathbf x}_2&=\mathbf b_2\end{aligned}
```

From the first line $\hat{\mathbf x}_1=\mathbf N_{11}^{-1}(\mathbf b_1-\mathbf N_{12}\hat{\mathbf x}_2)$. We put it into the second:

```math
(\mathbf N_{22}-\mathbf N_{21}\mathbf N_{11}^{-1}\mathbf N_{12})\,\hat{\mathbf x}_2=\mathbf b_2-\mathbf N_{21}\mathbf N_{11}^{-1}\mathbf b_1 . \tag{4.32}
```

These are the *reduced normal equations*. The solution $\hat{\mathbf x}_2$ is exactly the one of the full system, and the inverse of the reduced matrix is its covariance. The subtracted term is the price: a part of the information was
needed for $\mathbf x_1$.

**The clock of one epoch.** Let the observations of one epoch be $\mathbf y=\mathbf G\mathbf x_2+\mathbf 1 x_1+\mathbf e$, where $\mathbf 1$ is a column of ones and $x_1$ the clock. Then $\mathbf N_{11}=\mathbf 1^\top\mathbf W\mathbf 1=\sum w_i$, and (4.32) becomes

```math
\mathbf G^\top\mathbf M\mathbf G\,\hat{\mathbf x}_2=\mathbf G^\top\mathbf M\mathbf y,\qquad \mathbf M=\mathbf W-\mathbf W\mathbf 1\,(\mathbf 1^\top\mathbf W\mathbf 1)^{-1}\,\mathbf 1^\top\mathbf W . \tag{4.33}
```

For diagonal weights $\mathbf M$ has a simple meaning: from every column of $\mathbf G$ and from $\mathbf y$ the weighted mean is subtracted. The clock takes what the satellites have in common.

**Differencing does the same.** Another way to get rid of the clock is to subtract the observations of one satellite from the others. Let $\mathbf D$ be any matrix with $m-1$ independent rows and $\mathbf D\mathbf 1=\mathbf 0$. The differences $\mathbf D\mathbf y$ are free of the clock, and their covariance
is $\mathbf D\mathbf R\mathbf D^\top$. Least squares with them uses

```math
\mathbf M'=\mathbf D^\top(\mathbf D\mathbf R\mathbf D^\top)^{-1}\mathbf D . \tag{4.34}
```

**Claim:** with $\mathbf W=\mathbf R^{-1}$ we have $\mathbf M'=\mathbf M$. *Proof.* We multiply both matrices from the left and right by $\mathbf R^{1/2}$ and get two projections. $\mathbf R^{1/2}\mathbf M'\mathbf R^{1/2}$ is the orthogonal projection onto the space that is spanned by the columns of
$\mathbf R^{1/2}\mathbf D^\top$; it has $m-1$ dimensions. $\mathbf R^{1/2}\mathbf M\mathbf R^{1/2}=\mathbf I-\mathbf a(\mathbf a^\top\mathbf a)^{-1}\mathbf a^\top$ with $\mathbf a=\mathbf R^{-1/2}\mathbf 1$ is the projection onto everything that is orthogonal to $\mathbf a$, also $m-1$ dimensions. The first space is orthogonal
to $\mathbf a$, since $(\mathbf R^{1/2}\mathbf D^\top)^\top\mathbf a=\mathbf D\mathbf R^{1/2}\mathbf R^{-1/2}\mathbf 1=\mathbf D\mathbf 1=\mathbf 0$. Two spaces of the same dimension, one contained in the other, are equal. Hence the projections are equal. $\square$

So estimating the clock at every epoch and forming differences give the same positions ([Kouba, 2015][kouba-2015], section 3), *if* the correlations of the differences are taken into account. It does not matter which satellite is the reference. The whole discussion whether differenced or undifferenced processing is better comes down to
convenience.

```python
G = A[:, :3]                                      # position part of the last design matrix
one = np.ones((8, 1))
R = np.diag(sigma_p**2)
W = np.linalg.inv(R)

full = np.linalg.inv(np.hstack([G, one]).T @ W @ np.hstack([G, one]))[:3, :3]
M = W - W @ one @ np.linalg.inv(one.T @ W @ one) @ one.T @ W
D = np.hstack([-np.ones((7, 1)), np.eye(7)])      # satellite 1 is the reference
M_diff = D.T @ np.linalg.inv(D @ R @ D.T) @ D
M_wrong = D.T @ np.linalg.inv(np.diag(np.diag(D @ R @ D.T))) @ D      # correlations forgotten
for name, m_ in (("clock reduced", M), ("differences", M_diff), ("differences, no correlations", M_wrong)):
    print(f"{name:29s}", np.sqrt(np.diag(np.linalg.inv(G.T @ m_ @ G))).round(4))
print("full system                  ", np.sqrt(np.diag(full)).round(4))
S = np.linalg.inv(G.T @ M_wrong @ G)
real = S @ G.T @ M_wrong @ R @ M_wrong @ G @ S    # equation (4.13)
print("no correlations, in reality  ", np.sqrt(np.diag(real)).round(4))
```

```text
clock reduced                 [0.6419 0.6531 1.663 ]
differences                   [0.6419 0.6531 1.663 ]
differences, no correlations  [0.7348 0.6811 1.6028]
full system                   [0.6419 0.6531 1.663 ]
no correlations, in reality   [0.6517 0.6625 1.7164]
```

The first two lines and the full system agree in all digits. If the correlations are forgotten, two things go wrong. The position is no longer the best one, as the last line shows. And the computed standard deviations are wrong: that of the height
is smaller than before, although the height has become less accurate.

## 4.12 One observation after the other

Observations arrive in time. Must we store them all and solve again and again? No. Independent groups of observations simply add up in the normal equations. If group $k$ has the matrices $\mathbf A_k$, $\mathbf R_k$, $\mathbf y_k$, then

```math
\mathbf N_k=\mathbf N_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k,\qquad \mathbf b_k=\mathbf b_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k . \tag{4.35}
```

This is already a sequential method ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 22). If we want the solution after every group, it is better to work with $\hat{\mathbf x}$ and $\mathbf Q=\mathbf N^{-1}$ directly. We write $\mathbf b_k=\mathbf N_k\hat{\mathbf x}_k$ and $\mathbf b_{k-1}=\mathbf N_{k-1}\hat{\mathbf x}_{k-1}$:

```math
\mathbf N_k\hat{\mathbf x}_k=\mathbf N_{k-1}\hat{\mathbf x}_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k
=(\mathbf N_k-\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k)\hat{\mathbf x}_{k-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf y_k .
```

Multiplying by $\mathbf Q_k=\mathbf N_k^{-1}$ gives the *update form*

```math
\hat{\mathbf x}_k=\hat{\mathbf x}_{k-1}+\mathbf K_k(\mathbf y_k-\mathbf A_k\hat{\mathbf x}_{k-1}),\qquad \mathbf K_k=\mathbf Q_k\mathbf A_k^\top\mathbf R_k^{-1} . \tag{4.36}
```

New estimate = old estimate + **gain** times (observation minus prediction). To avoid the inversion of $\mathbf N_k$ we rewrite the gain. We start from an identity that is checked by multiplying out:

```math
\mathbf A^\top\mathbf R^{-1}(\mathbf A\mathbf Q_{k-1}\mathbf A^\top+\mathbf R)=(\mathbf A^\top\mathbf R^{-1}\mathbf A+\mathbf Q_{k-1}^{-1})\,\mathbf Q_{k-1}\mathbf A^\top=\mathbf Q_k^{-1}\mathbf Q_{k-1}\mathbf A^\top .
```

We multiply by $\mathbf Q_k$ from the left and by the inverse of the bracket from the right:

```math
\mathbf K_k=\mathbf Q_{k-1}\mathbf A_k^\top(\mathbf A_k\mathbf Q_{k-1}\mathbf A_k^\top+\mathbf R_k)^{-1}. \tag{4.37}
```

The matrix to be inverted now has the size of the *new observations*, not that of the unknowns. For the covariance we multiply $\mathbf Q_k^{-1}=\mathbf Q_{k-1}^{-1}+\mathbf A_k^\top\mathbf R_k^{-1}\mathbf A_k$ from the left by $\mathbf Q_k$ and from the right by $\mathbf Q_{k-1}$:

```math
\mathbf Q_{k-1}=\mathbf Q_k+\mathbf K_k\mathbf A_k\mathbf Q_{k-1}\quad\Rightarrow\quad \mathbf Q_k=(\mathbf I-\mathbf K_k\mathbf A_k)\,\mathbf Q_{k-1}. \tag{4.38}
```

If we insert (4.37), we have proved the *matrix inversion lemma*

```math
(\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}=\mathbf Q-\mathbf Q\mathbf A^\top(\mathbf A\mathbf Q\mathbf A^\top+\mathbf R)^{-1}\mathbf A\mathbf Q . \tag{4.39}
```

Equations (4.36) to (4.38) are the update of the Kalman filter. Only one thing is missing for the filter: the unknowns may change between two epochs. That is the subject of chapter 5.

We test it with the clock example, one comparison after the other. The start is "we know nothing": a very large covariance.

```python
x, Q = np.zeros(2), np.eye(2) * 1e8               # sigma 10 km and 10 km/min
for tk, yk in zip(t, y):
    a = np.array([[1.0, tk]])
    K = Q @ a.T / (a @ Q @ a.T + 1.0)
    x = x + (K * (yk - a @ x)).ravel()
    Q = Q - K @ a @ Q
    print(f"after t = {tk:.0f}: offset {x[0]:6.3f}, drift {x[1]:6.3f}, sigma {Q[0, 0]**0.5:.2f} and {Q[1, 1]**0.5:.2f}")
```

```text
after t = 0: offset  3.000, drift  0.000, sigma 1.00 and 10000.00
after t = 1: offset  3.000, drift  2.000, sigma 1.00 and 1.41
after t = 2: offset  3.167, drift  1.500, sigma 0.91 and 0.71
after t = 3: offset  2.700, drift  2.200, sigma 0.84 and 0.45
```

After the last comparison we have the result of section 4.4. After the first one, only the offset is determined.

## 4.13 Weights in practice: the elevation

Signals from satellites near the horizon are worse. The antenna receives them with less gain, reflections from the ground are strong, and errors of the model of the atmosphere are multiplied by the longer path. The path through a flat layer is $1/\sin E$ times the vertical one. This suggests

```math
\sigma(E)=\frac{\sigma}{\sin E}\qquad\text{or}\qquad \sigma(E)=\sqrt{a^2+\frac{b^2}{\sin^2E}} . \tag{4.40}
```

In the second formula one part of the error is independent of the elevation, the noise of the receiver, and the other one grows towards the horizon. With $a=b=\sigma$ it is $\sigma\sqrt{1+1/\sin^2E}$. The values relative to $\sigma$:

| elevation | 90° | 60° | 45° | 30° | 20° | 10° | 5° |
|---|---|---|---|---|---|---|---|
| $1/\sin E$ | 1.00 | 1.15 | 1.41 | 2.00 | 2.92 | 5.76 | 11.47 |
| $\sqrt{1+1/\sin^2E}$ | 1.41 | 1.53 | 1.73 | 2.24 | 3.09 | 5.84 | 11.52 |

![Standard deviation as a function of the elevation for the two models, and the weight](figures/ch04-weights.svg)

*Figure 4.3. The two models of (4.40), left as standard deviation relative to the zenith, right as weight relative to the zenith. At 10° a satellite has only 3 to 6 % of the weight of one at the zenith.*

A second source of information is the **signal strength**, the carrier-to-noise density ratio $C/N_0$ that the receiver records in the logarithmic unit dB-Hz ([chapter 6](06-signals.md)). The noise of a tracking loop falls with the amplitude of the signal ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 14), that is like $10^{-(C/N_0)/20}$. Six decibels less mean
twice the noise. A well-known model makes the variance proportional to $10^{-(C/N_0)/10}$ ([Hartinger and Brunner, 1999][hartinger-brunner-1999]). The software uses the same form as above; its constant of 50 dB-Hz is our choice:

```math
\sigma(C/N_0)=\sigma\sqrt{1+10^{\,(50-C/N_0)/10}} . \tag{4.41}
```

A third way is to look at the errors that a satellite has shown so far, for example in a combination of code and phase that contains nothing but the code error ([chapter 14](14-data-quality.md)). The weights then follow the data. This sounds attractive, but it is not always better: the weights
then depend on the same errors that they are supposed to judge.

**Code against phase.** The code has a noise of some decimetres, the phase of some millimetres. With $\sigma_P=0.3$ m and $\sigma_L=0.003$ m the weight ratio is $1:10\ 000$. The phase dominates everything that it can determine. The code is needed for what the phase cannot tell, the absolute distance ([chapter 6](06-signals.md)).

**Combinations.** If two observations with the same standard deviation are combined as $\alpha y_1+\beta y_2$, the standard deviation grows by $\sqrt{\alpha^2+\beta^2}$. For the combination that eliminates the ionosphere from two GPS frequencies this factor is 2.98 ([chapter 8](08-observation-equations.md)).

## 4.14 Finding wrong observations

**The global test.** The quantity $\Omega$ of (4.21) has a known distribution if the model is right ([Koch, 1999][koch-1999], chapter 4). If $\hat\sigma_0^2$ exceeds the limit that is exceeded in only 5 % (or 2.5 % on each side) of all cases by chance, something is wrong. The test does not tell what.

**The test of a single residual.** Under the assumption that the model is right, the residual $\hat v_i$ has the mean zero and the variance $(\mathbf Q_{\hat v})_{ii}$. The *standardised residual*

```math
w_i=\frac{\hat v_i}{\sqrt{(\mathbf Q_{\hat v})_{ii}}}=\frac{\hat v_i}{\sigma_i\sqrt{r_i}} \tag{4.42}
```

is a standard normal number (the second form holds for independent observations; $w_i$ is the usual symbol, not a weight). Absolute values above 3.29 occur by chance once in a thousand. This is the *w-test* ([Baarda, 1968][baarda-1968]). For independent observations it is the most powerful test against the hypothesis that just this one observation is wrong. Note the division by $\sqrt{r_i}$: a residual must not be compared with the standard deviation of the
observation, but with its own, which is smaller.

If the general level of the accuracy is unknown, one divides in addition by $\hat\sigma_0$. The result no longer has a normal distribution, because the suspicious residual is also contained in $\hat\sigma_0$; its largest possible value is $\sqrt{m-n}$. Its distribution is called *tau* ([Pope, 1976][pope-1976]). [Chapter 22](22-network-adjustment.md)
shows how the outlier is kept out of the variance factor.

**How large must an error be to be found?** An error $\nabla$ of observation $i$ shifts its residual by $r_i\nabla$ and hence $w_i$ by $\nabla\sqrt{r_i}/\sigma_i$. The test finds the error with a probability of 80 % if the shift is $\delta_0=3.29+0.84=4.13$: the limit plus the value that a normal variable exceeds with a
probability of 20 %. The **smallest detectable error** ([Baarda, 1968][baarda-1968]; [Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 24) is

```math
\nabla_i=\delta_0\,\frac{\sigma_i}{\sqrt{r_i}} . \tag{4.43}
```

Networks can be designed with this formula before anything is measured. For $r_i=0.5$ it is $5.8 \sigma_i$, for $r_i=0.04$ already $21 \sigma_i$. For $r_i=0$ the observation is not controlled at all. The effect of such an undetected error on the unknowns is $\mathbf Q_{\hat x}\mathbf A^\top\mathbf W\mathbf c_i\nabla_i$, where $\mathbf c_i$ is a column
of zeros with a one at position $i$. This is called *external reliability*.

![Probability that the test finds an error, as a function of its size, for several redundancy numbers](figures/ch04-power.svg)

*Figure 4.4. Probability that the w-test with the limit 3.29 finds an error, depending on its size. The less an observation is controlled (small redundancy number), the larger an error can be and stay unnoticed. The dots mark (4.43).*

**The procedure.** One wrong observation spoils the residuals of the others too, since it pulls the solution ([Ghilani, 2017][ghilani-2017], chapter 21). Therefore

1. adjust and compute all standardised residuals;
2. if the largest exceeds the limit, remove this observation, and only this one;
3. repeat from step 1 until none exceeds the limit or the redundancy is used up.

The misfit of a removed observation can be computed again from the solution that it no longer influences; it then shows its error nearly in full. The procedure works well for one outlier and usually for a few. It can fail: two errors of the same size can support each other, so that a good observation has the largest residual. With few observations it can even remove the good ones and keep the bad one. [Chapter 14](14-data-quality.md) shows such a case and a better search.

**What positioning programs do.** Epoch by epoch, with thousands of epochs, one simplifies. A common rule is

```math
\text{reject } i\quad\text{if}\quad \frac{\lvert\hat v_i\rvert}{\sigma_i}>k\quad\text{and}\quad\lvert\hat v_i\rvert>v_{\min}. \tag{4.44}
```

The residual is divided by the standard deviation of the observation instead of its own. This makes the test milder by the factor $\sqrt{r_i}$, which is acceptable because the accuracies are only roughly known anyway. The second condition, an absolute floor, prevents that good observations are lost because their standard
deviation was assumed too optimistically. For a single epoch of code observations typical values are $k=5$ and $v_{\min}=8$ m, for a filter with phases $k=4$ with 3 m for the code and 2 to 3 cm for the phase.

The example puts an error of 40 m on one of the eight pseudoranges.

```python
bad = pr.copy()
bad[2] += 40.0
use = np.arange(8)
while True:
    # linearised at the true position: dx is then the error of the solution
    d = sat[use] - truth
    r0 = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / r0[:, None], np.ones(use.size)])
    R = np.diag(sigma_p[use]**2)
    W = np.linalg.inv(R)
    omc = bad[use] - (r0 + clock)
    Q = np.linalg.inv(A.T @ W @ A)
    dx = Q @ A.T @ W @ omc
    v = omc - A @ dx
    w = v / np.sqrt(np.diag(R - A @ Q @ A.T))
    j = int(np.argmax(np.abs(w)))
    print(f"{use.size} satellites, variance factor {v @ W @ v / (use.size - 4):.1f}, position error {np.linalg.norm(dx[:3]):.1f} m")
    print("   standardised residuals", w.round(1))
    if abs(w[j]) < 3.29:
        break
    print(f"   satellite {use[j] + 1} is left out")
    use = np.delete(use, j)
```

```text
8 satellites, variance factor 246.9, position error 25.6 m
   standardised residuals [-12.7 -20.9  31.4 -13.5 -17.5   1.7  13.6   1.4]
   satellite 3 is left out
7 satellites, variance factor 0.5, position error 1.1 m
   standardised residuals [-1.  -0.   0.1  0.9 -1.2  0.8  0.4]
```

With one outlier several standardised residuals are far beyond the limit, and the largest one is that of the wrong observation. After its removal all are small.

**Robust alternatives.** Instead of squares one can minimise a function that grows more slowly for large residuals ([Koch, 1999][koch-1999]). The extreme case is the sum of absolute values; for one unknown its minimum is the *median*, the middle one of the sorted values. The median ignores even gross errors as long as fewer than half of the values
are wrong. It is used wherever a first value is needed before anything is checked, for example for the receiver clock.

## 4.15 Numbers in the computer

**Precision.** A computer number of the usual kind (64 bits) carries about 16 digits. A distance of $2.2\times10^7$ m is stored with steps of $4\times10^{-9}$ m, which is enough. Differences "observed minus computed" are small numbers and keep all their digits. This is another good reason for the linearised form (4.28).

**Condition.** The *condition number* of a matrix is the ratio of its largest to its smallest singular value. It tells by how much relative errors can grow when a system is solved; with $10^{8}$ eight of the 16 digits can be lost. Forming $\mathbf N=\mathbf A^\top\mathbf W\mathbf A$ squares the condition number. If this is a problem, one
decomposes $\mathbf W^{1/2}\mathbf A=\mathbf Q\mathbf R$ directly ($\mathbf Q$ with orthonormal columns, $\mathbf R$ triangular; these are the usual names of the *QR decomposition* and not the covariances of this book) and solves a triangular system. For the small and well-scaled systems of GNSS positioning the normal equations are sufficient.

**Units.** Bad conditions are often self-made. If the clock error is estimated in seconds, its column of $\mathbf A$ contains $c=3\times10^8$ next to elements of size 1. In metres the problem disappears:

```python
A_m = np.column_stack([-(sat / np.linalg.norm(sat, axis=1)[:, None]), np.ones(8)])
A_s = A_m * np.array([1, 1, 1, 299_792_458.0])
for name, a in (("clock in metres ", A_m), ("clock in seconds", A_s)):
    print(f"{name}: condition of A {np.linalg.cond(a):.1e}, of the normal matrix {np.linalg.cond(a.T @ a):.1e}")
```

```text
clock in metres : condition of A 5.4e+00, of the normal matrix 2.9e+01
clock in seconds: condition of A 1.3e+09, of the normal matrix 1.6e+18
```

**Solving.** One does not compute an inverse in order to solve a system; `solve` is faster and more accurate. Where the inverse is needed as covariance, it should be made symmetric, $\frac12(\mathbf Q+\mathbf Q^\top)$, because rounding errors destroy the symmetry little by little.

**Very large and very small weights.** A constraint with the standard deviation $10^{-9}$ m beside observations with 1 m, or an initial variance of $10^{20}$, costs digits. Choose values that are large or small enough in comparison with the problem, not larger.

## 4.16 Common mistakes

* **To take small residuals for a good position.** With few redundant observations the residuals are small whatever happens. With zero redundancy they are zero.
* **To believe the standard deviations.** They follow from the assumptions in $\mathbf R$. If errors are correlated in time or systematic, the real uncertainty is larger, often by a factor of 2 to 10.
* **To compare a residual with the standard deviation of the observation** and to forget that observations with small redundancy hide their errors.
* **To remove several observations at once.** After the removal of the worst one, the others are often perfectly fine.
* **To forget correlations** after differencing.
* **To repair a singular system** by adding a small number to the diagonal without knowing why it was singular. This adds pseudo-observations that say that all unknowns are zero.
* **To use weights $1/\sigma$ instead of $1/\sigma^2$.**

## Summary

* Least squares minimises the weighted sum of the squares of the residuals. The solution is $\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf y$ (4.7), a projection of the observations onto what the model can produce.
* The right weight is the inverse of the covariance matrix of the observations. Then the estimate has the smallest variance of all linear unbiased ones, and it is the most probable value for normally distributed errors.
* The covariance of the result is $\mathbf Q_{\hat x}=(\mathbf A^\top\mathbf R^{-1}\mathbf A)^{-1}$ (4.14), that of the residuals $\mathbf R-\mathbf A\mathbf Q_{\hat x}\mathbf A^\top$ (4.16).
* The redundancy number $r_i$ tells which part of an error becomes visible in its own residual. All together add up to $m-n$.
* The variance factor $\hat\sigma_0^2=\hat{\mathbf v}^\top\mathbf W\hat{\mathbf v}/(m-n)$ is expected to be 1. It does not notice errors that are common to many observations.
* Nonlinear models are linearised at an approximate value and solved by iteration. With satellites far away this converges within a few steps.
* A missing datum makes the normal matrix singular. It is supplied by fixing unknowns, by constraints or by pseudo-observations.
* Unknowns that are not wanted can be eliminated. Eliminating the clock of an epoch and forming differences with their correlations are the same.
* New observations can be added one after the other with the gain matrix, (4.36) to (4.38).
* An error is detectable if it exceeds about $4.1 \sigma_i/\sqrt{r_i}$. Outliers are removed one at a time.

## Exercises

**4.1** A distance is measured with a tape as 50.02 m ($\sigma=2$ cm) and with a laser as 50.005 m ($\sigma=3$ mm). Compute the weighted mean and its standard deviation. What does the tape contribute?

**4.2** In the clock example a fifth comparison at $t=4$ min gives 11 m. Compute offset, drift, residuals and redundancy numbers by hand.

**4.3** Show that for $m$ observations of one quantity with equal weights every redundancy number is $1-1/m$. How large must an error be in units of $\sigma$ to be found with 80 % probability if $m=2,\ 5,\ 20$? Why is the case $m=2$ special?

**4.4** Prove that $\hat{\mathbf x}$ and $\hat{\mathbf v}$ are uncorrelated if $\mathbf W=\mathbf R^{-1}$. Does it also hold for other weights?

**4.5** Three heights are connected by the differences $y_1=h_2-h_1=1.003$ m, $y_2=h_3-h_2=2.004$ m, $y_3=h_3-h_1=3.001$ m, all with the same accuracy. Compute the heights (a) with $h_1=0$, (b) with $h_1+h_2+h_3=0$. Compare the residuals and the variances of the heights in both cases.

**4.6** Derive (4.26) from the sum of all elements of the covariance matrix. Then find the number of seconds that a receiver has to observe until the mean of an error with $\sigma=0.5$ m and a correlation time of 60 s is accurate to 5 cm.

**4.7** Prove the matrix inversion lemma (4.39) by multiplying the right side by $\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A$.

**4.8** (computer) Extend the positioning example: draw 2000 sets of random errors, estimate the position each time with the weights $1/\sigma_i^2$ and with equal weights, and compare the real scatter of both with the formal standard deviations and with (4.13). What changes if all pseudoranges share an additional error of 3 m? And if this additional error is $3\ \text{m}/\sin E$?

## Where this is used

* `positioning/spp.py`: iterated weighted least squares per epoch with (4.28), the solution of the normal equations in `_lsq`. The iteration ends when the position changes by less than 0.1 mm. The standard deviation of a code observation is $0.5\ \text{m}/\max(\sin E,0.1)$ times the factor of the combination and a factor per constellation. Outliers are removed one at a time with (4.44), $k=5$ and
  $v_{\min}=8$ m. The covariance is scaled with $\max(\hat\sigma_0^2,1)$. The residual is divided by $\sigma_i$, not by its own standard deviation.
* `positioning/weighting.py`: `elevation_scale` is $\sqrt{1+1/\sin^2E}$, used by all filters; the options `"signal"`, `"snr"` (4.41) and `"adaptive"` of `CodeWeights` refine the weights of the codes.
* `positioning/ppp.py`, `ppp_uc.py`, `relative.py`: the update form of section 4.12; the median as first value of the receiver clock.
* `positioning/adjustment.py`: datum, variance factor and tests ([chapter 22](22-network-adjustment.md)). As in `spp.py`, covariances are scaled only upwards.
* Time correlations are not modelled inside the engines. The standard deviations of positions are therefore too small in general. For static PPP `positioning/realistic.py` adds the two terms of section 4.8 afterwards (`solution.realistic_sigma()`); the position does not change.

## Further reading

* [Koch (1999)][koch-1999], the complete theory of parameter estimation and hypothesis testing in linear models.
* [Ghilani (2017)][ghilani-2017], a detailed textbook of adjustment computations with many worked examples from surveying.
* [Baarda (1968)][baarda-1968], the original work on testing and reliability in geodetic networks.
* [Pope (1976)][pope-1976], the statistics of residuals when the variance factor is estimated from the same data.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017], handbook with chapters on the estimation methods of GNSS.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[hartinger-brunner-1999]: appendix-e-bibliography.md#hartinger-brunner-1999
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[pope-1976]: appendix-e-bibliography.md#pope-1976
[schon-brunner-2008]: appendix-e-bibliography.md#schon-brunner-2008
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
