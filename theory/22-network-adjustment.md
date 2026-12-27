# 22. Adjustment of networks

A baseline gives the vector between two points with an accuracy of some millimetres. How do we get coordinates of many points from many baselines, how do we find a wrong one, and how accurate are the coordinates really? This chapter applies the least squares of [chapter 4](04-least-squares.md) to the results
of [chapter 18](18-baselines.md), and it uses the search for outliers of [chapter 14](14-data-quality.md). Coordinates are Earth-centred ([chapter 3](03-coordinates.md)); where east, north and up are needed, the vectors are rotated.

## 22.1 Why one baseline is not enough

A surveyor sets up an antenna on a tripod, measures its height above the mark as 1.532 m and writes 1.482 m. The observations of the whole session are perfect. The ambiguities are fixed, the residuals are small, the computed standard deviation of the height is 3 mm. And the height of the point is wrong by 5 cm.

No analysis of this baseline can reveal the mistake, because an antenna that stands 5 cm lower is a perfectly possible antenna. The same is true for an antenna that was not centred above the mark, for a wrong antenna type, and for coordinates of the base station that belong to another reference frame. What reveals the mistake is a second, *independent* way to the same point: another baseline from another station, or a
second session with a new set-up. Then the two results disagree, and we know that something is wrong. With a third way we know *what* is wrong.

A **network** is a set of points that are connected by more baselines than necessary. As in chapter 4 there are two gains: the coordinates become more accurate, and errors become visible. In practice the second one is more important.

## 22.2 The observation equations

Let $\mathbf x_i$ be the coordinates of station $i$, a vector with three elements. The baseline from $i$ to $j$ is an observation of the difference ([Ghilani, 2017][ghilani-2017], chapter 17),

```math
\mathbf y_{ij}=\mathbf x_j-\mathbf x_i+\mathbf e_{ij},\qquad \mathrm{Cov}(\mathbf e_{ij})=\mathbf R_{ij}, \tag{22.1}
```

where $\mathbf R_{ij}$ is the $3\times3$ covariance matrix that came with the baseline. The equations are linear. No iteration is necessary, and approximate coordinates are needed only to keep the numbers small.

**A triangle by hand.** Station A is known, B and C are wanted. All three baselines have been observed. We look at one component only, say east, and give all baselines the same variance $\sigma^2$. In metres, with A at zero:

```math
y_{AB}=8000.003,\qquad y_{AC}=2999.998,\qquad y_{BC}=-5000.011 .
```

The unknowns are $x_B$ and $x_C$. Each row of the design matrix belongs to a baseline, with $-1$ for its start and $+1$ for its end. The column of A is missing, because A is known:

```math
\begin{pmatrix}y_{AB}\\y_{AC}\\y_{BC}\end{pmatrix}=\begin{pmatrix}1&0\\0&1\\-1&1\end{pmatrix}\begin{pmatrix}x_B\\x_C\end{pmatrix}+\mathbf e,\qquad
\mathbf N=\mathbf A^\top\mathbf A=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad \mathbf N^{-1}=\frac13\begin{pmatrix}2&1\\1&2\end{pmatrix}. \tag{22.2}
```

The right side is $\mathbf b=(y_{AB}-y_{BC},\ y_{AC}+y_{BC})=(13000.014,\ -2000.013)$. The solution is $x_B=\frac13(2\cdot13000.014-2000.013)=8000.005$ and $x_C=\frac13(13000.014-2\cdot2000.013)=2999.996$.

Look at the residuals $\hat v=y-\hat y$: $-2$ mm for AB, $+2$ mm for AC and $-2$ mm for BC. This has a simple interpretation. The way A, B, C, A must lead back to the start. The observed vectors do not:

```math
w=y_{AB}+y_{BC}-y_{AC}=8000.003-5000.011-2999.998=-0.006\ \mathrm m .
```

This is the **misclosure** of the loop. The adjustment has divided it into three equal parts, because the baselines were equally accurate.

The variances: before the third baseline was added, $\sigma_{x_B}^2=\sigma^2$. Now it is $\frac23\sigma^2$, 18 % less in standard deviation. The redundancy numbers (4.17) are $1-\frac23=\frac13$ for each baseline, with the sum 1. One observation more than necessary, one degree of freedom.

**The general rule.** With three components per station and arbitrary covariances nothing changes except that numbers become $3\times3$ blocks. With the weight $\mathbf W_{ij}=\mathbf R_{ij}^{-1}$ the baseline from $i$ to $j$ contributes to the normal equations

```math
\begin{aligned}
&+\mathbf W_{ij}\ \text{to the blocks}\ (i,i)\ \text{and}\ (j,j),\qquad -\mathbf W_{ij}\ \text{to the blocks}\ (i,j)\ \text{and}\ (j,i),\\
&-\mathbf W_{ij}\mathbf y_{ij}\ \text{to}\ \mathbf b_i,\qquad +\mathbf W_{ij}\mathbf y_{ij}\ \text{to}\ \mathbf b_j .
\end{aligned} \tag{22.3}
```

The normal matrix is the sum of these contributions. The blocks of known stations are deleted, after their coordinates were subtracted from the observations.

## 22.3 Loops

Before any adjustment one can look at the loops ([Ghilani, 2017][ghilani-2017], chapter 17). For three baselines that form a triangle

```math
\mathbf w=\mathbf y_{ab}+\mathbf y_{bc}+\mathbf y_{ca},\qquad \mathrm{Cov}(\mathbf w)=\mathbf R_{ab}+\mathbf R_{bc}+\mathbf R_{ca}, \tag{22.4}
```

where a baseline that was observed in the other direction enters with the opposite sign. The covariance is valid for independent baselines. A misclosure of 5 cm in a network of 5 mm baselines tells that one of three is wrong; a second loop that shares one side with the first tells which.

How many independent loops are there? A network with $n$ stations is just connected by $n-1$ baselines, a *tree*. Every further baseline closes one loop. With $b$ baselines there are $b-(n-1)$ independent loops, and as many redundant vectors. The adjustment uses all this information at once and with the right weights. Loops are a tool for looking.

**A loop that means nothing.** If three receivers observe at the same time and the three baselines are computed from the same observations, their loop closes almost perfectly, however wrong the antenna heights are. The antenna height of B enters $\mathbf y_{ab}$ with plus and $\mathbf y_{bc}$ with minus and cancels in the sum. Section 22.5 comes back to this.

## 22.4 The datum

**The defect.** Baselines determine the shape of the network but not its place. If all stations are shifted by the same vector, no difference changes. The normal matrix of *all* stations therefore has a rank defect of 3 (section 4.10). In contrast to levelling or to networks of distances there is no more freedom, because the vectors contain orientation and scale.

**Fixed stations.** One station with known coordinates removes the defect. The residuals, the shape and the test of the baselines do not depend on which station is chosen. An error of the fixed coordinates shifts the whole network by the same amount and is *invisible*. (It also makes the baselines themselves slightly wrong, chapter 18.)

**Two and more fixed stations** are more than the minimum. Now their known difference is an additional condition. Suppose A and D are fixed, B and C lie between them, connected by three equally accurate baselines A-B, B-C, C-D, and the given coordinate of D is wrong by $\delta$. The observed way from A to D differs from the given one by $\delta$. The adjustment distributes the difference like a misclosure:
$\delta/3$ to each baseline. B is wrong by $\delta/3$ and C by $2\delta/3$. The error is stretched over the network, and every baseline gets a residual of $\delta/3$ for which it is not responsible. The test of the residuals points to baselines, not to the fixed station.

So first adjust with *one* fixed station. Then compare the other known stations with their given coordinates. If they agree within their uncertainties, fix them all.

**Free network.** Sometimes no station deserves to be preferred, for example if one only wants to know whether a structure has deformed. Then we demand that the *mean* of all corrections is zero: the centre of the approximate coordinates $\mathbf x_0$ remains where it is. For $n$ stations and one component this is the condition $\mathbf G \Delta\mathbf x=0$ with $\mathbf G=(1,1,\dots,1)/\sqrt n$. For three components $\mathbf G$ consists of three such rows,

```math
\mathbf G=\frac{1}{\sqrt n}\,(\mathbf I_3\ \ \mathbf I_3\ \cdots\ \mathbf I_3),\qquad \mathbf G\mathbf G^\top=\mathbf I_3,\qquad \mathbf N\mathbf G^\top=\mathbf 0 . \tag{22.5}
```

The last equation says that a common shift changes nothing. These conditions are called **inner constraints** ([Koch, 1999][koch-1999]). How do we solve the singular system with them? We add the constraint as a pseudo-observation with an arbitrary weight $s>0$, which makes the matrix regular, $\mathbf N+s \mathbf G^\top\mathbf G$. Let $\mathbf Q$ be the matrix with the two properties $\mathbf N\mathbf Q=\mathbf I-\mathbf G^\top\mathbf G$ and $\mathbf G\mathbf Q=\mathbf 0$. Then

```math
(\mathbf N+s\,\mathbf G^\top\mathbf G)\Bigl(\mathbf Q+\frac1s\,\mathbf G^\top\mathbf G\Bigr)=\underbrace{\mathbf N\mathbf Q}_{\mathbf I-\mathbf G^\top\mathbf G}+\underbrace{\tfrac1s\,\mathbf N\mathbf G^\top\mathbf G}_{\mathbf 0}+\underbrace{s\,\mathbf G^\top\mathbf G\mathbf Q}_{\mathbf 0}+\mathbf G^\top\mathbf G\mathbf G^\top\mathbf G=\mathbf I ,
```

and therefore

```math
\mathbf Q=(\mathbf N+s\,\mathbf G^\top\mathbf G)^{-1}-\frac1s\,\mathbf G^\top\mathbf G,\qquad \Delta\hat{\mathbf x}=\mathbf Q\,\mathbf b . \tag{22.6}
```

$\mathbf Q$ does not depend on $s$. The solution fulfils $\mathbf G\Delta\hat{\mathbf x}=\mathbf 0$ because $\mathbf G\mathbf Q=\mathbf 0$. (In mathematics $\mathbf Q$ is the *pseudo-inverse* of $\mathbf N$.) For the arithmetic one chooses $s$ of the size of the elements of $\mathbf N$.

**Why this choice is special.** Let $\mathbf x'$ be the solution with any other minimal datum, e.g. one fixed station, with the covariance $\mathbf Q'$. It has the same shape and differs only by a shift. Subtracting the mean gives the free solution: $\Delta\hat{\mathbf x}=\mathbf P \Delta\mathbf x'$ with $\mathbf P=\mathbf I-\mathbf G^\top\mathbf G$. The sum of all its variances is

```math
\mathrm{tr}(\mathbf P\mathbf Q'\mathbf P)=\mathrm{tr}(\mathbf Q'\mathbf P)=\mathrm{tr}(\mathbf Q')-\mathrm{tr}(\mathbf G\mathbf Q'\mathbf G^\top)\ \le\ \mathrm{tr}(\mathbf Q') , \tag{22.7}
```

since the subtracted matrix is a covariance (of the mean) and has no negative diagonal elements. The inner constraints give the smallest variances on average. This does not mean that the network has become better. Uncertainties of coordinates always refer to a datum: with a fixed station A they are the uncertainties *relative to A*, in a free network those *relative to the centre*. Quantities that do not depend on the datum, such as the
difference of two stations, have the same variance in both.

![Error ellipses of the same simulated network with a fixed station and as a free network](figures/ch22-datum.svg)

*Figure 22.1. The same simulated network with 95 % error ellipses (enlarged), left with station A held fixed, right as a free network. The ellipses depend on the datum: left they grow with the distance from A, right they are smallest near the centre.*

## 22.5 How many baselines are independent?

Four receivers observe at the same time. From their data one can compute six baselines. Is that a network with $6-3=3$ redundant vectors?

No. Think of the position that each receiver would get from its own observations. Its error $\mathbf e_i$ is the noise and multipath of station $i$ (errors that are common to all, like those of the satellite clocks, cancel in the differences). Each baseline is the difference of two of them, $\mathbf y_{ij}-(\mathbf x_j-\mathbf x_i)=\mathbf e_j-\mathbf e_i$. Three baselines from A determine all $\mathbf e_i-\mathbf e_A$, and every other baseline is a combination of
these: $\mathbf y_{BC}=\mathbf y_{AC}-\mathbf y_{AB}$, *exactly*. The additional baselines contain nothing new.

**With $n$ stations in one session there are $n-1$ independent baselines ([Ghilani, 2017][ghilani-2017], chapter 17).** The number of all pairs, $n(n-1)/2$, is much larger.

What happens if all are used as if they were independent? Take one component, let every baseline have the variance $q$, and fix one station. By (22.3) the normal matrix for the $n-1$ others has $(n-1)/q$ on the diagonal and $-1/q$ beside it, $\mathbf N=\frac1q(n\mathbf I-\mathbf J)$, where $\mathbf J$ is full of ones. Its inverse is $\frac qn(\mathbf I+\mathbf J)$, as one checks with $\mathbf J\mathbf J=(n-1)\mathbf J$. The computed variance of a coordinate is

```math
\frac{2q}{n}\qquad\text{instead of the true value}\quad q . \tag{22.8}
```

With six stations the standard deviations are too small by $\sqrt3$. Worse: all loops close, the residuals are zero, and the variance factor is zero with a proud redundancy. The network looks perfect *because* nothing is controlled. An antenna height that is wrong in this session remains undetected.

**The remaining correlation.** Even the $n-1$ baselines of a tree are not independent of each other, since they share stations. If $\sigma_e^2$ is the variance of one station,

```math
\mathrm{Cov}(y_{AB},\,y_{AC})=\sigma_e^2=\tfrac12\,\mathrm{Var}(y_{AB}),\qquad \mathrm{Cov}(y_{AB},\,y_{BC})=-\sigma_e^2 . \tag{22.9}
```

Baselines that start at the same station are correlated by $+50$ %, consecutive ones by $-50$ %. The complete covariance of double differences shows the same. Let $\mathbf D_r$ form the differences between $n$ stations and $\mathbf D_s$ those between $m$ satellites, both like $\mathbf D$ in (4.25). If all undifferenced observations are independent with the variance $\sigma^2$, the double differences, ordered by baseline and within it by satellite, have the covariance

```math
\sigma^2\,(\mathbf D_r\mathbf D_r^\top)\otimes(\mathbf D_s\mathbf D_s^\top),\qquad
\mathbf D_r\mathbf D_r^\top=\begin{pmatrix}2&1&1\\1&2&1\\1&1&2\end{pmatrix}\ \text{for four stations}. \tag{22.10}
```

The sign $\otimes$ (Kronecker product) means that every element of the first matrix is multiplied by the whole second matrix. A program that computes baseline by baseline uses only the diagonal blocks $2\sigma^2\mathbf D_s\mathbf D_s^\top$. The blocks beside them, $\sigma^2\mathbf D_s\mathbf D_s^\top$, are the lost correlations between the baselines. Programs that process all stations of a session in one adjustment do not have this problem.

**What to do with finished baselines?**

* Use per session only $n-1$ baselines that form a tree.
* Choose *another* tree in every session. Then each station is reached in different ways, and the sessions control each other.
* Set the antennas up anew between the sessions, with a new height. An antenna that remains standing repeats its error in all sessions, and no adjustment will see it.

The neglected correlations within the trees make the estimate slightly less accurate than possible and its covariance slightly wrong. Compared with the errors of the next section this is harmless.

```python
import numpy as np

n, q = 6, 1.0
pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
rng = np.random.default_rng(22)


def design(edges, n):
    A = np.zeros((len(edges), n))
    for k, (i, j) in enumerate(edges):
        A[k, i], A[k, j] = -1.0, 1.0
    return A


tree = design([(0, j) for j in range(1, n)], n)[:, 1:]      # station 0 is fixed
full = design(pairs, n)[:, 1:]
print("computed sigma of a coordinate, tree     :", np.sqrt(np.linalg.inv(tree.T @ tree)[0, 0] * q).round(3))
print("computed sigma of a coordinate, all pairs:", np.sqrt(np.linalg.inv(full.T @ full)[0, 0] * q).round(3))

errors, factors = [], []
for _ in range(2000):
    e = np.sqrt(q / 2) * rng.normal(size=n)                 # error of every station, once per session
    y = design(pairs, n) @ e
    x = np.linalg.lstsq(full, y, rcond=None)[0]
    errors.append(x[0])
    factors.append(np.sum((y - full @ x)**2) / q / (len(pairs) - (n - 1)))
print("real sigma with all pairs                :", np.std(errors).round(3))
print("variance factor with all pairs           :", f"{np.mean(factors):.3f}")
```

```text
computed sigma of a coordinate, tree     : 1.0
computed sigma of a coordinate, all pairs: 0.577
real sigma with all pairs                : 0.985
variance factor with all pairs           : 0.000
```

## 22.6 The variance factor tells the truth about the baselines

The covariance matrix that a baseline program delivers follows from the noise that it assumes and from the number of observations. It takes the errors of all epochs as independent. The real errors, reflections and the remaining atmosphere, last for minutes to hours. We have calculated in section 4.8 what this means: standard deviations that are too small by a factor of several.

Within one baseline nobody notices. In a network with independent sessions the baselines contradict each other by their *real* errors. The variance factor

```math
\hat\sigma_0^2=\frac{\sum\hat{\mathbf v}_{ij}^\top\mathbf R_{ij}^{-1}\hat{\mathbf v}_{ij}}{f},\qquad f=3\,(b-n+n_{\text{fixed}})\quad(\text{free network: }f=3\,(b-n+1)) \tag{22.11}
```

compares the contradictions with the promised accuracy. A value of 9 means: the errors are three times larger than stated. If this is true for all baselines in the same way, the coordinates remain right, and their covariance has to be multiplied by $\hat\sigma_0^2$, as in (4.23). A value below 1 is no licence to make the uncertainties smaller: in a small network it often happens by chance, as we shall see now.

**Is it significantly different from 1?** If the stated covariances were right, $f\hat\sigma_0^2$ would follow the chi-square distribution with $f$ degrees of freedom. Its quantiles are found in tables. For a program there is a good approximation ([Wilson and Hilferty, 1931][wilson-hilferty-1931]). Where does it come from? $X=\chi_f^2/f$ has the mean 1 and the variance $2/f$, and its distribution is skew. A power $X^h$ can be made nearly symmetric. Expanding $X^h$ around 1 to the
second order gives

```math
E(X^h)\approx1+\frac{h(h-1)}{2}\cdot\frac2f,\qquad \mathrm{Var}(X^h)\approx h^2\cdot\frac2f . \tag{22.12}
```

The third central moment of $X$ is $8/f^2$. To leading order that of $X^h$ is $h^3\cdot\frac{8}{f^2}+3h^3(h-1)\bigl(\frac2f\bigr)^2=\frac{4h^3}{f^2}(3h-1)$. It vanishes for $h=\frac13$. So the *cube root* of $X$ is nearly normally distributed, with the mean $1-\frac{2}{9f}$ and the variance $\frac{2}{9f}$. The quantile that belongs to the value $u$ of a standard normal variable is

```math
\chi_f^2\approx f\left(1-\frac{2}{9f}+u\sqrt{\frac{2}{9f}}\right)^3 . \tag{22.13}
```

With $u=\pm1.96$ this gives the limits between which 95 % of all variance factors lie by chance:

```python
def chi2_factor(u, f):
    c = 2 / (9 * f)
    return max(1 - c + u * np.sqrt(c), 0)**3


rng = np.random.default_rng(0)
print("  f   limits (22.13)    simulated")
for f in (3, 9, 24, 75):
    s = np.sort(rng.chisquare(f, 400_000) / f)
    print(f"{f:3d}   {chi2_factor(-1.96, f):.2f} to {chi2_factor(1.96, f):.2f}    {s[10_000]:.2f} to {s[390_000]:.2f}")
```

```text
  f   limits (22.13)    simulated
  3   0.06 to 3.11    0.07 to 3.12
  9   0.30 to 2.11    0.30 to 2.12
 24   0.52 to 1.64    0.52 to 1.64
 75   0.71 to 1.34    0.71 to 1.34
```

With three degrees of freedom any value between 0.07 and 3.1 is normal. A small network does not know its own accuracy.

**What the variance factor does not see:** an error that is the same in all baselines of a station (the antenna that remained standing), an error of the datum, and an error in proportion to the length (scale), because it changes the size of all triangles without opening them.

## 22.7 Errors that grow with the length

Some errors do not depend on the distance (centring, antenna height, multipath). Others grow with it: remaining troposphere and ionosphere, errors of the orbits. A common description is ([Ghilani, 2017][ghilani-2017])

```math
\sigma^2=a^2+(b\,L)^2, \tag{22.14}
```

with $a$ in millimetres and $b$ in millimetres per kilometre (1 mm/km is $10^{-6}$ or 1 ppm). If a network has baselines of 1 km and 100 km, one variance factor for all is not right: the long ones may be five times worse than stated, the short ones not at all. The weights between them are then wrong. The remedy is to add (22.14) to the covariance matrix of each baseline *before* the adjustment,

```math
\mathbf R_{ij}\ \leftarrow\ \mathbf R_{ij}+\bigl(a^2+b^2L_{ij}^2\bigr)\,\mathbf I , \tag{22.15}
```

and to choose $a$ and $b$ such that the variance factor becomes about 1 for the short and for the long baselines. In the horizontal components $b\approx10^{-7}$ (0.1 mm/km) is a cautious value for sessions of hours; with precise orbits [Eckl et al. (2001)][eckl-2001] found practically no dependence on the distance between 25 and 300 km.

## 22.8 The search for wrong baselines

The rules are those of section 4.14, with three additions.

**Redundancy of a baseline.** A baseline has three components. The share of it that is controlled by the others is

```math
r_{ij}=\tfrac13\,\mathrm{tr}\bigl(\mathbf Q_{\hat v}\,\mathbf R_{ij}^{-1}\bigr),\qquad \mathbf Q_{\hat v}=\mathbf R_{ij}-\mathbf Q_{\hat y},\qquad \mathbf Q_{\hat y}=\mathbf Q_{ii}+\mathbf Q_{jj}-\mathbf Q_{ij}-\mathbf Q_{ji} . \tag{22.16}
```

$\mathbf Q_{\hat y}$ is the covariance of the adjusted vector, formed from the blocks of the covariance of the coordinates. A baseline that is the only connection to a station has $r=0$. Its residual is zero, and an error of it goes completely into the coordinates of the station. The sum of all $3r_{ij}$ is $f$.

**The standardised residual.** A misplaced or tilted antenna shows itself in east, north or up. The residual is therefore rotated into these directions, $\hat{\mathbf v}'=\mathbf E\hat{\mathbf v}$ and $\mathbf Q_{\hat v'}=\mathbf E\mathbf Q_{\hat v}\mathbf E^\top$ with the rotation matrix $\mathbf E$ of chapter 3, and every component is divided by its standard deviation ([Baarda, 1968][baarda-1968]):

```math
t_c=\frac{\hat v'_c}{\sqrt{(\mathbf Q_{\hat v'})_{cc}}},\qquad c=\text{east, north, up} . \tag{22.17}
```

The largest of the three values is the test value of the baseline.

**The unknown level.** We know already that the stated accuracies are too good by a factor. So $t_c$ has to be divided by $\hat\sigma_0$ ([Pope, 1976][pope-1976]). But if there is an outlier, it has increased $\hat\sigma_0$ itself, and hides behind it. A better comparison uses the variance factor that the *other* observations would give. It can be computed without a new adjustment. In units in which all errors have the variance 1 and are independent (section 4.7) the residual vector lies in a space with $f$ dimensions, and its
squared length is $\Omega=f\hat\sigma_0^2$. The value $t_c$ is a linear function of the residuals with the variance 1. That is, it is the coordinate of the residual vector along *one* direction of this space. The other $f-1$ coordinates are independent of it, and the sum of their squares is $\Omega-t_c^2$. The right quantity is therefore

```math
T_c=\frac{t_c}{\sqrt{(\Omega-t_c^2)/(f-1)}} . \tag{22.18}
```

If there is no outlier, $T_c$ is a standard normal number divided by the root of an independent mean square with $f-1$ degrees of freedom. This is the definition of **Student's distribution**. For independent observations $\Omega-t_c^2$ is exactly the weighted sum of squares of the adjustment without this observation (exercise 22.6).

Student's distribution has heavier tails than the normal one. With 8 degrees of freedom the value that is exceeded once in a thousand cases is 5.04 instead of 3.29. To work with one limit we translate $T$ into the normal value $u$ that is as improbable. The density of Student's distribution with $\nu$ degrees of freedom is proportional to $(1+T^2/\nu)^{-(\nu+1)/2}$. Comparing it with $e^{-u^2/2}$ suggests $u^2\approx\nu\ln(1+T^2/\nu)$ for large $\nu$. With a small correction the approximation is good to about one percent, and to two percent for $\nu=3$ ([Wallace, 1959][wallace-1959]; [Brophy, 1987][brophy-1987]):

```math
u=\frac{8\nu+1}{8\nu+3}\,\sqrt{\nu\,\ln\!\left(1+\frac{T^2}{\nu}\right)} . \tag{22.19}
```

**The search.** Compute $u$ for all components of all baselines. If the largest exceeds the limit (3.29, once in a thousand), and if the network stays connected without this baseline, leave the baseline out and adjust again. With many values the chance for a false alarm grows: for 100 tested components it is about $100/1000=10$ %. An outlier is a *suspicion*. Before a baseline is thrown away, one looks for the reason in the field book: the antenna height, the
name of the point, the number of epochs, the ambiguities.

**Its limits:**

* *Two ways to a point.* If a station is connected by two equally accurate baselines and one is wrong, both get the same residual with opposite signs. The test sees that something is wrong but not which. With three baselines it can decide. The redundancy number of 0.5 is therefore not a good value, only an acceptable one.
* *Masking.* Two wrong baselines can hide each other, as the slips in section 14.7. If a station has a wrong antenna height in one session and three baselines of this session lead to it, all three are consistently wrong and may defeat the right ones.
* *Small redundancy.* With $f\le3$ no reliable decision is possible at all.
* *The smallest detectable error* (4.43) for a baseline component with the real standard deviation $\hat\sigma_0\sigma$ is about $4.1 \hat\sigma_0\sigma/\sqrt r$ ([Baarda, 1968][baarda-1968]). With $\hat\sigma_0\sigma=5$ mm and $r=0.5$ this is 29 mm. Smaller errors stay in the network, and we should not claim otherwise.

## 22.9 Error ellipses

The standard deviations of east and north do not tell the whole story, because the errors of both are correlated ([Ghilani, 2017][ghilani-2017], chapter 19). In which direction is a point known worst? Take the unit vector with the azimuth $\alpha$, $(\sin\alpha,\cos\alpha)$ in (east, north). The variance in this direction is

```math
\begin{aligned}
\sigma^2(\alpha)&=\sigma_e^2\sin^2\alpha+\sigma_n^2\cos^2\alpha+2\sigma_{en}\sin\alpha\cos\alpha\\
&=\frac{\sigma_e^2+\sigma_n^2}{2}+\frac{\sigma_n^2-\sigma_e^2}{2}\cos2\alpha+\sigma_{en}\sin2\alpha .
\end{aligned} \tag{22.20}
```

The last two terms are a cosine with the amplitude $h=\sqrt{\frac14(\sigma_n^2-\sigma_e^2)^2+\sigma_{en}^2}$. The largest and smallest variance are

```math
\sigma_{\max,\min}^2=\frac{\sigma_e^2+\sigma_n^2}{2}\pm h,\qquad \tan2\alpha_{\max}=\frac{2\sigma_{en}}{\sigma_n^2-\sigma_e^2} . \tag{22.21}
```

(The quadrant of $2\alpha$ follows from the signs of numerator and denominator.) The two directions are perpendicular. $\sigma_{\max}^2$ and $\sigma_{\min}^2$ are the *eigenvalues* of the covariance matrix $\mathbf C$ of east and north, and the directions are its eigenvectors. Along these axes the errors are uncorrelated.

**What the ellipse contains.** Let $p$ and $q$ be the errors along the two axes. For normal distributions the density depends only on $p^2/\sigma_{\max}^2+q^2/\sigma_{\min}^2$. Lines of equal density are ellipses with the half-axes $k\sigma_{\max}$ and $k\sigma_{\min}$. The probability to be inside is found by scaling both axes to variance 1 and integrating in polar coordinates:

```math
\Pr(k)=\int_0^{2\pi}\!\!\int_0^k\frac{1}{2\pi}\,e^{-r^2/2}\,r\,dr\,d\theta=1-e^{-k^2/2},\qquad k=\sqrt{-2\ln(1-\Pr)} . \tag{22.22}
```

| | $k$ | probability |
|---|---|---|
| standard ellipse | 1 | 39 % |
| | 2 | 86 % |
| 95 % ellipse | 2.45 | 95 % |
| | 3 | 99 % |

![Simulated errors of a point with the standard ellipse and the 95 % ellipse](figures/ch22-ellipse.svg)

*Figure 22.2. 1000 simulated errors of a point with $\sigma_e=3$ mm, $\sigma_n=5$ mm and a correlation of 0.6. The standard ellipse contains 39 % of them, the large one 95 %. Dashed: major axis.*

The standard ellipse contains only 39 % of the errors, not the 68 % that one knows from a single quantity. The reason: both coordinates have to be good at the same time. Whoever compares accuracies must know which ellipse is meant.

**With an estimated variance factor.** So far the covariance was supposed to be known. In fact we have scaled it with $\hat\sigma_0^2$, which is uncertain itself if the redundancy $f$ is small. If the factor came out too small by chance, the ellipse is too small as well. We take this into account by averaging the probability to be *outside* over all values that $\hat\sigma_0^2$ can have. Let $\sigma_0^2$ be the true factor. The half-axes that we draw are $k\hat\sigma_0$ instead of $k\sigma_0$ times the unscaled standard deviations, so by (22.22) the probability to be outside is $e^{-k^2\hat\sigma_0^2/(2\sigma_0^2)}$ for a given $\hat\sigma_0^2$. (The errors of the coordinates do not depend on $\hat\sigma_0^2$, because adjusted values and residuals are uncorrelated.) And $X=f\hat\sigma_0^2/\sigma_0^2$ follows the chi-square distribution with $f$ degrees of freedom (section 22.6).

We need the mean of $e^{tX}$ for a number $t<0$. For the square of a single standard normal variable $z$ it is

```math
E\bigl(e^{tz^2}\bigr)=\int_{-\infty}^{\infty}\frac{1}{\sqrt{2\pi}}\,e^{-(1-2t)z^2/2}\,dz=(1-2t)^{-1/2},
```

because the integrand is, up to this factor, the density of a normal distribution with the variance $1/(1-2t)$. $X$ is the sum of $f$ independent squares, so its means multiply to $(1-2t)^{-f/2}$. With $t=-k^2/(2f)$

```math
1-\Pr=\Big(1+\frac{k^2}{f}\Big)^{-f/2}\qquad\Rightarrow\qquad k=\sqrt{f\,\big((1-\Pr)^{-2/f}-1\big)} . \tag{22.23}
```

The **F-distribution** is the distribution of the ratio of two independent estimated variances, here with 2 and $f$ degrees of freedom ([Koch, 1999][koch-1999]). $k^2/2$ is its quantile, $k^2=2F_{2,f}$. For 95 % the factor $k$ is 4.37 with $f=3$, 2.92 with $f=9$, 2.58 with $f=30$, and it approaches the 2.45 of (22.22) for large $f$. Whoever uses 2.45 with $f=3$ draws an ellipse that contains only 81 % of the errors.

## 22.10 A complete example

Five stations, three sessions of four baselines each, every session with another tree. The program that computed the baselines claims standard deviations of 1, 1 and 3 mm (east, north, up). The real errors are 2.5 times larger. In the second session the antenna height at C was written down 5 cm too small, so that this session puts the mark C 5 cm too high. Station A is known.

```python
names = ["A", "B", "C", "D", "E"]
true = {"A": (0, 0, 0), "B": (9000, 2000, 30), "C": (4000, 8000, -12), "D": (12000, 9000, 55), "E": (-5000, 6000, 8)}
true = {k: np.array(v, dtype=float) for k, v in true.items()}                          # east, north, up [m]
sessions = ["AB AC BD AE", "AB BD DC AE", "AC CD BC CE"]                                # one tree per session
claimed = np.array([0.001, 0.001, 0.003])                                              # standard deviations [m]
rng = np.random.default_rng(7)
edges, vectors = [], []
for number, session in enumerate(sessions):
    for a, b in session.split():
        y = true[b] - true[a] + 2.5 * claimed * rng.normal(size=3)
        if number == 1:                                      # wrong antenna height at C
            y[2] += 0.05 * ((b == "C") - (a == "C"))
        edges.append((a, b))
        vectors.append(y)


def adjust(edges, vectors, fixed=None):
    """Network adjustment; returns coordinates, covariance (not scaled), residuals, test values, redundancy."""
    n, W = len(names), np.diag(1 / claimed**2)
    N, rhs = np.zeros((3 * n, 3 * n)), np.zeros(3 * n)
    for (a, b), y in zip(edges, vectors):                    # rule (22.3)
        i, j = 3 * names.index(a), 3 * names.index(b)
        for p, sp in ((i, -1), (j, 1)):
            rhs[p:p + 3] += sp * W @ y
            for r, sr in ((i, -1), (j, 1)):
                N[p:p + 3, r:r + 3] += sp * sr * W
    Q = np.zeros_like(N)
    if fixed:                                                # its coordinates are zero here
        keep = np.array([k for k in range(3 * n) if k // 3 != names.index(fixed)])
        Q[np.ix_(keep, keep)] = np.linalg.inv(N[np.ix_(keep, keep)])
    else:                                                    # inner constraints (22.6)
        G = np.tile(np.eye(3), n) / np.sqrt(n)
        s = np.trace(N) / len(N)
        Q = np.linalg.inv(N + s * G.T @ G) - G.T @ G / s
    x = (Q @ rhs).reshape(n, 3)
    v, t, red = [], [], []
    for (a, b), y in zip(edges, vectors):
        i, j = 3 * names.index(a), 3 * names.index(b)
        v.append(y - (x[j // 3] - x[i // 3]))
        qy = Q[i:i + 3, i:i + 3] + Q[j:j + 3, j:j + 3] - Q[i:i + 3, j:j + 3] - Q[j:j + 3, i:i + 3]
        qv = np.diag(claimed**2) - qy                        # (22.16)
        t.append(v[-1] / np.sqrt(np.maximum(np.diag(qv), 1e-12)))
        red.append(np.trace(qv @ W) / 3)
    return x, Q, np.array(v), np.array(t), np.array(red)


def student_as_normal(t, nu):
    return (8 * nu + 1) / (8 * nu + 3) * np.sqrt(nu * np.log1p(t**2 / nu))


used = list(range(12))
while True:
    e, y = [edges[k] for k in used], [vectors[k] for k in used]
    x, Q, v, t, red = adjust(e, y, fixed="A")
    f = 3 * (len(used) - 4)
    omega = np.sum((v / claimed)**2)
    T = np.abs(t) / np.sqrt((omega - t**2) / (f - 1))        # (22.18)
    u = student_as_normal(T, f - 1).max(axis=1)              # (22.19)
    print(f"{len(used)} baselines, f = {f}, variance factor {omega / f:.1f} "
          f"(95 %: {chi2_factor(-1.96, f):.2f} to {chi2_factor(1.96, f):.2f}), sum of 3 r = {3 * red.sum():.1f}")
    for (a, b), k, vi, ui, ri in zip(e, used, v, u, red):
        print(f"   {a}{b} session {k // 4 + 1}: residual {' '.join(f'{1e3 * c:6.1f}' for c in vi)} mm, test {ui:4.1f}, redundancy {ri:.2f}")
    worst = int(u.argmax())
    if u[worst] < 3.29:
        break
    print(f"   -> {''.join(e[worst])} of session {used[worst] // 4 + 1} is left out")
    used.pop(worst)

s0 = np.sqrt(omega / f)
print("station  error E    N    U [mm]     sigma E    N    U [mm]")
for i, name in enumerate(names[1:], start=1):
    err, sig = 1e3 * (x[i] - true[name]), 1e3 * s0 * np.sqrt(np.diag(Q)[3 * i:3 * i + 3])
    print(f"   {name}    {err[0]:6.1f} {err[1]:4.1f} {err[2]:4.1f}         {sig[0]:6.1f} {sig[1]:4.1f} {sig[2]:4.1f}")
```

```text
12 baselines, f = 24, variance factor 9.3 (95 %: 0.52 to 1.64), sum of 3 r = 24.0
   AB session 1: residual   -0.8    1.3    2.7 mm, test  0.5, redundancy 0.68
   AC session 1: residual   -1.3    0.6   -2.4 mm, test  0.5, redundancy 0.73
   BD session 1: residual   -0.3    3.1    7.1 mm, test  1.2, redundancy 0.67
   AE session 1: residual    0.1    1.6    4.8 mm, test  0.6, redundancy 0.64
   AB session 2: residual   -0.5   -1.8    4.6 mm, test  0.7, redundancy 0.68
   BD session 2: residual    1.2   -3.6    7.3 mm, test  1.4, redundancy 0.67
   DC session 2: residual   -2.6   -1.9   25.7 mm, test  3.9, redundancy 0.67
   AE session 2: residual    1.1   -2.8    4.2 mm, test  1.1, redundancy 0.64
   AC session 3: residual    1.3    1.2  -13.8 mm, test  1.8, redundancy 0.73
   CD session 3: residual   -3.5   -1.5   11.3 mm, test  1.5, redundancy 0.67
   BC session 3: residual   -2.2   -0.1   -7.1 mm, test  0.9, redundancy 0.68
   CE session 3: residual   -1.2    1.3   -9.0 mm, test  1.3, redundancy 0.55
   -> DC of session 2 is left out
11 baselines, f = 21, variance factor 4.7 (95 %: 0.49 to 1.69), sum of 3 r = 21.0
   AB session 1: residual   -0.4    1.6   -0.8 mm, test  0.9, redundancy 0.67
   AC session 1: residual   -1.6    0.4    0.2 mm, test  0.8, redundancy 0.72
   BD session 1: residual    0.3    3.6    0.5 mm, test  2.2, redundancy 0.63
   AE session 1: residual    0.1    1.5    5.7 mm, test  1.1, redundancy 0.64
   AB session 2: residual   -0.1   -1.5    1.1 mm, test  0.8, redundancy 0.67
   BD session 2: residual    1.9   -3.1    0.8 mm, test  1.8, redundancy 0.63
   AE session 2: residual    1.0   -2.9    5.0 mm, test  1.7, redundancy 0.64
   AC session 3: residual    1.0    1.0  -11.2 mm, test  2.1, redundancy 0.72
   CD session 3: residual   -2.2   -0.5   -1.3 mm, test  1.4, redundancy 0.51
   BC session 3: residual   -2.8   -0.5   -1.0 mm, test  1.6, redundancy 0.64
   CE session 3: residual   -1.1    1.4  -10.7 mm, test  2.3, redundancy 0.54
station  error E    N    U [mm]     sigma E    N    U [mm]
   B       0.4 -0.8 -1.3            1.2  1.2  3.7
   C      -0.7 -1.5 -7.6            1.1  1.1  3.4
   D       0.2 -1.1 -5.5            1.6  1.6  4.9
   E      -1.6 -0.3 -3.0            1.3  1.3  3.9
```

What do we learn from the output?

* The first variance factor is 9.3, far above the limits. It has two causes at once: all errors are 2.5 times too large (this alone gives about $2.5^2=6$), and one baseline is wrong.
* The wrong height of 50 mm leaves a residual of 26 mm at the baseline DC, since only the part $r=0.67$ becomes visible (33 mm), and the noise happens to have the opposite sign. The error also pulls the residuals of the neighbours AC, CD, BC and CE.
* The test value of DC is the only one beyond 3.29. The session is found, and the field book will tell the rest: 1.482 instead of 1.532.
* Afterwards the variance factor is 4.7, within the expectation for 21 degrees of freedom around 6. It is *not* 1, and it must not be: the stated accuracies are still too good. The scaled standard deviations have the size of the real errors.
* By (4.43) the smallest detectable error of the height is about $4.1\cdot7.5/\sqrt{0.67}=38$ mm. We were lucky that the mistake was not 2 cm (exercise 22.7).

The same data with the software, as a check of both:

```python
from pygnsslab.coords import enu_rotation, geodetic_to_ecef
from pygnsslab.positioning.adjustment import Baseline, adjust_network

lat, lon = np.radians(41.0), np.radians(29.0)
E = enu_rotation(lat, lon)
origin = np.array(geodetic_to_ecef(lat, lon, 100.0), dtype=float)
baselines = [Baseline(a, b, E.T @ y, E.T @ np.diag(claimed**2) @ E) for (a, b), y in zip(edges, vectors)]
net = adjust_network(baselines, fixed={"A": origin}, remove_outliers=True)
print("left out:", net.info["left_out"], f" variance factor {net.variance_factor:.2f} (here {omega / f:.2f})")
difference = max(np.abs(E @ (net.coordinates(k) - origin) - x[i]).max() for i, k in enumerate(names))
print("largest difference of the coordinates below 0.01 mm:", difference < 1e-5)
a, b, azimuth = net.ellipse("D")
k = np.sqrt(f * (0.05 ** (-2 / f) - 1))
print(f"95 % ellipse of D: half-axes {1e3 * a:.1f} and {1e3 * b:.1f} mm; from (22.23) with k = {k:.2f}: {1e3 * s0 * k * np.sqrt(Q[9, 9]):.1f} mm")
```

```text
left out: ['D - C']  variance factor 4.66 (here 4.66)
largest difference of the coordinates below 0.01 mm: True
95 % ellipse of D: half-axes 4.3 and 4.3 mm; from (22.23) with k = 2.63: 4.3 mm
```

## 22.11 A measured example

The study `baselines` of the repository contains a test with real data: six stations of the European permanent network in northern Italy, six sessions of four hours, and in every session five independent baselines in another tree. That gives 30 baselines of 23 to 103 km. One station (BOLG) was held fixed, and the coordinates of the others were compared with the published ones of the same day. Measured with pygnsslab:

| RMS | east | north | up |
|---|---|---|---|
| single baselines minus published | 1.6 mm | 2.5 mm | 7.3 mm |
| adjusted coordinates minus published | 0.9 mm | 0.6 mm | 3.9 mm |

![Adjusted minus published coordinates of five stations with their standard deviations](figures/ch22-measured.svg)

*Figure 22.3. Measured with pygnsslab: adjusted minus published coordinates of the five stations, with the standard deviations of the adjustment after scaling with the variance factor (one standard deviation).*

Let us read the result with the tools of this chapter.

* The redundancy is $3 (30-5)=75$. The variance factor is 7.4, far outside of the limits 0.71 to 1.34. The stated standard deviations of the baselines are too small by $\sqrt{7.4}=2.7$. This is the effect of errors that last for hours.
* After scaling with it, the differences to the published coordinates are 1.1 times the standard deviations (RMS). So the scaled uncertainties can be taken at face value. This is the purpose of the variance factor.
* The redundancy of the single baselines lies between 0.76 and 0.90. Every station is reached in several ways.
* Then one baseline was falsified by 5 cm in east. Without a test the variance factor rises to 99, and the east coordinates are wrong by 4.6 mm (RMS), those of the station at the end of the falsified baseline by 9 mm. An error of 5 cm in one of 30 baselines is already diluted by the others. With the test the falsified baseline has by far the largest value and is left out. The errors return to 0.8, 0.6 and 4.8 mm.
* The test also removes a second baseline that is not falsified. It differs by 7.5 mm in north from the others and had the largest value already before. In 90 components a value of this size can be chance, or a real problem of this session. The test cannot tell.

### Passing the result on: SINEX

Whoever wants to combine the network with others needs more than a list of coordinates. The **SINEX** format ([Rothacher and Thaller, 2006][rothacher-thaller-2006]) contains in fixed columns

* the stations with their receivers, antennas and antenna heights, because a comparison of coordinates is worthless if nobody knows to which point they refer;
* the estimated coordinates with their reference epoch and standard deviations;
* the *full* covariance matrix, usually its lower triangle. Two stations that were determined from the same fixed station share its error and the errors of the common baselines. Without the covariances between the stations a combination would take them as independent and give wrong weights;
* a code for the constraints (0: held fixed). A station that was held fixed has a standard deviation of zero, which says nothing about how well it is known.

With these, the coordinates of the file are the observations of the next adjustment, $\mathbf l=\hat{\mathbf x}$ with $\mathbf R=\mathbf Q_{\hat x}$. The daily solutions of all analysis centres are combined in this way ([Kouba, 2015][kouba-2015], section 7.1).

## 22.12 Common mistakes

* **To use all baselines of a session.** Redundancy on paper is no control.
* **To leave the antenna standing** and to count the next session as an independent repetition. Noise and atmosphere are new, centring and height are not.
* **To fix several stations without having checked them.**
* **To compare ellipses of different probability or different datum.**
* **To remove baselines until the variance factor is 1.** The result is a network of baselines that agree, not of baselines that are right.
* **To quote the standard deviations of the baseline program** as the accuracy of the coordinates.
* **To adjust short and long baselines together** without (22.15).

## Summary

* A baseline observes the difference of two coordinate vectors. Its contribution to the normal equations is $\pm\mathbf W_{ij}$ in four blocks (22.3).
* Baselines leave the position of the network free (rank defect 3). One fixed station or the inner constraints (22.6) supply the datum without changing the shape. More fixed stations are conditions, and a wrong one distorts the network.
* With $n$ stations per session only $n-1$ baselines are independent. Use another tree in every session.
* The variance factor shows by how much the stated accuracies are too optimistic. The covariances are multiplied by it. Limits by chance: (22.13).
* Baselines are tested with standardised residuals in east, north and up, relative to the variance factor of the others (22.18). The worst one is left out, one at a time, and only after looking for the reason.
* An error smaller than about $4 \hat\sigma_0\sigma/\sqrt r$ cannot be found.
* The half-axes of an error ellipse are the roots of the eigenvalues of the covariance times $k$; $k=1$ contains 39 %, $k=2.45$ contains 95 %. If the covariance was scaled with a variance factor from few redundant observations, a larger $k$ is needed (22.23).

## Exercises

**22.1** In the triangle of section 22.2 the baseline BC is three times less accurate than the other two ($\sigma_{BC}=3\sigma$). How is the misclosure divided now? Compute the redundancy numbers.

**22.2** Station P is connected with the fixed stations A and B by one baseline each, both with $\sigma=4$ mm in height. The heights of P differ by 24 mm. Compute the adjusted height, its standard deviation and the standardised residuals. Is there an outlier? Which one?

**22.3** Seven receivers observe in four sessions, all at the same time. How many independent baselines are there? Redundancy with one fixed station? What would a careless user compute from all pairs?

**22.4** Show that in a free network with equal weights in which every pair of $n$ stations is connected by one independent baseline of variance $q$, the variance of each coordinate is $q (n-1)/n^2$. Compare it with (22.8).

**22.5** A point has $\sigma_e=4$ mm, $\sigma_n=6$ mm and $\sigma_{en}=10\ \mathrm{mm}^2$. Compute half-axes and azimuth of the standard ellipse and of the 95 % ellipse, if these values are known exactly. How large is the 95 % ellipse if they were scaled with a variance factor from $f=9$ redundant observations?

**22.6** Prove for independent observations that leaving out observation $i$ reduces the weighted sum of squares by $t_i^2$. Hint: section 14.6, equations (14.14) and (14.16).

**22.7** (computer) Repeat the example of section 22.10 for 200 different seeds. How often is the wrong baseline found? How often is a good one removed? What changes if the antenna height is wrong by 2 cm?

**22.8** (computer) In the example give C a wrong height in *all* sessions. What do variance factor and tests say? What does the height of C look like?

## Where this is used

* `positioning/adjustment.py`: `adjust_network` implements (22.3), fixed stations or the free network (22.6), the variance factor (22.11), the limits (22.13), the redundancy (22.16) and the test (22.17) to (22.19) with the limit 3.29. The covariances are scaled with the variance factor if it is larger than 1. A smaller one does not reduce them, because in a small network it happens by chance. The residuals are given as adjusted minus observed, the opposite sign of this book.
* `relative_error` and `constant_error` are $b$ and $a$ of (22.15).
* `remove_outliers=True` leaves out baselines one at a time, as long as more than three degrees of freedom are left and all stations stay connected. A baseline with a redundancy below 0.05 is not tested.
* `NetworkAdjustment.ellipse` computes (22.21) with eigenvalues and (22.23). Where the variance factor is below 1 and is not applied, the ellipse is larger than necessary.
* `loop_misclosures` gives the triangles of section 22.3.
* `Baseline.from_solution` takes vector and covariance from the baseline engine. The correlations between baselines of one session are not known to the adjustment. The user has to choose independent ones.
* `io/sinex.py`: `write_sinex` and `read_sinex_covariance`, the exchange of section 22.11.
* Command line: `pygnsslab relative ... --save-baseline net.csv` and `pygnsslab adjust net.csv`, with `--out net.snx --epoch ...` as SINEX.

## Further reading

* [Ghilani (2017)][ghilani-2017], adjustment computations; chapter 17 treats networks of GNSS baselines.
* [Baarda (1968)][baarda-1968], testing and reliability of geodetic networks.
* [Pope (1976)][pope-1976], residuals tested with an estimated variance factor.
* [Koch (1999)][koch-1999], hypothesis tests, distributions and free networks.
* [Wilson and Hilferty (1931)][wilson-hilferty-1931], [Wallace (1959)][wallace-1959], [Brophy (1987)][brophy-1987], the approximations of the distributions.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[brophy-1987]: appendix-e-bibliography.md#brophy-1987
[eckl-2001]: appendix-e-bibliography.md#eckl-2001
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[koch-1999]: appendix-e-bibliography.md#koch-1999
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[pope-1976]: appendix-e-bibliography.md#pope-1976
[rothacher-thaller-2006]: appendix-e-bibliography.md#rothacher-thaller-2006
[wallace-1959]: appendix-e-bibliography.md#wallace-1959
[wilson-hilferty-1931]: appendix-e-bibliography.md#wilson-hilferty-1931
