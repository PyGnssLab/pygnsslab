# D. Solutions to the exercises

Try an exercise before you read its solution. A different way that leads to the same result is as good.

## Chapter 1

**1.1** $8\ \text{s}\cdot340\ \text{m/s}=2720$ m. In 8 seconds a radio signal travels $8c=2.4\times10^6$ km, about six times the distance to the Moon.

**1.2** $c\cdot10^{-8}\ \text{s}=3.0$ m. For 1 mm the resolution must be $10^{-3}\ \text{m}/c=3.3\times10^{-12}$ s, 3.3 picoseconds.

**1.3** The equations are $x^2+y^2=100$ and $(x-21)^2+y^2=289$. The second minus the first gives $-42x+441=189$, so $x=6$. Then $y^2=100-36=64$ and $y=\pm8$. The two possibilities are $(6, 8)$ and $(6, -8)$. Their distances to C at $(0, 20)$ are $\sqrt{36+144}=13.42$ km and $\sqrt{36+784}=28.64$ km. The position is $(6, 8)$.

**1.4** With (1.7), $x=(157-161+20)/2=8$ km from A, and the clock error is $(157+161-20)/2=149$ km. Divided by $c$ this is 497 microseconds; the clock is ahead.

**1.5** From $(2.162, 3.139)$ the vectors to the transmitters are $(-17.162, 16.861)$, $(-2.162, 16.861)$ and $(13.838, 8.861)$ with the lengths 24.0588, 16.9991 and 16.4319 km. Observed minus computed (with $q=3.256$) is $-0.2728$, $-0.1381$ and $-0.0449$. The equations are

```math
\begin{aligned}
0.7133\,\Delta x-0.7008\,\Delta y+\Delta q&=-0.2728\\
0.1272\,\Delta x-0.9919\,\Delta y+\Delta q&=-0.1381\\
-0.8421\,\Delta x-0.5393\,\Delta y+\Delta q&=-0.0449
\end{aligned}
```

First minus second: $0.5861\Delta x+0.2911\Delta y=-0.1348$. Third minus second: $-0.9693\Delta x+0.4526\Delta y=0.0931$. The solution is $\Delta x=-0.161$, $\Delta y=-0.139$, and then $\Delta q=-0.255$. The new values are $(2.001, 3.000, 3.001)$, as printed for step 2.

**1.6** The rows of the matrix are $(-\mathbf u_i^\top, 1)$. The three equations have no unique solution if some vector $(\Delta\mathbf x, \Delta q)$ other than zero satisfies $-\mathbf u_i\cdot\Delta\mathbf x+\Delta q=0$ for all $i$, that is $\mathbf u_i\cdot\Delta\mathbf x=\Delta q$. For fixed $\Delta\mathbf x$ and $\Delta q$ this is the equation of a straight line in the plane of $\mathbf u$. So the solution is not unique exactly if the ends of all three unit vectors lie on one line. The ends also lie on the unit circle, and a line meets a circle in at most two points; hence two of the vectors must be equal. In space the condition says that the ends of the four unit vectors lie in one plane. A plane cuts the unit sphere in a circle, so the four satellites lie on a cone around some axis, for example all at the same elevation. This does happen.

**1.7** (a) The position does not change (the differences are of the order $10^{-9}$ m, rounding); the estimated clock grows by $c\cdot10^{-6}\ \text{s}=299.79$ m. (b) Depending on the satellite the position error becomes 4.6 to 12.9 m instead of 2.2 m. The sum of the squared misfits grows from 0.37 m² to between 5.1 and 60.8 m². For six satellites and four unknowns, a sum of about 2 is expected and more than 6.0 only in 5 % of the cases ([appendix A](appendix-a-mathematics.md)), so the error is noticed for all satellites but the fourth, where the sum is 5.1. (c) With four satellites the position error is 13 to 84 m, and the sum of the squared misfits is always zero. Four equations with four unknowns can always be satisfied exactly; there is no control at all.

```python
import numpy as np

c = 299792458.0
sats = 1e3 * np.array([[15600.0, 7540.0, 20140.0], [18760.0, 2750.0, 18610.0], [17610.0, 14630.0, 13480.0],
                       [21130.0, -13950.0, 8110.0], [2170.0, 20590.0, 16640.0], [-3580.0, -12210.0, 23310.0]])
truth = np.array([4075580.0, 931854.0, 4801568.0])

def solve_position(s, P):
    x = np.zeros(4)
    for _ in range(10):
        rho = np.linalg.norm(s - x[:3], axis=1)
        A = np.column_stack([-(s - x[:3]) / rho[:, None], np.ones(len(s))])
        x = x + np.linalg.solve(A.T @ A, A.T @ (P - rho - x[3]))
    return x, P - np.linalg.norm(s - x[:3], axis=1) - x[3]

P = np.linalg.norm(sats - truth, axis=1) + c * 1e-3 + np.random.default_rng(1).normal(0.0, 1.0, 6)
for n in (6, 4):
    for k in range(n):
        x, v = solve_position(sats[:n], P[:n] + 10.0 * (np.arange(n) == k))
        print(f"{n} satellites, 10 m on number {k + 1}: position error {np.linalg.norm(x[:3] - truth):5.1f} m, sum of squares {v @ v:5.1f}")
```

```text
6 satellites, 10 m on number 1: position error  12.9 m, sum of squares  44.9
6 satellites, 10 m on number 2: position error  12.3 m, sum of squares  60.8
6 satellites, 10 m on number 3: position error   4.6 m, sum of squares  58.6
6 satellites, 10 m on number 4: position error  10.2 m, sum of squares   5.1
6 satellites, 10 m on number 5: position error   9.9 m, sum of squares  22.2
6 satellites, 10 m on number 6: position error   9.2 m, sum of squares  10.5
4 satellites, 10 m on number 1: position error  65.8 m, sum of squares   0.0
4 satellites, 10 m on number 2: position error  84.1 m, sum of squares   0.0
4 satellites, 10 m on number 3: position error  24.7 m, sum of squares   0.0
4 satellites, 10 m on number 4: position error  12.7 m, sum of squares   0.0
```

**1.8** In one simulation the standard deviations of $x$, $y$ and $z$ were 1.1, 0.7 and 2.0 m. The distance from the centre of the Earth scattered by 1.9 m, the two horizontal directions by 0.8 m (east) and 1.2 m (north). The height is the weakest component, although nothing in the numbers for $x$, $y$ and $z$ says so directly. How to rotate them is the subject of [chapter 3](03-coordinates.md).

## Chapter 2

**2.1** $0.5\times10^{-6}\cdot3600\ \text{s}=1800$ microseconds, times $c$: 540 km. One millisecond is reached after $10^{-3}/(0.5\times10^{-6})=2000$ s, 33 minutes.

**2.2** GPS time is 18 s ahead: 06:30:18. For the MJD, $y'=2026$, $m'=9$, $d=27$. The years give $739\thinspace 490+506-20+5=739\thinspace 981$, the months $\lfloor(153\cdot9+2)/5\rfloor=275$. MJD $=739\thinspace 981+275+27-678\thinspace 882=61\thinspace 401$. Minus 44 244 this is 17 157 days $=2451\cdot7+0$: GPS week 2451, day 0, a Sunday. The seconds of week are $6\cdot3600+30\cdot60+18=23\thinspace 418$. The day of year is $365-4=361$.

**2.3** Week 2309 was in April 2024, so $w_{\text a}\approx2310$ and $(2310-285)/1024=1.98$, rounded 2. The full week is $285+2048=2333$. Its Sunday is $6\ \text{January}\ 1980+2333\cdot7$ days, 22 September 2024. A receiver that knows only about the rollover of 1999 adds 1024 instead of 2048 and shows week 1309, which began on 6 February 2005.

**2.4** The constellation is earlier by $86\thinspace 400-86\thinspace 164.1=235.9$ s every day. In ten days this is 2359 s, 39 min 19 s. The reflection is expected at about 09:20:41.

**2.5** Gravity: $4.435\times10^{-3}\cdot(1.56961\times10^{-7}-3.37838\times10^{-8})=5.463\times10^{-10}$, times 86 400 s: $+47.2$ microseconds per day. Velocity: $v^2=GM/r=(3670\ \text{m/s})^2$, $-v^2/(2c^2)=-7.49\times10^{-11}$: $-6.5$ microseconds. Rotation of the Earth: $+0.1$. Sum: $+40.8$ microseconds per day. Without the rotation, (2.24) is zero if $\frac1R=\frac{3}{2r}$, that is $r=\frac32R=9557$ km.

**2.6** $gH/c^2=9.81\cdot2000/(2.998\times10^8)^2=2.18\times10^{-13}$, times 86 400 s: 18.9 ns. The clock must be better than this over one day. A hydrogen maser with $10^{-14}$ shows the effect clearly, a caesium clock with $10^{-13}$ just about; for all quartz clocks it is out of reach.

**2.7** The rate of the satellite clock is $-v^2/(2c^2)-GM/(rc^2)$ plus a constant, equations (2.20) and (2.23). With $v^2=GM(2/r-1/a_{\text{orb}})$ the first term is $-\frac{GM}{c^2}\left(\frac1r-\frac{1}{2a_{\text{orb}}}\right)$, so together $-\frac{2GM}{c^2}\cdot\frac1r$ plus a constant. On a circular orbit $1/r=1/a_{\text{orb}}$ all the time; the deviation from this rate, which is also the mean, is $-\frac{2GM}{c^2}\left(\frac1r-\frac{1}{a_{\text{orb}}}\right)$. Both effects have the same sign and contribute equally. With $1/r\approx(1+e\cos nt)/a_{\text{orb}}$ the deviation is $-\frac{2GMe}{c^2a_{\text{orb}}}\cos nt$. The integral over the time from the perigee is

```math
\Delta t_{\text{rel}}=-\frac{2GM\,e}{c^2a_{\text{orb}}\,n}\sin nt=-\frac{2GM\,e}{c^2a_{\text{orb}}}\sqrt{\frac{a_{\text{orb}}^3}{GM}}\,\sin nt=-\frac{2\sqrt{GM\,a_{\text{orb}}}}{c^2}\,e\,\sin nt .
```

This is (2.26); for small $e$ the angles $nt$ and $E_{\text k}$ are nearly equal. For GPS the amplitude is $2.29\times10^{-6}\ \text{s}\cdot e$.

**2.8** The two agree to better than a microsecond of sidereal time. Taking GPS time for UTC makes the time 18 s too late, so GMST grows by $18\cdot1.00274=18.05$ s, or 0.075 degrees.

```python
import numpy as np
from pygnsslab import gtime

def gmst_seconds(date, ut1):                                          # equations (2.17) and (2.18)
    t_u = ((np.datetime64(date, "D") - np.datetime64("2000-01-01")).astype(int) - 0.5) / 36525
    return (24110.54841 + 8640184.812866 * t_u + 0.093104 * t_u ** 2 - 6.2e-6 * t_u ** 3 + 1.00273790935 * ut1) % 86400

largest = 0.0
for year in range(1990, 2030, 4):
    date, ut1 = f"{year}-0{1 + year % 9}-17", 4321 * (year % 19)
    epoch = gtime.utc_to_gpst(np.datetime64(date) + np.timedelta64(ut1, "s"))
    largest = max(largest, abs(gmst_seconds(date, ut1) - float(gtime.gmst(epoch)) * 86400 / (2 * np.pi)))
print("largest difference below one microsecond:", largest < 1e-6)
```

```text
largest difference below one microsecond: True
```

## Chapter 3

**3.1** At the equator $R_N=a$. With $\cos\varphi=1$, $\cos\lambda_g=0$, $\sin\lambda_g=1$ equation (3.7) gives $(0, 6\thinspace 378\thinspace 237, 0)$ m. At the pole $\cos\varphi=0$ and $R_N=a/\sqrt{1-e^2}$, so $Z=a(1-e^2)/\sqrt{1-e^2}=a\sqrt{1-e^2}=b$: $(0, 0, 6\thinspace 356\thinspace 752.314)$ m.

**3.2** $3\times10^{-7}$ degrees are $5.236\times10^{-9}$ rad. At 60° latitude $R_M=6383.5$ km and $R_N\cos\varphi=3197.1$ km. The differences are 33.4 mm to the north and 16.7 mm to the east.

**3.3** From (3.7), $p\cos\varphi+Z\sin\varphi=(R_N+h)\cos^2\varphi+(R_N(1-e^2)+h)\sin^2\varphi=h+R_N(1-e^2\sin^2\varphi)$. With the definition of $R_N$ the last term is $a\sqrt{1-e^2\sin^2\varphi}$, and the formula follows. Nothing is divided by $\cos\varphi$ or $\sin\varphi$, so it works everywhere. It is also insensitive to a small error of the latitude: the derivative of the right side with respect to $\varphi$ is zero at the correct latitude.

**3.4** With $\cos(90^\circ-\varphi)=\sin\varphi$, $\sin(90^\circ-\varphi)=\cos\varphi$, $\cos(90^\circ+\lambda_g)=-\sin\lambda_g$ and $\sin(90^\circ+\lambda_g)=\cos\lambda_g$:

```math
\begin{pmatrix}1&0&0\\0&\sin\varphi&\cos\varphi\\0&-\cos\varphi&\sin\varphi\end{pmatrix}
\begin{pmatrix}-\sin\lambda_g&\cos\lambda_g&0\\-\cos\lambda_g&-\sin\lambda_g&0\\0&0&1\end{pmatrix}
=\begin{pmatrix}-\sin\lambda_g&\cos\lambda_g&0\\-\sin\varphi\cos\lambda_g&-\sin\varphi\sin\lambda_g&\cos\varphi\\\cos\varphi\cos\lambda_g&\cos\varphi\sin\lambda_g&\sin\varphi\end{pmatrix} .
```

**3.5** $\mathbf x=(-4045.3, 4205.1, -2557.8)$ km, $\boldsymbol\omega=(7.209, 5.697, 5.929)\times10^{-9}$ rad per year. The cross product is $(-39.5, -5.5, 53.4)$ mm per year. In the local system this is 32.3 mm to the east, 58.3 mm to the north and zero up. The speed is 66.6 mm per year; from 2000 to 2024 this is 1.6 m.

**3.6** The mean of the variances is 20.5 and the root in (3.23) $\sqrt{4.5^2+12^2}=12.82$. The semi-axes are $\sqrt{33.32}=5.77$ mm and $\sqrt{7.68}=2.77$ mm. The azimuth is $\frac12\mathrm{atan2}(24, -9)=55.3^\circ$. At 135° equation (3.22) with $\cos270^\circ=0$ and $\sin270^\circ=-1$ gives $20.5-12=8.5$ mm², so 2.9 mm. The position is twice as accurate from northwest to southeast as from southwest to northeast. Probably there are only few satellites in the northeast and southwest.

**3.7** Let $\mathbf M(t)$ be the matrix of scale and rotation, so $\mathbf x_2(t)=\mathbf x_1(t)+\mathbf T(t)+\mathbf M(t)\mathbf x_1(t)$, and $\Delta=t'-t$. *Epoch first:* $\mathbf x_1(t')=\mathbf x_1+\mathbf v_1\Delta$, then the transformation with the parameters at $t'$:

```math
\mathbf x_1+\mathbf v_1\Delta+\mathbf T+\dot{\mathbf T}\Delta+(\mathbf M+\dot{\mathbf M}\Delta)(\mathbf x_1+\mathbf v_1\Delta) .
```

*Frame first:* $\mathbf x_2(t)+\mathbf v_2\Delta$ with the full equation (3.31) is

```math
\mathbf x_1+\mathbf T+\mathbf M\mathbf x_1+(\mathbf v_1+\dot{\mathbf T}+\dot{\mathbf M}\mathbf x_1+\mathbf M\mathbf v_1)\Delta .
```

The difference is $\dot{\mathbf M}\mathbf v_1\Delta^2$. For ETRF2000, 25 mm per year and 14 years it is about $2\times10^{-5}$ mm. Strictly, if the station moves with a constant velocity in one frame, its velocity in the other one is not quite constant, because the frames rotate with respect to each other.

**3.8** The Pacific plate is the fastest with up to 75 mm per year; it rotates about a pole at 63° south, 112° east. The Nazca and the Australian plates follow with 70 mm per year. The Eurasian plate reaches at most 28 mm per year, the South American plate 13 mm per year.

```python
import numpy as np
from pygnsslab.frames import PLATES

for name, w in sorted(PLATES.items(), key=lambda p: -np.linalg.norm(p[1])):
    speed = np.linalg.norm(w) * np.pi / 180 / 3600e3 * 6371e6
    print(f"{name}  {speed:5.1f} mm/yr   pole at latitude {np.degrees(np.arctan2(w[2], np.hypot(w[0], w[1]))):6.1f}, longitude {np.degrees(np.arctan2(w[1], w[0])):7.1f} deg")
```

```text
PCFC   74.7 mm/yr   pole at latitude  -63.0, longitude   111.6 deg
NAZC   69.9 mm/yr   pole at latitude   45.2, longitude  -101.8 deg
AUST   69.7 mm/yr   pole at latitude   32.8, longitude    38.3 deg
INDI   56.8 mm/yr   pole at latitude   51.8, longitude     0.7 deg
ARAB   56.6 mm/yr   pole at latitude   51.6, longitude    -7.4 deg
CARB   49.7 mm/yr   pole at latitude   26.8, longitude   -81.7 deg
SOMA   34.8 mm/yr   pole at latitude   50.1, longitude   -96.4 deg
AMUR   31.2 mm/yr   pole at latitude   55.9, longitude  -103.4 deg
NUBI   28.7 mm/yr   pole at latitude   50.5, longitude   -81.3 deg
EURA   28.4 mm/yr   pole at latitude   55.1, longitude   -99.3 deg
ANTA   24.5 mm/yr   pole at latitude   58.7, longitude  -130.8 deg
NOAM   20.8 mm/yr   pole at latitude   -8.4, longitude   -86.1 deg
SOAM   12.8 mm/yr   pole at latitude  -22.2, longitude  -132.8 deg
```

**3.9** The rotation is added instead of subtracted, or the other way round, so the error is twice the rotation term: $2\lVert\boldsymbol\rho_R\times\mathbf x\rVert=1.75$ m at WTZR in April 2024. The term is largest for points at right angles to the axis of the rotation, which passes through 57.9° north, 99.4° west and the opposite point. There the error reaches $2\lVert\boldsymbol\rho_R\rVert\cdot6378\ \text{km}=2.04$ m, for example on the equator at 9° west.

**3.10** With (3.40) $k=0.9996 (1+\frac12(90/6371)^2)=0.9996997$. The projection to the ellipsoid contributes $6371/6371.8=0.9998744$. The product is $0.999574$, so the road is 4997.87 m long in the map, 2.13 m shorter. Map and ground agree where $k=1+h/R=1.0001256$, that is $y^2/2R^2=5.26\times10^{-4}$ and $y=207$ km.

**3.11** On the central meridian $\lambda_g=0$, so $\xi'=\chi$ and $\eta'=0$, and $\sin\chi=\tanh q$ is the definition of the conformal latitude. On the equator $\chi=0$, $\xi'=0$ and $\eta'=\mathrm{arsinh}(\tan\lambda_g)$. Then $\sin(\mathrm i\eta')=\mathrm i\sinh\eta'=\mathrm i\tan\lambda_g=\tanh(\mathrm i\lambda_g)$. (The two sides are differentiable functions of $q+\mathrm i\lambda_g$ that agree on a line, so they agree everywhere.) At
$\lambda_g=90^\circ$ the tangent is infinite: on the sphere this point lies infinitely far away and cannot be shown. The projection is made for a strip.

## Chapter 4

**4.1** Weights $1/2^2=0.25$ and $1/0.3^2=11.11$ (in $\text{cm}^{-2}$). The mean is $(0.25\cdot50.020+11.11\cdot50.005)/11.36=50.0053$ m, its standard deviation $1/\sqrt{11.36}=0.297$ cm. The tape has 2.2 % of the weight. It moves the result by 0.3 mm and improves the standard deviation from 3.00 to 2.97 mm. Its real use is control: a gross error of the laser of 10 cm would be noticed.

**4.2** The sums are $\sum t=10$, $\sum t^2=30$, $\sum y=35$, $\sum ty=91$. With

```math
\mathbf N=\begin{pmatrix}5&10\\10&30\end{pmatrix},\qquad \mathbf N^{-1}=\frac1{50}\begin{pmatrix}30&-10\\-10&5\end{pmatrix}
```

the offset is $(30\cdot35-10\cdot91)/50=2.8$ m and the drift $(-10\cdot35+5\cdot91)/50=2.1$ m/min. Residuals: $0.2,\ 0.1,\ -1.0,\ 0.9,\ -0.2$ m, with the sum zero. The redundancy numbers are $1-(30-20t+5t^2)/50$, that is $0.4,\ 0.7,\ 0.8,\ 0.7,\ 0.4$. Their sum is 3.

**4.3** $\mathbf A$ is a column of ones, $\mathbf N^{-1}=1/m$ and every element of $\mathbf H$ is $1/m$. So $r_i=1-1/m$. The smallest detectable error is $4.13 \sigma/\sqrt{1-1/m}$: $5.8\sigma$ for $m=2$, $4.6\sigma$ for $m=5$, $4.2\sigma$ for $m=20$. For $m=2$ the two residuals always have the same size and opposite signs. The error is detected, but nobody can say which observation is wrong.

**4.4** $\hat{\mathbf x}=\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf y$ and $\hat{\mathbf v}=(\mathbf I-\mathbf H)\mathbf y$, so that

```math
\mathrm{Cov}(\hat{\mathbf x},\hat{\mathbf v})=\mathbf N^{-1}\mathbf A^\top\mathbf W\mathbf R(\mathbf I-\mathbf H)^\top .
```

With $\mathbf W\mathbf R=\mathbf I$ this is $\mathbf N^{-1}\bigl((\mathbf I-\mathbf H)\mathbf A\bigr)^\top=\mathbf 0$, because $\mathbf H\mathbf A=\mathbf A$. For other weights the product $\mathbf W\mathbf R$ does not disappear, and estimate and residuals are correlated in general. In other words: the residuals then still contain information about the unknowns, which the estimate has not used.

**4.5** (a) With $h_1=0$ the unknowns are $h_2,h_3$, $\mathbf N=\begin{pmatrix}2&-1\cr-1&2\end{pmatrix}$ and $\mathbf b=(y_1-y_2,\ y_2+y_3)=(-1.001,\ 5.005)$. This gives $h_2=1.001$ and $h_3=3.003$ m. (b) From this solution we subtract its mean, 1.3347 m: $-1.3347,\ -0.3337,\ 1.6683$ m. The residuals are $+2,\ +2,\ -2$ mm in both cases. The variances in units of that of one observation: (a) $0,\ \frac23,\ \frac23$; (b) $\frac29$ for each height. In case (b) the variances refer to the mean of the three points, in case (a) to point 1.

**4.6** The variance of the mean is $\frac1{m^2}\sum_i\sum_jR_{ij}$. For a value far from both ends the row sum is $\sigma^2(1+2q+2q^2+\dots)$. With the geometric series $q+q^2+\dots=\frac q{1-q}$ it becomes $\sigma^2\bigl(1+\frac{2q}{1-q}\bigr)=\sigma^2\frac{1+q}{1-q}$. There are $m$ rows, which gives (4.26). (The rows near the ends are shorter, which matters only if the series is not much longer than the correlation time.) For 60 s and 1 Hz, $q=e^{-1/60}$ and the factor is 120. From $0.25\cdot120/m=0.0025$ follows $m=12\ 000$ s, that is 3 hours and 20 minutes. Independent errors would need 100 s.

**4.7** Let $\mathbf D=\mathbf A\mathbf Q\mathbf A^\top+\mathbf R$, so that $\mathbf A\mathbf Q\mathbf A^\top=\mathbf D-\mathbf R$. Then

```math
\begin{aligned}
(\mathbf Q^{-1}+\mathbf A^\top\mathbf R^{-1}\mathbf A)(\mathbf Q-\mathbf Q\mathbf A^\top\mathbf D^{-1}\mathbf A\mathbf Q)
&=\mathbf I+\mathbf A^\top\bigl[\mathbf R^{-1}-\mathbf D^{-1}-\mathbf R^{-1}(\mathbf D-\mathbf R)\mathbf D^{-1}\bigr]\mathbf A\mathbf Q\\
&=\mathbf I+\mathbf A^\top\bigl[\mathbf R^{-1}-\mathbf D^{-1}-\mathbf R^{-1}+\mathbf D^{-1}\bigr]\mathbf A\mathbf Q=\mathbf I .
\end{aligned}
```

**4.8** Because the problem is nearly linear, it is enough to apply the matrices $\mathbf L=\mathbf N^{-1}\mathbf A^\top\mathbf W$ to the simulated errors. One result (east, north, up, clock, in metres):

| | scatter in the simulation | formula |
|---|---|---|
| weights $1/\sigma_i^2$ | 0.62, 0.65, 1.66, 1.23 | 0.64, 0.65, 1.66, 1.22 by (4.14) |
| equal weights | 0.75, 1.10, 2.19, 1.55 | 0.77, 1.10, 2.19, 1.55 by (4.13) |

If one computed the covariance of the second solution with (4.14) as if all observations had $\sigma=1$ m, one would get 0.63, 0.60, 1.49 and 0.85 m, too small for every component. A common error of 3 m in all pseudoranges goes completely into the clock (its scatter becomes 3.2 m), and the position does not notice it: a common error looks exactly like a clock error. An error of $3\ \text{m}/\sin E$, however, resembles a combination of height and clock. It makes the height wrong by about 11 m, three and a half times the zenith value, and the residuals stay below two standard deviations, so that no test notices anything. This is how an error of the troposphere model acts.

## Chapter 5

**5.1** $K=1/(1+0.25)=0.8$, the estimate is $18+0.8\cdot2=19.6$ °C with the variance $0.8\cdot0.25=0.2$ (0.45 °C). One hour later the prediction is 19.6 °C with the variance $0.2+1=1.2$. $K=1.2/1.45=0.83$, the estimate is $19.6+0.83\cdot1.4=20.8$ °C and the variance $0.83\cdot0.25=0.21$.

**5.2** $q\sqrt t$: 1.7 mm after 5 minutes, 10 mm after 3 hours, 21 mm after 12 hours. The value of $q$ remains $10^{-4}\ \mathrm m/\sqrt{\mathrm s}$, because the noise per second does not depend on the sampling. Only $\Delta t$ in $q^2\Delta t$ changes.

**5.3** Expanded, the Joseph form is the first line of (5.10), $\mathbf Q^--\mathbf K\mathbf A\mathbf Q^--\mathbf Q^-\mathbf A^\top\mathbf K^\top+\mathbf K\mathbf D\mathbf K^\top$. With $\mathbf K\mathbf D=\mathbf Q^-\mathbf A^\top$ the last term is $\mathbf Q^-\mathbf A^\top\mathbf K^\top$ and cancels the third one. What remains is $(\mathbf I-\mathbf K\mathbf A)\mathbf Q^-$.

**5.4** $V(t)=100+(1-100) e^{-2t/600\ \mathrm s}$ in cm²: 19 after 1 min, 87 after 10 min, 100 after an hour. The standard deviations are 4.4, 9.3 and 10.0 cm. The random walk has $q=10\sqrt{2/600}=0.58\ \mathrm{cm}/\sqrt{\mathrm s}$ and the variance $1+q^2t$: 4.6, 14 and 35 cm. After one minute both agree, after an hour the random walk is three times too pessimistic.

**5.5** With $\boldsymbol\Phi=\mathbf I$ and $\mathbf S=\mathbf 0$ the prediction is the last filtered state, $\hat{\mathbf x}_{k+1}^-=\hat{\mathbf x}_k$ and $\mathbf Q_{k+1}^-=\mathbf Q_k$, and hence $\mathbf G_k=\mathbf I$. (5.30) gives $\hat{\mathbf x}_k^s=\hat{\mathbf x}_k+\hat{\mathbf x}_{k+1}^s-\hat{\mathbf x}_k=\hat{\mathbf x}_{k+1}^s$ and $\mathbf Q_k^s=\mathbf Q_{k+1}^s$. The same value goes back to the first epoch. Smoothing a static position gives the final filtered position at every epoch. It is useful only for the other states, for example the troposphere.

**5.6** A change $dv$ of the velocity at the time $\tau$ (counted from the beginning of the interval) stays until the end and moves the position by $(\Delta t-\tau) dv$. The contribution to the state at the end is the vector $(\Delta t-\tau,\ 1)^\top dv$. The changes are independent, so the covariances add up, and the sum becomes an integral:

```math
\mathbf S=q_a^2\int_0^{\Delta t}\begin{pmatrix}(\Delta t-\tau)^2&\Delta t-\tau\\\Delta t-\tau&1\end{pmatrix}d\tau .
```

The integrals are $\Delta t^3/3$, $\Delta t^2/2$ and $\Delta t$. The variance of the velocity is $q_a^2\Delta t$ in $\mathrm m^2/\mathrm s^2$, so the unit of $q_a$ is $\mathrm m/\mathrm s^{3/2}$, a velocity per root of a second.

**5.7** One uses `run_filter` with the phase `L2 = L.copy(); L2[60:] += 0.2`. Errors of the coordinate in metres, filter / smoother:

| epoch | jump unnoticed | ambiguity set up anew |
|---|---|---|
| 31 | 0.05 / $-0.09$ | 0.05 / $-0.04$ |
| 59 | $-0.03$ / $-0.08$ | $-0.03$ / $-0.03$ |
| 61 | 0.16 / 0.11 | $-0.24$ / 0.06 |
| 81 | 0.16 / 0.12 | 0.14 / 0.07 |
| 120 | 0.12 / 0.12 | 0.07 / 0.07 |

Unnoticed, the filter averages the old and the new ambiguity. After the jump the coordinate is too large, and slowly becomes better. The smoother distributes the error to both sides: the epochs *before* the jump, which were right, are now wrong by $-0.1$ m. With a new ambiguity the filter starts to converge again at epoch 61. The smoother has two arcs of 60 epochs, each with the standard deviation $0.5/\sqrt{60}=0.065$ m instead of 0.046 m. For the epochs 1 to 60 it knows nothing from the later ones, because no state is carried over the jump. (In real data the troposphere and the other satellites connect the two parts.)

**5.8** Replace the call of `update` by two calls with one row each, `update(x, Q, y[:1], A[:1], R[:1, :1])` and then the same with the second row. State and covariance agree to rounding errors, in either order. The reason is that information adds up, (4.35), and a sum does not depend on the order. It works because $\mathbf R$ is diagonal; correlated observations have to be transformed first (section 4.8). The matrix $\mathbf D$ is then a single number, and its inversion becomes a division.

## Chapter 6

**6.1** $\lambda = 299 792 458/1 176 450 000 = 0.2548$ m. The chip is $299 792 458/10 230 000 = 29.31$ m long. One chip contains $1176.45/10.23 = 115$ cycles, exactly, because both rates come from the same clock.

**6.2** (a) $10^{3.8} = 6310$ Hz. (b) The ratio is about $(C/N_0)\cdot T$: 6.3 (8 dB) for 1 ms and 126 (21 dB) for 20 ms. One millisecond is not enough for a safe detection, 20 ms are. (c) $\sigma_\phi = \sqrt{15/6310}/2\pi = 0.0078$ cycles, times 190.3 mm this is 1.5 mm. The signal is 7 dB weaker than the one in the text, a factor of 5 in power, so the noise is $\sqrt5$ times larger.

**6.3** The pseudorange is 24 592 558.781 m, the LLI is 0 and the signal strength digit is 6. The phase is 129 234 731.178 cycles (the digits behind it, 06, are again LLI and signal strength), and in metres $129 234 731.178\cdot0.190293673 = 24 592 551.65$ m.

**6.4** (a) $54 689.977\cdot0.190293673 = 10 407.2$ m. (b) $D = -54 689.977/30 = -1823.0$ Hz. (c) No. The distance grows, the satellite moves away, and the Doppler shift is negative.

**6.5** The amplitude is reduced by $\sin(x)/x$ with $x = \pi\delta f T$, the power by its square. 1 dB corresponds to the factor $10^{-0.1} = 0.794$ in power, or 0.891 in amplitude. $\sin(x)/x = 0.891$ for $x = 0.822$, that is $\delta f T = 0.26$. So neighbouring steps of the search may be $0.52/T$ apart: 520 Hz for 1 ms, which gives about 20 steps between $-5$ and $+5$ kHz. For 20 ms they are 26 Hz apart, and we need about 385 steps. The longer averaging finds weaker signals, but each step takes 20 times longer and there are 20 times more of them.

**6.6** Let $x_i$ and $y_i$ be the chips. $\mathrm E[x_iy_i] = \mathrm E[x_i] \mathrm E[y_i] = 0$ because of the independence. The variance of the product is $\mathrm E[x_i^2y_i^2] = 1$. The mean of $N$ independent products has the variance $1/N$ and the standard deviation $1/\sqrt N$. For $N = 1023$ this is 0.031. The largest value of the C/A codes, $65/1023 = 0.064$, is only twice as large. Among 1023 shifts of random codes one would expect values above $3/\sqrt N$. The codes have been constructed to avoid such large values.

**6.7** (With the function `ca_code` of the chapter.)

```python
rng = np.random.default_rng(7)
fs = 4.092e6                                              # four samples per chip
time = np.arange(4092) / fs
code = np.repeat(ca_code(5), 4)
y = np.roll(code, 1702) * np.exp(2j * np.pi * 2300 * time)
y = y + 3 * (rng.standard_normal(4092) + 1j * rng.standard_normal(4092)) / np.sqrt(2)
for shift in range(-5000, 5001, 500):
    z = y * np.exp(-2j * np.pi * shift * time)            # remove the assumed Doppler shift
    corr = np.abs(np.fft.ifft(np.fft.fft(z) * np.conj(np.fft.fft(code)))) / 4092
    k = int(np.argmax(corr))
    print(f"{shift:6d} Hz: largest correlation {corr[k]:.2f} at {k / 4:.2f} chips")
```

```text
 -5000 Hz: largest correlation 0.16 at 880.50 chips
 -4500 Hz: largest correlation 0.14 at 275.50 chips
 -4000 Hz: largest correlation 0.14 at 324.75 chips
 -3500 Hz: largest correlation 0.17 at 700.50 chips
 -3000 Hz: largest correlation 0.16 at 447.50 chips
 -2500 Hz: largest correlation 0.16 at 668.75 chips
 -2000 Hz: largest correlation 0.16 at 25.50 chips
 -1500 Hz: largest correlation 0.15 at 488.25 chips
 -1000 Hz: largest correlation 0.16 at 20.50 chips
  -500 Hz: largest correlation 0.15 at 8.50 chips
     0 Hz: largest correlation 0.15 at 732.50 chips
   500 Hz: largest correlation 0.17 at 331.50 chips
  1000 Hz: largest correlation 0.20 at 425.50 chips
  1500 Hz: largest correlation 0.24 at 425.50 chips
  2000 Hz: largest correlation 0.87 at 425.50 chips
  2500 Hz: largest correlation 0.94 at 425.50 chips
  3000 Hz: largest correlation 0.37 at 425.50 chips
  3500 Hz: largest correlation 0.17 at 425.50 chips
  4000 Hz: largest correlation 0.15 at 900.50 chips
  4500 Hz: largest correlation 0.16 at 774.75 chips
  5000 Hz: largest correlation 0.17 at 367.50 chips
```

The correlation is 0.94 at 2500 Hz, 0.87 at 2000 Hz, 0.37 at 3000 Hz and 0.24 at 1500 Hz, always at the correct delay of 425.5 chips. At the other frequencies the largest values are 0.14 to 0.20, mostly at arbitrary delays: noise. Formula (6.10) predicts 0.94 for an error of 200 Hz and 0.86 for 300 Hz. After such a search the tracking loops pull the frequency and the delay to their exact values.

**6.8** The same in both: orbit and clock of the satellite, ionosphere, troposphere, multipath, everything in the antenna. Different: the noise of the receivers, their clocks and their biases. The difference of the two pseudoranges of a satellite contains the difference of the clocks and biases, which is the same for all satellites, and the noise of both. If we also subtract the difference for a reference satellite, only noise is left. It contains four observations, so its standard deviation is twice that of a single one (if both receivers are equally good).

## Chapter 7

**7.1** $T_{\text{rev}} = 2\pi\sqrt{(2.96\times10^7)^3/3.986\times10^{14}} = 50 681$ s, or 14 h 4.7 min. The mean motion is $360^\circ/14.078 \text{h} = 25.57^\circ$ per hour, the velocity $\sqrt{GM/a} = 3670$ m/s. 17 revolutions take $17\cdot50 681/86 400 = 9.972$ days, which is 10 sidereal days (9.973 days).

**7.2** In radians, $M = 1.570796$. The iteration $\mathcal E_{k+1} = M+0.02\sin\mathcal E_k$ gives 1.590796, 1.590792, 1.590792. So $\mathcal E = 1.590792$ rad $= 91.146^\circ$. With (7.11), $\nu = \mathrm{atan2}(0.99980\cdot0.99980, -0.01999-0.02) = 92.291^\circ$, and $r = 26 560\cdot(1+0.02\cdot0.01999) = 26 570.6$ km. The three anomalies differ by about $e$ (in radians) from one to the next.

**7.3** First part, with $\sin^2\mathcal E = 1-\cos^2\mathcal E$:

```math
\begin{aligned}
x^2+y^2 &= a^2\big[(\cos\mathcal E-e)^2+(1-e^2)(1-\cos^2\mathcal E)\big] \\
&= a^2\big[1-2e\cos\mathcal E+e^2\cos^2\mathcal E\big] = a^2(1-e\cos\mathcal E)^2 .
\end{aligned}
```

Second part:

```math
\begin{aligned}
x\dot x+y\dot y &= \frac{na^2}{1-e\cos\mathcal E}\big[-(\cos\mathcal E-e)\sin\mathcal E+(1-e^2)\sin\mathcal E\cos\mathcal E\big] \\
&= \frac{na^2}{1-e\cos\mathcal E}\,e\sin\mathcal E\,(1-e\cos\mathcal E) = na^2e\sin\mathcal E .
\end{aligned}
```

**7.4** The relative difference is $\delta GM/GM = -1.46\times10^{-7}$. Therefore $\delta n/n = -7.3\times10^{-8}$. In 7200 s the satellite travels $7200\cdot3884$ m $= 2.8\times10^7$ m, and it will be $2.8\times10^7\cdot7.3\times10^{-8} = 2.0$ m behind. The computation with the function `broadcast` of the chapter confirms it: the difference is 2.04 m, along the orbit, against the direction of motion; the radial difference is 1 cm. ($a$ is not changed, because $\sqrt a$ is a parameter of the message.)

**7.5** The satellite at the horizon is $\sqrt{26 560^2-6378^2} = 25 783$ km away from the receiver, perpendicular to its vertical. With the receiver at $(R,0,0)$: satellite in the east at $(R, d, 0)$, in the west at $(R,-d,0)$, in the north at $(R,0,d)$. The formula (7.39) gives $-\frac{\omega_e}{c}Rd = -40.0$ m in the east, $+40.0$ m in the west and 0 in the north: the motion of the receiver is perpendicular to that direction.

**7.6** The angular momentum is $h = r^2\dot\nu$. With $h = na^2\sqrt{1-e^2}\approx na^2$ and $r = a(1-e^2)/(1+e\cos\nu)\approx a(1-e\cos\nu)$ we get

```math
\dot\nu = \frac{h}{r^2}\approx n\,(1+2e\cos\nu)\approx n\,(1+2e\cos M) ,
```

because $\nu$ and $M$ differ by a term with $e$ only, which would give $e^2$ here. The integral over the time, with $dM = n dt$, is $\nu = M+2e\sin M$. The constant is zero, because both angles are zero in the perigee.

**7.7** For $m=1$ the product $(t-t_0)(t-t_1)$ has its largest absolute value $\Delta^2/4$ in the middle. The second derivative is the acceleration, 0.565 m/s². So the error is at most $\tfrac12\cdot0.565\cdot\Delta^2/4 = 0.565 \Delta^2/8$. With $\Delta$ = 30 s this is 64 m. For 1 mm the nodes would have to be $\sqrt{8\cdot0.001/0.565} = 0.12$ s apart.

**7.8** (With the variables of the chapter.)

```python
for hours in np.arange(0, 3.5, 0.5):
    when = np.datetime64("2024-04-09T00:00") + np.timedelta64(int(hours * 3600), "s")
    r, _, v = precise.state(["G05"], when, velocity=True)
    r, v = r[0], v[0] + np.cross([0, 0, OMEGA_E], r[0])
    h = np.cross(r, v)
    e_vec = np.cross(v, h) / GM - r / np.linalg.norm(r)
    axis = 1 / (2 / np.linalg.norm(r) - v @ v / GM)
    print(when, axis / 1000, np.linalg.norm(e_vec), np.degrees(np.arccos(h[2] / np.linalg.norm(h))))
```

```text
2024-04-09T00:00:00 26557.87165769847 0.005689058637830606 55.61510109069594
2024-04-09T00:30:00 26557.610497039324 0.005683211422561106 55.61487831220972
2024-04-09T01:00:00 26557.861222981577 0.005701456763693367 55.61501124619539
2024-04-09T01:30:00 26558.553826877072 0.0057327767187468105 55.61547806914927
2024-04-09T02:00:00 26559.496241170702 0.0057594109800047436 55.61616573417151
2024-04-09T02:30:00 26560.431276498948 0.005767556657755879 55.61690303389745
2024-04-09T03:00:00 26561.108714449834 0.005755090838227568 55.617509274513466
```

| time | $a$ [km] | $e$ | $i$ |
|---|---|---|---|
| 00:00 | 26 557.872 | 0.005689 | 55.6151° |
| 01:00 | 26 557.861 | 0.005701 | 55.6150° |
| 02:00 | 26 559.496 | 0.005759 | 55.6162° |
| 03:00 | 26 561.109 | 0.005755 | 55.6175° |
| broadcast | 26 559.473 | 0.005745 | 55.6148° |

These are *osculating* elements: those of the ellipse that the satellite would follow if all perturbations stopped at this moment. The flattening of the Earth, the Moon and the Sun change them all the time; $a$ varies by some kilometres. The broadcast elements describe a mean ellipse, and the harmonic corrections contain the variations. So the two sets agree only roughly, although both give the correct position.

## Chapter 8

**8.1** $dt_r = -2$ µs, $dt^s = +100$ µs. The clocks contribute $c (dt_r-dt^s) = -299 792 458\cdot102\times10^{-6} = -30 578.83$ m. Hence $P_1 = 22 000 000-30 578.83+5+8 = 21 969 434.17$ m. On L2 the ionospheric delay is $\mu_2I = 1.6469\cdot8 = 13.18$ m, so $P_2 = 21 969 439.34$ m. For the phase, $L_1 = 22 000 000-30 578.83+5-8 = 21 969 418.17$ m.

**8.2** Ionosphere-free: a change $\delta T$ enters both codes, so the combination changes by $(\alpha_1+\alpha_2) \delta T = \delta T$. Geometry-free: the receiver motion changes $\rho$ in both observations by the same amount, and the difference $P_2-P_1$ does not notice it. The same is true for the clocks.

**8.3** $P_2-P_1 = 4.238$ m. $P_{IF} = P_1+\alpha_2(P_2-P_1) = 20 917 789.750-1.5457\cdot4.238 = 20 917 783.199$ m, and $I = 4.238/0.6469 = 6.55$ m. With the biases, $P_1$ grows by 1.594 m and $P_2$ by 2.545 m. The difference becomes 5.189 m and $I$ = 8.02 m, a change of 1.5 m or 22 %. $P_{IF}$ changes only by $2.546\cdot1.594-1.546\cdot2.545 = +0.12$ m. For the pair `C1W`, `C2W`, to which the clock refers, it would not change at all; the 12 cm come from the difference between `C1C` and `C1W`. Neither value of $I$ is the true ionosphere yet: both still contain the code biases of the receiver, some 5 m for this one (section 8.8).

**8.4** With $f_1$ = 1207.14 and $f_2$ = 1176.45 MHz: $a_1 = 1207.14/30.69 = 39.33$, $a_2 = -38.33$, noise factor 54.9, $\lambda = c/30.69 \text{MHz} = 9.77$ m. A phase noise of 3 mm becomes 16 cm. For a position this is worse than either phase alone. But relative to the wavelength it is 0.017 cycles, so the integer can be found at once if the distance is known to a few metres. After that the known integer helps to find those of the shorter wavelengths, step by step.

**8.5** Wide lane, $i=1$, $j=-1$:

```math
q = -\frac{f_1}{f_2}\cdot\frac{f_2-f_1}{f_1-f_2} = +\frac{f_1}{f_2} , \qquad\text{narrow lane, } i=j=1:\quad q = -\frac{f_1}{f_2}\cdot\frac{f_2+f_1}{f_1+f_2} = -\frac{f_1}{f_2} .
```

These are the factors for phases. For the narrow lane of the codes the sign of the ionosphere is reversed: $+f_1/f_2$. In the difference (8.26) the factors are $f_1/f_2-f_1/f_2 = 0$.

**8.6** $L_{GF}$ changes by $9\lambda_1-7\lambda_2 = 1.7126-1.7095 = 0.0032$ m, about the noise of the combination. It is practically invisible. $N_{WL} = N_1-N_2$ changes by 2 cycles, or 1.72 m in $L_{MW}$, which is easy to see. The opposite case are equal slips on both frequencies: the wide lane does not change, but $L_{GF}$ changes by $\lambda_1-\lambda_2 = -5.4$ cm per cycle. So one needs both tests.

**8.7**

```python
rng = np.random.default_rng(1)
n = 7
az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(15, 85, n))
u = np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=1)
A = np.column_stack([-u, np.ones(n)])
y = A @ np.array([3.0, -2.0, 1.0, 50.0]) + 0.01 * rng.standard_normal(n)      # single differences, independent
x_single = np.linalg.lstsq(A, y, rcond=None)[0][:3]
for ref in (0, 3):
    others = [i for i in range(n) if i != ref]
    D = np.eye(n)[others] - np.eye(n)[ref]
    B, z = D @ A[:, :3], D @ y
    W = np.linalg.inv(D @ D.T)
    x_right = np.linalg.solve(B.T @ W @ B, B.T @ W @ z)
    x_equal = np.linalg.lstsq(B, z, rcond=None)[0]
    print(f"reference {ref}: right weights {1000 * np.linalg.norm(x_right - x_single):.6f} mm, equal weights {1000 * np.linalg.norm(x_equal - x_single):.2f} mm")
```

```text
reference 0: right weights 0.000000 mm, equal weights 5.30 mm
reference 3: right weights 0.000000 mm, equal weights 6.10 mm
```

With the matrix (8.36) the difference to the solution from single differences is zero (below $10^{-9}$ mm), for each reference satellite. With equal weights it is 5.3 mm for the first and 6.1 mm for the fourth satellite as the reference: the result depends on an arbitrary choice.

Why they are equal: estimating the clock with least squares is the same as projecting the observations onto the space perpendicular to the vector of ones. The matrix $\mathbf D^\top(\mathbf D\mathbf D^\top)^{-1}\mathbf D$ is exactly this projection, because the rows of $\mathbf D$ span the space of all vectors whose elements add up to zero, whatever the reference satellite is.

**8.8** (With the variables of the chapter.)

```python
P1, P2, L1, L2, S1 = (obs.grid("G", k) for k in ("C1C", "C2W", "L1C", "L2W", "S1C"))
L1, L2 = L1 * lam1, L2 * lam2
errors = {}
for name, P, m in (("MP1", P1, 1.0), ("MP2", P2, mu2)):
    mp = P - L1 - (m + 1) / (mu2 - 1) * (L1 - L2)
    for s in range(mp.shape[1]):              # remove the mean of every arc; a new arc begins at a gap or a jump
        good = np.nonzero(np.isfinite(mp[:, s]))[0]
        cuts = np.nonzero((np.diff(good) > 5) | (np.abs(np.diff((L1 - L2)[good, s])) > 0.15) | (np.abs(np.diff(mp[good, s])) > 6))[0] + 1
        for arc in np.split(good, cuts):
            mp[arc, s] = mp[arc, s] - mp[arc, s].mean() if arc.size > 40 else np.nan
    errors[name] = mp
for lo in (30, 35, 40, 45, 50):
    m = (S1 >= lo) & (S1 < lo + 5) & np.isfinite(errors["MP1"] + errors["MP2"])
    print(lo, m.sum(), errors["MP1"][m].std(), errors["MP2"][m].std())
```

```text
30 108 0.5870463215643734 0.5727649288564425
35 734 0.4170309031914806 0.5497405209276842
40 701 0.2635952158891515 0.31786675295437705
45 1298 0.14140466938080218 0.17553601139850267
50 661 0.13028757931831864 0.11864869446850787
```

| `S1C` [dB-Hz] | number | $MP_1$ [m] | $MP_2$ [m] |
|---|---|---|---|
| 30 to 35 | 108 | 0.59 | 0.57 |
| 35 to 40 | 734 | 0.42 | 0.55 |
| 40 to 45 | 701 | 0.26 | 0.32 |
| 45 to 50 | 1298 | 0.14 | 0.18 |
| 50 to 55 | 661 | 0.13 | 0.12 |

The code errors of weak signals, which come from low satellites, are four to five times larger than those of strong ones. This is the reason for weights that depend on the elevation or on C/N0 (chapter 13). The mean of each arc has been removed, so a constant part of the multipath is not contained in these numbers.

## Chapter 9

**9.1** The denominator of (9.11) is $1-0.00266\cos94^\circ-0.28\times10^{-6}\times560=1+0.000186-0.000157=1.00003$. So $\text{ZHD}=0.0022768\times948.3/1.00003=2.1590$ m. An error of 2 hPa changes it by $2\times2.277$ mm = 4.6 mm.

**9.2** The integral of an exponential function is its initial value times the scale height: $10^{-6}\times273\times8400\ \text{m}=2.293$ m. The share above the height $h$ is $e^{-h/H}=e^{-20/8.4}=0.092$, that is 9 % or 21 cm.

**9.3** Hydrostatic delay: we invert (9.11) at $H=900$ m. With $\cos2\varphi=\cos92^\circ=-0.0349$ the denominator is 0.99984, and $p(H)=2.080\times0.99984/0.0022768=913.4$ hPa. The lift by 600 m with (9.33) multiplies the pressure by $(1-2.26\times10^{-5}\times600)^{5.225}=0.93115$, so $p(h)=850.5$ hPa. The denominator at 1500 m is 0.99967, and $\text{ZHD}=0.0022768\times850.5/0.99967=1.937$ m. Wet delay: $0.120 e^{-600/2000}=0.0889$ m.

**9.4** From the gas law and the hydrostatic equation, as for (9.12), $T/T_0=(P/P_0)^\kappa$ with $\kappa=R_d\beta/g_m$. With $\pi=P/P_0$ and $dh/T=-\frac{R_d}{g_m}\frac{d\pi}{\pi}$:

```math
\int\frac{e}{T}dh = \frac{R_de_0}{g_m}\int_0^1\pi^{\lambda}d\pi = \frac{R_de_0}{g_m(\lambda+1)},\qquad
\int\frac{e}{T^2}dh = \frac{R_de_0}{g_mT_0}\int_0^1\pi^{\lambda-\kappa}d\pi = \frac{R_de_0}{g_mT_0(\lambda+1-\kappa)} .
```

The ratio of the second to the first integral is $1/T_m=\frac{1}{T_0}\frac{\lambda+1}{\lambda+1-\kappa}$. With $\kappa=287.05\times0.0065/9.784=0.1907$ and $\lambda=3$: $T_m=288.15\times3.8093/4=274.4$ K. The example gives 274.5 K; the small difference comes from the layer above 11 km with constant temperature and from the change of gravity with height.

For the exponent we insert $T_m$ into (9.19) without $k_2'$: $\text{ZWD}=10^{-6}\frac{k_3R_d}{g_m(\lambda+1-\kappa)}\frac{e_0}{T_0}$. This equals $0.002277\times1255 e_0/T_0$ if $\lambda+1-\kappa=\frac{0.3776\times287.05/9.784}{2.8576}=3.877$, so $\lambda=3.07$.

**9.5** (9.24) with $\cos^2E\approx1$ is $1/\sqrt{\sin^2E+2h/R}$ for a single layer at the height $h$. The constant 0.002001 is $2h/R$, which gives $h=0.002001\times6371/2=6.4$ km. The factor 1.001 makes the function 1 in the zenith, because $\sqrt{1.002001}=1.001$. The whole atmosphere is replaced by one layer at an effective height.

| $E$ | $1/\sin E$ | simple function | ray tracing, hydrostatic | ray tracing, wet |
|---|---|---|---|---|
| 5° | 11.474 | 10.218 | 10.133 | 10.755 |
| 10° | 5.759 | 5.582 | 5.553 | 5.658 |

The ray-traced values are interpolated between those of the example. At 5° the error of the hydrostatic delay is 0.085 × 2.3 m = 20 cm, at 10° 7 cm. For single point positioning with a mask of 10° this is good enough.

**9.6** The modelled delay is 4 cm too small at the end. According to the table in section 9.11 the height becomes too large by about three times the error: the series rises by about 12 cm in three hours, although the antenna stands still. The clock absorbs a similar amount. The residuals show almost nothing, except a few millimetres at low elevations.

**9.7** (a) The derivative of $e^{-u^2}$ is $-2u e^{-u^2}$. We write $u=(u-t)+t$ and obtain

```math
2n\,I_n+2t\,I_{n-1} = 2\int_t^\infty\left[\frac{(u-t)^n}{(n-1)!}+t\,\frac{(u-t)^{n-1}}{(n-1)!}\right]e^{-u^2}du
= \int_t^\infty\frac{(u-t)^{n-1}}{(n-1)!}\,2u\,e^{-u^2}du .
```

Integration by parts with $2u e^{-u^2}=-\frac{d}{du}e^{-u^2}$ gives for $n\ge2$ no boundary term and $\int_t^\infty\frac{(u-t)^{n-2}}{(n-2)!}e^{-u^2}du=I_{n-2}$. For $n=1$ the integral is $\int_t^\infty2u e^{-u^2}du=e^{-t^2}=I_{-1}$. So $2nI_n+2tI_{n-1}=I_{n-2}$.

(b) Let $q_n=I_n/I_{n-1}$. Dividing the recursion by $I_{n-1}$ gives $1/q_{n-1}=2t+2n q_n$, that is $q_{n-1}=\dfrac{1}{2t+2n q_n}$. The start is $q_0=I_0/I_{-1}=e^{t^2}\int_t^\infty e^{-u^2}du=\frac{\sqrt\pi}{2}e^{t^2}\mathrm{erfc}(t)$. Hence

```math
\sqrt\pi\,e^{t^2}\mathrm{erfc}(t) = 2q_0 = \frac{1}{t+q_1},\qquad
n\,q_n = \frac{n}{2t+2(n+1)\,q_{n+1}} = \frac{n/2}{t+(n+1)\,q_{n+1}} .
```

Inserting the second relation repeatedly for $n=1,2,3,\dots$ gives $\dfrac{1}{t+} \dfrac{1/2}{t+} \dfrac{1}{t+} \dfrac{3/2}{t+}\cdots$

**9.8** Add the columns $m_g\cos\alpha$ and $m_g\sin\alpha$ to `A` and use $0.5 m_g\cos\alpha$ (in mm) as the error. With 400 uniformly distributed satellites one finds, without estimated gradients:

| mask | error of north [mm] | error of the height [mm] |
|---|---|---|
| 5° | −2.1 | −0.2 |
| 10° | −1.8 | −0.1 |
| 20° | −1.4 | −0.1 |

With estimated gradients both errors are zero, because the model is complete. The horizontal position moves by about four times the gradient (here to the south, away from the side with the longer delays). The height hardly changes, because the effect cancels on opposite sides of the sky.

## Chapter 10

**10.1** The exponent $\frac12(1-z-e^{-z}/\cos\chi)$ has the derivative $\frac12(-1+e^{-z}/\cos\chi)$, which is zero for $e^{-z}=\cos\chi$, i.e. $z=\ln(1/\cos\chi)$. At this point $e^{-z}/\cos\chi=1$, and the density is $N_0\exp\frac12(-z)=N_0\sqrt{\cos\chi}$. For $\chi=70^\circ$: $z=1.07$ (with $H=60$ km the maximum is 64 km higher), $N=0.585 N_0$.

**10.2** By (10.10) $I=(P_2-P_1)/(\mu_2-1)=6.8/0.64694=10.51$ m. The electron content is $\text{STEC}=I f_1^2/\kappa=10.51/0.1624=64.7$ TECU. The ionosphere-free distance is $P_1-I=22\ 345\ 668.39$ m.

**10.3** Write $n^2=1-a/f^2$ with $a=f_p^2$. The derivative with respect to $f$ is $2n \frac{dn}{df}=\frac{2a}{f^3}$, so $n f\frac{dn}{df}=\frac{a}{f^2}$. Then $n n_g=n^2+n f\frac{dn}{df}=1-\frac a{f^2}+\frac a{f^2}=1$. So phase and group velocity satisfy $v_\varphi v_g=c^2$ exactly. The equal size of delay and advance, however, is only the first order: $n_g=1/n$.

**10.4** $\sqrt{1-X}=1-\frac X2-\frac{X^2}8-\dots$ with $X=2\kappa N_e/f^2$. The third term is $-\frac{\kappa^2N_e^2}{2f^4}$, and its integral is the phase effect. For the group, (10.6) turns a term $-b f^{-4}$ into $-bf^{-4}+4bf^{-4}=+3bf^{-4}$; the effect on the code is $+\frac{3\kappa^2}{2f^4}\int N_e^2ds$. Numbers: $\int N_e^2ds\approx0.66\times3\times10^{12}\times2\times10^{18}=3.96\times10^{30}\ \text m^{-5}$, $\kappa^2/2=812.4$, $f_1^4=6.16\times10^{36}$. The phase is advanced by 0.52 mm, the code delayed by 1.6 mm.

**10.5** The conditions are $\sum a_j=1$ (geometry), $\sum a_j/f_j^2=0$ and $\sum a_j/f_j^3=0$.

```python
import numpy as np
f = np.array([1575.42, 1227.60, 1176.45]) / 1575.42
a = np.linalg.solve([np.ones(3), f**-2, f**-3], [1, 0, 0])
print(np.round(a, 2), round(np.sqrt(a @ a), 1))      # [  7.08 -26.13  20.05] 33.7
```

```text
[  7.08 -26.13  20.05] 33.7
```

The noise is multiplied by 34 instead of 3. A phase noise of 2 mm becomes 7 cm, in order to remove an effect of a few millimetres. The combination is useless; the correction with a map and a model of the magnetic field is far better.

**10.6** $F=2$ means $\cos z'=\frac12$, $z'=60^\circ$. By (10.18) $\cos E=\sin z=\frac{6821}{6371}\sin60^\circ=0.9272$, so $E=22.0^\circ$, $z=68.0^\circ$ and $\psi=z-z'=8.0^\circ$. In the south ($\alpha=180^\circ$) the longitude stays the same, and (10.20) gives $\sin\varphi_p=\sin(\varphi-\psi)$: the pierce point is at 39.0° N, 8° E, 890 km south of the receiver, at the coast of Sardinia.

**10.7** Put the calculation into a function of the time and call it for every quarter of an hour, with $E=15^\circ$ and $\alpha=180^\circ$. The slant factor is $1+16 (0.53-0.0833)^3=2.43$. The night value is $2.43\times1.5$ m = 3.6 m, the maximum 19.5 m at 14 h. The delay differs from the night value between about 5.6 h and 22.4 h local time (the condition $\lvert x\rvert<1.57$ with a period of 33 to 34 hours): in this model of 2024 the "day" lasts 17 hours, because the coefficients try to reproduce the slow decrease in the evening.

**10.8** For example

```python
import numpy as np
rng = np.random.default_rng(1)
minutes = np.arange(121) * 0.5
stec = 40 + 0.1 * minutes - 0.002 * minutes**2
stec[60:] += np.cumsum(rng.normal(0, 0.3, 61))
def roti(s):
    rot = np.diff(s) / 0.5
    return np.round([rot[i:i + 10].std() for i in range(0, 120, 10)], 2)
slip = stec.copy()
slip[25:] += (0.19029 - 0.24421) / 0.10504            # one cycle on both frequencies
print(roti(stec)); print(roti(slip))
```

```text
[0.01 0.01 0.01 0.01 0.01 0.06 0.38 0.27 0.81 0.62 0.32 0.45]
[0.01 0.01 0.31 0.01 0.01 0.06 0.38 0.27 0.81 0.62 0.32 0.45]
```

In the quiet half ROTI is 0.01, in the disturbed half 0.3 to 0.8 TECU/min; a random walk with a step of 0.3 TECU per half minute has an expected value of 0.6. The slip of one cycle on both frequencies changes $L_1-L_2$ by $\lambda_1-\lambda_2=-5.4$ cm, which is 0.51 TECU or a single value of ROT of 1.03 TECU/min. The ROTI of this window rises from 0.01 to 0.31. An isolated slip looks like a disturbed ionosphere.

## Chapter 11

**11.1** The offsets are combined like the observations in metres. Ionosphere-free, with 2.5457 and $-1.5457$: north $2.5457\times0.6-1.5457\times0.2=1.22$ mm, east 1.72 mm, up $2.5457\times90.4-1.5457\times118.0=47.7$ mm. Wide lane, with $f_1/(f_1-f_2)=4.5294$ and $-f_2/(f_1-f_2)=-3.5294$: 2.0, 2.5 and $-7.0$ mm. The "phase centre" of a combination can lie outside the antenna.

**11.2** Without the correction every observation contains the error $-\mathbf a\cdot\mathbf u^s$. The observation equation has the coefficients $-\mathbf u^s$ for the coordinates ([chapter 4](04-least-squares.md)). The error $-\mathbf a\cdot\mathbf u^s$ is therefore exactly what a displacement of the receiver by $\mathbf a$ causes. The least squares solution reproduces it completely, $\delta\hat{\mathbf x}=\mathbf a$, for every set of satellites and every weighting, and the residuals do not show it. The estimated position is that of the phase centre instead of the ARP.

**11.3** $\sin\eta_{\max}=R/r^s$ for $E=0$: Galileo $\arcsin(6371/29600)=12.4^\circ$, geostationary $8.7^\circ$. For the receiver in a low orbit the radius in the formula is that of its own orbit, 7171 km: $15.7^\circ$. (Such a receiver also sees satellites below its local horizontal, $E<0$, but $\cos E$ has its maximum at $E=0$, so the nadir angle does not get larger.) The variations of the satellite antennas must therefore be known up to about 16 to 17° if low satellites shall be positioned. Ground stations determine them only up to 14°.

**11.4** By (11.9) with $\dot\mu=360^\circ/43082\ \text s=0.00836$°/s: 0.96°/s for $\beta=0.5^\circ$, 0.16°/s for 3°, 0.023°/s for 20°. The limit of 0.11°/s is exceeded for $\tan\beta<0.00836/0.11=0.076$, i.e. $\lvert\beta\rvert<4.3^\circ$.

**11.5** $q_0=\cos\frac\theta2=0.9239$, so $\theta=45^\circ$, and the axis is $z$. The matrix is

```math
\mathbf M = \begin{pmatrix}0.7071&-0.7071&0\\0.7071&0.7071&0\\0&0&1\end{pmatrix},\qquad \mathbf M\,(1,0,0)^\top=(0.7071,0.7071,0)^\top ,
```

a rotation of the vector by +45° about $z$. If the axes of the body system are turned by +45°, they are the columns of $\mathbf M$ in the fixed system. The coordinates of a *fixed* vector in the turned system are its scalar products with these axes, $\mathbf v_{\text{body}}=\mathbf M^\top\mathbf v$; the vector $(1,0,0)$ becomes $(0.7071,-0.7071,0)$, turned by −45°. An ORBEX file would contain for this orientation the quaternion with the opposite vector part, $(0.9239,0,0,-0.3827)$, because there $\mathbf v_{\text{body}}=\mathbf M(\mathbf q)\mathbf v_{\text{ECEF}}$ by definition.

**11.6** $L_1-L_2$ changes by $\lambda_1\omega-\lambda_2\omega=(\lambda_1-\lambda_2) \omega=-5.4$ cm per cycle. The phase part of the Melbourne-Wübbena combination is $\frac{f_1L_1-f_2L_2}{f_1-f_2}=\frac{c (\phi_1-\phi_2)}{f_1-f_2}$, and both phases change by the same $\omega$; the code part does not change. So the effect is zero, and nothing happens to the wide-lane ambiguity if the correction is forgotten. The narrow-lane ambiguity, however, is wrong by $\omega$ cycles.

**11.7** With all quantities in units of length and $b=a\cos\theta$, the sum of the triangles is $S(x)=1-\frac{\lvert x\rvert}{T_c}+b\left(1-\frac{\lvert x-\delta\rvert}{T_c}\right)$. Early sample $x=e-\frac d2<0$: $\lvert x\rvert=\frac d2-e$, $\lvert x-\delta\rvert=\delta+\frac d2-e$. Late sample $x=e+\frac d2<\delta$: $\lvert x\rvert=e+\frac d2$, $\lvert x-\delta\rvert=\delta-e-\frac d2$. Setting $S$ equal and multiplying by $T_c$:

```math
-\left(\tfrac d2-e\right)-b\left(\delta+\tfrac d2-e\right) = -\left(e+\tfrac d2\right)-b\left(\delta-e-\tfrac d2\right)
\ \Longrightarrow\ 2e-b d=0\ \Longrightarrow\ e=b\,\frac d2 .
```

The detour $\delta$ has dropped out.

**11.8**

```python
import numpy as np
f1, f2, c = 1575.42e6, 1227.60e6, 299792458.0
a1 = f1**2 / (f1**2 - f2**2)
E = np.arange(np.radians(5), np.radians(85), 1.2e-4)            # one value per second
a, delta = 0.3 * np.exp(-np.degrees(E) / 20), 2 * 2.0 * np.sin(E)
def error(f):
    theta = 2 * np.pi * delta * f / c
    return 1000 * c / f / (2 * np.pi) * np.arctan2(a * np.sin(theta), 1 + a * np.cos(theta))
combination = a1 * error(f1) + (1 - a1) * error(f2)
rms = lambda x: np.sqrt(np.mean(x**2))
print("RMS [mm]: L1 %.1f, L2 %.1f, ionosphere-free %.1f (largest %.0f)" % (rms(error(f1)), rms(error(f2)), rms(combination), np.abs(combination).max()))
for minutes in (5, 20, 60):
    n = 60 * minutes
    print(minutes, "min: RMS of the session means %.1f mm" % rms(combination[: combination.size // n * n].reshape(-1, n).mean(axis=1)))
```

```text
RMS [mm]: L1 1.8, L2 2.3, ionosphere-free 6.0 (largest 30)
5 min: RMS of the session means 2.9 mm
20 min: RMS of the session means 0.5 mm
60 min: RMS of the session means 0.4 mm
```

The result is 1.8 mm on L1, 2.3 mm on L2 and 6.0 mm for the combination, with single values up to 30 mm. The means over 5, 20 and 60 minutes have an RMS of 2.9, 0.5 and 0.4 mm. With periods of 7 to 12 minutes, five minutes do not help much. From 20 minutes on, more than one period is averaged. The decrease does not follow the law $1/\sqrt n$ of white noise.

## Chapter 12

**12.1** The tidal acceleration is proportional to $M_b/d^3$. The Moon has 0.0123 Earth masses at $3.844\times10^8$ m. The ratio is $\frac{0.815}{0.0123}\left(\frac{3.844\times10^8}{4.1\times10^{10}}\right)^3=5.5\times10^{-5}$. The largest tide of Venus is 0.05 ‰ of that of the Moon, about a hundredth of a millimetre. No planet needs to be considered.

**12.2** By $(406.7/356.5)^3=1.48$. The tide of a near Moon is half as large again as that of a far one.

**12.3** With $\epsilon=-2x\cos\zeta+x^2$, $x=r/d$:

```math
(1+\epsilon)^{-1/2} = 1-\tfrac12(-2x\cos\zeta+x^2)+\tfrac38\,(4x^2\cos^2\zeta+\dots)+\dots
= 1+x\cos\zeta+x^2\left(\tfrac32\cos^2\zeta-\tfrac12\right)+O(x^3) ,
```

which are the first three terms of (12.3).

**12.4** Let $A=\sin\varphi\sin\delta$, $B=\cos\varphi\cos\delta$. Then

```math
\tfrac32\cos^2\zeta-\tfrac12 = \tfrac32A^2+\tfrac34B^2-\tfrac12\;+\;3AB\cos H\;+\;\tfrac34B^2\cos2H .
```

The last term is that of (12.11). The second one is $3\sin\varphi\cos\varphi\sin\delta\cos\delta\cos H=\frac34\sin2\varphi\sin2\delta\cos H$. For the first one, with $a=\sin^2\varphi$ and $b=\sin^2\delta$: $\frac32ab+\frac34(1-a)(1-b)-\frac12=\frac94ab-\frac34a-\frac34b+\frac14=\left(\frac32a-\frac12\right)\left(\frac32b-\frac12\right)$.

**12.5** At the equator $P_2(\sin\varphi)=-\frac12$, so $h_2=0.6081$. Moon, $\zeta=0$: $0.6081\times0.358=0.218$ m upwards, no horizontal part, because $\hat{\mathbf r}_b-\cos\zeta \hat{\mathbf r}=0$. Sun, $\zeta=90^\circ$: $-\frac12\times0.6081\times0.165=-0.050$ m, and no horizontal part, because $\cos\zeta=0$. Together +16.8 cm. If the Sun is in the zenith too, +31.8 cm. The horizontal displacement is largest at $\zeta=45^\circ$.

**12.6** $P_2(\sin60^\circ)=0.625$ and (12.13) gives $\bar u_r=(-0.1206+0.0001\times0.625)\times0.625=-75.3$ mm. The mean-tide height is 1234.492 m. At 45° $P_2=0.25$ and $\bar u_r=-30.1$ mm. The height difference between the two stations differs by 45 mm between the two systems.

**12.7** The factor $\sin2\theta$ is largest at the colatitudes 45° and 135°, i.e. at the latitudes ±45°, and zero at the equator and at the poles. There the change of the centrifugal force is horizontal only. The largest possible value is $33\times0.4=13$ mm, at the longitude towards which the pole has moved (and with the opposite sign on the other side of the Earth).

**12.8** Use `solid_tide` of the chapter with `days = start + np.arange(0, 30, 1/24)`, take the vertical component, and build a design matrix with a constant and the columns $\cos\omega_jt$, $\sin\omega_jt$ for the rates of `ARGUMENTS`; the amplitude is $\sqrt{a_j^2+b_j^2}$. For 41° N, 29° E one obtains about 83 mm for $M_2$, 46 mm for $S_2$, 70 mm for $O_1$ and 78 mm for $K_1$, and residuals of 20 mm RMS from the constituents that are not in the model ($N_2$ above all). To separate two oscillations, the time series must be long enough that their phases drift apart by about one turn. For $K_1$ and $P_1$ this takes $2\pi/(\omega_{K_1}-\omega_{P_1})=183$ days. In one month the amplitude found for $K_1$ is that of the sum of both, and $S_2$ contains $K_2$ in the same way.

## Chapter 13

**13.1** All pseudoranges are too long by $c\cdot0.5\ \text{ms}=149.9$ km. The time of emission would be wrong by 0.5 ms, and the satellites would be computed $3900\ \text{m/s}\cdot0.0005\ \text{s}\approx2$ m from their true places, each in the direction of its own motion. Such an error is not the same for all satellites and enters the position.

**13.2** With all satellites at the same elevation the column of the height is $-\sin45^\circ$ in every row, that is $-0.707$ times the column of the clock. Two proportional columns make $\mathbf A^\top\mathbf A$ singular: a higher position cannot be told from an earlier clock reading. East and north are still determined.

With the fifth satellite the mean of $\sin E$ is $(4\cdot0.7071+1)/5=0.7657$ and the mean of $\sin^2E$ is $(4\cdot0.5+1)/5=0.6$. So $\mathrm{var}(\sin E)=0.6-0.7657^2=0.01373$ and $G_{UU}=1/(5\cdot0.01373)=14.6$, VDOP $=3.8$. For the horizontal components, $\sum\cos^2E\sin^2\alpha=2\cdot0.5=1$, so $G_{EE}=G_{NN}=1$ and HDOP $=\sqrt2=1.41$. The same follows from (13.18): $2/(5\cdot0.4)=1$.

**13.3** Let the single satellite have the row $(-\mathbf u^\top,\ 1)$, where the 1 stands in the column of its own clock $q$, in which no other row has an entry. The normal equation of $q$ is $w (-\mathbf u^\top\delta\mathbf r+q)=w y$, so $q=y+\mathbf u^\top\delta\mathbf r$: whatever the position is, the clock makes the residual of this satellite zero. We insert this into the normal equations of the other unknowns. The satellite contributes $w \mathbf u\mathbf u^\top$ to the normal matrix of the position, and the elimination of $q$ subtracts $(w\mathbf u) w^{-1}(w\mathbf u)^\top=w \mathbf u\mathbf u^\top$. Nothing remains, neither in the matrix nor on the right side.

**13.4** Horizontal: $0.9\cdot1.2=1.1$ m; vertical: $1.6\cdot1.2=1.9$ m. By (13.18) with $s_0=\sin10^\circ=0.174$, HDOP $=\sqrt{2G_{EE}}=\sqrt2\cdot1.828/\sqrt n$. Setting this to 0.9 gives $n=(1.414\cdot1.828/0.9)^2\approx8.3$: eight to nine satellites.

**13.5** A constant $k$ added to all observations adds $k \mathbf e$ to $\mathbf y$, where $\mathbf e$ is the vector of ones. This vector is the last column of $\mathbf A$: $\mathbf e=\mathbf A (0,0,0,1)^\top$. Hence the solution changes by $(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\mathbf A (0,0,0,k)^\top=(0,0,0,k)^\top$. Only the clock changes. Everything that is the same for all satellites is harmless for the position: delays in the antenna cable and the receiver, a common error of the satellite clocks (the time scale of the product), and the part of the atmospheric delay that all satellites share.

**13.6** For the ionosphere-free combinations code and phase contain no $I$. In the derivation, $\bar P_{k-1}+L_k-L_{k-1}-\rho_k=d_{k-1}$ without a term $\Delta I$, so $d_k=(1-1/m) d_{k-1}$, which goes to zero. The noise remains: $\sigma_{IF}$ is 2.98 times larger, and a mean over $m$ epochs reduces it by about $\sqrt{2m-1}$ in the steady state (each new weight is $1/m$, and $\sum_i m^{-2}(1-1/m)^{2i}=1/(2m-1)$).

**13.7** Counting epochs without a solution as infinitely bad, the medians are 9.0 for GPS alone, 3.8 for both systems with two clocks and 3.7 with one clock. The second constellation is worth much more than what its clock costs. With `dops` as printed in the chapter, which leaves epochs without a solution out of the median, GPS alone gives 6.75. (The functions `satellites` and the variables `truth` and `enu` are those of the chapter.)

```python
def pdop(groups, mask, clocks):
    rows = []
    for g, sat in enumerate(groups):
        d = (sat - truth) @ enu.T
        u = d / np.linalg.norm(d, axis=1)[:, None]
        u = u[u[:, 2] > np.sin(mask)]
        c = np.zeros((len(u), clocks))
        c[:, min(g, clocks - 1)] = 1
        rows.append(np.hstack([-u, c]))
    A = np.vstack(rows)
    A = A[:, np.abs(A).sum(axis=0) > 0]                 # a system without satellites has no clock
    if A.shape[0] < A.shape[1]:
        return np.inf
    return np.sqrt(np.trace(np.linalg.inv(A.T @ A)[:3, :3]))

r = []
for t in np.arange(0, 86164, 300):
    gps, gal = satellites(t), satellites(t, 3, 8, 29.6e6, np.radians(56))
    r.append([pdop([gps], np.radians(30), 1), pdop([gps, gal], np.radians(30), 2), pdop([gps, gal], np.radians(30), 1)])
print(np.median(r, axis=0))
```

```text
[9.01206504 3.8186603  3.69021557]
```

**13.8** The product term is $80\cdot700/c=0.19$ mm/s: negligible. The second error is $1\ \text{m/s}^2\cdot0.5\ \text{s}=0.5$ m/s, two to three orders of magnitude more than the noise. For moving receivers the definition of the time to which the Doppler shift belongs is more important than all relativistic subtleties.

## Chapter 14

**14.1** Geometry-free, (14.4): $-2\cdot0.1903+0.2442=-0.136$ m. Melbourne-Wübbena: $-2+1=-1$ cycle. Ionosphere-free: $c (f_1n_1-f_2n_2)/(f_1^2-f_2^2)=-2\cdot0.484+0.377=-0.591$ m.

**14.2** $f_1/f_2=1.3051=77/59$. Good approximations are $4/3=1.333$, $9/7=1.286$ and $13/10=1.300$. Up to 10 cycles the pair (4, 3) has the smallest jump, $4\cdot0.19029-3\cdot0.24835=0.016$ m. Next come (9, 7) with $-26$ mm, (8, 6) with 32 mm and (5, 4) with $-42$ mm. Melbourne-Wübbena changes by one cycle only and does not show (4, 3). The ionosphere-free phase jumps by 0.78 m.

**14.3** The rate of $L_{GF}$ is $0.647\cdot1.5=0.97$ mm/s, so the changes are 1 mm, 29 mm and 0.29 m. The test quantity is zero in all cases, because a constant rate cancels. With a second derivative $a$ of the delay the second difference is $0.647 a \Delta t^2$: practically nothing at 1 s, 0.6 mm at 30 s, 58 mm at 300 s. At 5 minutes this normal behaviour of the ionosphere is already as large as a slip of (1, 1).

**14.4** $P_3=\tilde\rho+\mu_3I+M_3$. The conditions for $P_3+aL_1+bL_2$ are $1+a+b=0$ and $\mu_3-a-\mu_2b=0$. With $a=-1-b$ the second one gives $b=\frac{\mu_3+1}{\mu_2-1}$, hence

```math
MP_3=P_3-\left(1+\frac{\mu_3+1}{\mu_2-1}\right)L_1+\frac{\mu_3+1}{\mu_2-1}\,L_2 .
```

This is (14.21) for $b=3$ with the terms sorted by $L_1$ and $L_2$.

**14.5** Let the new unknown $q$ be $\mathbf x_1$. Observation $i$ has the row $\mathbf a_i^\top$ for the other unknowns, the element 1 for $q$ and the weight $w_i$. No other observation contains $q$. So $N_{11}=w_i$, $\mathbf N_{12}=w_i\mathbf a_i^\top$ and $b_1=w_iy_i$. The reduced system (4.32) is

```math
\Bigl(\sum_kw_k\mathbf a_k\mathbf a_k^\top-w_i\mathbf a_i\mathbf a_i^\top\Bigr)\hat{\mathbf x}_2=\sum_kw_k\mathbf a_ky_k-w_i\mathbf a_iy_i .
```

The contributions of observation $i$ are subtracted again. This is the system without this observation.

**14.6** Seven satellites and four unknowns: redundancy 3. If two satellites are left out, five remain with a redundancy of 1. The agreement of the remaining ones is then a single condition, and there are 21 different pairs that one could leave out. The chance that a wrong pair satisfies the condition is too large. At rest there is only one unknown. Five satellites have a redundancy of 4, and four conditions are not fulfilled by chance.

**14.7** One millisecond is $1\ 602\ 000+562.5 k$ cycles. It is an integer for even $k$ and contains half a cycle for odd $k$. The repair adds metres to the phases, exactly the value that is missing, so it does not matter. Without the repair the ambiguities of all satellites are set up anew at the jump. For the satellites with odd $k$ the new ambiguity is then an integer plus one half. An ambiguity resolution that expects integers would fail for them.

**14.8** With 1000 simulations each, `time_difference_slips(z, v, limit, moving)` found the right pair

| satellites | moving receiver | receiver at rest |
|---|---|---|
| 8 | 78 % | 100 % |
| 12 | 99 % | 100 % |

In the remaining cases it chose another pair (or a single satellite) that explains the data within the limits as well. With eight satellites and two of them left out the redundancy is only 2, and small slips are partly hidden in the apparent motion. The knowledge that the receiver does not move is worth more than four additional satellites.

## Chapter 15

**15.1** $\alpha=1575.42^2/(1575.42^2-1176.45^2)=2.261$, $\beta=-1.261$, noise factor $\sqrt{\alpha^2+\beta^2}=2.59$, $\lambda_{NL}=299.792/(1575.42+1176.45)=10.89$ cm. The frequencies are farther apart than L1 and L2. The ionospheric delays differ more, and the combination has to amplify the noise less: 2.59 instead of 2.98.

**15.2** Observations: $16\cdot2=32$. Unknowns: 3 coordinates, 1 clock, 1 inter-system bias, 1 zenith wet delay, 16 ambiguities, together 22. Redundancy 10. All of it is in the code: 16 code observations for 6 unknowns, while 16 phases determine 16 ambiguities. At the second epoch 32 observations are added and only one new unknown, the clock (the random walks of the wet delay and the inter-system bias are almost constant). The redundancy grows by 31.

**15.3** The process noise allows $10^{-4}\sqrt{3600}=6$ mm in an hour (one sigma). The front moves the delay by five sigma. The filter still follows, because the many observations of an hour outweigh the process noise, but with a delay, and the height is disturbed for this time. With a noise ten times smaller the change is suppressed almost completely. The filter must put 3 cm of zenith delay somewhere else. It goes into the height (up to about 3 mm per mm for a delay that is not modelled at all) and into the residuals of the low satellites.

**15.4** In a phase equation the clock and the ambiguity both have the coefficient 1, so $+k-k=0$: the predicted phases do not change at all. In a code equation only the clock occurs, so the predicted codes change by $k$. The code determines $k$ as a mean. With $100\cdot8=800$ independent values of 1.5 m: $\sigma_k=1.5/\sqrt{800}=5.3$ cm. This is the size of the $\sigma$ of the single ambiguities in section 15.8.

**15.5** The model places the antenna 5 cm too low above the marker. The observations determine the position of the antenna, so the marker comes out 5 cm too high. The residuals show nothing, because a constant height offset has exactly the signature of the height.

**15.6** With the rows $(-\dot u t_i, -1)$ the normal matrix is

```math
\mathbf N=\frac1{\sigma_L^2}\begin{pmatrix}\dot u^2\sum t_i^2&\dot u\sum t_i\\ \dot u\sum t_i&n\end{pmatrix}.
```

Elimination of $A$ leaves $\frac{\dot u^2}{\sigma_L^2}\bigl(\sum t_i^2-\tfrac1n(\sum t_i)^2\bigr)=\frac{\dot u^2}{\sigma_L^2} n\mathrm{var}(t)$. For many equally spaced values in an interval of length $t$ the variance is $t^2/12$. Hence $\sigma_\delta^2=12 \sigma_L^2/(\dot u^2t^2n)$. With a fixed sampling interval $n\propto t$, so $\sigma_\delta^2\propto t^{-3}$.

**15.7** One adds a column for the inter-system bias (process noise $10^{-3}$ m/√s) and 24 ambiguities. The mean over the start times gives after 30 minutes 4.4 / 2.4 / 6.8 cm with one and 3.3 / 1.7 / 4.0 cm with two constellations (east, north, up): factors 1.3, 1.4 and 1.7. The measured factors for 30 minutes are 58.5/30.8 = 1.9, 20.9/13.8 = 1.5 and 44.5/31.4 = 1.4. More satellites alone would give about $\sqrt2=1.4$.

**15.8** Processing the three hours kinematically with the smoother, once with and once without the wind-up correction, the positions differ by 20, 4 and 16 mm (RMS in east, north, up). In static mode the differences were 17, 10 and 7 mm. The effects are of the same order; in kinematic mode each epoch follows the error of its own moment. A wind-up error that is the same for all satellites, for instance because the receiver antenna turns, goes into the receiver clock and does no harm to the position.

## Chapter 16

**16.1** $\mu=1,\ 1.6469,\ 1.7933$ and $40.308\times10^{16}/f^2=0.162,\ 0.267,\ 0.291$ m per TECU for L1, L2 and L5. At 15° the mapping function is $1/\sqrt{1-(0.934\cos15^\circ)^2}=2.32$, and the delay is $60\cdot2.32\cdot0.291=40.5$ m.

**16.2** The map gives $I=12\cdot0.162=1.95$ m, and the mapping function is 1 near the zenith. So $d=\tilde I-I=-2.3-1.95=-4.25$ m. By (16.3) $b_{r,2}-b_{r,1}=(\mu_2-1) d=0.647\cdot(-4.25)=-2.75$ m, that is $-9.2$ ns. The uncertainty of the map, about 3 TECU, makes $d$ uncertain by 0.5 m.

**16.3** With $\alpha=\mu_2/(\mu_2-1)$ and $\beta=-1/(\mu_2-1)$, $\alpha+\beta=1$ and $\alpha+\beta\mu_2=0$. Hence $\alpha P_1+\beta P_2=g+c dt_r+\alpha b_{r,1}+\beta b_{r,2}+(\alpha+\beta\mu_2)I=g+c dt_r+\dfrac{\mu_2b_{r,1}-b_{r,2}}{\mu_2-1}=g+\tilde t$.

**16.4** The rows of $\mathbf A$ are $(1,\mu_j)$. With the normal matrix $\mathbf N=\mathbf A^\top\mathbf A$ the weights are the first row of $\mathbf N^{-1}\mathbf A^\top$:

```math
\mathbf N=\begin{pmatrix}3&\sum\mu\\ \sum\mu&\sum\mu^2\end{pmatrix},\qquad
w_j=\frac{\sum\mu^2-\mu_j\sum\mu}{3\sum\mu^2-(\sum\mu)^2} .
```

The sum over $j$ is $\bigl(3\sum\mu^2-(\sum\mu)^2\bigr)/\bigl(\dots\bigr)=1$, and $\sum w_j\mu_j=\bigl(\sum\mu^2\sum\mu-\sum\mu\sum\mu^2\bigr)/(\dots)=0$. For L1, L2 and L5 the weights are $2.327,\ -0.360,\ -0.967$, and the noise factor is $\sqrt{\sum w_j^2}=2.55$.

**16.5** $\sigma_G^2=\tfrac14(\sigma_P^2+\sigma_L^2)\approx\tfrac14\sigma_P^2$. With a known ionosphere the best combination is the weighted mean with $a=\sigma_L^2/(\sigma_P^2+\sigma_L^2)\approx10^{-4}$: practically the phase alone. (The phase still has its ambiguity; what is meant is the noise.)

**16.6** 4 TECU per hour are 0.65 m per hour or 0.18 mm/s: 5 mm in 30 s and 54 mm in 300 s. The random walk of 20 mm/√s allows 110 mm and 346 mm. The change through the morning rise is well inside the limits; the change through the motion of the satellites is larger.

**16.7** From (16.10), $g_{k-1}=I_{k-1}-M_{k-1}-t_{k-1}o$. Insert this into $I_k=M_k+t_ko+\varphi g_{k-1}+w_k$ and sort the terms with $o$: (16.12). For $\tau\to\infty$, $\varphi=1$ and $\mathrm{var}(w)=0$: $I_k=I_{k-1}+(M_k-M_{k-1})+(t_k-t_{k-1}) o$. The delay follows the changes of the map exactly, scaled by the offset, and the initial difference of each satellite stays constant. For $\tau\to0$, $\varphi=0$: $I_k=M_k+t_ko+w_k$ with the full variance. Every epoch uses the map anew as an independent observation.

**16.8** After 10 minutes the standard deviations are 6.4 / 6.4 / 23.6 cm instead of 17.0 / 10.2 / 37.0 cm (mean over six start times): factors 2.7, 1.6 and 1.6. At the first epoch the factor is about 4. With known $A_1-A_2$ the phases give the ionosphere directly, $L_1-L_2-(A_1-A_2)=(\mu_2-1)I$, with a noise of millimetres. Then both codes can be corrected, and their mean has the noise $\sigma/\sqrt2$ instead of $2.98 \sigma$: $2.98\sqrt2=4.2$. The ionosphere-free code and phase do not contain $A_1-A_2$ any more, so knowing it does not change them; one would have to bring it back with a third combination. (In the simulation with `combined=True` nothing improves.)

```py
# the changes of the function run; everything else as printed in the chapter
    for i in range(n):
        a, b = 6 + n + i, 6 + 2 * n + i
        Q[a, b] = Q[b, a] = 3600.0
        Q[a, a] = Q[b, b] = 3600.0 + 1e-6
    x[6 + n:6 + 2 * n], x[6 + 2 * n:] = N[:, 0], N[:, 1]        # after N has been drawn
```

## Chapter 17

**17.1** The observations of one epoch are $f$ code and $f$ phase vectors with the same design matrix $\mathbf G$ for the position. If the integers are known, all of them are distances, and the normal matrix of the position is a sum over the observations. Its inverse is

```math
\mathbf Q_{\check b}=\frac1f\left(\frac1{\sigma_P^2}+\frac1{\sigma_L^2}\right)^{-1}(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}.
```

In the float solution every phase vector has its own ambiguity vector $\lambda_j\mathbf a_j$. The design matrix of these ambiguities, $\lambda_j\mathbf I$, can be inverted, so any phase vector can be explained by ambiguities alone. In the reduced normal equations (chapter 4) the phase part is subtracted completely. Only the code remains:

```math
\mathbf Q_{\hat b}=\frac{\sigma_P^2}f(\mathbf G^\top\mathbf C^{-1}\mathbf G)^{-1}.
```

The ratio of the variances is $\sigma_P^2(1/\sigma_P^2+1/\sigma_L^2)=1+\sigma_P^2/\sigma_L^2$. With 0.3 m and 3 mm the ratio of the standard deviations is 100.005.

**17.2** The distance from the nearest integer is 0.31. With $\sigma=0.12$ the odds (17.29) are $\exp(0.38/0.0288)=\exp(13.2)$, about 540 000 to 1. Rounding in general is right with the probability $\mathrm{erf}(0.5/(0.12\sqrt2))=0.99997$. With $\sigma=0.4$ the odds are only $\exp(1.19)=3.3$ to 1, and rounding is right in 79 % of the cases.

**17.3** $\ell=0.070/0.050=1.4$, $d_2=0.050$, $d_1=0.101-0.098=0.003$. Gauss with $\mu=1$: $\ell=0.4$. Exchange: $d_2'=0.003+0.16\times0.050=0.011$ is less than 0.050, yes; $d_1'=0.003\times0.050/0.011=0.01364$ and $\ell'=0.4\times0.050/0.011=1.818$. Gauss with $\mu=2$: $\ell=-0.182$. Exchange: $0.01364+0.0331\times0.011=0.014$ is larger than 0.011, no. The result is

```math
\mathbf Z^\top=\begin{pmatrix}-2&3\\1&-1\end{pmatrix},\qquad \mathbf Q_{\hat z}=\begin{pmatrix}0.014&-0.002\\-0.002&0.011\end{pmatrix}.
```

The correlation goes from 0.985 to $-0.16$. The bootstrapped success rate was 0.975 (conditional standard deviations 0.055 and 0.224 cycles) and is now 0.99998 (0.117 and 0.105 cycles).

**17.4** The rows of the transformation are $(4,-5)$ and $(1,-1)$, its determinant is $-4+5=1$, so it is admissible. The inverse: $N_2=4z_2-z_1$ and $N_1=5z_2-z_1$. The wavelengths are $c/(4f_1-5f_2)=1.83$ m and $c/(f_1-f_2)=0.862$ m. The long wavelength of the first one is no gift: the noise of the two phases and the ionosphere are multiplied by large factors.

**17.5** The test accepts if the float value is within $x_0=0.366$ cycles of any integer. For $\sigma=0.5$ the right integer is accepted with the probability $\mathrm{erf}(x_0/(\sigma\sqrt2))=0.536$, a wrong one with

```math
2\sum_{n\ge1}\left[\Phi\left(\frac{n+x_0}\sigma\right)-\Phi\left(\frac{n-x_0}\sigma\right)\right]=0.200 .
```

In total 73.5 % are accepted, and 0.200/0.735 = 27 % of these are wrong. For $\sigma=0.1$ the test accepts 99.97 %, and only about $2\times10^{-10}$ of them are wrong. The same test with the same threshold is dangerous in one case and unnecessary in the other.

**17.6** *Beginning with the second ambiguity:* $\check a_2=3$, $\hat a_{1|2}=5.55-1.3\times0.42=5.004$, so the result is $(5,3)$. *Beginning with the first:* $\check a_1=6$; the factor is now 0.130/0.173 = 0.751, $\hat a_{2|1}=3.42+0.751\times0.45=3.758$, so the result is $(6,4)$. Bootstrapping gives two different answers. Integer least squares minimises a quadratic form. Exchanging the ambiguities only changes the order in which its terms are written, so the minimum stays the same: $(5,3)$ with the squared distance 1.77, against 26.5 for $(6,4)$.

**17.7** Build $\mathbf D$, $\mathbf A_b$, $\mathbf A_a$ and $\mathbf R$ as in `model`, but with the first $m$ rows of `u`, and call `success(decorrelate(Qa)[2])`:

| satellites | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|
| one frequency | 0.002 | 0.013 | 0.045 | 0.102 |
| two frequencies | 0.340 | 0.893 | 0.980 | 0.991 |

The second frequency helps far more than three additional satellites.

**17.8** Add $1/0.02^2$ to the first three diagonal elements of the normal matrix before inverting it. The standard deviations of the ambiguities fall from 3 to 7 cycles to 0.10 to 0.21 cycles, and the success rate with one frequency rises from 0.10 to 0.99996. If a receiver loses the signals for a moment and its position is still known to centimetres, for example because it stands still or because an inertial sensor bridges the gap, the integers can be found again from a single epoch.

## Chapter 18

**18.1** By (18.5) only the part of $\mathbf e$ counts that points along the baseline, as seen from the satellite: the error must be parallel to the part of $\mathbf b$ that is perpendicular to the line of sight. An error along the line of sight, or perpendicular to both, cancels. With $\rho$ = 21 000 km the factor $b/\rho$ is $2.4\times10^{-4}$ for 5 km. The errors are at most 0.36 mm, 3.6 mm and 36 mm. For 1 mm over 500 km the orbit must be good to 1 mm times 21 000/500, that is 42 mm. Precise orbits fulfil this.

**18.2** To satellite 1:

```math
\mathbf D=\begin{pmatrix}-1&1&0&0\\-1&0&1&0\\-1&0&0&1\end{pmatrix},\qquad \sigma^2\mathbf D\mathbf D^\top=\begin{pmatrix}32&16&16\\16&32&16\\16&16&32\end{pmatrix}\text{mm}^2.
```

Let $d_2,d_3,d_4$ be these differences. The differences to satellite 3 are $x_1-x_3=-d_3$, $x_2-x_3=d_2-d_3$ and $x_4-x_3=d_4-d_3$, hence

```math
\mathbf M=\begin{pmatrix}0&-1&0\\1&-1&0\\0&-1&1\end{pmatrix},\qquad \det\mathbf M=1 .
```

The covariance matrix of the new differences, $\mathbf M(\sigma^2\mathbf D\mathbf D^\top)\mathbf M^\top$, is again the matrix with 32 on the diagonal and 16 elsewhere. This must be so, because no satellite is distinguished.

**18.3** In 0.8 ms the range changes by up to 800 m/s times 0.0008 s, which is 0.64 m. For a rising satellite the distance decreases, for a setting one it increases, and at the highest point of the arc it does not change. The clock parameter is one number for all satellites. It absorbs only the mean of these errors; differences of up to a metre between the satellites remain.

**18.4** The matrix inversion lemma (4.39) with a single column $\mathbf m$ gives

```math
\mathbf R^{-1}=\frac1{\sigma_L^2}\left(\mathbf I-\frac{\sigma_I^2\,\mathbf m\mathbf m^\top}{\sigma_L^2+\sigma_I^2\,\mathbf m^\top\mathbf m}\right).
```

With $\mathbf 1^\top\mathbf 1=2$, $\mathbf 1^\top\mathbf m=1+\mu$ and $\mathbf m^\top\mathbf m=1+\mu^2$ we get (18.13). For $\sigma_I=0$ the bracket is 2. For $\sigma_I\to\infty$ it becomes $2-(1+\mu)^2/(1+\mu^2)=(\mu-1)^2/(1+\mu^2)$, which is (18.14). $\sigma_g=\sigma_L$ requires that the bracket is 1, so $\sigma_I^2(1+\mu)^2=\sigma_L^2+\sigma_I^2(1+\mu^2)$. This gives $2\mu\sigma_I^2=\sigma_L^2$ and $\sigma_I=\sigma_L/\sqrt{2\mu}=1.65$ mm. At 3 mm/km this is a baseline of 550 m.

**18.5** `fit(lambda s, x, b, sin_e: 0.001 / sin_e, base, frame, 0 * frame[0], mask)` gives for the height 3.7 mm (5°), 3.2 mm (10°), 2.8 mm (15°) and 1.9 mm (30°), and at most 0.1 mm for the horizontal components. Low satellites increase the magnification. They are nevertheless useful, because they allow the zenith delay to be estimated.

**18.6** A wrong antenna height is a constant vertical shift of the antenna. It fits all observations perfectly: the software determines the position of the antenna correctly and then subtracts the wrong height. Integers, ratio, residuals and standard deviations are as good as before. The coordinates of the mark are 0.45 m too low. The error is revealed only by information from outside: a second set-up with another antenna height, a known point, or the closure with other baselines ([chapter 22](22-network-adjustment.md)).

**18.7** Use only the first column of the code and phase differences, one block of each kind in $\mathbf W$ and $\mathbf A$, and $\lambda_1\mathbf I$ for the ambiguities. Perhaps surprisingly, all 360 epochs are right (largest error 13 mm, in the height), although the float position has an RMS of 18, 22 and 48 cm. 342 epochs pass the ratio test, and none of these is wrong. The formal success rate with 0.3 m and 3 mm is only 36 % for the nine satellites of a typical epoch. But the real noise is much smaller. With 0.12 m for the code and 1 mm for the phase, which fits the observed scatter, the formula gives 99.9 % for a typical epoch. A success rate is only as good as the assumed standard deviations. With a simple antenna in a street the numbers would be different.

**18.8** In `one_epoch`, give `calculated` for the rover the time `t - np.timedelta64(4, "ms")`, leave the time of the base as it is, and subtract `C * 0.004` from the code and the phase (in metres) of the rover. The positions change by less than $10^{-7}$ m: code and phase of all satellites change by the same amount, so the double differences are the same, and the times of emission (18.18) are the same too. If only the time tag is changed, the satellites are calculated at wrong places, and the distances are wrong by up to 3 m. The float positions change by up to 4.7 m, the "fixed" ones by up to 10 m, and the median of the ratio falls from 44 to 1.1.

**18.9** With the antennas across the keel the vector points to starboard; its direction gives the heading (plus 90°), its inclination the roll. Heading: $0.002/12$ rad = 0.010°. Roll: $0.005/12$ rad = 0.024°. In 0.5 ms the ship moves by 5 mm in the direction of the keel, which is sideways for this vector: the heading is wrong by $0.005/12$ rad = 0.024°, more than twice its standard deviation. For antennas along the keel the 5 mm only change the length. The heading remains right.

## Chapter 19

**19.1** $\lambda_{NL}=c/(f_1+f_2)=10.77$ cm, $\lambda_{WL}=c/(f_1-f_2)=81.4$ cm, $\beta_{WL}=cf_2/(f_1^2-f_2^2)=35.3$ cm. A wide lane that is wrong by one changes the narrow lane by $\beta_{WL}/\lambda_{NL}=f_2/(f_1-f_2)=3.278$ cycles. The fractional part is 0.28 cycles or 3 cm. It is noticed when the float solution is good to about 0.1 cycles, that is later than for GPS L1/L2 (0.47), but the situation is better than for E1/E5a (0.05).

**19.2** The bias is subtracted: $12.36+0.72=13.08$, so $\nabla N_{WL}=13$. Then $\beta_{WL}\nabla N_{WL}=0.37748\times13=4.9073$ m, and $(6.442-4.9073-0.031)/0.106953=14.06$, so $\nabla N_1=14$. The fixed value is $14\times0.106953+4.9073+0.031=6.4356$ m, 6 mm less than the float one.

**19.3** The bracket of (19.7) consists of a phase part and a code part. With $\mu_1=1$ and $\mu_2=f_1^2/f_2^2$ they change by

```math
\frac{-f_1\mu_1g+f_2\mu_2g}{f_1-f_2}=\frac{f_1}{f_2}\cdot\frac{f_1-f_2}{f_1-f_2}\,g=\frac{f_1}{f_2}\,g,\qquad
\frac{f_1\mu_1g+f_2\mu_2g}{f_1+f_2}=\frac{f_1}{f_2}\cdot\frac{f_2+f_1}{f_1+f_2}\,g=\frac{f_1}{f_2}\,g .
```

The difference is zero. In the ionosphere-free combinations the change is $\pm(\alpha_1\mu_1+\alpha_2\mu_2)g$, and $\alpha_1+\alpha_2f_1^2/f_2^2=(f_1^2-f_1^2)/(f_1^2-f_2^2)=0$.

**19.4** Let the new clock be the old one minus $d^s$ (in metres). In terms of the new clock, written with a bar, the equations are

```math
\begin{aligned}
L_{IF}&=\rho+c\,d\tilde t_r-c\,d\bar t^s+T+\lambda_{NL}N_1+\beta_{WL} N_{WL}+d_r,\\
P_{IF}&=\rho+c\,d\tilde t_r-c\,d\bar t^s-d^s+T .
\end{aligned}
```

The phase contains no satellite bias any more, and the code residual contains $-d^s$. Whole narrow lanes can be moved into $N_1$, so $d^s$ is at most half a narrow lane, 5 cm. The noise of the ionosphere-free code is about a metre, and its weight in the solution is small. So 5 cm do no harm.

**19.5** The range changes by 40.0 mm at the nadir angle 0° and by $40\cos14^\circ=38.8$ mm at 14°. The common part of about 39.4 mm is a constant for each satellite. The float ambiguity absorbs it. For the integers it is 0.37 narrow-lane cycles, which is fatal. What remains is $\pm0.6$ mm, which no float solution would ever show.

**19.6** One needs $(0.25/0.10)^2=6.25$ independent values. According to (4.26) with $q=e^{-\Delta t/\tau}$, $m$ values with the interval $\Delta t$ are worth $m(1-q)/(1+q)$ independent ones, which is about $m\Delta t/(2\tau)$. So the duration must be 6.25 times 10 minutes, about an hour. For a high satellite with 0.12 cycles a quarter of an hour is enough.

**19.7** With 50 repetitions the scatter of the estimated biases (wide lane / narrow lane, in cycles) was about 0.040 / 0.036 with 3 stations, 0.020 / 0.024 with 10, 0.012 / 0.013 with 30 and 0.007 / 0.008 with 100. It falls with the square root of the number of stations. (When comparing with the true values, remember that a wide-lane bias that differs by $m$ cycles belongs to a narrow-lane bias that differs by $m\beta_{WL}/\lambda_{NL}$.) If only $w$ is increased by one cycle, all $N_{WL}$ decrease by one, the narrow lanes move by 3.53 cycles, and with the old $d$ they lie almost half a cycle away from the integers. No user could fix a narrow lane with this pair.

**19.8** An equal error on both phases enters the wide-lane phase with the factor $(f_1-f_2)/(f_1-f_2)=1$. The wide lane changes by $0.027/\lambda_{WL}=0.03$ cycles, which nobody would notice. The narrow lane changes by $(\alpha_1+\alpha_2)0.027/\lambda_{NL}=0.25$ cycles. In the picture of section 19.9 this satellite would stand alone, a quarter of a cycle away from the others. A changed antenna offset of 27 mm produces an error of this size.

## Chapter 20

**20.1** From (20.1): channel $-4$ has $f_1=1599.7500$ MHz and $f_2=1244.2500$ MHz. The wavelengths are $\lambda_1=18.7400$ cm, $\lambda_2=24.0942$ cm, the wide lane
$c/(355.5\ \mathrm{MHz})=84.330$ cm, the narrow lane $c/(2844\ \mathrm{MHz})=10.5412$ cm. Channel $+6$: $f_1=1605.3750$ MHz, $f_2=1248.6250$ MHz, $\lambda_1=18.6743$ cm, $\lambda_2=24.0098$ cm, wide lane
84.034 cm, narrow lane 10.5043 cm. All wavelengths differ by the same factor $2854/2844=1.0035$, because $f_1$ and $f_2$ contain the same factor $1+k\delta$.

**20.2** By (20.8) the error is $M\lambda_0\delta(k_i-k_r)=40\cdot0.0657\cdot8=21.0$ mm on G1 and $40\cdot0.0845\cdot8=27.0$ mm on G2. In cycles both are 0.112: the error in cycles is about $M\delta(k_i-k_r)$, which does not depend on
the band. (a) No problem: the error is linear in the channel number and is absorbed by the estimated rate, which changes by $40\cdot0.0657=2.6$ mm per channel. (b) Yes: 0.11 cycles are several times the noise and make the integers uncertain; for satellites 13 channels
apart it is 0.18 cycles. A datum computed from the code is normally not wrong by more than a few cycles, unless code and phase have an offset.

**20.3** Let the first receiver be the rover. By (20.16) $\gamma=-\delta(-71.94-0)=+25.26$ mm per channel. The datum is off by $71.94/0.187136=384.4$ cycles. Half a cycle is 93.6 mm on G1, which is reached at
$93.6/25.26=3.7$ channels: from a distance of four channels on, the nearest integer is a wrong one.

**20.4** In cycles, (20.13) reads $\phi_i=N_i+q_id/\Lambda+\gamma k_iq_i/\Lambda$ with $q_i=2848+k_i$. The coefficients (20.11) satisfy $\sum c_i=0$ and $\sum c_ik_i=0$, hence $\sum c_iq_i=2848\sum c_i+\sum c_ik_i=0$ and $d$ disappears. For the bias,

```math
\frac{\gamma}{\Lambda}\sum_ic_ik_i(2848+k_i)=\frac{\gamma}{\Lambda}\left(2848\sum_ic_ik_i+\sum_ic_ik_i^2\right)=\frac{\gamma}{\Lambda}\sum_ic_ik_i^2
```

For the channels $-7,0,6$ the coefficients are $-6,13,-7$, and $\sum c_ik_i^2=-6\cdot49-7\cdot36=-546$. With $\gamma=0.025$ m and $\Lambda=532.96$ m the rest is $-0.026$ cycles, much less than the noise of the combination ($\sqrt{36+169+49}=16$ times that
of one phase). The combination is an integer whatever the rate is. For the search this means: with three satellites there is only one such combination that can contradict a wrong solution, with $m$ satellites there are $m-2$. These combinations decide whether a minimum of $J$ is
deep. The rate itself is determined only together with the choice of $M$ and $n$ in (20.12).

**20.5** Let $\bar y_1$ be the mean of the first $n_1$ values and $\bar y_2$ the mean of all $n_2$, each value with the variance $\sigma^2$. Then $\bar y_2=(n_1\bar y_1+(n_2-n_1)\bar y')/n_2$ with the mean $\bar y'$ of the additional values, and
$\bar y_1-\bar y_2=\frac{n_2-n_1}{n_2}(\bar y_1-\bar y')$. The two means on the right are independent:

```math
\mathrm{Var}(\bar y_1-\bar y_2)=\left(\frac{n_2-n_1}{n_2}\right)^2\left(\frac{\sigma^2}{n_1}+\frac{\sigma^2}{n_2-n_1}\right)
=\left(\frac{n_2-n_1}{n_2}\right)^2\frac{n_2\,\sigma^2}{n_1(n_2-n_1)}=\frac{(n_2-n_1)\sigma^2}{n_1n_2}=\frac{\sigma^2}{n_1}-\frac{\sigma^2}{n_2}
```

which is $Q_1-Q_2$.

**20.6** From (20.25), $\dfrac{\beta_{WL}}{\lambda_{NL}}=\dfrac{cf_2}{(f_1-f_2)(f_1+f_2)}\cdot\dfrac{f_1+f_2}{c}=\dfrac{f_2}{f_1-f_2}$. For GLONASS $f_1/f_2=9/7$, so the ratio is $7/(9-7)=3.5$ for every channel. If the wide-lane integer is wrong by one, the narrow-lane value changes by 3.5 cycles:
its fractional part is off by half a cycle, the worst possible error, and the ambiguity cannot be fixed. If it is wrong by two, the change is 7 cycles, an integer. The narrow lane then looks perfectly good, but its integer is wrong by 7, and nothing in the
fractional parts shows it. ($N_1$ and $N_2$ are then both wrong in such a way that the ionosphere-free combination stays the same: $9\cdot7-7\cdot9=0$.)

**20.7** (a) With the same seeds and 20 epochs: 4 satellites, errors of 5 mm: 7 wrong rates of 200, median contrast 7.2; errors of 12 mm: 100 of 200, contrast 2.3. 9 satellites: 0 and 9 of 200, contrast 7.4 and 2.6. The nine wrong ones are only a little more than 2 mm per channel off, the
wrong ones with four satellites mostly by 30 to 40 mm. (b) With nine satellites on even channels about half of the rates are wrong, all by about 0.094 m, and the contrast is 1.1. If all differences $k_i-k_r$ are even, a change of $\gamma$ by *half* a wavelength changes the double differences by whole cycles. The period of $J$
(property 2) is then half as long, and the interval of one wavelength contains two equally good minima. The contrast exposes it: a rule that asks for 2.5 rejects every case. The remedy is a satellite with an odd channel number.

**20.8** Two groups with 4 and 7 satellites: $3+6=9$ integer double differences instead of 10. In the second case every receiver treats its eleven satellites alike; the difference between the two signals is common to all satellites and disappears in the double difference: 10 integers.
(This assumes that the phases of the two signals are aligned, as RINEX 3 demands.)

## Chapter 21

**21.1** By (21.2) the error is at most $\lVert\mathbf b\rVert/\rho$ times 2 m. With $\rho$ = 22 000 km: 0.9 mm for 10 km, 9 mm for 100 km, 91 mm for 1000 km. It reaches 5 mm at 0.005/2 times 22 000 km, that is at 55 km. (This is the largest possible value; usually only a part of the orbit error is perpendicular to the line of sight and
parallel to the baseline.)

**21.2** The weight of A is $30/80=0.375$, the correction $0.375\times48=18.0$ mm. If the ambiguity is wrong by one cycle, the value of A is $48+190.3=238.3$ mm and the correction 89.4 mm. The double difference of the rover is wrong by $0.375\times190.3=71.4$ mm, more than a third of a cycle. No integer of the rover can absorb this.

**21.3** $\mu_2=(1575.42/1227.60)^2=1.6469$. By (21.21) $I=(-62+108)/0.6469=71.1$ mm and $n=-62+71.1=9.1$ mm. The code corrections are $n+I=80.2$ mm on L1 and $n+\mu_2I=126.2$ mm on L2. Test: $n-\mu_2I=9.1-117.1=-108$ mm.

**21.4** For the triangle, (21.17) with $\mathbf x_u=\mathbf x_a$ has the solution $w_a=1$, $w_b=0$, because $\mathbf x_a$ and $\mathbf x_b$ are linearly independent. Hence $\hat e_u=r_a$. The plane returns $\mathbf x_a\cdot\hat{\mathbf g}=r_a-\hat v_a$, where $\hat v_a$ is the residual of the adjustment at station $a$. With more than two auxiliary
stations there are more values than unknowns, and the residuals are in general not zero. The same is true for the linear combination, which by (21.14) is an adjusted plane as well. Both methods therefore *smooth*: they treat deviations from a plane as noise. This is right for real noise and wrong for a wave in the ionosphere. A rover directly beside a reference
station gets a correction that contradicts this station.

**21.5** At the centre of gravity $\mathbf x_u=\frac1{n+1}\sum_i\mathbf x_i$. The weights $\alpha_i=1/(n+1)$ satisfy both conditions of (21.10). They are also those with the smallest sum of squares, since for a fixed sum of 1 the sum of squares is smallest if all weights are equal. As the solution is unique, it is this one. If the centre of gravity is the master itself, then
$\mathbf x_u=\mathbf0$, and (21.16) gives $\mathbf w=\mathbf0$: the plane through the master uses the master only. The linear combination gives the mean of all stations, with a noise that is $\sqrt{n+1}$ times smaller.

**21.6** The largest curvature of a wave $A\sin(2\pi x/\Lambda_w)$ is $q=A(2\pi/\Lambda_w)^2$. From $\frac18qD^2=0.02$ m follows $D=\sqrt{0.16/q}$. (a) $q=4.93\times10^{-5}$ m/km², $D=57$ km. (b) $q=1.18\times10^{-4}$ m/km², $D=37$ km. The length of the wave matters more than its amplitude: $D\propto\Lambda_w/\sqrt A$.

**21.7** The integers of the network are right in 236 of 300 epochs. In the wide lane an ionospheric error is larger than on L1 by the factor $f_1/f_2=1.28$. The double differences of the baselines contain up to several decimetres at low elevation. From 34 cm on L1, i.e. 43 cm in the wide lane, half a wavelength is reached, and rounding finds the wrong integer. A real network avoids part of
this by filtering over time. With the 236 good epochs only:

| | 95 % of the errors below | all below 1/4 cycle | position |
|---|---:|---:|---:|
| nothing | 114 mm | 25 % | 43.6 mm |
| linear combination | 64 mm | 47 % | 26.6 mm |
| plane | 43 mm | 86 % | 15.1 mm |
| triangle | 43 mm | 85 % | 15.9 mm |

With `rng = np.random.default_rng(21)` as in the text. A good network result is not guaranteed even if its own integers are right.

**21.8** The factor is 0.50 at the centre of gravity of the stations, east 14.5 km, north 6.75 km: this is $1/\sqrt4$ (exercise 21.5). It reaches 1 at a distance of 37 to 61 km from there, depending on the direction, close to the edge of the network (it is 0.90 at A and C, 1.00 at B). At the corners of the grid it is up to 5.3. Outside the network a
correction soon becomes noisier than the observation it is meant to improve, even if the errors were perfectly linear.

```python
import numpy as np
stations = np.array([[0.0, 0.0], [-20.0, 45.0], [48.0, 22.0], [30.0, -40.0]])
B = np.vstack([np.ones(4), stations.T])
g = np.arange(-150, 151, 1.0)
X, Y = np.meshgrid(g, g)
alpha = np.einsum("ij,jab->iab", np.linalg.solve(B @ B.T, B).T, np.stack([np.ones_like(X), X, Y]))
factor = np.sqrt((alpha ** 2).sum(axis=0))
i = np.unravel_index(factor.argmin(), factor.shape)
print(factor.min(), X[i], Y[i], factor.max())
```

```text
0.5000905031899406 14.0 7.0 5.337359065520938
```

## Chapter 22

**22.1** The parts are proportional to the variances, $1:1:9$. Of the misclosure of 6 mm, AB and AC get $6/11=0.5$ mm each and BC gets $54/11=4.9$ mm. To see it, minimise $v_1^2/\sigma_1^2+v_2^2/\sigma_2^2+v_3^2/\sigma_3^2$ under the condition that the $v$ add up to the misclosure: each $v_i$ becomes proportional to $\sigma_i^2$. The same argument gives the redundancy numbers $\sigma_i^2/\sum\sigma^2$: $\frac1{11},\ \frac1{11},\ \frac9{11}$. The accurate baselines are hardly controlled by an inaccurate one.

**22.2** The adjusted height is the mean, with the standard deviation $4/\sqrt2=2.8$ mm. The residuals are $\pm12$ mm. Their standard deviation is $\sigma\sqrt r=4\sqrt{0.5}=2.8$ mm, the standardised residuals are $\pm4.2$. This is beyond 3.29, so something is wrong with one of the baselines (or with the coordinates of A or B). Which one cannot be decided, since both values are equal. A third baseline is needed.

**22.3** $4\cdot6=24$ independent baselines. With one fixed station there are 6 unknown stations, the redundancy is $3 (24-6)=54$. All pairs give $4\cdot21=84$ baselines and an apparent redundancy of $3 (84-6)=234$. The computed standard deviations are too small by $\sqrt{7/2}=1.9$.

**22.4** The normal matrix of all $n$ stations is $\mathbf N=\frac1q (n\mathbf I-\mathbf J)$ with $\mathbf J\mathbf J=n\mathbf J$. The matrix $\mathbf Q=\frac qn (\mathbf I-\frac1n\mathbf J)$ has the two properties that lead to (22.6): $\mathbf N\mathbf Q=\frac1n (n\mathbf I-\mathbf J)(\mathbf I-\frac1n\mathbf J)=\mathbf I-\frac1n\mathbf J=\mathbf I-\mathbf G^\top\mathbf G$, and its columns add up to zero, $\mathbf G\mathbf Q=\mathbf 0$. The diagonal element is $\frac qn (1-\frac1n)=q\frac{n-1}{n^2}$. With a fixed station it is $\frac{2q}n$, about twice as much: that is the variance of a difference of two stations, the other one that relative to the centre.

**22.5** The mean of the variances is 26 mm², $h=\sqrt{\frac14(36-16)^2+10^2}=14.14$ mm². $\sigma_{\max}=\sqrt{40.14}=6.3$ mm, $\sigma_{\min}=\sqrt{11.86}=3.4$ mm. $\tan2\alpha=20/20$ with both signs positive, so $2\alpha=45^\circ$ and the azimuth is $22.5^\circ$. The 95 % ellipse has the half-axes $2.448\cdot6.34=15.5$ mm and $2.448\cdot3.44=8.4$ mm. With $f=9$ equation (22.23) gives $k=\sqrt{9 (0.05^{-2/9}-1)}=2.918$, and the half-axes are 18.5 mm and 10.0 mm, 19 % more. The azimuth is the same.

**22.6** Whitened observations have equal weights, so that (14.14) and (14.16) apply. With a single satellite (observation) $i$ in the group, $\mathbf r'=\mathbf r-\mathbf M_{:,i} \hat s$ with $\hat s=r_i/M_{ii}$. Then

```math
\lVert\mathbf r'\rVert^2=\lVert\mathbf r\rVert^2-2\hat s\,\mathbf M_{:,i}^\top\mathbf r+\hat s^2\,\mathbf M_{:,i}^\top\mathbf M_{:,i}
=\lVert\mathbf r\rVert^2-2\hat s\,r_i+\hat s^2M_{ii}=\lVert\mathbf r\rVert^2-\frac{r_i^2}{M_{ii}},
```

where $\mathbf M_{:,i}^\top\mathbf r=r_i$ and $\mathbf M_{:,i}^\top\mathbf M_{:,i}=M_{ii}$ were used. The last term is $t_i^2$, since $M_{ii}$ is the variance of $r_i$.

**22.7** With the seeds 0 to 199 the wrong baseline was found in 176 cases, and in 3 cases a good baseline was removed. With a wrong height of 2 cm it was found only 16 times. This agrees with the smallest detectable error of 38 mm: an error of 50 mm is found in most cases, one of 20 mm rarely. Without any error a good baseline was removed in 4 of 200 cases.

**22.8** Every session now contains the same error of C. In the baselines AC, BC, DC and CE it is consistent. For the seed of the example the variance factor is 5.1, no test value exceeds 2.3, and nothing is removed. The height of C is wrong by 42 mm with a standard deviation of 3.6 mm. The adjustment has no means to see it. Only a new set-up of the antenna, a direct measurement of the height difference by another method, or a point with known height reveals it.

## Chapter 23

**23.1** The denominator is $1-0.00266\cos93.8^\circ-0.28\times10^{-6}\cdot980=0.99990$, so ZHD $=0.0022768\cdot905.3/0.99990=2.0614$ m and ZWD $=139.6$ mm. $Q=10^6/\bigl(461522 (3739/272+0.221)\bigr)=0.1551$, PWV $=21.7$ mm.

**23.2** The hydrostatic delay is $2\cdot2.28=4.6$ mm too large, the wet delay 4.6 mm too small, and the water vapour $0.156\cdot4.6=0.7$ mm too small.

**23.3** Without $k_2'$: $Q=10^6T_m/(\rho_wR_vk_3)=T_m/(1000\cdot461.522\cdot3739/10^6)=T_m/1725.6$. At 273 K this is 0.1582 instead of 0.1557. The approximation is 1.6 % too large, the ratio of $k_2'=0.221$ to $k_3/T_m=13.7$.

**23.4** $q=40.31\times10^{16} (1/f_{5}^2-1/f_1^2)=0.1288$ m per TECU. 12 ns are 3.60 m, so $3.60/0.1288=27.9$ TECU. On E1 this is a shift of the slant delays by $27.9\cdot0.1624=4.5$ m.

**23.5** $F(80^\circ)=1.0126$ and $F(25^\circ)=1.7910$. The two equations $41.0=1.0126 V+B$ and $55.0=1.7910 V+B$ give $V=14.0/0.7783=18.0$ TECU and $B=22.8$ TECU. If the low satellite sees 3 TECU more, $55.0=1.7910 (V+3)+B$, so $V=(14.0-5.37)/0.7783=11.1$ TECU and $B=29.8$ TECU. A gradient that looks harmless changes the bias by 7 TECU. One pair of satellites is far too little for a calibration.

**23.6** One cycle on both is $\lambda_2-\lambda_1=5.39$ cm or 0.513 TECU. Two cycles in 30 s are a single ROT value of $2\cdot0.513/0.5=2.05$ TECU/min. With ten values in the window ROTI is $2.05\sqrt{0.1\cdot0.9}=0.62$, above the usual threshold for irregularities. At 60 s one cycle gives 0.513 TECU/min, and with five values $0.513\sqrt{0.2\cdot0.8}=0.21$.

**23.7** With one epoch every five minutes and a mask of 20° there are about 1500 values. With (23.15) alone: $V=20.9$ and $B=29.1$ TECU, an error of the bias of 0.9 TECU. With the additional column $F\cdot x$ for the gradient the simulation returns 20.0, $-0.5$ and 30.0 exactly, because the model is now complete. (The error of the first solution is small because over a day the pierce points lie on both sides of the station; their mean latitude difference is only $-0.5°$. With a short session or a one-sided sky it is larger.)

```python
lat, lon = np.radians(47.0), np.radians(8.0)
enu = np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

def directions(t, a=26.56e6, inc=np.radians(55.0)):
    """Unit vectors (east, north, up) to 24 satellites in six orbital planes, as in chapter 16."""
    i, j = np.divmod(np.arange(24), 4)
    node = 2 * np.pi * i / 6 - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / 4 + i / 24) + np.sqrt(3.986004418e14 / a**3) * t
    r = a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                             np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])
    d = r @ enu.T - np.array([0, 0, 6371e3])
    return d / np.linalg.norm(d, axis=1)[:, None]

def F(e):
    return 1 / np.sqrt(1 - (6371 / (6371 + 506.7) * np.sin(0.9782 * (np.pi / 2 - e)))**2)

rows, y = [], []
for t in np.arange(0, 86400, 300):
    u = directions(t)
    u = u[u[:, 2] > np.sin(np.radians(20))]
    e, a = np.arcsin(u[:, 2]), np.arctan2(u[:, 0], u[:, 1])
    psi = np.pi / 2 - e - np.arcsin(6371 / 6821 * np.cos(e))
    x = np.degrees(np.arcsin(np.sin(lat) * np.cos(psi) + np.cos(lat) * np.sin(psi) * np.cos(a)) - lat)
    rows.append(np.column_stack([F(e), np.ones(e.size), F(e) * x]))
    y.append((20 - 0.5 * x) * F(e) + 30)
A, y = np.vstack(rows), np.concatenate(y)
print(np.linalg.lstsq(A[:, :2], y, rcond=None)[0], np.linalg.lstsq(A, y, rcond=None)[0])
```

```text
[20.93852406 29.05524167] [20.  30.  -0.5]
```

**23.8** $12/0.1585=76$ mm of zenith delay in an hour. The process noise of $10^{-4}$ m/√s allows 6 mm in an hour, so this is 13 sigma. The filter would follow too slowly and put a part into the height. For such weather one would increase the noise of the wet delay by a factor of three to ten, at the price of a noisier height and noisier zenith delays on normal days. In static processing with smoothing the harm is smaller, because the position is constrained by the whole day.

## Chapter 24

**24.1** By (24.4) $C=\sqrt{2.1^2+1.4^2}=2.52$ mm. $\mathrm{atan2}(1.4,-2.1)=2.554$ rad (second quadrant: the cosine is negative, the sine positive). Divided by $2\pi$: 0.406 years or 148 days, that is about 28 May.

**24.2** With 52 positions per year, $N=156$ after 3 years and $\sigma_v=\sqrt{12}\cdot5/(3\sqrt{156})=0.46$ mm per year; after 10 years ($N=520$) 0.076 mm per year. Setting $\sigma_v=0.1$ in $\sqrt{12}\cdot5/(T\sqrt{52T})$ gives $T^{3/2}=24.0$ and $T=8.3$ years. For flicker noise the table of section 24.6 gives for 4, 8 and 16 years
$5\times(0.260,\ 0.123,\ 0.059)=1.30,\ 0.62,\ 0.30$ mm per year. Interpolated with $1/T$: about 1.7 mm per year after 3 years and 0.5 mm per year after 10 years. (Computed directly: 1.78 and 0.48.) For 0.1 mm per year one would need almost 50 years. The simple formula is wrong by a factor of 4 after 3 years and 6 after 10 years: the longer the series,
the more it exaggerates.

**24.3** From (24.10) with $C=6$ mm: 11.5 mm per year for 1 year, 1.1 for 1.5 years, 2.9 for 2 years, 0.7 for 4 years. If at most two years are possible, 1.5 years are better than 2 with respect to the seasonal motion. (With respect to the noise the longer series is better. If the seasonal terms are estimated, as they should be, two years are preferable.)

**24.4** Let $N$ be even and $t_i-\bar t=(i-\frac{N+1}{2})\Delta$. The step adds $g$ to the second half. The numerator is $g\sum_{i>N/2}(t_i-\bar t)$. The second half has $N/2$ values with the mean $N\Delta/4$, so the numerator is $gN^2\Delta/8$. The denominator is $\Delta^2N(N^2-1)/12\approx\Delta^2N^3/12$. The quotient is
$\frac{12g}{8N\Delta}=1.5g/T$ with $T=N\Delta$. This is (24.31) for $q=\frac12$.

**24.5** From (24.17) with $\kappa=1$: $h_0=1$, $h_1=\frac12$, $h_2=\frac12\cdot\frac{1.5}{2}=\frac38$. With the rows $(1,0,0)$, $(\frac12,1,0)$, $(\frac38,\frac12,1)$ of $\mathbf U$ the scalar products are

```math
\mathbf J=\begin{pmatrix}1&0.5&0.375\\0.5&1.25&0.6875\\0.375&0.6875&1.390625\end{pmatrix}
```

For random walk all $h_i=1$. Row $i$ of $\mathbf U$ consists of $i$ ones followed by zeros. The scalar product of the rows $i$ and $j$ counts the places where both have a one, and this is the smaller one of $i$ and $j$. (In words: the values at $i$ and $j$ have all steps up to the earlier epoch in common.)

**24.6** (a) $1.5\cdot8/3=4.0$ mm per year; spoilt slopes: $1/(3-1)$, that is 50 %, the limit of what a median can bear. (b) $1.5\cdot8/10=1.2$ mm per year; spoilt slopes $1/9$, that is 11 %. A long series protects against single steps in both methods.

**24.7** One possible result (random numbers `default_rng(24)`, noise that began 600 weeks before the series): scatter 3.9 mm, stated with white noise 0.085 mm per year, true scatter of the velocities 0.54 mm per year, a factor of 6. With flicker noise 0.51 is stated and 0.52 is found. With daily positions over four
years the factor was 9. It is smaller here because there are fewer positions; it would grow with the length of the series, because white noise promises $T^{-3/2}$ and flicker noise only about $T^{-1}$.

**24.8** With `rng = np.random.default_rng(7)`, without outliers, and steps of $+10$ mm at 21.9 and $-10$ mm at 22.9: least squares 13.26 (clean series 12.43), median of slopes 12.77 (clean 12.41). By (24.31) the two steps contribute to a straight line $\frac{60}{4}(0.475\cdot0.525-0.725\cdot0.275)=+0.75$ mm per year: they nearly cancel, because both are
close to the middle and have opposite signs. For the median, one third of all slopes is 10 mm per year too large, one third 10 too small, and only one third is good. The median still lies among the good ones because the errors are symmetrical. But the spread of the slopes is large, and the stated uncertainty rises from 0.7 to 6.0 mm per year. It
says honestly that something is wrong. The least-squares fit without noise model would not say so.

## Chapter 25

**25.1** From the example in section 25.2: roll $=\arctan(-0.51/9.79)=-3.0°$, so the left side is lower, and pitch $=\arcsin(0.17/9.80)=1.0°$, nose up. An error of 1 mg is a thousandth of gravity and tilts the result by 0.001 rad, that is 0.06°.

**25.2** The horizontal part is $2\omega_Ev\sin\varphi=2\cdot7.292\cdot10^{-5}\cdot80\cdot\sin41°=7.7\cdot10^{-3}$ m/s², to the right of the motion, here to the east. In 60 s it gives $\frac12\cdot0.0077\cdot60^2=13.8$ m.

**25.3** A change of the velocity $\delta v$ at the time $s$ shifts the position at the time $t$ by $(t-s)\delta v$. The changes at different times are independent, so the variances are added:

```math
\sigma_r^2=\int_0^tN_a^2(t-s)^2\,ds=N_a^2\frac{t^3}{3} .
```

A change of the tilt $\delta\theta$ at the time $s$ causes from then on the acceleration $g\,\delta\theta$, and at the time $t$ the shift $\frac12g\,\delta\theta(t-s)^2$. Hence

```math
\sigma_r^2=\int_0^tN_g^2\,\frac{g^2(t-s)^4}{4}\,ds=g^2N_g^2\frac{t^5}{20} .
```

**25.4** The gap lasts 50 s. The formulas give 63 m (consumer), 21 m (industrial), 1.95 m (tactical) and 0.4 m (navigation): the tactical class is just sufficient. With half of the gap, 25 s, they give 8.6, 2.9, 0.4 and 0.1 m. After smoothing the industrial class is enough for 3 m. In practice it is better still, because in the middle
two results meet and are averaged. With the vehicle constraint of section 25.9 much cheaper sensors can do it.

**25.5** (a) The heading only turns the measured specific force. Without horizontal acceleration there is nothing to turn, and the velocity comes from the satellites. (b) The velocity decreases by 6 m/s. The filter computes this change in a direction that is wrong by 1°, so $6\cdot\sin1°=0.10$ m/s across the direction of motion are wrong. This is more than three times the noise of the Doppler velocity and therefore visible.

**25.6** The satellites give the right position of the antenna. The filter subtracts a lever arm that is 10 cm too short, so the computed IMU is 10 cm too far ahead: to the north when driving north, to the east when driving east. When the vehicle turns, the wrong position would have to jump from one direction to the other, but the measured forces show no such motion.
The residuals change with the heading. As the error is constant in the body axes, the three components of the lever arm can be estimated as additional states, provided that the vehicle turns.

**25.7** With `np.radians(0)` instead of `np.radians(80)` in the line of the heading: the standard deviation of the heading grows to 7° after five minutes, and the error reaches 7.7°. The gyroscope bias stays unknown (249° per hour are found instead of 150), whereas the accelerometer biases are found, because they act at once on the velocity. Without satellites
the position gets *less* uncertain than with curves (0.85 instead of 1.10 m after 60 s): a wrong heading does no harm as long as there is no force to turn.

**25.8** In every step keep $\mathbf G=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}$, the correction (zero if there was no position), and the corrected trajectory. Then go backwards with (25.17). In 30 series of random numbers the largest error in the gap is 0.99 m for the filter and 0.18 m for the smoother (medians), and in the worst
series 2.3 and 0.33 m. The largest error of the smoother lies near the middle, about 35 s after the beginning of the gap. The heading at the beginning, wrong by 5° in the filter, is good to 0.1° after smoothing.
