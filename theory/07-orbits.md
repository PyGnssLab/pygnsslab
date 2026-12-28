# 7. Where the satellites are

In [chapter 1](01-the-idea.md) we assumed that the positions of the satellites are known. This chapter explains where this knowledge comes from. It answers three questions: Why do satellites
move the way they do? How does a receiver compute the position and the clock error of a satellite from the few numbers of the navigation message? And how do we get positions that are much more
accurate, some days later? We use [chapter 2](02-time.md) (time scales, relativity), [chapter 3](03-coordinates.md) (Earth-fixed and inertial frames, rotation matrices) and [chapter 6](06-signals.md).

A remark on symbols: in textbooks the eccentric anomaly is called $E$. In this book $E$ is the elevation angle of a satellite, so we write $\mathcal E$ for the eccentric anomaly.

## 7.1 How accurate must it be?

A GPS satellite moves with 3.9 km/s, faster than a rifle bullet. Suppose we know its orbit perfectly, but use a wrong moment. An error of one millisecond moves it by 3.9 m. This gives a first impression of the two
tasks: we need the orbit *and* the exact time.

An error $\delta\mathbf r$ of the satellite position does not enter the distance completely. Only its component in the direction of the receiver counts:

```math
\delta\rho = \mathbf u\cdot\delta\mathbf r ,
\tag{7.1}
```

where $\mathbf u$ is the unit vector from the receiver to the satellite. Seen from a GPS satellite the whole Earth fits into a cone of 13.9° half angle (section 7.13). The direction to any receiver is therefore close to the direction to
the centre of the Earth. An error along the radius enters nearly fully, an error across it with at most $\sin 13.9^\circ=0.24$. The radial component of the orbit is the important one, and it adds directly to the error of the
satellite clock.

For positions within some metres, orbits and clocks good to about one metre are enough. The satellites broadcast them. For centimetres and millimetres we need precise orbits and clocks, which analysis centres compute from the data of
hundreds of stations.

## 7.2 One force: gravitation

Newton's law says: two masses attract each other with a force that is proportional to both masses and inversely proportional to the square of their distance. The satellite feels the acceleration

```math
\ddot{\mathbf r} = -\frac{GM}{r^3}\,\mathbf r , \qquad r = \lvert\mathbf r\rvert ,
\tag{7.2}
```

where $\mathbf r$ is the vector from the Earth's centre to the satellite. The vector $-\mathbf r/r$ is the direction towards the Earth, the factor $GM/r^2$ the size. $GM$ is the product of the gravitational constant and the
mass of the Earth. It is known much better than $G$ or $M$ separately ([Petit and Luzum, 2010][petit-luzum-2010], chapter 1):

```math
GM = 3.986004418\times10^{14}\ \text{m}^3/\text{s}^2 .
```

The mass of the satellite does not appear. Light and heavy satellites follow the same path.

Three assumptions are hidden in (7.2): the Earth attracts like a point (or like a sphere of homogeneous shells, which is equivalent), there are no other forces, and the axes of the coordinate system do not rotate. We come back to the
first two in section 7.6. The third one means that this section takes place in an *inertial* frame, see chapter 3.

At the height of GPS, $r$ = 26 560 km, the acceleration is 0.565 m/s², a seventeenth of that on the ground. Why does the satellite not fall down? It does fall, all the time, but it also moves sideways so fast that the
surface of the Earth curves away below it. For a circular orbit, the attraction must be equal to the centripetal acceleration $v^2/r$, so

```math
\frac{v^2}{r} = \frac{GM}{r^2} \quad\Rightarrow\quad v = \sqrt{\frac{GM}{r}} = 3874\ \text{m/s} .
```

## 7.3 The orbit is an ellipse

### What stays constant

Equation (7.2) is a differential equation. We could solve it with a computer, step by step (we shall do so later). But two quantities do not change with time, and they give us the shape of the orbit without any integration ([Montenbruck and Gill, 2000][montenbruck-gill-2000], chapter 2).

**The angular momentum** (per unit mass) is $\mathbf h = \mathbf r\times\dot{\mathbf r}$. Its derivative is

```math
\dot{\mathbf h} = \dot{\mathbf r}\times\dot{\mathbf r} + \mathbf r\times\ddot{\mathbf r} = \mathbf 0 - \frac{GM}{r^3}\,\mathbf r\times\mathbf r = \mathbf 0 ,
\tag{7.3}
```

because the vector product of a vector with itself is zero. So $\mathbf h$ is constant in size and direction. Both $\mathbf r$ and $\dot{\mathbf r}$ are perpendicular to it. **The satellite stays in a fixed plane through the centre of the
Earth**, the *orbital plane*.

**The eccentricity vector** is less obvious:

```math
\mathbf e = \frac{\dot{\mathbf r}\times\mathbf h}{GM} - \frac{\mathbf r}{r} .
\tag{7.4}
```

We show that it is constant. With the rule $\mathbf a\times(\mathbf b\times\mathbf c) = \mathbf b(\mathbf a\cdot\mathbf c) - \mathbf c(\mathbf a\cdot\mathbf b)$ the derivative of the first part is

```math
\frac{\ddot{\mathbf r}\times\mathbf h}{GM} = -\frac{1}{r^3}\,\mathbf r\times(\mathbf r\times\dot{\mathbf r})
= -\frac{1}{r^3}\big[\mathbf r(\mathbf r\cdot\dot{\mathbf r}) - \dot{\mathbf r}\,r^2\big]
= \frac{\dot{\mathbf r}}{r} - \frac{\mathbf r\,(\mathbf r\cdot\dot{\mathbf r})}{r^3} .
```

The derivative of the second part, $\mathbf r/r$, is by the quotient rule $\dot{\mathbf r}/r - \mathbf r \dot r/r^2$. From $r^2 = \mathbf r\cdot\mathbf r$ follows $r\dot r = \mathbf r\cdot\dot{\mathbf r}$, so both parts are equal and
$\dot{\mathbf e} = \mathbf 0$. The vector $\mathbf e$ lies in the orbital plane (its two parts are perpendicular to $\mathbf h$) and always points in the same direction.

### The shape

Now multiply (7.4) by $\mathbf r$. Let $\nu$ be the angle between $\mathbf r$ and $\mathbf e$, and $e = \lvert\mathbf e\rvert$. On the left we have $r e\cos\nu$. On the right,
$\mathbf r\cdot(\dot{\mathbf r}\times\mathbf h) = (\mathbf r\times\dot{\mathbf r})\cdot\mathbf h = h^2$ with $h=\lvert\mathbf h\rvert$. So

```math
r e\cos\nu = \frac{h^2}{GM} - r \quad\Rightarrow\quad
r = \frac{p}{1+e\cos\nu}, \qquad p = \frac{h^2}{GM} .
\tag{7.5}
```

This is the equation of a conic section in polar coordinates with one focus at the origin. For $0\le e<1$ it is an **ellipse**. The Earth is not at its centre, but in one *focus*. This is **Kepler's first law**.

To see that it is an ellipse, use the coordinates $x=r\cos\nu$ (along $\mathbf e$) and $y=r\sin\nu$ in the plane. Then (7.5) reads $r = p - e x$. Squared: $x^2+y^2 = (p-ex)^2$. Completing the square gives

```math
\frac{(x+ae)^2}{a^2} + \frac{y^2}{b^2} = 1, \qquad a = \frac{p}{1-e^2}, \qquad b = a\sqrt{1-e^2} .
\tag{7.6}
```

$a$ is the **semi-major axis**, $b$ the semi-minor axis, $e$ the **eccentricity**. The centre of the ellipse is at $x=-ae$. The satellite is closest to the Earth at $\nu=0$, in the **perigee**, with $r=a(1-e)$, and farthest at $\nu=180^\circ$, in
the *apogee*, with $r=a(1+e)$. The vector $\mathbf e$ points to the perigee. The angle $\nu$ is the **true anomaly**.

Orbits of navigation satellites are almost circular. With $e$ = 0.01 and $a$ = 26 560 km, the distance varies by ±266 km. The ellipse itself, however, differs from a circle by $a-b = a e^2/2$ = 1.3 km only.

### How fast

In the short time $dt$ the radius vector covers a triangle of the area $\tfrac12\lvert\mathbf r\times\dot{\mathbf r} dt\rvert = \tfrac12 h dt$. As $h$ is constant, **equal areas are covered in equal times** (Kepler's second law). The satellite is faster
near the perigee.

In one revolution $T_{\text{rev}}$ the whole area $\pi a b$ is covered: $\tfrac12 h T_{\text{rev}} = \pi a b$. With $h = \sqrt{GM p} = \sqrt{GM a(1-e^2)}$ and $b$ from (7.6) the factor $\sqrt{1-e^2}$ cancels, and we obtain **Kepler's third law**,

```math
T_{\text{rev}} = 2\pi\sqrt{\frac{a^3}{GM}}, \qquad n = \frac{2\pi}{T_{\text{rev}}} = \sqrt{\frac{GM}{a^3}} .
\tag{7.7}
```

$n$ is the mean angular velocity, the **mean motion**. The period depends on the semi-major axis only. For GPS it is 43 077 s, or 11 h 58 min.

A last useful formula. The energy per unit mass, $\tfrac12v^2-GM/r$, is constant, as one can verify by differentiating it and using (7.2). At the perigee $r = a(1-e)$ and $v = h/r$. Inserting $h^2 = GM a(1-e^2)$ gives the constant
$-GM/2a$, and therefore

```math
v^2 = GM\Big(\frac2r-\frac1a\Big) .
\tag{7.8}
```

## 7.4 The position in the ellipse: Kepler's equation

We know the shape of the orbit and the time of one revolution. What we need is the position at a given time. On a circle this would be easy: the angle grows uniformly. On the ellipse the angle $\nu$ does not grow uniformly. Kepler solved
the problem with an auxiliary angle.

![Ellipse with auxiliary circle, true and eccentric anomaly](figures/ch07-ellipse.svg)

*The orbit (blue) with the eccentricity 0.5, far larger than in reality, and the circle with the radius $a$. The eccentric anomaly $\mathcal E$ is the angle at the centre of the circle to the point vertically above the satellite. The true anomaly $\nu$ is the angle at
the Earth. The mean anomaly $M$ (dotted) grows uniformly with time.*

Draw a circle with the radius $a$ around the centre of the ellipse and move the satellite vertically onto it. The angle at the centre is the **eccentric anomaly** $\mathcal E$. An ellipse is a circle that has been compressed by the factor $b/a$ in one direction, so

```math
x = a(\cos\mathcal E - e), \qquad y = b\sin\mathcal E = a\sqrt{1-e^2}\,\sin\mathcal E ,
\tag{7.9}
```

measured from the focus. The distance from the Earth is $\sqrt{x^2+y^2}$, which becomes (the square root can be drawn exactly)

```math
r = a(1-e\cos\mathcal E) ,
\tag{7.10}
```

and the true anomaly follows from $\tan\nu = y/x$:

```math
\nu = \mathrm{atan2}\big(\sqrt{1-e^2}\,\sin\mathcal E,\ \cos\mathcal E-e\big) .
\tag{7.11}
```

Now the relation with time. The angular momentum in the coordinates of the plane is $h = x\dot y - y\dot x$. With (7.9)

```math
h = a(\cos\mathcal E-e)\,b\cos\mathcal E\,\dot{\mathcal E} + b\sin\mathcal E\,a\sin\mathcal E\,\dot{\mathcal E} = ab\,(1-e\cos\mathcal E)\,\dot{\mathcal E} .
```

On the other hand $h = 2\pi ab/T_{\text{rev}} = n ab$. So $(1-e\cos\mathcal E) \dot{\mathcal E} = n$, and integration over the time since the passage of the perigee $t_p$ gives **Kepler's equation**

```math
\mathcal E - e\sin\mathcal E = M, \qquad M = n\,(t-t_p) .
\tag{7.12}
```

The **mean anomaly** $M$ is an angle that grows uniformly with time. It has no direct geometrical meaning. The way from time to position is therefore $t \to M \to \mathcal E \to (x,y)$.

Equation (7.12) cannot be solved for $\mathcal E$ with elementary functions. But it can be solved quickly by iteration. **Simple iteration** starts with $\mathcal E_0 = M$ and repeats $\mathcal E_{k+1} = M + e\sin\mathcal E_k$. The error decreases in each step by the
factor $e\lvert\cos\mathcal E\rvert$, because this is the derivative of the right-hand side. For $e$ = 0.01 we gain two digits per step. **Newton's method** ([appendix A](appendix-a-mathematics.md)) looks for the zero of $f(\mathcal E)=\mathcal E-e\sin\mathcal E-M$ and is faster:

```math
\mathcal E_{k+1} = \mathcal E_k - \frac{\mathcal E_k-e\sin\mathcal E_k-M}{1-e\cos\mathcal E_k} .
\tag{7.13}
```

```python
import numpy as np

def kepler(M, e, steps=10):
    """Eccentric anomaly from the mean anomaly with Newton's method."""
    ecc = M + e * np.sin(M)
    for _ in range(steps):
        ecc = ecc - (ecc - e * np.sin(ecc) - M) / (1 - e * np.cos(ecc))
    return ecc

M, e, a = 1.0, 0.01, 26560e3
exact = kepler(M, e)
simple, newton = M, M
print("step   error of simple iteration   of Newton  [m along the orbit]")
for k in range(1, 5):
    simple = M + e * np.sin(simple)
    newton = newton - (newton - e * np.sin(newton) - M) / (1 - e * np.cos(newton))
    print(f"{k:3d} {abs(simple - exact) * a:20.6f} {abs(newton - exact) * a:20.6f}")
```

```text
step   error of simple iteration   of Newton  [m along the orbit]
  1          1206.050708             8.056122
  2             6.430461             0.000000
  3             0.034285             0.000000
  4             0.000183             0.000000
```

With Newton's method two steps are enough for navigation satellites.

**The velocity** in the plane is the derivative of (7.9) with $\dot{\mathcal E} = n/(1-e\cos\mathcal E)$ from above:

```math
\dot x = -\frac{n a\sin\mathcal E}{1-e\cos\mathcal E}, \qquad \dot y = \frac{n a\sqrt{1-e^2}\,\cos\mathcal E}{1-e\cos\mathcal E} .
\tag{7.14}
```

## 7.5 The orbit in space

Two numbers ($a$, $e$) fix the size and the shape of the ellipse, one ($M$ at a given time) the position of the satellite in it. To place the ellipse in space we need three more, all of them angles. Together these are the six **Keplerian elements**. Six
is no accident: a motion is determined by three coordinates and three velocity components at one moment, and these are six numbers, too.

![The orbital plane relative to the equator with inclination, node and argument of perigee](figures/ch07-elements.svg)

*Orientation of the orbital plane. The right ascension of the ascending node $\Omega$ turns in the plane of the equator, the inclination $i$ tilts the orbital plane, the argument of perigee $\omega_p$ turns the ellipse in its plane. The argument of latitude is the sum
$\omega_p+\nu$.*

* The **inclination** $i$ is the angle between the orbital plane and the equator.
* The orbit crosses the equator in two points, the *nodes*. In the **ascending node** the satellite goes from south to north. The **right ascension of the ascending node** $\Omega$ is the angle in the equator from the $x$ axis of the inertial frame, which points to the vernal equinox, to this node.
* The **argument of perigee** $\omega_p$ is the angle in the orbital plane from the ascending node to the perigee. (The usual symbol is $\omega$, which means something else in this book.)

To get from the coordinates $(x,y,0)$ in the plane to space we undo these three turns, one after the other. With the rotation matrices $\mathbf R_1$ and $\mathbf R_3$ of chapter 3,

```math
\mathbf r = \mathbf R_3(-\Omega)\,\mathbf R_1(-i)\,\mathbf R_3(-\omega_p)\begin{pmatrix}x\\y\\0\end{pmatrix} .
\tag{7.15}
```

It is convenient to combine the last rotation with the true anomaly. The satellite is at the angle $\Phi = \omega_p+\nu$ from the node, the **argument of latitude**. Writing (7.15) out gives

```math
\mathbf r = r\begin{pmatrix}\cos\Phi\cos\Omega - \sin\Phi\cos i\sin\Omega\\ \cos\Phi\sin\Omega+\sin\Phi\cos i\cos\Omega\\ \sin\Phi\sin i\end{pmatrix} .
\tag{7.16}
```

The last line is easy to check: at the node $\Phi=0$ and $z=0$; a quarter of a revolution later $z=r\sin i$. The latitude of a satellite never exceeds the inclination.

**Earth-fixed coordinates.** The Earth turns with $\omega_e = 7.292115\times10^{-5}$ rad/s below the orbit. The Earth-fixed $x$ axis (Greenwich) makes the angle $\theta(t)$, the sidereal time, with the inertial one. In the Earth-fixed frame we only have to replace $\Omega$ by
$\Omega-\theta(t)$, because this is the angle between the Greenwich meridian and the node: the *longitude of the ascending node*.

The Earth-fixed velocity is not just the rotated inertial velocity. A point at rest in the Earth-fixed frame moves in space with $\boldsymbol\omega_e\times\mathbf r$. Therefore

```math
\dot{\mathbf r}_{\text{inertial, rotated}} = \dot{\mathbf r}_{\text{Earth-fixed}} + \boldsymbol\omega_e\times\mathbf r, \qquad
\boldsymbol\omega_e\times\mathbf r = \omega_e\begin{pmatrix}-y\\x\\0\end{pmatrix} .
\tag{7.17}
```

For a GPS satellite the difference reaches 1.9 km/s. We shall need (7.17) twice in this chapter.

## 7.6 The real orbit: perturbations

If (7.2) were the whole truth, six numbers would describe the orbit for all time. In fact, there are more forces. They are small compared with the main term of 0.565 m/s², but they act all the time ([Montenbruck and Gill, 2000][montenbruck-gill-2000], chapter 3).

| cause | acceleration at GPS height [m/s²] | remark |
|---|---|---|
| attraction of the Earth as a point | 0.57 | equation (7.2) |
| flattening of the Earth ($J_2$) | $5\times10^{-5}$ | below |
| Moon | $5\times10^{-6}$ | difference of the attraction of satellite and Earth |
| Sun | $2\times10^{-6}$ | |
| finer structure of the gravity field | some $10^{-7}$ | |
| radiation pressure of sunlight | $10^{-7}$ | hard to model: depends on the shape, the materials and the orientation of the satellite |
| tides, relativity, radiation from the Earth | $10^{-9}$ to $10^{-10}$ | |

The atmosphere has practically no effect at this height. What remains uncertain in precise orbits is mainly the pressure of the light. On a satellite of a ton this force is as large as the weight of a coarse grain of sand, and still moves it by many metres per day.

### The flattening of the Earth

The Earth is an ellipsoid. The additional mass around the equator pulls the satellite towards the equatorial plane. The potential of the Earth, whose gradient is the acceleration, is to this approximation

```math
V = \frac{GM}{r}\Big[1 - J_2\Big(\frac{a_e}{r}\Big)^2\,\frac{3\sin^2\varphi'-1}{2}\Big], \qquad \sin\varphi' = \frac zr ,
\tag{7.18}
```

with $J_2 = 1.0826\times10^{-3}$, the equatorial radius $a_e$ and the geocentric latitude $\varphi'$ ([Petit and Luzum, 2010][petit-luzum-2010], chapter 1). (Where this comes from: any gravity field can be expanded in a series of spherical harmonics, and this is its first and by far largest term. We do not derive the series.) We need the gradient. Written with
$z$, the second part is $-\tfrac12 GM J_2a_e^2 (3z^2r^{-5} - r^{-3})$. With $\partial r/\partial x = x/r$ we get

```math
\begin{aligned}
\ddot x &= -\frac{GM}{r^3}x - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)x , \\
\ddot y &= -\frac{GM}{r^3}y - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)y , \\
\ddot z &= -\frac{GM}{r^3}z - \frac32\,\frac{GM J_2 a_e^2}{r^5}\Big(3-\frac{5z^2}{r^2}\Big)z .
\end{aligned}
\tag{7.19}
```

What does this do to an orbit? The most visible effect is on the node. The component of the additional force that does not point to the centre of the Earth is $-3GMJ_2a_e^2 z/r^5$ in the direction of the $z$ axis: it pulls the satellite to the equator. This force produces a
torque that wants to tilt the orbit into the equator. But the orbit behaves like a spinning top: it does not tilt, it turns aside. The calculation is short for a circular orbit. Put the node on the $x$ axis, so that $\mathbf r = r(\cos\Phi, \sin\Phi\cos i, \sin\Phi\sin i)$. The torque is

```math
\dot{\mathbf h} = \mathbf r\times\Big(0,\,0,\,-3GMJ_2a_e^2\frac{z}{r^5}\Big)
= -\frac{3GMJ_2a_e^2}{r^3}\,\sin\Phi\sin i\begin{pmatrix}\sin\Phi\cos i\\-\cos\Phi\\0\end{pmatrix} .
```

Averaged over one revolution, $\sin^2\Phi$ gives $\tfrac12$ and $\sin\Phi\cos\Phi$ gives 0. The mean torque is $-\tfrac32GMJ_2a_e^2r^{-3}\sin i\cos i$ in the $x$ direction. The angular momentum is $\mathbf h = h(\sin\Omega\sin i, -\cos\Omega\sin i, \cos i)$, and at $\Omega=0$ a turn of
the node changes its $x$ component by $h\sin i \dot\Omega$. Equating both and using $h = n r^2$, $GM = n^2r^3$:

```math
\dot\Omega = -\frac32\,J_2\Big(\frac{a_e}{a}\Big)^2 n\cos i .
\tag{7.20}
```

The orbital plane of a GPS satellite turns to the west by 0.039° per day, or 14° per year. On the orbit this is 18 km per day. We shall find this number again in the navigation message.

### Numerical integration

With several forces there is no closed formula any more. We integrate the equations of motion step by step. We write position and velocity in one vector $\mathbf s = (\mathbf r,\dot{\mathbf r})$. Its derivative $\dot{\mathbf s} = \mathbf f(\mathbf s) = (\dot{\mathbf r},\ddot{\mathbf r})$ is
known: the velocity is in the vector itself, the acceleration follows from the position.

The simplest method takes a step $\Delta t$ with the derivative at its beginning (Euler). It is bad, because the derivative changes during the step. The classical **Runge-Kutta method** ([Montenbruck and Gill, 2000][montenbruck-gill-2000], chapter 4) evaluates the derivative four times, at the beginning, twice in the middle and at the end:

```math
\begin{aligned}
\mathbf k_1 &= \mathbf f(\mathbf s), &
\mathbf k_2 &= \mathbf f(\mathbf s+\tfrac{\Delta t}2\mathbf k_1), &
\mathbf k_3 &= \mathbf f(\mathbf s+\tfrac{\Delta t}2\mathbf k_2), &
\mathbf k_4 &= \mathbf f(\mathbf s+\Delta t\,\mathbf k_3), \\
&& \mathbf s(t+\Delta t) &= \mathbf s + \frac{\Delta t}{6}(\mathbf k_1+2\mathbf k_2+2\mathbf k_3+\mathbf k_4) . &&
\end{aligned}
\tag{7.21}
```

If $\mathbf f$ depended on time only, this would be Simpson's rule for integrals. The weights are chosen such that the result agrees with the Taylor series of the exact solution up to the term $\Delta t^4$. (The proof consists of a long comparison of coefficients; we do not give it.) The error of one step is
proportional to $\Delta t^5$, and after a fixed time, as the number of steps is proportional to $1/\Delta t$, to $\Delta t^4$: half the step, a sixteenth of the error.

The example integrates an orbit for twelve hours with one perturbation at a time and shows how far the satellite ends up from the undisturbed orbit:

```python
GM, J2, AE = 3.986004418e14, 1.0826257e-3, 6378137.0
MOON, SUN = 4.9028e12, 1.32712e20

def rk4(f, s, t_total, steps):
    h = t_total / steps
    for _ in range(steps):
        k1 = f(s); k2 = f(s + h / 2 * k1); k3 = f(s + h / 2 * k2); k4 = f(s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return s

def third_body(r, gm, d):                         # attraction of the satellite minus that of the Earth
    return gm * ((d - r) / np.linalg.norm(d - r) ** 3 - d / np.linalg.norm(d) ** 3)

def flattening(r):
    q, z2 = -1.5 * GM * J2 * AE ** 2 / np.linalg.norm(r) ** 5, 5 * r[2] ** 2 / (r @ r)
    return q * r * np.array([1 - z2, 1 - z2, 3 - z2])

def motion(extra):
    return lambda s: np.concatenate([s[3:], -GM * s[:3] / np.linalg.norm(s[:3]) ** 3 + extra(s[:3])])

forces = {"flattening": flattening,
          "Moon": lambda r: third_body(r, MOON, np.array([3.844e8, 0.0, 0.0])),
          "Sun": lambda r: third_body(r, SUN, np.array([0.0, 1.496e11, 0.0])),
          "sunlight": lambda r: np.array([0.0, -1e-7, 0.0])}
inc = np.radians(55.0)
start = np.concatenate([[a, 0, 0], np.sqrt(GM / a) * np.array([0, np.cos(inc), np.sin(inc)])])
print("distance from the undisturbed orbit [m]   after 1 h      6 h       12 h")
for name, force in forces.items():
    d = [np.linalg.norm((rk4(motion(force), start, h * 3600, h * 60) - rk4(motion(lambda r: 0 * r), start, h * 3600, h * 60))[:3]) for h in (1, 6, 12)]
    print(f"{name:32s} {d[0]:15.1f} {d[1]:10.0f} {d[2]:10.0f}")
```

```text
distance from the undisturbed orbit [m]   after 1 h      6 h       12 h
flattening                                 332.0       9060      17175
Moon                                        33.5        653       1080
Sun                                          7.1        121        235
sunlight                                     0.6         31         25
```

Within hours, the forces move the satellite by kilometres and hundreds of metres. No fixed ellipse can describe this. There are two ways out, and the systems use both: GPS, Galileo and BeiDou broadcast an ellipse with corrections, valid for some hours (next section). GLONASS broadcasts position and velocity for a
moment and leaves the integration to the user (section 7.8).

## 7.7 The broadcast ephemeris

### The idea

The control segment of each system tracks its satellites, determines their orbits and predicts them. Then it fits a slightly deformed Kepler orbit to a few hours of the prediction. The parameters are uploaded, and the satellite broadcasts them. A new set comes every two hours (GPS), every hour (BeiDou) or more often (Galileo; [IS-GPS-200][is-gps-200]; [BeiDou ICD][beidou-icd]).

The deformed orbit has 16 parameters:

| symbol | meaning | example (G05) |
|---|---|---|
| $t_{oe}$ | reference time of the ephemeris, seconds of week | 172 800 |
| $\sqrt a$ | square root of the semi-major axis [$\mathrm{m}^{1/2}$] | 5153.588 |
| $e$ | eccentricity | 0.0057448 |
| $i_0$ | inclination at $t_{oe}$ [rad] | 0.970661 |
| $\Omega_0$ | longitude of the node, see (7.27) [rad] | $-2.385419$ |
| $\omega_p$ | argument of perigee [rad] | 1.233505 |
| $M_0$ | mean anomaly at $t_{oe}$ [rad] | 0.0352219 |
| $\Delta n$ | correction of the mean motion [rad/s] | $4.48\times10^{-9}$ |
| $\dot\Omega$ | rate of the node [rad/s] | $-8.106\times10^{-9}$ |
| $\dot i$ (IDOT) | rate of the inclination [rad/s] | $5.94\times10^{-10}$ |
| $C_{us}, C_{uc}$ | corrections of the argument of latitude [rad] | $9.88\times10^{-6}$, $3.66\times10^{-6}$ |
| $C_{rs}, C_{rc}$ | corrections of the radius [m] | 66.0, 193.9 |
| $C_{is}, C_{ic}$ | corrections of the inclination [rad] | $8.38\times10^{-8}$, $-7.08\times10^{-8}$ |

Six are the Keplerian elements at the reference time. Three rates let the elements drift: $\dot\Omega$ is mainly the effect (7.20) of the flattening. Our formula gives $-7.7\times10^{-9}$ rad/s for this orbit, and the message has $-8.1\times10^{-9}$. (The rest comes from the Moon and the Sun.)

Why the six numbers with $C$? The flattening acts equally in the northern and southern half of the orbit. Its effect therefore repeats *twice* per revolution. This is why the corrections have the form $C_s\sin2\Phi+C_c\cos2\Phi$ with twice the argument of latitude. Their size: $C_{rc}$ = 194 m in the radius, and
$a C_{us}$ = 262 m along the orbit.

### The algorithm

These are the steps for the position at the time $t$, given in seconds of the GPS week ([IS-GPS-200][is-gps-200]). We have derived most of them already.

1. Semi-major axis, mean motion and time since the reference epoch:

```math
a = (\sqrt a)^2, \qquad n = \sqrt{\frac{GM}{a^3}} + \Delta n, \qquad t_k = t - t_{oe} .
\tag{7.22}
```

The absolute value of $t_k$ must not exceed half a week, 302 400 s. If $t_k$ is larger, subtract a week (604 800 s); if it is below the negative limit, add one. Otherwise the change of the week leads to an error of one week.

2. Mean, eccentric and true anomaly:

```math
M_k = M_0+n\,t_k, \qquad \mathcal E_k - e\sin\mathcal E_k = M_k, \qquad \nu_k = \mathrm{atan2}(\sqrt{1-e^2}\sin\mathcal E_k,\ \cos\mathcal E_k-e) .
\tag{7.23}
```

3. Argument of latitude without corrections, $\Phi_k = \nu_k+\omega_p$, and the corrections:

```math
\begin{aligned}
\delta u_k &= C_{us}\sin2\Phi_k + C_{uc}\cos2\Phi_k, \\
\delta r_k &= C_{rs}\sin2\Phi_k + C_{rc}\cos2\Phi_k, \\
\delta i_k &= C_{is}\sin2\Phi_k + C_{ic}\cos2\Phi_k .
\end{aligned}
\tag{7.24}
```

4. Corrected argument of latitude, radius and inclination:

```math
u_k = \Phi_k+\delta u_k, \qquad r_k = a(1-e\cos\mathcal E_k)+\delta r_k, \qquad i_k = i_0+\dot i\,t_k+\delta i_k .
\tag{7.25}
```

5. Position in the orbital plane, with the first axis towards the node:

```math
x'_k = r_k\cos u_k, \qquad y'_k = r_k\sin u_k .
\tag{7.26}
```

6. Longitude of the ascending node at the time $t$:

```math
\Omega_k = \Omega_0 + (\dot\Omega-\omega_e)\,t_k - \omega_e\,t_{oe} .
\tag{7.27}
```

This line needs an explanation. $\Omega_0$ is the angle between the node at the time $t_{oe}$ and the Greenwich meridian *at the beginning of the week*. Until $t_{oe}$ Greenwich has turned by $\omega_et_{oe}$, and by a further $\omega_et_k$ until $t$. Meanwhile, the node itself has moved by $\dot\Omega t_k$.
So no sidereal time is needed.

7. Earth-fixed coordinates, equation (7.16) with $\Omega_k$:

```math
\begin{aligned}
x &= x'_k\cos\Omega_k - y'_k\cos i_k\sin\Omega_k, \\
y &= x'_k\sin\Omega_k + y'_k\cos i_k\cos\Omega_k, \\
z &= y'_k\sin i_k .
\end{aligned}
\tag{7.28}
```

The result refers to the Earth-fixed frame *of the time $t$*. This will be important in section 7.11. It is the position of the *antenna* of the satellite, not of its centre of mass.

The constants belong to the algorithm. GPS prescribes $GM = 3.986005\times10^{14}$ m³/s² and $\omega_e = 7.2921151467\times10^{-5}$ rad/s. The first is not the best known value, but the parameters have been fitted with it. Who uses a "better" one computes a worse position (exercise 7.4).

### Worked example

This is a record from a RINEX navigation file of 9 April 2024. The first line contains the satellite, the reference time of the clock and the three clock coefficients. The numbers of the other lines come in the order of the message. (The letter `E` separates the exponent. In the
message itself the angles are given in half circles; RINEX files contain radians.)

```python
record = """\
G05 2024 04 09 00 00 00-1.684399321680E-04-1.364242052660E-12 0.000000000000E+00
     5.300000000000E+01 6.603125000000E+01 4.484472510570E-09 3.522187106370E-02
     3.660097718240E-06 5.744837224480E-03 9.879469871520E-06 5.153588378910E+03
     1.728000000000E+05-7.078051567080E-08-2.385419337790E+00 8.381903171540E-08
     9.706614199210E-01 1.938750000000E+02 1.233505491170E+00-8.106409093050E-09
     5.939533119680E-10 1.000000000000E+00 2.309000000000E+03 0.000000000000E+00
     2.000000000000E+00 0.000000000000E+00-1.071020960810E-08 5.300000000000E+01"""
names = """af0 af1 af2 iode crs dn m0 cuc e cus sqrta toe cic omega0 cis i0 crc omega omegadot
           idot codes week flag accuracy health tgd iodc""".split()
rows = [line[4:].ljust(76) if i else " " * 19 + line[23:] for i, line in enumerate(record.splitlines())]
fields = [row[19 * k:19 * k + 19] for row in rows for k in range(4)]
eph = dict(zip(names, [float(f) for f in fields if f.strip()]))

C, GM_GPS, OMEGA_E = 299792458.0, 3.986005e14, 7.2921151467e-5

def broadcast(p, t, gm=GM_GPS, we=OMEGA_E, show=False):
    """Earth-fixed position [m] and eccentric anomaly, equations (7.22) to (7.28)."""
    a = p["sqrta"] ** 2
    tk = (t - p["toe"] + 302400) % 604800 - 302400
    m = p["m0"] + (np.sqrt(gm / a ** 3) + p["dn"]) * tk
    ecc = kepler(m, p["e"])
    nu = np.arctan2(np.sqrt(1 - p["e"] ** 2) * np.sin(ecc), np.cos(ecc) - p["e"])
    phi = nu + p["omega"]
    s, k = np.sin(2 * phi), np.cos(2 * phi)
    du, dr, di = p["cus"] * s + p["cuc"] * k, p["crs"] * s + p["crc"] * k, p["cis"] * s + p["cic"] * k
    u, r, i = phi + du, a * (1 - p["e"] * np.cos(ecc)) + dr, p["i0"] + p["idot"] * tk + di
    xp, yp = r * np.cos(u), r * np.sin(u)
    om = p["omega0"] + (p["omegadot"] - we) * tk - we * p["toe"]
    if show:
        print(f"tk = {tk:.0f} s, a = {a:.3f} m, M = {m:.9f}, ecc. anomaly = {ecc:.9f}, nu = {nu:.9f} rad")
        print(f"phi = {phi:.9f} rad, du = {du:.4e} rad, dr = {dr:.3f} m, di = {di:.4e} rad")
        print(f"u = {u:.9f} rad, r = {r:.3f} m, i = {i:.9f} rad, node = {om % (2 * np.pi):.9f} rad")
    pos = np.array([xp * np.cos(om) - yp * np.cos(i) * np.sin(om), xp * np.sin(om) + yp * np.cos(i) * np.cos(om), yp * np.sin(i)])
    return pos, ecc

t = 2 * 86400 + 3600.0                            # Tuesday 01:00:00, seconds of week
pos, ecc = broadcast(eph, t, show=True)
print("position:", pos.round(3))
```

```text
tk = 3600 s, a = 26559473.179 m, M = 0.560338278, ecc. anomaly = 0.563406419, nu = 0.566482052 rad
phi = 1.799987543 rad, du = -7.6539e-06 rad, dr = -203.080 m, di = 2.6384e-08 rad
u = 1.799979889 rad, r = 26430272.875 m, i = 0.970663585 rad, node = 3.600816282 rad
position: [ 11825639.256 -10368746.13   21241532.057]
```

Follow the numbers once with a pocket calculator, at least for the first two lines. After that you will never again consider an ephemeris a mystery.

Now we compare with the software, and with the precise orbit of the analysis centre CODE ([Dach et al., 2026][dach-2026]), which is accurate to a few centimetres:

```python
from pygnsslab import io
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.orbits.precise import PreciseEphemeris

nav = io.read_rinex_nav("tests/data/BRDC00IGS_R_20241000000_02H_MN.rnx.gz")
brd = BroadcastEphemeris(nav)
epoch = np.datetime64("2024-04-09T01:00:00")
print("difference to pygnsslab [m]:  ", (brd.state(["G05"], epoch)[0][0] - pos).round(6) + 0.0)

sp3 = io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz")
clk = io.read_rinex_clk("tests/data/COD0OPSFIN_20241000000_CLK_sample.CLK.gz")
precise = PreciseEphemeris(sp3, clk)
p, dt_precise, v = precise.state(["G05"], epoch, velocity=True)
p, v = p[0], v[0] + np.cross([0, 0, OMEGA_E], p[0])          # inertial velocity (7.17)
radial = p / np.linalg.norm(p)
cross = np.cross(p, v) / np.linalg.norm(np.cross(p, v))
along = np.cross(cross, radial)
print("G05, broadcast - precise [m]: radial {:.2f}, along {:.2f}, cross {:.2f}".format(*[(pos - p) @ x for x in (radial, along, cross)]))

sats = [f"G{k:02d}" for k in range(1, 33)]
b, p = brd.state(sats, epoch)[0], precise.state(sats, epoch)[0]
v = precise.state(sats, epoch, velocity=True)[2] + np.cross([0, 0, OMEGA_E], p)
radial = p / np.linalg.norm(p, axis=1)[:, None]
cross = np.cross(p, v) / np.linalg.norm(np.cross(p, v), axis=1)[:, None]
diff = np.array([np.sum((b - p) * x, axis=1) for x in (radial, np.cross(cross, radial), cross)])
diff = diff[:, np.isfinite(diff[0])]
print(f"{diff.shape[1]} satellites, mean [m]:", diff.mean(axis=1).round(2), " standard deviation:", diff.std(axis=1).round(2))

antex = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")
offset = np.array([2.546 * antex.satellite(s, epoch).pco("G01")[2] - 1.546 * antex.satellite(s, epoch).pco("G02")[2]
                   for s, ok in zip(sats, np.isfinite(b[:, 0])) if ok])
print(f"antenna offsets {offset.min():.1f} to {offset.max():.1f} m; radial difference + offset: mean {np.mean(diff[0] + offset):.2f} m, standard deviation {np.std(diff[0] + offset):.2f} m")
```

```text
difference to pygnsslab [m]:   [0. 0. 0.]
G05, broadcast - precise [m]: radial -0.62, along -0.42, cross 0.72
31 satellites, mean [m]: [-1.3   0.25  0.13]  standard deviation: [0.49 0.88 0.36]
antenna offsets 0.6 to 2.0 m; radial difference + offset: mean -0.01 m, standard deviation 0.11 m
```

The first difference is zero to the micrometre: the formulas are complete. The second one is about one metre, a typical error of a broadcast orbit.

The statistics of all satellites tell something more. The mean of the radial differences is not zero, but $-1.3$ m. This is no error. The broadcast ephemeris gives the position of the *antenna*, the precise orbit that of the *centre of mass*, and the antenna is mounted on the side of the satellite
that faces the Earth. If we add the antenna offsets from a calibration file ([chapter 11](11-antennas.md); the factors are those of the ionosphere-free combination of [chapter 8](08-observation-equations.md)), the mean disappears and the scatter shrinks to 11 cm. So the broadcast orbits are
best in the radial direction, which matters most. The scatter is largest along the orbit, where errors of the prediction accumulate.

### Which record?

A navigation file contains many records per satellite. A good rule for GPS is to take the healthy one whose reference time $t_{oe}$ is closest to $t$. The fit is valid for two hours before and after it ([IS-GPS-200][is-gps-200]). Galileo and BeiDou predict from $t_{oe}$ into the future, so the latest record with $t_{oe}\le t$ is taken. Outside the interval the error grows quickly,
because a deformed ellipse is no orbit model for the long term. Records contain an *issue of data* (IODE): a number that changes with every new set. All parts of a set must have the same issue.

### Galileo, BeiDou, QZSS, NavIC

They use the same algorithm with small differences ([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]; [IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]):

| | GPS, QZSS, NavIC | Galileo | BeiDou |
|---|---|---|---|
| $GM$ [m³/s²] | $3.986005\times10^{14}$ | $3.986004418\times10^{14}$ | $3.986004418\times10^{14}$ |
| $\omega_e$ [rad/s] | $7.2921151467\times10^{-5}$ | the same | $7.292115\times10^{-5}$ |
| time of $t_{oe}$ | GPS time | Galileo time, for this purpose equal to GPS time | BeiDou time = GPS time $-14$ s |
| messages | LNAV; newer CNAV with rates of $a$ and $\Delta n$ | I/NAV and F/NAV with different clock data | D1, D2; newer CNAV |

The 14 s of BeiDou are a frequent source of errors. A satellite moves 40 to 55 km in this time.

### Geostationary satellites of BeiDou

If the inclination is nearly zero, the node is poorly defined: two planes that almost coincide intersect somewhere, and a tiny tilt moves the line of intersection by many degrees. A fit of $\Omega_0$, $i_0$ and $\omega_p$ becomes unstable. For its geostationary satellites BeiDou therefore uses a trick ([BeiDou ICD][beidou-icd]). The orbit is described
in an auxiliary frame that is tilted by $5^\circ$ against the equator. In this frame the inclination is about 5° and everything is well defined.

The user computes steps 1 to 5 as usual. In step 6 the Earth rotation during $t_k$ is left out,

```math
\Omega_k = \Omega_0+\dot\Omega\,t_k-\omega_e\,t_{oe} ,
\tag{7.29}
```

so that (7.28) gives a position $\mathbf r_{\text{aux}}$ in the auxiliary frame, which does not rotate from $t_{oe}$ on. Then follow the tilt and the rotation of the Earth since $t_{oe}$:

```math
\mathbf r = \mathbf R_3(\omega_et_k)\,\mathbf R_1(-5^\circ)\,\mathbf r_{\text{aux}} .
\tag{7.30}
```

```python
table = nav["C"]

def rot1(w): return np.array([[1, 0, 0], [0, np.cos(w), np.sin(w)], [0, -np.sin(w), np.cos(w)]])
def rot3(w): return np.array([[np.cos(w), np.sin(w), 0], [-np.sin(w), np.cos(w), 0], [0, 0, 1]])

we, gm = 7.292115e-5, 3.986004418e14              # constants of BeiDou
epoch_c = np.datetime64("2024-04-09T00:30:00")
row = table.select("C03", epoch_c)
geo = {k: float(table[k][row]) for k in names[3:] if k in table.columns}
tk = float((epoch_c - table["toe_time"][row]) / np.timedelta64(1, "s"))      # toe_time is given in GPS time
t = geo["toe"] + tk
print(f"tk = {tk:.0f} s, inclination in the message {np.degrees(geo['i0']):.2f} deg")
aux, _ = broadcast(geo | {"omegadot": geo["omegadot"] + we}, t, gm, we)      # cancels the rate -we in (7.27)
r = rot3(we * tk) @ rot1(np.radians(-5)) @ aux
print("position [km]             ", (r / 1000).round(3), " latitude", round(np.degrees(np.arcsin(r[2] / np.linalg.norm(r))), 2), "deg")
print("difference to pygnsslab [m]", (brd.state(["C03"], epoch_c)[0][0] - r).round(4) + 0.0)
wrong, _ = broadcast(geo, t, gm, we)
print("error without the special step [km]", round(np.linalg.norm(wrong - r) / 1000))
```

```text
tk = 1786 s, inclination in the message 6.22 deg
position [km]              [-14691.681  39495.121  -1158.437]  latitude -1.57 deg
difference to pygnsslab [m] [0. 0. 0.]
error without the special step [km] 3251
```

The reference time was 00:00 in BeiDou time, which is 00:00:14 in GPS time. That is why $t_k$ is 1786 s and not 1800 s. The latitude of the satellite is not zero: the operators let the inclination of geostationary orbits drift by one or two degrees, because
corrections cost fuel.

## 7.8 GLONASS: a state vector and an integrator

GLONASS broadcasts every 30 minutes no elements, but the position, the velocity and the acceleration caused by Moon and Sun, all in Earth-fixed coordinates, for the middle of the interval. The user integrates the equations of motion for at most 15 minutes forwards or backwards ([GLONASS ICD][glonass-icd], 2008).

The coordinates are Earth-fixed, so Newton's law needs two additional terms. We differentiate (7.17) once more. If $\mathbf v$ is the Earth-fixed velocity, the acceleration in space is

```math
\ddot{\mathbf r}_{\text{inertial}} = \dot{\mathbf v} + 2\,\boldsymbol\omega_e\times\mathbf v + \boldsymbol\omega_e\times(\boldsymbol\omega_e\times\mathbf r) .
```

Solved for $\dot{\mathbf v}$, and with $\boldsymbol\omega_e = (0,0,\omega_e)$, the last two terms become the *Coriolis* and the *centrifugal* acceleration

```math
-2\boldsymbol\omega_e\times\mathbf v = 2\omega_e\begin{pmatrix}v_y\\-v_x\\0\end{pmatrix}, \qquad
-\boldsymbol\omega_e\times(\boldsymbol\omega_e\times\mathbf r) = \omega_e^2\begin{pmatrix}x\\y\\0\end{pmatrix} .
```

Together with (7.19) and the broadcast accelerations $\ddot x_{ms}, \ddot y_{ms}, \ddot z_{ms}$ of Moon and Sun, which are taken as constant during the interval, the equations are

```math
\begin{aligned}
\dot v_x &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)+\omega_e^2\Big]x + 2\omega_ev_y+\ddot x_{ms}, \\
\dot v_y &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(1-\frac{5z^2}{r^2}\Big)+\omega_e^2\Big]y - 2\omega_ev_x+\ddot y_{ms}, \\
\dot v_z &= \Big[-\frac{GM}{r^3} - \frac32\frac{GMJ_2a_e^2}{r^5}\Big(3-\frac{5z^2}{r^2}\Big)\Big]z+\ddot z_{ms} .
\end{aligned}
\tag{7.31}
```

The constants are those of the Russian frame PZ-90. The integration uses the Runge-Kutta method (7.21). How large may the step be, and how long may we integrate?

```python
GM_R, AE_R, J2_R, WE_R = 3.9860044e14, 6378136.0, 1.0826257e-3, 7.292115e-5

def glonass_motion(luni_solar):
    def f(s):
        r, v = s[:3], s[3:]
        d = np.linalg.norm(r)
        q, z2 = 1.5 * GM_R * J2_R * AE_R ** 2 / d ** 5, 5 * (r[2] / d) ** 2
        acc = -GM_R / d ** 3 * r - q * r * np.array([1 - z2, 1 - z2, 3 - z2]) + luni_solar
        acc[:2] += WE_R ** 2 * r[:2] + 2 * WE_R * np.array([v[1], -v[0]])
        return np.concatenate([v, acc])
    return f

table = nav["R"]
toe, first = np.unique(table["toe_time"][table.rows("R05")], return_index=True)
rows = table.rows("R05")[first]
state = lambda i: np.array([table[k][rows[i]] for k in ("x", "y", "z", "vx", "vy", "vz")])
move = glonass_motion(np.array([table[k][rows[0]] for k in ("ax", "ay", "az")]))

best = rk4(move, state(0), 900.0, 900)
for steps in (3, 6, 15):
    print(f"15 minutes in {steps:2d} steps of {900 / steps:3.0f} s: error {np.linalg.norm((rk4(move, state(0), 900.0, steps) - best)[:3]) * 1000:8.3f} mm")
print("difference to pygnsslab [mm]:", round(1000 * np.linalg.norm(brd.state(["R05"], toe[0], 900.0)[0][0] - rk4(move, state(0), 900.0, 15)[:3]), 6))
for i in range(1, 5):
    minutes = (toe[i] - toe[0]) / np.timedelta64(60, "s")
    print(f"integrated {minutes:4.0f} min, distance from the broadcast position there: {np.linalg.norm((rk4(move, state(0), minutes * 60, int(minutes)) - state(i))[:3]):6.2f} m")
```

```text
15 minutes in  3 steps of 300 s: error  301.668 mm
15 minutes in  6 steps of 150 s: error   18.977 mm
15 minutes in 15 steps of  60 s: error    0.488 mm
difference to pygnsslab [mm]: 0.0
integrated   30 min, distance from the broadcast position there:   3.39 m
integrated   60 min, distance from the broadcast position there:  13.69 m
integrated   90 min, distance from the broadcast position there:  32.84 m
integrated  120 min, distance from the broadcast position there:  63.17 m
```

Half the step reduces the error by a factor of 16, as promised. With 60 s it is half a millimetre. The integration itself is not the problem. But the starting values have errors, and the force model is simplified. After 30 minutes we arrive some metres beside the position of the next record, after two hours 60 m. The error grows with
the square of the time. This is the reason for the limit of 15 minutes.

GLONASS time is linked to UTC and has leap seconds ([chapter 2](02-time.md)). SBAS satellites broadcast position, velocity and acceleration as well, but the user computes a simple polynomial of degree 2 in time ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 12).

## 7.9 The clock of the satellite

### The polynomial

An error of the satellite clock of 1 ns changes the pseudorange by 30 cm. The atomic clocks run freely; they are not corrected on board. Instead, the message says how wrong they are:

```math
dt^s = a_{f0}+a_{f1}(t-t_{oc})+a_{f2}(t-t_{oc})^2+\Delta t_{\text{rel}} .
\tag{7.32}
```

$t_{oc}$ is the reference time of the clock data. The coefficients are the offset, the drift and its change. For G05 in our example $a_{f0}=-168.4$ µs, which is 50 km, and $a_{f1}=-1.4\times10^{-12}$, which is 1.5 m per hour.

### Relativity: the periodic part

A clock in a satellite runs differently from one on the ground. It moves, which slows it down, and it is higher in the gravity field, which speeds it up. Chapter 2 derives the constant part. The manufacturers compensate it by a slightly lower nominal frequency ([IS-GPS-200][is-gps-200]). But the orbit is not exactly circular. Near the perigee the
satellite is faster *and* deeper in the gravity field, both slow the clock down. Near the apogee it is the reverse. This gives a term with the period of one revolution, which the user must compute.

To first order a clock with the velocity $v$ at the distance $r$ shows, compared with coordinate time,

```math
\frac{d\tau}{dt} = 1-\frac{GM}{c^2r}-\frac{v^2}{2c^2} .
```

With $v^2$ from (7.8) this becomes

```math
\frac{d\tau}{dt} = 1-\frac{GM}{c^2}\Big(\frac2r-\frac1{2a}\Big) = \underbrace{1-\frac{3GM}{2c^2a}}_{\text{constant}}-\frac{2GM}{c^2}\Big(\frac1r-\frac1a\Big) .
```

The constant part is contained in the nominal frequency and in $a_{f1}$. We integrate the last term over time. From $dt = (1-e\cos\mathcal E) d\mathcal E/n = (r/a) d\mathcal E/n$ follows $\int\frac{dt}{r} = \mathcal E/(na)$, and $\int\frac{dt}{a} = t/a = (\mathcal E-e\sin\mathcal E)/(na)$. The difference is $e\sin\mathcal E/(na)$. So

```math
\Delta t_{\text{rel}} = -\frac{2GM}{c^2}\,\frac{e\sin\mathcal E}{na} = -\frac{2\sqrt{GM}}{c^2}\,e\sqrt a\,\sin\mathcal E = F\,e\sqrt a\,\sin\mathcal E .
\tag{7.33}
```

In the last steps we used $n = \sqrt{GM/a^3}$. The constant $F = -2\sqrt{GM}/c^2 = -4.442807633\times10^{-10}$ $\mathrm{s\cdot m}^{-1/2}$ is the one of [IS-GPS-200][is-gps-200].

There is a second form without orbital elements. In the plane, $\mathbf r\cdot\dot{\mathbf r} = x\dot x+y\dot y$. Inserting (7.9) and (7.14) and simplifying gives $\mathbf r\cdot\dot{\mathbf r} = na^2e\sin\mathcal E = \sqrt{GM a} e\sin\mathcal E$. A comparison with (7.33) shows

```math
\Delta t_{\text{rel}} = -\frac{2\,\mathbf r\cdot\dot{\mathbf r}}{c^2} .
\tag{7.34}
```

This is what one uses with precise orbits, where positions and velocities are known, but no elements. The velocity must be the inertial one. (With the Earth-fixed velocity the result is the same, because $\boldsymbol\omega_e\times\mathbf r$ is perpendicular to $\mathbf r$.)

```python
def velocity(p, t, h=0.5):
    """Earth-fixed velocity by numerical differentiation of the position."""
    return (broadcast(p, t + h)[0] - broadcast(p, t - h)[0]) / (2 * h)

t = 2 * 86400 + 3600.0
F = -2 * np.sqrt(GM_GPS) / C ** 2
form1 = F * eph["e"] * eph["sqrta"] * np.sin(ecc)
form2 = -2 * pos @ velocity(eph, t) / C ** 2
print(f"F = {F:.9e}")
print(f"relativistic term: {form1 * 1e9:.4f} ns from (7.33), {form2 * 1e9:.4f} ns from (7.34) = {form1 * C:.3f} m")
print(f"largest value for e = 0.02: {-F * 0.02 * eph['sqrta'] * 1e9:.1f} ns = {-F * 0.02 * eph['sqrta'] * C:.1f} m")
dt = eph["af0"] + eph["af1"] * (t - eph["toe"]) + form1
print(f"clock error of G05: {dt * 1e6:.6f} us, pygnsslab {brd.state(['G05'], epoch)[1][0] * 1e6:.6f} us, precise {dt_precise[0] * 1e6:.6f} us")
print(f"broadcast - precise clock: {(dt - dt_precise[0]) * C:.2f} m")
```

```text
F = -4.442807633e-10
relativistic term: -7.0249 ns from (7.33), -7.0297 ns from (7.34) = -2.106 m
largest value for e = 0.02: 45.8 ns = 13.7 m
clock error of G05: -168.451868 us, pygnsslab -168.451868 us, precise -168.451649 us
broadcast - precise clock: -0.07 m
```

The two forms differ by some picoseconds. The reason is not the derivation, but the orbit: (7.34) contains the perturbations, which (7.33) ignores. GLONASS makes an exception. Its broadcast clock parameters already contain the relativistic term, so nothing is added. Files with precise clocks do *not* contain it, for no system ([Kouba, 2015][kouba-2015], section 5.3.4): by convention the
user adds (7.34).

### Group delays: to which signal does the clock belong?

The signals of one satellite do not leave the antenna exactly at the same time. The electronics delay each of them differently, by some nanoseconds. "The" clock error of a satellite is therefore only defined together with a signal. For GPS the broadcast clock refers to the ionosphere-free combination (chapter 8) of the P(Y) codes on L1 and L2 ([IS-GPS-200][is-gps-200]). Users of
that combination need no correction. All others do.

Let $\tau_1$ and $\tau_2$ be the delays of the two signals. The delay of the combination is, with $\gamma = (f_1/f_2)^2$,

```math
\tau_{IF} = \frac{\gamma\tau_1-\tau_2}{\gamma-1} .
```

The delay of the L1 signal compared with it is

```math
\tau_1-\tau_{IF} = \frac{(\gamma-1)\tau_1-\gamma\tau_1+\tau_2}{\gamma-1} = \frac{\tau_1-\tau_2}{1-\gamma} \equiv T_{GD} ,
\qquad \tau_2-\tau_{IF} = \gamma\,T_{GD} .
\tag{7.35}
```

$T_{GD}$ is the **timing group delay** of the message, for G05 $-10.7$ ns, or $-3.2$ m. A signal that leaves later looks like one of a satellite whose clock is slow. So a user of the L1 code alone uses the clock error $dt^s-T_{GD}$, a user of L2 alone $dt^s-\gamma T_{GD}$. For the ionosphere-free combination the
corrections cancel, as they must. Galileo has two such values, BGD(E1,E5a) for the clock of the F/NAV message and BGD(E1,E5b) for that of I/NAV ([Galileo OS SIS ICD][galileo-icd]). The clock of BeiDou refers to the single signal B3I; $T_{GD1}$ and $T_{GD2}$ are the delays of B1I and B2I against it ([BeiDou ICD][beidou-icd]).

**Newer signals.** $T_{GD}$ belongs to the P(Y) code. For the civil signals of GPS the new messages (CNAV) contain a further constant each, the **inter-signal correction** $\text{ISC}_i=\tau_1-\tau_i$, the delay of L1 P(Y) minus that of the signal $i$. The clock for a user of this signal alone is ([IS-GPS-200][is-gps-200], [IS-GPS-705][is-gps-705])

```math
dt^s_i = dt^s-T_{GD}+\text{ISC}_i , \qquad i = \text{L1 C/A},\ \text{L2C},\ \text{L5 I},\ \text{L5 Q} .
```

For L5 there is no substitute: (7.35) holds for L1 and L2 only, and with $T_{GD}$ alone, even scaled with the frequencies, positions from L1 and L5 are wrong by 8 to 10 m. BeiDou sends the delays of its new signals in its new messages, too: $T_{GD}$ of B1C and B2a (for the pilot components) and of B2b against B3I, and an ISC for the data components of B1C and B2a ([BeiDou ICD][beidou-icd]). Taken as zero they cost about 20 m. All these messages are contained in RINEX 4 files only, not in RINEX 3 ([Gini and Hauschild, 2024][gini-hauschild-2024]).

$T_{GD}$ is applied to P(Y) or, approximately, to the C/A code. For more signals and more accuracy one uses bias files, see [chapter 8](08-observation-equations.md).

## 7.10 When was the signal sent?

The position is needed for the moment of *emission*. The signal travels for about 70 ms, and in this time the satellite moves by 270 m. How do we get the emission time?

**With the pseudorange.** This is the elegant way. By its definition (6.17) the pseudorange is $P = c(\tilde t_r-\tilde t^s)$, where $\tilde t_r$ is the reading of the receiver clock, i.e. the time in the observation file, and $\tilde t^s$ the reading of the satellite clock at emission. So

```math
\tilde t^s = \tilde t_r-\frac Pc, \qquad t_e = \tilde t^s-dt^s .
\tag{7.36}
```

The error of the receiver clock has disappeared! It is contained in $\tilde t_r$ and in $P$ in the same way. To compute $dt^s$ we would need $t_e$, but the clock error changes so slowly that its value at $\tilde t^s$ is good enough: a drift of $10^{-11}$ multiplied by a time error of a millisecond is nothing.

**With geometry.** If there is no pseudorange (for predictions, or for the phase in some programs), we solve the equation

```math
t_e = t_r-\frac{\rho}{c}, \qquad \rho = \lvert\mathbf r^s(t_e)-\mathbf r_r(t_r)\rvert
\tag{7.37}
```

by iteration, beginning with the travel time 0.07 s. The error shrinks in each step by the factor $\dot\rho/c$, that is below $3\times10^{-6}$. Two or three steps are enough. Here the time $t_r$ must be the *true* time of reception. If the receiver clock is wrong by 1 ms and we do not correct it, the
distance is wrong by up to 0.8 m, because it changes by up to about 800 m/s.

## 7.11 The Earth turns while the signal travels

The broadcast algorithm gives the position in the Earth-fixed frame of the emission time $t_e$. The receiver position belongs to the Earth-fixed frame of the reception time. Between the two moments the frame has turned by

```math
\omega_e\tau = 7.29\times10^{-5}\cdot0.07 = 5\times10^{-6}\ \text{rad} .
```

This sounds like nothing, but at the distance of the satellite it is 135 m. We may only compute distances between points of the *same* frame.

![Rotation of the frame during the travel time](figures/ch07-sagnac.svg)

*View from above the North Pole, with a strongly exaggerated rotation. The signal leaves the satellite at S and meets the receiver at the place where the Earth has carried it in the meantime. In the Earth-fixed frame of the reception time the satellite position must be turned back by $\omega_e\tau$.*

We express the satellite position in the frame of the reception. Its axes have been turned forwards by $\omega_e\tau$, so the coordinates of a fixed point in space turn backwards:

```math
\mathbf r^s_{\text{(frame of }t_r)} = \mathbf R_3(\omega_e\tau)\,\mathbf r^s_{\text{(frame of }t_e)} =
\begin{pmatrix}\cos\omega_e\tau & \sin\omega_e\tau & 0\\ -\sin\omega_e\tau & \cos\omega_e\tau & 0\\ 0&0&1\end{pmatrix}\mathbf r^s .
\tag{7.38}
```

Then $\rho$ is the distance of this turned position from the receiver.

The correction can also be written as a formula. For a small angle the satellite position changes by $\delta\mathbf r = \omega_e\tau (y^s,-x^s,0)$. With (7.1), $\mathbf u = (\mathbf r^s-\mathbf r_r)/\rho$ and $\tau = \rho/c$,

```math
\delta\rho = \frac{\omega_e}{c}\big[(x^s-x_r)y^s-(y^s-y_r)x^s\big] = \frac{\omega_e}{c}\,(x^sy_r-y^sx_r) .
\tag{7.39}
```

This is the **Sagnac correction**. The bracket is twice the area of the triangle Earth centre, receiver, satellite, projected onto the equatorial plane. For a satellite in the east it is negative: the receiver moves towards it, the way becomes shorter. At the equator the largest value is 40 m.

All satellites are turned by nearly the same angle. If one forgets the correction, the position of the receiver therefore turns with them: at latitude 47° it moves by about 25 m to the east.

```python
rcv = np.array([4331296.797, 567556.224, 4633134.157])           # station Zimmerwald
t_r = 2 * 86400 + 3600.0
tau = 0.07
for step in range(1, 5):
    sat, _ = broadcast(eph, t_r - tau)
    rho = np.linalg.norm(rot3(OMEGA_E * tau) @ sat - rcv)
    print(f"step {step}: travel time {tau * 1000:.9f} ms, distance {rho:.4f} m")
    tau = rho / C
without = np.linalg.norm(sat - rcv)
formula = OMEGA_E / C * (sat[0] * rcv[1] - sat[1] * rcv[0])
print(f"rotation changes the distance by {rho - without:.4f} m, formula (7.39): {formula:.4f} m")
```

```text
step 1: travel time 70.000000000 ms, distance 21251078.6983 m
step 2: travel time 70.885968380 ms, distance 21251079.1708 m
step 3: travel time 70.885969956 ms, distance 21251079.1708 m
step 4: travel time 70.885969956 ms, distance 21251079.1708 m
rotation changes the distance by 12.5565 m, formula (7.39): 12.5565 m
```

## 7.12 Precise orbits and clocks

### Where they come from

The International GNSS Service (IGS) collects the observations of a worldwide network of stations. Its analysis centres reverse the task of positioning: the stations are (nearly) known, and the unknowns are the orbits, the clocks of the satellites and stations, the rotation of the Earth and much more ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 34). The orbits
obey the equations of motion with all the forces of section 7.6 ([Yunck, 1996][yunck-1996]); some parameters describe the pressure of the sunlight. The results are published as files ([Kouba, 2015][kouba-2015]). For GPS, [Johnston et al. (2017)][johnston-2017] list these accuracies:

| product | available after | orbit | satellite clock, RMS | satellite clock, standard deviation |
|---|---|---|---|---|
| broadcast ephemeris, for comparison | in real time | 1 m | 5 ns (1.5 m) | 2.5 ns (75 cm) |
| ultra-rapid, predicted half | in real time | 5 cm | 3 ns (90 cm) | 1.5 ns (45 cm) |
| ultra-rapid, observed half | 3 to 9 hours | 3 cm | 0.15 ns (4.5 cm) | 0.05 ns (1.5 cm) |
| rapid | 17 to 41 hours | 2.5 cm | 0.075 ns (2 cm) | 0.025 ns (0.8 cm) |
| final | 12 to 18 days | 2 cm | 0.075 ns (2 cm) | 0.020 ns (0.6 cm) |

The orbit values hold for one coordinate. (The web page of the IGS gives 2.5 cm for the final orbits, too.) Why two numbers for the clocks? The standard deviation is computed after a constant has been removed for each satellite. A constant error of a satellite clock looks like a part of the ambiguity, so the
smaller number counts for the phase and the larger one for the code. A predicted orbit is almost as good as an observed one, because it follows from the laws of motion. A predicted clock is worse by a factor of 20 to 30: a clock obeys no such law.

The single analysis centres publish products of their own, many of them for all constellations.

The **SP3** format ([Hilla, 2016][hilla-2016]) gives for each satellite the coordinates in kilometres and the clock error in microseconds, every 15 or every 5 minutes:

```
*  2024  4  8 23  0  0.00000000
PG01  17987.489704  11055.892095 -16675.413688    178.742269
PG02   7665.258546  13746.552036 -20955.612118   -456.621938
```

Four conventions are important ([Kouba, 2015][kouba-2015], section 5):

* The positions are those of the **centre of mass** of the satellite, because this is the point that moves according to the equations of motion. The signal comes from the antenna, one to three metres away. [Chapter 11](11-antennas.md) shows how to get from one to the other.
* The frame is a realisation of the ITRS, for example IGS20, and Earth-fixed at each epoch.
* The time is GPS time.
* The clocks refer to the ionosphere-free combination of certain code signals, and contain no periodic relativistic term.

### Interpolation with polynomials

We need the position at the emission time, for example 01:00:12.93, but the file has only 01:00 and 01:05. A straight line between two points of the orbit would be wrong by up to $\tfrac18\cdot0.565\cdot300^2$ m = 6 km in the middle (exercise 7.7). We need more points and a smooth curve.

Through $m+1$ points $(t_j, f_j)$ there is exactly one polynomial of degree $m$. We do not have to solve for its coefficients. Lagrange's idea was to construct, for each node $j$, a polynomial that is 1 at this node and 0 at all the others:

```math
\ell_j(t) = \prod_{\substack{k=0\\k\ne j}}^{m}\frac{t-t_k}{t_j-t_k}, \qquad p(t) = \sum_{j=0}^{m} f_j\,\ell_j(t) .
\tag{7.40}
```

At $t=t_j$ all factors of $\ell_j$ are 1. At every other node one factor is 0. So $p$ runs through all points, and its degree is $m$. That is all.

**How large is the error?** Let $f$ be the true function. Fix a point $t$ between the nodes and consider the function $g(s) = f(s)-p(s)-K\prod_k(s-t_k)$, where $K$ is chosen such that $g(t)=0$. Then $g$ has $m+2$ zeros: the $m+1$ nodes and $t$. Between two zeros of a function there is a zero of its derivative.
Repeating this $m+1$ times shows that the derivative of order $m+1$ of $g$ has at least one zero $\xi$ in the interval. The polynomial $p$ has degree $m$, so its derivative of this order vanishes, and that of the product is $(m+1)!$. Therefore $K = f^{(m+1)}(\xi)/(m+1)!$ and

```math
f(t)-p(t) = \frac{f^{(m+1)}(\xi)}{(m+1)!}\,\prod_{k=0}^{m}(t-t_k) .
\tag{7.41}
```

Two things follow from this formula:

1. **The middle is better than the ends.** For 11 nodes in steps of $\Delta$ the product is about $5\times10^3 \Delta^{11}$ halfway between the middle nodes and $3\times10^5 \Delta^{11}$ in the first and the last interval, 67 times larger. The same happens with the small errors of the file. In the middle the absolute
   values of the weights $\ell_j$ add up to 1.6 at most. Near the ends they reach 30, so that errors of 1 mm of the nodes can become 3 cm.
2. **Slow functions are easier.** The orbit is an oscillation with the angular velocity $n$, so its derivative of order $m+1$ is about $a n^{m+1}$. In the Earth-fixed frame the coordinates contain also the rotation of the Earth, and the fastest part has the angular velocity $n+\omega_e = 1.5 n$. The derivative of order 11 is then $1.5^{11}$ = 86 times larger.
   (The eccentricity has a similar effect, because it adds small oscillations with $2n$, $3n$ and so on.)

From the second point follows a trick. Before interpolating we remove the rotation of the Earth: we turn the position of each node from the frame of its own time $t_j$ into the frame of the wanted time $t$,

```math
\mathbf r'_j = \mathbf R_3\big(\omega_e(t-t_j)\big)\,\mathbf r_j ,
\tag{7.42}
```

and interpolate the $\mathbf r'_j$. Now the coordinates describe the orbit in a frame that does not turn, and at the time $t$ this frame coincides with the Earth-fixed one. So no back rotation is needed. [Schenewerk (2003)][schenewerk-2003] compares strategies of this kind.

From the first point follows a rule: **use the files of three days**. For the first observation of a day, 00:00, the window needs five nodes from the day before, and at the end of the day five from the day after.

We test this with a real file. It has positions every 5 minutes. We take only every third of them as nodes, and compare the interpolated positions with those that we have left out:

```python
def lagrange(nodes, values, x):
    out = 0.0
    for j in range(len(nodes)):
        others = np.delete(nodes, j)
        out = out + values[j] * np.prod((x - others) / (nodes[j] - others))
    return out

times = (sp3.epochs - sp3.epochs[0]) / np.timedelta64(1, "s")
def interpolation_error(n_nodes, minute, turn=True):
    """RMS over all satellites of the 3D interpolation error [mm]; nodes every 15 minutes from 0 on."""
    nodes = times[: 3 * n_nodes : 3]
    values = sp3.pos[: 3 * n_nodes : 3]
    x = minute * 60.0
    if turn:
        values = np.array([p @ rot3(OMEGA_E * (x - tj)).T for p, tj in zip(values, nodes)])
    d = lagrange(nodes, values, x) - sp3.pos[minute // 5]
    return 1000 * np.sqrt(np.mean(np.sum(d ** 2, axis=1)))

print("nodes  rotation removed   first interval   middle  [mm]")
for n_nodes, first, middle in ((7, 5, 40), (9, 5, 55), (11, 5, 80)):
    for turn in (True, False):
        print(f"{n_nodes:4d} {str(turn):>14s} {interpolation_error(n_nodes, first, turn):18.1f} {interpolation_error(n_nodes, middle, turn):10.1f}")
print("one hour after the last of 11 nodes [m]:", round(interpolation_error(11, 210) / 1000, 1))
```

```text
nodes  rotation removed   first interval   middle  [mm]
   7           True              445.1       47.7
   7          False             1313.8      140.8
   9           True               20.6        1.5
   9          False               45.2        2.0
  11           True               32.0        1.5
  11          False               32.0        1.5
one hour after the last of 11 nodes [m]: 526.6
```

![Interpolation error within the window](figures/ch07-interpolation.svg)

*Error of the interpolation between nodes every 15 minutes, for 32 GPS satellites (RMS of the position). With 7 nodes the polynomial does not follow the orbit well enough. With 11 nodes the errors of the file itself limit the result: compare with the dashed line, which was computed with an exact, simulated orbit. In all cases the ends of the
window are much worse than the middle. The small peak at 1.1 h is at midnight, where the orbits of two days meet, which do not fit perfectly.*

The results agree with the theory. In the middle of 11 nodes the error is one to two millimetres, which is the size of the irregularities of the file itself. In the first interval it is some centimetres. Outside the nodes, a polynomial is useless. With 7 nodes, and with 9 at the edge, the removal of the rotation reduces the error by a factor of two to three. With 11 nodes it no longer matters at this level, because the errors of the file are larger.

The **velocity** is obtained by interpolating at two close times and dividing the difference by the interval.

### Interpolation of clocks

A clock is not an orbit. No differential equation keeps it smooth. An atomic clock makes small random steps all the time ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 5), similar to a drunken walker, and a polynomial of high degree through such points would swing wildly. For clocks we use the nearest two values and a straight line. The error then depends on the distance of the nodes and on the quality of
the clock:

```python
bias = clk.bias[:361] * C * 1000                  # 3 hours of 30 s satellite clocks [mm]
print("nodes every   interpolation error [mm]:  best   median   worst satellite")
for step in (2, 10, 30):
    x = np.arange(bias.shape[0])
    rms = np.array([np.sqrt(np.mean((np.interp(x, x[::step], y[::step]) - y)[x % step != 0] ** 2)) for y in bias.T])
    order = np.argsort(rms)
    print(f"{step * 30:6d} s {rms[order[0]]:33.1f} {np.median(rms):8.1f} {rms[order[-1]]:7.1f}   ({clk.sats[order[0]]}, {clk.sats[order[-1]]})")
```

```text
nodes every   interpolation error [mm]:  best   median   worst satellite
    60 s                               1.2      2.2    28.0   (G26, G05)
   300 s                               1.6      3.8    58.1   (G26, G05)
   900 s                               2.4      5.5    68.1   (G26, G17)
```

With 5 minutes between the values the median error is 4 mm, but satellites with older clocks reach some centimetres. That is much more than the noise of the phase. This is why precise point positioning uses clock files with values every 30 s or even every 5 s ([Kouba, 2015][kouba-2015]).

Orbits and clocks must come from the same source ([Kouba, 2015][kouba-2015], section 5.3). An analysis centre estimates both together, and a small radial error of the orbit is compensated by its clock. Mixing the orbit of one centre with the clock of another destroys this compensation.

## 7.13 What the observer sees

### Rise and set

Consider the triangle of the Earth's centre, the receiver and the satellite. $R$ is the radius of the Earth, $a$ that of the orbit. The angle at the receiver is $90^\circ+E$. Let $\eta$ be the angle at the satellite (the **nadir angle**), and $\psi$ that at the centre of the Earth. The sine rule gives

```math
\sin\eta = \frac Ra\cos E, \qquad \psi = 90^\circ-E-\eta .
\tag{7.43}
```

For GPS and a satellite at the horizon ($E=0$), $\eta$ = 13.9° and $\psi$ = 76.1°. From one satellite, a cap with the radius $\psi$ of the Earth is visible, $(1-\cos\psi)/2$ = 38 % of its surface. So, averaged over all places, a receiver without obstructions sees 38 % of the satellites of a constellation. Of 31 GPS satellites these are 12; above 10° elevation about 9.

In central Europe a pass from rise to set takes up to about seven hours, near the equator it can be longer. The orbits have an inclination of 55 to 65°, so satellites never pass over the pole. An observer in central Europe sees a hole in the north of the sky where never a satellite appears. This is one reason why the north and the east component of a position are not equally accurate.

### Ground track and repetition

The *ground track* is the path of the point directly below the satellite. In an inertial frame it would be a great circle, but the Earth turns below. After one revolution the node has moved to the west by $\omega_eT_{\text{rev}}$.

If the period and the sidereal day have a simple ratio, the track closes. For GPS the period is half a sidereal day (23 h 56 min 4 s). After two revolutions the satellite stands above the same place, at the same sidereal time, which is nearly four minutes earlier on our clocks. So the same constellation, with the same multipath errors, returns every day four minutes earlier.
[Chapter 24](24-time-series.md) shows that this leaves traces in coordinate series.

```python
GM_E, SIDEREAL = 3.986004418e14, 86164.0905
print("            a [km]   period        velocity   revolutions per sidereal day   repeats after [sidereal days]")
for name, axis, revs, days in (("GPS", 26560, 2, 1), ("GLONASS", 25510, 17, 8), ("Galileo", 29600, 17, 10), ("BeiDou MEO", 27906, 13, 7), ("GEO, IGSO", 42164, 1, 1)):
    T = 2 * np.pi * np.sqrt((axis * 1e3) ** 3 / GM_E)
    print(f"{name:11s} {axis:6d}   {int(T // 3600):2d} h {T % 3600 / 60:4.1f} min   {np.sqrt(GM_E / axis / 1e3) / 1e3:.2f} km/s {SIDEREAL / T:12.4f}   ({revs}/{days} = {revs / days:.4f})   {days}")
```

```text
            a [km]   period        velocity   revolutions per sidereal day   repeats after [sidereal days]
GPS          26560   11 h 58.0 min   3.87 km/s       2.0002   (2/1 = 2.0000)   1
GLONASS      25510   11 h 15.8 min   3.95 km/s       2.1250   (17/8 = 2.1250)   8
Galileo      29600   14 h  4.7 min   3.67 km/s       1.7001   (17/10 = 1.7000)   10
BeiDou MEO   27906   12 h 53.2 min   3.78 km/s       1.8572   (13/7 = 1.8571)   7
GEO, IGSO    42164   23 h 56.1 min   3.07 km/s       1.0000   (1/1 = 1.0000)   1
```

![Ground tracks of a GPS, a Galileo, an IGSO and a GEO satellite](figures/ch07-ground-tracks.svg)

*Simulated ground tracks. GPS: two revolutions, the track closes after one sidereal day. Galileo: the first day of ten. The inclined geosynchronous satellite describes an eight, the geostationary one stands still.*

GPS satellites repeat after a day, so an unfavourable geometry returns every day at the same place. The later systems avoid this. A period of exactly half a sidereal day has another disadvantage: the irregular gravity field of the Earth pushes the satellite each time at the same places and in the same direction (*resonance*), and the
orbits must be corrected more often.

## 7.14 Sun and Moon

Some models of the later chapters need the positions of the Sun and the Moon: the tides of the solid Earth ([chapter 12](12-tides.md)), the orientation of the satellites, which turn their solar panels to the Sun ([chapter 11](11-antennas.md)), and the question whether a satellite is in the shadow of the Earth. None of them needs high accuracy. The tidal
displacement is about 30 cm and proportional to $1/d^3$. An error of the distance $d$ of 0.1 % changes it by 0.3 %, or 1 mm. So short series are enough ([Montenbruck and Gill, 2000][montenbruck-gill-2000]).

**The Sun** is easy, because we have all the tools. Seen from the Earth, it moves on a Kepler ellipse with the eccentricity $e$ = 0.0167. For small $e$ we can solve Kepler's equation by a series. To the first order $\mathcal E = M+e\sin M$, and (7.11) gives $\nu = M+2e\sin M+\tfrac54e^2\sin2M+\dots$ (exercise 7.6 for the first term). This
difference between true and mean anomaly is the *equation of the centre*. In degrees $2e$ = 1.915° and $\tfrac54e^2$ = 0.020°. Also from (7.10), $r = a(1+\tfrac12e^2-e\cos M-\tfrac12e^2\cos2M)$. These are exactly the numbers that the formulas for the Sun contain. With the time $T$ in centuries (36 525 days) since 1 January 2000, 12:00 (TT):

```math
\begin{aligned}
M_\odot &= 357.5277^\circ + 35999.050^\circ\,T, \\
\lambda_\odot &= 280.460^\circ+36000.770^\circ\,T+1.9147^\circ\sin M_\odot+0.0200^\circ\sin2M_\odot, \\
r_\odot &= (1.000140-0.016709\cos M_\odot-0.000140\cos2M_\odot)\cdot149\,597\,870.7\ \text{km} .
\end{aligned}
\tag{7.44}
```

$\lambda_\odot$ is the longitude in the plane of the Earth's orbit, the *ecliptic*. This plane is tilted against the equator by $\varepsilon = 23.4393^\circ-0.0130^\circ T$. The equatorial coordinates are

```math
\mathbf r_\odot = r_\odot\begin{pmatrix}\cos\lambda_\odot\\ \cos\varepsilon\sin\lambda_\odot\\ \sin\varepsilon\sin\lambda_\odot\end{pmatrix} .
\tag{7.45}
```

For the Earth-fixed frame a rotation by the sidereal time (chapter 2) follows.

**The Moon** is much more irregular, because the Sun disturbs its orbit strongly. Its longitude is again a mean longitude plus periodic terms. The largest are the equation of the centre (6.29°, from the eccentricity 0.055), the *evection* (1.27°) and the *variation* (0.66°), both caused by the Sun. Its latitude is up to 5.1°, the
inclination of its orbit against the ecliptic. The distance varies between 356 000 and 407 000 km. About fifteen terms give the direction to typically 0.1° (at worst 0.4°) and the distance to typically 400 km (at worst 1200 km, or 0.3 %), compared with a complete theory. We take them as they are. The tide of the Moon is then wrong by 1 % at most, some millimetres.

```python
from pygnsslab import gtime
from pygnsslab.orbits.sunmoon import sun_moon_inertial

T = float(gtime.julian_centuries_tt(epoch))
deg = np.pi / 180
ms = (357.5277 + 35999.050 * T) * deg
lam = (280.460 + 36000.770 * T + 1.9147 * np.sin(ms) + 0.0200 * np.sin(2 * ms)) * deg
r = (1.000140 - 0.016709 * np.cos(ms) - 0.000140 * np.cos(2 * ms)) * 149597870.7e3
eps = (23.4393 - 0.0130 * T) * deg
sun = r * np.array([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)])
s, m = sun_moon_inertial(epoch)
print(f"Sun:  declination {np.degrees(np.arcsin(sun[2] / r)):.2f} deg, distance {r / 1e9:.2f} million km, "
      f"direction differs from pygnsslab by {np.degrees(np.arccos(min(1.0, s @ sun / np.linalg.norm(s) / r))) * 3600:.1f} arc seconds")
print(f"Moon: distance {np.linalg.norm(m) / 1e6:.1f} thousand km, angle Sun - Moon {np.degrees(np.arccos(s @ m / np.linalg.norm(s) / np.linalg.norm(m))):.1f} deg")
```

```text
Sun:  declination 7.70 deg, distance 149.83 million km, direction differs from pygnsslab by 0.1 arc seconds
Moon: distance 360.6 thousand km, angle Sun - Moon 4.1 deg
```

The date was chosen by chance. The small angle between Sun and Moon has a reason: some hours earlier there was a total eclipse of the Sun in North America.

## 7.15 Common mistakes

* **The wrong week or time scale.** $t_k$ must be reduced to ±half a week. BeiDou time differs from GPS time by 14 s, and GLONASS time by the leap seconds (and three hours in the original message).
* **Other constants than those of the interface document.** $GM$ and $\omega_e$ belong to the parameters of the message.
* **Distances between points of different frames.** The satellite position must be turned by the travel time (7.38) before the distance to the receiver is computed.
* **The relativistic term forgotten or applied twice.** Broadcast clocks of GPS, Galileo and BeiDou and all precise clock files need it, the broadcast clock of GLONASS does not.
* **$T_{GD}$ applied to the ionosphere-free combination.** It is needed for single frequencies only.
* **Centre of mass and antenna confused.** Precise orbits refer to the first, broadcast orbits to the second.
* **Interpolation at the end of the file.** The first and last hour of a day need the files of the neighbouring days.
* **Broadcast parameters used as an orbit.** The elements of a message describe a curve that fits for a few hours. $a$ and $e$ of consecutive records jump, although the satellite does not.

## Summary

* The motion in the field of a point mass takes place in a fixed plane on an ellipse with the Earth in one focus, $r = p/(1+e\cos\nu)$. The period is $T_{\text{rev}} = 2\pi\sqrt{a^3/GM}$.
* From time to position: $M = n(t-t_p)$, then Kepler's equation $\mathcal E-e\sin\mathcal E=M$, then $x = a(\cos\mathcal E-e)$, $y = a\sqrt{1-e^2}\sin\mathcal E$, then the rotations with $\omega_p$, $i$, $\Omega$ and the Earth's rotation.
* The flattening of the Earth is the largest perturbation. It turns the orbital plane, $\dot\Omega = -\tfrac32J_2(a_e/a)^2n\cos i$, and causes variations with twice the frequency of the revolution.
* The broadcast ephemeris is a Kepler orbit with rates and six harmonic corrections, accurate to 1 to 2 m within its validity. GLONASS sends a state vector that is integrated with a Runge-Kutta method.
* Satellite clock: polynomial plus relativity, $\Delta t_{\text{rel}} = F e\sqrt a\sin\mathcal E = -2\mathbf r\cdot\dot{\mathbf r}/c^2$, up to 15 m; for single frequencies minus the group delay.
* Time of emission: $t_e = \tilde t_r-P/c-dt^s$. The receiver clock error cancels.
* The rotation of the Earth during the travel time changes the distance by up to 40 m, $\delta\rho = \omega_e(x^sy_r-y^sx_r)/c$.
* Precise orbits refer to the centre of mass and are interpolated with a polynomial of degree about 10 in the middle of the window, after removal of the Earth rotation. Clocks are interpolated linearly between close values.

## Exercises

**7.1** The semi-major axis of Galileo orbits is 29 600 km. Compute the period, the mean motion in degrees per hour and the velocity. After how many days does the ground track repeat if 17 revolutions take 10 sidereal days?

**7.2** An orbit has $a$ = 26 560 km, $e$ = 0.02, $M$ = 90°. Solve Kepler's equation by simple iteration on a pocket calculator until the change is below $10^{-6}$ rad. Compute $\nu$ and $r$.

**7.3** Show that (7.10) follows from (7.9), and derive $\mathbf r\cdot\dot{\mathbf r} = na^2e\sin\mathcal E$ from (7.9) and (7.14).

**7.4** (Computer.) Compute the position of G05 two hours after the reference time with $GM = 3.986005\times10^{14}$ and with $3.986004418\times10^{14}$ m³/s². How large is the difference, and in which direction? Estimate the result beforehand from $\delta n/n = \tfrac12\delta GM/GM$.

**7.5** Compute the Sagnac correction for a receiver on the equator at longitude 0 and a satellite on the horizon in the east, in the west and in the north. Use $R$ = 6378 km and $a$ = 26 560 km.

**7.6** Derive the first term of the equation of the centre, $\nu\approx M+2e\sin M$, from (7.5) and the constancy of $h = r^2\dot\nu$. Neglect terms with $e^2$.

**7.7** Use (7.41) to estimate the error of linear interpolation of an orbit with nodes 30 s apart. What spacing would be needed for an error of 1 mm?

**7.8** (Computer.) Take the precise position and the inertial velocity of a satellite and compute the Keplerian elements $a, e, i$ from them, with $\mathbf h$, (7.4) and (7.8). Do it for several epochs and compare with the broadcast elements. Why are the elements not constant?

## Where this is used

* `pygnsslab.orbits.broadcast`: `solve_kepler` (7.13), `kepler_state` (7.22) to (7.30) and (7.33), `glonass_state` (7.31) with steps of at most 60 s, `BroadcastEphemeris.state` for positions and clocks, `group_delays` (7.35), and the choice of the record: the nearest one within 7500 s for GPS, QZSS and NavIC (1500 s for GLONASS), the latest one
  not older than 4 h for Galileo and 2 h for BeiDou.
* `pygnsslab.orbits.precise.PreciseEphemeris`: interpolation of SP3 orbits with 11 nodes after removal of the Earth rotation (7.40), (7.42), linear interpolation of clocks (none over long gaps), the relativistic term (7.34).
* `pygnsslab.orbits.sunmoon`: Sun and Moon (7.44), (7.45), with the low-precision series.
* `pygnsslab.models.satellite.sagnac_rotate` (7.38).
* `pygnsslab.positioning.spp` and `.ppp`: emission time from the pseudorange (7.36).
* `pygnsslab.io`: `read_rinex_nav` (reference times are converted to GPS time), `read_sp3` (several days are merged), `read_rinex_clk`.

Simplifications: the software uses the orbits and clocks of the legacy messages (LNAV, I/NAV or F/NAV, D1/D2) and not those of the newer CNAV types, from which it takes only the group delays. The integration of GLONASS orbits takes the accelerations of Moon and Sun from the message. The rotation of Sun and Moon to the Earth-fixed frame uses the mean sidereal time only.

## Further reading

* [Montenbruck and Gill (2000)][montenbruck-gill-2000]: the textbook on satellite orbits, with force models, numerical integration and the series for Sun and Moon.
* [IS-GPS-200][is-gps-200], the [Galileo OS SIS ICD][galileo-icd], the [BeiDou ICD][beidou-icd], the [GLONASS ICD][glonass-icd]: the user algorithms in the original.
* [Kouba (2015)][kouba-2015]: how to use the products of the IGS, with the necessary corrections.
* [Hilla (2016)][hilla-2016]: the SP3 format.
* [Schenewerk (2003)][schenewerk-2003]: comparison of interpolation methods for orbits.
* [Yunck (1996)][yunck-1996]: how orbits are determined from observations.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: chapters on orbits, clocks and relativity.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2026]: appendix-e-bibliography.md#dach-2026
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[hilla-2016]: appendix-e-bibliography.md#hilla-2016
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[schenewerk-2003]: appendix-e-bibliography.md#schenewerk-2003
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[yunck-1996]: appendix-e-bibliography.md#yunck-1996
