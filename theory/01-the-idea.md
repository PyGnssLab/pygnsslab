# 1. Positioning with satellites: the idea

A receiver the size of a coin finds out where on Earth it is, and it does so only by listening. How is that possible, and why
does one instrument give the position to a few metres and another one to a few millimetres? This chapter answers the first
question completely, with numbers that you can check on paper. It gives an overview of the second one, which the rest of the
book treats in detail. It builds on no other chapter. Vectors appear in section 1.3, derivatives and matrices in section 1.5; if they are new to you, keep
[appendix A](appendix-a-mathematics.md) open next to it.

## 1.1 What a receiver measures: the time that a signal travels

You see a lightning flash and count the seconds until you hear the thunder. Light arrives practically at once, sound travels
at about 340 m per second. If you count 6 seconds, the lightning was

```math
6\ \text{s} \times 340\ \text{m/s} \approx 2\,000\ \text{m}
```

away. You have measured a distance with a clock. No tape was stretched, and the lightning did not know that you were
listening. The method needs three things: a signal whose speed is known, the moment at which it was sent, and the
moment at which it arrived.

Satellite navigation is this method with radio waves. A **GNSS** (global navigation satellite system) consists of
some 24 to 45 satellites that carry precise clocks and send signals all the time ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 1). The
systems with satellites around the whole Earth are GPS (United States), GLONASS (Russia), Galileo (European Union) and BeiDou (China); QZSS (Japan)
and NavIC (India) serve a region. Every signal says, in a coded form explained in [chapter 6](06-signals.md), at which moment it left the satellite.
The receiver notes when it arrives. The difference is the travel time $\tau$, and

```math
\rho = c\,\tau \tag{1.1}
```

is the distance between satellite and receiver. Radio waves travel at the speed of light ([Petit and Luzum, 2010][petit-luzum-2010], chapter 1), $c$ = 299 792 458 m/s exactly in a
vacuum.

The speed of light makes the task hard. The satellites of GPS are about 26 560 km from the centre of the
Earth, that is some 20 200 km above the ground ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 7). From a satellite straight above us the signal needs 67 milliseconds, from
one at the horizon 86 milliseconds. To know the distance to one metre, we have to know the travel time to

```math
\frac{1\ \text{m}}{299\,792\,458\ \text{m/s}} = 3.3\times10^{-9}\ \text{s},
```

which is 3.3 nanoseconds. It pays to memorise the following small table, because in this field times and distances are
used as if they were the same quantity.

| time | name | distance at the speed of light |
|---|---|---|
| 1 s | second | 299 792 km, almost to the Moon |
| $10^{-3}$ s | millisecond | 300 km |
| $10^{-6}$ s | microsecond | 300 m |
| $10^{-9}$ s | nanosecond | 30 cm |
| $10^{-12}$ s | picosecond | 0.3 mm |

Note what the receiver does *not* measure. It does not measure angles; its simple antenna cannot tell from which direction a signal comes. It does not
send anything. And the satellite does not know who is listening, so the number of users is unlimited.

## 1.2 From distances to a position: circles in the plane

One distance does not tell where we are. It tells where we can be: at all points that have this distance from the
transmitter. In the plane, on a map for example, these points form a circle.

Two transmitters give two circles, and two circles intersect in two points. We can calculate them. Let transmitter A
stand at the origin of a map and transmitter B 14 km east of it, at $(14, 0)$. We measure 15 km to A and 13 km
to B. Our position $(x, y)$ satisfies

```math
\begin{aligned}
x^2 + y^2 &= 15^2 = 225,\\
(x-14)^2 + y^2 &= 13^2 = 169.
\end{aligned} \tag{1.2}
```

Both equations contain squares, but the difference of the two does not. We subtract the first from the second:

```math
(x-14)^2 - x^2 = -28x + 196 = 169 - 225 = -56
\quad\Rightarrow\quad x = \frac{196+56}{28} = 9 .
```

Then the first equation gives $y^2 = 225 - 81 = 144$, so $y = 12$ or $y = -12$. The two points $(9, 12)$ and $(9, -12)$ lie
symmetrically on either side of the line through A and B. No calculation with these two distances can decide
between them. We need something else: a third transmitter, or the knowledge that we are north of the line.

![Two circles around the transmitters A and B intersect in two points; a third circle selects one of them](figures/ch01-circles.svg)

*Positioning in the plane. The distances to A and B leave two possibilities, which are mirror images of each other. The
distance to a third transmitter C, which is not on the line through A and B, selects one of them.*

The example contains two lessons that remain true for the rest of the book. First, **a position is the solution of a system of
equations**, one equation per measured distance. Second, the difference of two such equations is simpler than the
equations themselves. We will subtract equations from each other very often.

## 1.3 Spheres in space

In space, all points at a given distance from a satellite form a sphere. Its centre is the satellite, whose
position we assume to be known; the satellites send the data from which it is computed
([chapter 7](07-orbits.md)). With the satellite at $\mathbf r^s = (X^s, Y^s, Z^s)$ and the receiver at
$\mathbf r_r = (x, y, z)$, Pythagoras' theorem in three dimensions says

```math
\rho^s = \lVert \mathbf r^s - \mathbf r_r \rVert = \sqrt{(X^s-x)^2 + (Y^s-y)^2 + (Z^s-z)^2} . \tag{1.3}
```

Two spheres intersect in a circle, like two soap bubbles that touch. A third sphere cuts this circle in two points. So
three distances give two solutions, and as in the plane they are mirror images: this time the mirror is the plane through the three satellites.

For a user on the ground the ambiguity is harmless. The satellites are high above us, and so is the plane through three of them. Our mirror image is on the
other side of that plane, far out in space. The following lines calculate it. Coordinates are in kilometres,
counted from the centre of the Earth, whose surface is about 6370 km away from it; the satellite positions are invented but realistic.

```python
import numpy as np

receiver = np.array([4075.580, 931.854, 4801.568])     # a point on the ground in Bavaria [km]
satellites = np.array([[15600.0,  7540.0, 20140.0],
                       [18760.0,  2750.0, 18610.0],
                       [17610.0, 14630.0, 13480.0]])
normal = np.cross(satellites[1] - satellites[0], satellites[2] - satellites[0])
normal /= np.linalg.norm(normal)                       # unit vector perpendicular to the plane
mirror = receiver - 2.0 * np.dot(receiver - satellites[0], normal) * normal

for name, point in [("receiver", receiver), ("mirror image", mirror)]:
    ranges = np.linalg.norm(satellites - point, axis=1)
    print(f"{name:13s} distances {np.round(ranges, 3)} km")
    print(f"{'':13s} {np.linalg.norm(point):.0f} km from the centre of the Earth")
```

```text
receiver      distances [20291.558 20238.84  21121.906] km
              6367 km from the centre of the Earth
mirror image  distances [20291.558 20238.84  21121.906] km
              45283 km from the centre of the Earth
```

Both points have exactly the same distances to the three satellites, but only one of them is on the Earth.

So three satellites should be enough. In practice they are not, and the reason is the clock.

## 1.4 The problem of the clocks

### Why listening alone is not enough

The travel time is the difference of two readings of two *different* clocks: the satellite's clock when the signal is sent, the receiver's
clock when it arrives. If the receiver's clock is ahead by one thousandth of a second, all travel times appear one
thousandth of a second too long, and all distances 300 km too long. The quartz clock in a
receiver is a relative of the one in a wrist watch, only some ten times better. It gains or loses about a microsecond in every second, which is 300 m.

There is a way around it. A radar sends a pulse and waits for the echo. Sending and arrival are read from the *same* clock, and
an error of its reading cancels in the difference. But a user of this two-way method has to transmit, with enough power to be heard 20 000 km
away, and the satellite has to answer each of them. GNSS is one-way: it accepts the problem of the clocks, and
solves it by calculation.

### The pseudorange

Let $t^s_{\text{true}}$ and $t_{r,\text{true}}$ be the true moments of emission and reception. The clocks do not show the true time. The satellite clock is ahead by $dt^s$, the
receiver clock by $dt_r$, so what they show is

```math
t^s = t^s_{\text{true}} + dt^s, \qquad t_r = t_{r,\text{true}} + dt_r . \tag{1.4}
```

The receiver can only form the difference of the readings. Multiplied by $c$ this is the **pseudorange**, "false distance" ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 19):

```math
\begin{aligned}
P^s = c\,(t_r - t^s) &= c\,(t_{r,\text{true}} - t^s_{\text{true}}) + c\,dt_r - c\,dt^s\\
 &= \rho^s + c\,dt_r - c\,dt^s .
\end{aligned} \tag{1.5}
```

This is the most important equation of the book. All later chapters add terms to it, but they never change its structure:
distance, plus receiver clock, minus satellite clock.

The two clock terms are treated differently. Satellites carry atomic clocks, which run so evenly that their error can be predicted; the prediction is
part of the message that the satellites send. So $dt^s$ is known. The receiver clock error $dt_r$ is not
known and changes from second to second. But it has one property that saves us: at a given moment (an **epoch**, as we will say from now on) **it is the same for all
satellites**, because there is only one receiver clock. It is one single additional unknown. We have four unknowns, $x$, $y$, $z$ and $dt_r$, and
therefore we need four equations: four satellites.

### An example on a straight road

The simplest case with a clock error has one dimension. A road of length $\ell$ has a transmitter at each end, A at 0 and B at $\ell$. A car at the unknown place
$x$ receives both. With the receiver clock error in metres, $c\thinspace dt_r$, equation (1.5) reads

```math
P_A = x + c\,dt_r, \qquad P_B = (\ell - x) + c\,dt_r . \tag{1.6}
```

The difference of the two equations contains no clock, and their sum contains no position:

```math
x = \frac{P_A - P_B + \ell}{2}, \qquad c\,dt_r = \frac{P_A + P_B - \ell}{2} . \tag{1.7}
```

Let the road be 10 km long and the measurements 304 km and 302 km, which is much more than the length of the road.
Then $x = (304 - 302 + 10)/2 = 6$ km, and the clock error is $(304 + 302 - 10)/2 = 298$ km, or
$298/299\thinspace 792 = 0.994$ milliseconds. The position is right although each measurement was wrong by 298 km. The
clock was even set to the correct time on the way: every GNSS receiver is also a precise clock.

Now put both transmitters at the same end, A at 0 and B at $-5$ km. Then $P_A = x + c\thinspace dt_r$ and $P_B = x + 5 + c\thinspace dt_r$. The
difference is always 5 km, wherever we are. The two equations say the same thing, and the position cannot be separated from the
clock. **The number of satellites is not all that counts; they must also be in different directions.** This has a consequence for every
GNSS user: satellites are visible only *above* us, never below, because the Earth is in the way. An error of the height and an error
of the clock therefore look similar, and the height is determined less well than the horizontal position, typically by a factor of two or three.

### The picture in the plane

In the plane we have three unknowns ($x$, $y$ and the clock) and need three transmitters. The receiver draws three circles, and
all are too large by the same amount. They do not pass through one common point. Now reduce all three radii
by the same length and look for the length that makes them meet: this is the clock error, and the point where they meet is the position.

![Left: three circles that are all too large by the same amount do not meet in one point. Right: after the common amount is subtracted they do](figures/ch01-clock.svg)

*The numbers are those of section 1.5; 1, 2 and 3 mark parts of the circles around the three transmitters. Left: the pseudoranges as measured; the circles enclose a triangle. Right: all three radii reduced by
the same 3 km, which corresponds to a clock error of 10 microseconds. Only with this value the circles meet in one point.*

## 1.5 The complete solution of a small example

### The equations are not linear

We now solve the example of the figure completely. The method is the one that real receivers and all programs use ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 2);
in reality there are only more satellites and one more dimension.

Three transmitters stand at known places (coordinates in kilometres), and we measure three pseudoranges:

| transmitter | $X^s$ | $Y^s$ | pseudorange $P^s$ |
|---|---:|---:|---:|
| 1 | $-15$ | 20 | 27.042 |
| 2 | 0 | 20 | 20.117 |
| 3 | 16 | 12 | 19.643 |

The transmitter clocks are correct, $dt^s = 0$. The unknowns are $x$, $y$ and $q$, where we abbreviate the clock error in kilometres as
$q = c\thinspace dt_r$. The equations are

```math
P^s = \sqrt{(X^s-x)^2 + (Y^s-y)^2} + q, \qquad s = 1, 2, 3. \tag{1.8}
```

The square root makes them nonlinear, and they cannot be solved for $x$ directly.

The way out is an idea of Isaac Newton. Start with a guess, even a bad one. Near the guess, replace the curved
functions by straight ones, whose equations we can solve. The solution is not exact, but better than the
guess. Take it as the new guess and repeat.

### The straight function next to the guess

How does the distance $\rho = \sqrt{(X^s-x)^2 + (Y^s-y)^2}$ change when we move the receiver by a small amount $\Delta x$ to the
east? The derivative tells us. By the chain rule ([appendix A](appendix-a-mathematics.md)),

```math
\begin{aligned}
\frac{\partial \rho}{\partial x} &= \frac{1}{2\rho}\cdot 2\,(X^s-x)\cdot(-1) = -\frac{X^s-x}{\rho} = -u_x ,\\
\frac{\partial \rho}{\partial y} &= -\frac{Y^s-y}{\rho} = -u_y .
\end{aligned} \tag{1.9}
```

$\mathbf u = (u_x, u_y)$ is the vector of length one that points from the receiver to the transmitter. The formula agrees with
intuition. If we move one metre straight towards the transmitter, the distance shrinks by one metre. If we move at right angles to it, the distance
does not change at first.

With the guess $(x_0, y_0, q_0)$, the distance $\rho_0$ computed from it, and the small corrections $\Delta x, \Delta y, \Delta q$, the pseudorange is nearly

```math
P \approx \rho_0 + q_0 - u_x\,\Delta x - u_y\,\Delta y + \Delta q . \tag{1.10}
```

Everything known goes to the left side. What we observed minus what we should have observed at the place of our guess is

```math
\Delta P = P - (\rho_0 + q_0) = -u_x\,\Delta x - u_y\,\Delta y + \Delta q . \tag{1.11}
```

This is a linear equation for the corrections, one for each transmitter.

### The first step by hand

We guess that we are at the origin with a perfect clock: $x_0 = y_0 = q_0 = 0$. The distances to the transmitters are
then

```math
\sqrt{15^2+20^2} = 25, \qquad 20, \qquad \sqrt{16^2+12^2} = 20,
```

and the unit vectors are $(-15/25, 20/25) = (-0.6, 0.8)$, then $(0, 1)$ and $(0.8, 0.6)$. Observed minus computed is $27.042 - 25 = 2.042$,
$0.117$ and $-0.357$. Equation (1.11) becomes

```math
\begin{aligned}
 0.6\,\Delta x - 0.8\,\Delta y + \Delta q &= \phantom{-}2.042 &&(\text{I})\\
 -1.0\,\Delta y + \Delta q &= \phantom{-}0.117 &&(\text{II})\\
 -0.8\,\Delta x - 0.6\,\Delta y + \Delta q &= -0.357 &&(\text{III})
\end{aligned} \tag{1.12}
```

As before, a difference removes the clock:

```math
\begin{aligned}
\text{I} - \text{II}: \quad & \phantom{-}0.6\,\Delta x + 0.2\,\Delta y = 1.925\\
\text{III} - \text{II}: \quad & -0.8\,\Delta x + 0.4\,\Delta y = -0.474
\end{aligned}
```

Twice the first minus the second gives $2.0 \Delta x = 4.324$, so $\Delta x = 2.162$. Then
$\Delta y = (1.925 - 0.6\cdot 2.162)/0.2 = 3.139$, and from (II) $\Delta q = 0.117 + 3.139 = 3.256$. The new guess is
$(2.162, 3.139)$ with a clock error of 3.256 km.

### The next steps

Now we repeat the calculation from the new guess, with new distances and new unit vectors. Python does it for us. The matrix `A` holds the
coefficients of (1.11), one row for each transmitter.

```python
transmitters = np.array([[-15.0, 20.0], [0.0, 20.0], [16.0, 12.0]])
P = np.array([27.042, 20.117, 19.643])

x = np.zeros(3)                                    # guess: x, y, clock error q [km]
print("step      x         y         q     largest misfit")
for step in range(4):
    d = transmitters - x[:2]                       # vectors from the receiver to the transmitters
    rho = np.linalg.norm(d, axis=1)
    dP = P - (rho + x[2])                          # observed minus computed
    print(f"{step:3d} {x[0]:10.6f} {x[1]:9.6f} {x[2]:9.6f}    {np.abs(dP).max():.1e} km")
    A = np.column_stack([-d / rho[:, None], np.ones(3)])
    x = x + np.linalg.solve(A, dP)
```

```text
step      x         y         q     largest misfit
  0   0.000000  0.000000  0.000000    2.0e+00 km
  1   2.162000  3.139000  3.256000    2.7e-01 km
  2   2.001035  3.000058  3.000613    9.3e-04 km
  3   2.000551  3.001003  3.000689    3.4e-08 km
```

After three steps the misfit is below a tenth of a millimetre. The solution is the point $(2, 3)$ with $q = 3$ km, up to
the rounding of the pseudoranges to whole metres. The clock error is $3\ \text{km}/c = 10$ microseconds.

The last column shows the largest difference between observed and computed. This misfit does not shrink by a constant factor. It shrinks faster and faster, because the
error after a step is proportional to the *square* of the error before it. [Appendix A](appendix-a-mathematics.md) shows why.

### More equations than unknowns

Real measurements contain errors, and usually there are more satellites than necessary, today often 30 or more. Then no point
fits all equations exactly. We take the point that fits best, in the sense that the sum of the squares of the misfits is as
small as possible. This is the method of **least squares**, the subject of [chapter 4](04-least-squares.md). In the program only one line
changes: `solve`, which needs as many equations as unknowns, is replaced by the solution of the normal equations

```math
(\mathbf A^\top \mathbf A)\,\Delta\mathbf x = \mathbf A^\top \Delta\mathbf P . \tag{1.13}
```

Here is the whole thing in three dimensions with six satellites. The receiver starts from the worst possible guess, the
centre of the Earth, its clock is wrong by one millisecond, and every pseudorange has a random error with a standard deviation
of 1 m.

```python
rng = np.random.default_rng(1)
sats = 1e3 * np.array([[15600.0, 7540.0, 20140.0], [18760.0, 2750.0, 18610.0],
                       [17610.0, 14630.0, 13480.0], [21130.0, -13950.0, 8110.0],
                       [2170.0, 20590.0, 16640.0], [-3580.0, -12210.0, 23310.0]])
truth = np.array([4075580.0, 931854.0, 4801568.0])
c = 299792458.0
P = np.linalg.norm(sats - truth, axis=1) + c * 1e-3 + rng.normal(0.0, 1.0, 6)

x = np.zeros(4)
print("step   moved by [m]   distance from the truth [m]")
for step in range(7):
    d = sats - x[:3]
    rho = np.linalg.norm(d, axis=1)
    A = np.column_stack([-d / rho[:, None], np.ones(6)])
    dx = np.linalg.solve(A.T @ A, A.T @ (P - rho - x[3]))
    x = x + dx
    print(f"{step + 1:3d} {np.linalg.norm(dx[:3]):14.4f} {np.linalg.norm(x[:3] - truth):17.4f}")
print(f"clock error {x[3] / c * 1e3:.9f} ms")
```

```text
step   moved by [m]   distance from the truth [m]
  1   7829518.4828      1465763.1028
  2   1399726.1588        66392.8629
  3     66256.8590          136.1770
  4       137.8178            2.1572
  5         0.0006            2.1577
  6         0.0000            2.1577
  7         0.0000            2.1577
clock error 0.999997260 ms
```

Five steps lead from the centre of the Earth to the position. The remaining error of a few metres does not come from the
method. It comes from the errors of the pseudoranges, and more steps do not reduce it.

The calculation above *is* satellite navigation. Everything that follows in this book is about making the
pseudorange (1.5) more complete and the measurement more precise.

## 1.6 Good and bad geometry

The same measuring error can lead to a small or to a large error of the position. It depends on the directions of the
satellites. In the plane this can be seen and calculated.

Take two transmitters, seen from the receiver in the directions $\mathbf u_1$ and $\mathbf u_2$ with the angle $\gamma$ between them, and a perfect
clock. According to (1.11), errors $\varepsilon_1$ and $\varepsilon_2$ of the distances move the position by $\Delta\mathbf x$ with

```math
\begin{pmatrix} -\mathbf u_1^\top \\ -\mathbf u_2^\top \end{pmatrix} \Delta\mathbf x = \mathbf A\,\Delta\mathbf x = \begin{pmatrix} \varepsilon_1 \\ \varepsilon_2 \end{pmatrix} .
```

Let both errors have the standard deviation $\sigma$ and be independent of each other. Then the covariance matrix of the position is
$\sigma^2(\mathbf A^\top\mathbf A)^{-1}$ (this is equation (A.37) of [appendix A](appendix-a-mathematics.md) with $\mathbf B=\mathbf A^{-1}$), and the sum of its two diagonal elements is the mean square of the
distance between the calculated and the true position. For a $2\times2$ matrix the trace of the inverse is the trace divided by the determinant. The trace of
$\mathbf A^\top\mathbf A$ is the sum of the squares of all elements of $\mathbf A$, which is 2, because the unit vectors have length one. The
determinant of $\mathbf A$ is $\pm\sin\gamma$, the area of the parallelogram between the unit vectors. The determinant of a product is the product of the determinants, so that of $\mathbf A^\top\mathbf A$ is $\sin^2\gamma$. Together

```math
\sigma_{\text{position}} = \sigma\,\sqrt{\frac{2}{\sin^2\gamma}} = \frac{\sqrt 2}{\lvert\sin\gamma\rvert}\,\sigma . \tag{1.14}
```

At a right angle the factor is 1.4, at 30 degrees 2.8, at 10 degrees 8.1, and if both transmitters are in the same direction it is
infinite. The factor is called *dilution of precision*, DOP ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 11). [Chapter 13](13-single-point-positioning.md) treats it for satellites and with the clock.

![Two pairs of rings; where they cross at a right angle the common area is small, where they cross at a small angle it is long](figures/ch01-geometry.svg)

*Every distance is known only up to an error, so instead of a line we have a ring. The position is somewhere in the area
common to both rings (orange). Left: the directions to the transmitters differ by 90 degrees. Right: by 20 degrees; the rings have the same width, but
the common area is long.*

## 1.7 What makes the distances wrong

Equation (1.5) is too simple. The signal comes through the atmosphere, the satellite is not exactly where we think it
is, the Earth turns while the signal is on its way. Each of these effects is an additional term in the equation, and each has its chapter. The table lists them
with their size, as an effect on the measured distance. The values are common orders of magnitude, not exact limits ([Kouba, 2015][kouba-2015]; [Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapters 6 and 19). A *precise product* is a file with
orbits or clocks that an analysis centre has computed afterwards from the data of a worldwide network of stations ([Johnston et al., 2017][johnston-2017]).

| what | size | treated in |
|---|---|---|
| receiver clock | up to 1 ms, 300 km | always estimated, this chapter and [13](13-single-point-positioning.md) |
| satellite clock, uncorrected | up to 1 ms, 300 km | [2](02-time.md), [7](07-orbits.md) |
| satellite clock, after the correction that the satellite sends | about 1 m | [7](07-orbits.md) |
| satellite clock, precise product | about 2 cm | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| satellite position from the message of the satellite | 1 to 2 m | [7](07-orbits.md) |
| satellite position, precise product | 2 to 3 cm | [7](07-orbits.md) |
| rotation of the Earth during the travel time | up to 40 m | [7](07-orbits.md) |
| relativity: elliptical orbit | up to about 15 m | [2](02-time.md), [7](07-orbits.md) |
| relativity: path in the gravity field | up to 2 cm | [8](08-observation-equations.md) |
| ionosphere (60 to 1000 km high, electrically charged) | 1 to 15 m from above, up to three times more near the horizon | [10](10-ionosphere.md) |
| troposphere (the air we breathe) | 2.3 m from above, some 25 m at 5 degrees elevation | [9](09-troposphere.md) |
| delays in the electronics of satellite and receiver (code biases) | up to 10 m | [8](08-observation-equations.md) |
| antennas: electrical centre is not the mechanical one | up to 15 cm at the receiver, 0.5 to 3 m at the satellite | [11](11-antennas.md) |
| rotation of the antennas about the line of sight (phase wind-up) | up to some decimetres, phase only | [11](11-antennas.md) |
| reflections (multipath) | code: up to metres; phase: up to about 5 cm | [11](11-antennas.md) |
| tides of the solid Earth | up to 30 or 40 cm | [12](12-tides.md) |
| movement of the crust under the changing weight of the ocean tides | some centimetres at the coast | [12](12-tides.md) |
| noise of the receiver | code: some 30 cm; phase: 2 to 3 mm | [6](06-signals.md) |
| unknown number of whole waves (ambiguity) | phase only, multiples of about 20 cm | [8](08-observation-equations.md), [17](17-integer-ambiguities.md) |

The last two rows need a word of explanation, because they are the key to high accuracy. A receiver makes two kinds of measurements. The
**code** observation is the pseudorange as we have described it: unambiguous, but with a noise of decimetres. The **phase** observation
follows the wave that carries the signal. The wave is about 19 cm long, and the receiver can measure its phase to a hundredth of a cycle, which is 2 mm. But all waves look the same.
The receiver sees at which point of a wave it is, not which wave it is. The phase is a very precise
ruler on which the numbers have been rubbed off: the millimetre marks are there, the whole metres are missing. The missing number is a whole number, an integer, the
**ambiguity**. A large part of this book deals with finding these integers.

## 1.8 What the methods do about it

There are only four ways to deal with an error term.

1. **Model it.** Calculate the term from physics or tables and subtract it. The tides of the solid Earth are an example: they
   follow from the positions of the Moon and the Sun.
2. **Estimate it.** Treat it as an unknown and determine it together with the position. This is what we did with the receiver
   clock. It costs observations, and it works only if the term behaves differently from the coordinates.
3. **Eliminate it.** Combine observations so that the term cancels. The delay in the ionosphere depends on the frequency,
   so a suitable combination of two frequencies is free of it.
4. **Let it average out.** This works for noise. It does not work for errors that stay the same.

The positioning methods differ in which way they choose for which term.

**Single point positioning** uses the code, the orbits and clocks that the satellites send themselves, and models for the rest. One receiver and one moment are enough.

**Precise point positioning (PPP)** also uses a single receiver, but code and phase, and orbits and clocks that analysis centres have computed from the data of a worldwide
network of stations ([Zumberge et al., 1997][zumberge-1997]; [Kouba and Héroux, 2001][kouba-heroux-2001]). All other effects of the table must be modelled to the centimetre
or estimated. The ambiguities are estimated too, and this takes time: the satellites have to move across the sky before the
unknowns separate from each other. If the products also contain the phase biases of the satellites, the ambiguities can be fixed to
integers, and the method is called PPP-AR (ambiguity resolution; [Ge et al., 2008][ge-2008]; [Laurichesse et al., 2009][laurichesse-2009]; [Collins et al., 2010][collins-2010]).

**Relative positioning** uses a second receiver at a known place, the *base*. The receiver whose position is wanted is called the *rover*, even if it stands still ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26). Write down equation (1.5) for both receivers $r$ and $b$
and the same satellite, and subtract:

```math
P^s_r - P^s_b = (\rho^s_r - \rho^s_b) + c\,(dt_r - dt_b) . \tag{1.15}
```

The error of the satellite clock is gone, whatever its size. The other terms do not cancel exactly, but both signals have come almost the same way. The delays
in the atmosphere are nearly equal if the receivers are a few kilometres apart. An error of the satellite position
changes both distances by nearly the same amount too; the remaining effect on the position is about the error times the ratio of
the distance between the receivers to the distance to the satellite ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26). With a satellite misplaced by 2 m and receivers 10 km apart this is
$2\ \text{m}\times 10/20\thinspace 000 = 1$ mm. The price is the second receiver, and the coordinates are only as good as those of the base.

**Network RTK** (RTK stands for real-time kinematic, relative positioning of a moving receiver at once) surrounds the user with several reference stations and interpolates the remaining errors between them ([Wübbena et al., 2001][wubbena-2001]; [Landau et al., 2002][landau-2002]), so that the
distance to the next station matters less.

| | single point | PPP | PPP-AR | baseline | network RTK |
|---|---|---|---|---|---|
| receivers needed | 1 | 1 | 1 | 2 | 1 + network |
| observations | code | code + phase | code + phase | code + phase | code + phase |
| satellite clock | message | precise product | precise product with phase biases | cancels | cancels |
| satellite position | message | precise product | precise product | message is sufficient | message is sufficient |
| ionosphere | model or two frequencies | two frequencies or estimated | two frequencies or estimated | cancels or estimated | interpolated |
| troposphere | model | model + estimated | model + estimated | cancels or estimated | interpolated |
| ambiguities | none | estimated as real numbers | integers | integers | integers |
| frame of the result | that of the orbits | that of the orbits | that of the orbits | that of the base | that of the network |
| chapter | [13](13-single-point-positioning.md) | [15](15-precise-point-positioning.md), [16](16-uncombined-ppp.md) | [19](19-ppp-ar.md) | [18](18-baselines.md) | [21](21-network-rtk.md) |

## 1.9 How accurate, and how fast?

The following numbers have been measured with pygnsslab on permanent stations whose coordinates are known to a few millimetres. They are root mean square
errors (RMS) in the directions east, north and up, taken from the README of the software and its study of
single-frequency positioning. They hold for good receivers with a free view of the sky.

| method | data used for one position | east | north | up |
|---|---|---:|---:|---:|
| code of one frequency, ionosphere from a map | one moment | 0.47 m | 0.61 m | 1.50 m |
| PPP with one frequency, not moving | 24 hours | 24 mm | 25 mm | 61 mm |
| PPP, ambiguities real numbers, not moving | 1 hour | 17.8 mm | 7.4 mm | 19.1 mm |
| PPP-AR, not moving | 30 minutes | 4.0 mm | 4.0 mm | 15.3 mm |
| PPP-AR, not moving | 1 hour | 3.4 mm | 3.2 mm | 13.0 mm |
| PPP-AR, not moving | 24 hours | 0.6 mm | 1.0 mm | 5.1 mm |
| baselines of 1.6 m to 9.6 km, ambiguities fixed, a new position at every epoch | one moment | 1.3 to 8.6 mm | 1.8 to 6.4 mm | 3.2 to 18.2 mm |

The rows of PPP with two frequencies are solutions with GPS and Galileo. That of 30 minutes contains the 96 % of the sessions in which the integers could be found.
In the last row "one moment" is not the whole truth: the ambiguities must have been found before. When the stations were processed as if they were moving, starting again from nothing every hour, PPP-AR had its first
position with integer ambiguities after 10 minutes (median, GPS and Galileo; 23 minutes with GPS alone). Network RTK in a network with stations 23 to
136 km apart needed 2.5 to 5.5 minutes depending on the method, with 1.0 cm horizontally and 2 cm in height afterwards, but it was unreliable around midday, when the ionosphere was
too uneven. On short baselines the integers are often known from the first moment.

![RMS errors of static PPP against the length of the session, with float and with integer ambiguities](figures/ch01-accuracy-time.svg)

*Measured with pygnsslab: PPP at eight stations on 2024-04-09, GPS and Galileo, sessions of different length. The horizontal value combines east and
north. Integer ambiguities help most in short sessions and in the horizontal position.*

Three patterns appear in the table, and they return throughout the book. Phase is about a hundred times better than code. The height is worse than a horizontal component, mostly by a factor of two to six, for the
reason of section 1.4 and because of the troposphere. (In one hour with real-valued ambiguities east is nearly as bad; [chapter 15](15-precise-point-positioning.md) explains why.) And time helps: partly because noise averages out, mostly because the satellites
move and give new directions.

Repeated over years, daily positions show the motion of the ground. At twelve stations the velocities from four
years of PPP, one day per month, agreed with those of the analysis centre CODE ([Dach et al., 2026][dach-2026]) to 0.12, 0.24 and 0.61 mm per year (east, north, up; not an independent comparison, because the orbits and clocks were
those of CODE). This is the drift of continents,
measured with the principle of thunder and lightning. [Chapter 24](24-time-series.md) shows how.

## 1.10 From the question to the chapter

| question | chapter |
|---|---|
| Which clock does the timestamp refer to, and what are leap seconds? | [2 Time](02-time.md) |
| My coordinates differ by a metre from the official ones. Why? | [3 Coordinates and reference frames](03-coordinates.md) |
| How do I combine more measurements than necessary, and how accurate is the result? | [4 Least squares](04-least-squares.md) |
| How do I treat something that changes with time? | [5 Filtering and smoothing](05-kalman-filter.md) |
| What are code, phase and Doppler, and what do L1 and E5a mean? | [6 Signals and observations](06-signals.md) |
| Where is the satellite, and what does its clock show? | [7 Where the satellites are](07-orbits.md) |
| Which terms belong in the equation, and what do the combinations of observations do? | [8 Observation equations](08-observation-equations.md) |
| How does the air delay the signal? | [9 Troposphere](09-troposphere.md), [10 Ionosphere](10-ionosphere.md) |
| To which point do the coordinates refer? | [11 Antennas](11-antennas.md) |
| Does the ground move under the receiver? | [12 Tides and loading](12-tides.md), [24 Time series](24-time-series.md) |
| I have one receiver and need metres, or the velocity | [13 Single point positioning](13-single-point-positioning.md) |
| What is a cycle slip, and how is it found? | [14 Data quality](14-data-quality.md) |
| I have one receiver and need centimetres | [15 PPP](15-precise-point-positioning.md), [19 PPP-AR](19-ppp-ar.md) |
| My receiver has only one frequency | [16 Uncombined processing](16-uncombined-ppp.md) |
| How are the integers found, and how sure can I be? | [17 Integer ambiguities](17-integer-ambiguities.md) |
| I have two receivers | [18 Baselines](18-baselines.md) |
| GLONASS behaves differently. Why? | [20 GLONASS](20-glonass.md) |
| I am surrounded by reference stations | [21 Network RTK](21-network-rtk.md) |
| I have measured many baselines and want one set of coordinates | [22 Adjustment of networks](22-network-adjustment.md) |
| Can the receiver measure the weather? | [23 Water vapour and electron content](23-atmosphere-sounding.md) |

## 1.11 Common misunderstandings

* **"The satellites locate me."** They only send. The receiver locates itself.
* **"Four satellites are needed because space has three dimensions and one satellite is a reserve."** The fourth is needed for the clock. A reserve is the fifth: only with it can an error be noticed at all.
* **"GNSS measures angles (triangulation)."** It measures distances. The directions to the satellites follow from the known satellite positions and are used in the calculation, but they are not measured.
* **"The clock error is a nuisance that costs accuracy."** It costs one unknown per epoch. Its size does not matter for the position, as the
  example of the road showed. (Very large errors have an indirect effect, because the satellites move 4 m per millisecond; the time of the measurement must be right to
  better than a microsecond for millimetres. The estimated clock error takes care of that.)
* **Precision is not accuracy.** Repeated positions can agree with each other to a millimetre and all be wrong by a decimetre, for example because
  the antenna was of another type than the program assumed. The scatter does not show such errors.

## Summary

* A distance follows from the travel time of a signal: $\rho = c\tau$. One nanosecond corresponds to 30 cm.
* A measured distance restricts the position to a circle in the plane and to a sphere in space. The position is the solution of a system of equations, one per satellite.
* The receiver measures pseudoranges, which contain the clock errors: $P^s = \rho^s + c\thinspace dt_r - c\thinspace dt^s$, equation (1.5).
* The receiver clock error is the same for all satellites at one moment. It is the fourth unknown, therefore four satellites are needed.
* The equations are solved by linearisation at a guess and repetition. The coefficients are the components of the unit vector to the satellite with a
  negative sign, and 1 for the clock, equation (1.11).
* The geometry multiplies the measuring error; in the plane with two transmitters by $\sqrt2/\lvert\sin\gamma\rvert$. Heights are weaker than horizontal positions because no satellites are visible below us.
* Errors are modelled, estimated, eliminated or averaged. The methods differ in which they choose for which error.
* Code is unambiguous and has a noise of decimetres. Phase has a noise of millimetres and an unknown integer number of waves.

## Exercises

**1.1** You see a flash of lightning and hear the thunder 8 seconds later. How far away was it? Over which distance does a radio signal travel in the same time?

**1.2** A receiver measures travel times with a resolution of 10 nanoseconds. Which error of the distance follows from this? Which resolution is needed for 1 mm?

**1.3** Transmitter A stands at $(0, 0)$, transmitter B at $(21, 0)$. The distances are 10 km to A and 17 km to B (clocks are perfect). Calculate both possible positions. A third transmitter C at
$(0, 20)$ is 13.42 km away. Which position is right?

**1.4** On a road of 20 km with a transmitter at each end (equation 1.6) you measure 157 km and 161 km. Where are you, and how wrong is your clock in microseconds?

**1.5** Continue the hand calculation of section 1.5: calculate the second step from the guess $(2.162, 3.139, 3.256)$. Compare with the output of the program.

**1.6** Show that in equation (1.11) for three transmitters in the plane the position cannot be determined if the ends of the three unit vectors $\mathbf u_1, \mathbf u_2, \mathbf u_3$ lie on one straight
line. Why can this only happen if two of the transmitters are in the same direction? What is the corresponding condition for four satellites in space?

**1.7** (computer) Change the program with six satellites: (a) add $10^{-6}$ s to the clock error; does the position change? (b) add 10 m to only one pseudorange; how large is the position error, and does the sum of the squared
misfits reveal that something is wrong? (c) use only the first four satellites and repeat (b).

**1.8** (computer) Simulate 1000 positions with the six satellites and a noise of 1 m, and calculate the standard deviations of $x$, $y$ and $z$ and of the distance from the centre of the Earth, which is nearly the height. Compare the last one with the
scatter in the two directions perpendicular to it.

Solutions are in [appendix D](appendix-d-solutions.md).

## Where this is used

The calculation of section 1.5 is the function `spp` in `pygnsslab.positioning.spp`: unit vectors with a negative sign, a column of ones for the clock of each constellation, weights, and repetition until
the position moves by less than 0.1 mm. `coords` and `gtime` provide coordinates and times.

The package follows the order of this book:

| part of the package | content | chapters |
|---|---|---|
| `constants`, `gtime`, `coords`, `frames` | constants, time, coordinates, reference frames | 2, 3 |
| `io`, `download` | reading files, fetching data and products | 6, 7 |
| `orbits`, `models` | satellites, atmosphere, antennas, tides | 7 to 12 |
| `preprocess` | cycle slips, clock jumps, quality | 14 |
| `positioning` | the engines: `spp`, `ppp`, `ppp_uc`, `relative`, `network`, `adjustment` | 13, 15 to 22 |
| `atmosphere`, `timeseries` | water vapour, electron content, station motion | 23, 24 |

`pipeline` connects them: it takes a station and a date, downloads observations and products, reads them, and calls the engine. Example: `pipeline.ppp_auto("WTZR", "2024-04-09")`.

## Further reading

* Teunissen and Montenbruck (eds) (2017): handbook that covers all subjects of this book in depth.
* Kaplan and Hegarty (eds) (2017): systems, signals and receivers from the view of an engineer.
* [Zumberge et al. (1997)][zumberge-1997]: the article that introduced precise point positioning.
* [Kouba and Héroux (2001)][kouba-heroux-2001]: PPP with the products of the International GNSS Service, and the corrections that it needs.
* [Johnston et al. (2017)][johnston-2017]: the network of stations and the products on which precise positioning rests.

[collins-2010]: appendix-e-bibliography.md#collins-2010
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[landau-2002]: appendix-e-bibliography.md#landau-2002
[laurichesse-2009]: appendix-e-bibliography.md#laurichesse-2009
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-2001]: appendix-e-bibliography.md#wubbena-2001
[zumberge-1997]: appendix-e-bibliography.md#zumberge-1997
