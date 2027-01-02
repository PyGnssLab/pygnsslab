# 11. Antennas, attitude, wind-up and multipath

We measure distances with an accuracy of millimetres. But between which two points? The antenna of the receiver is half a metre wide, that of the satellite
more than a metre, and the coordinates of the orbit belong to a third point, the centre of mass of the satellite. This chapter follows the
signal at both ends. It explains the calibration of antennas, the orientation of the satellites in space, the rotation that is hidden
in circularly polarised waves, and what happens when the signal arrives on two ways at the same time.

It builds on the coordinate systems of [chapter 3](03-coordinates.md), on the signals of [chapter 6](06-signals.md), and on the observation equations of [chapter 8](08-observation-equations.md).
At several places the influence on the height is estimated with least squares as in [section 9.11](09-troposphere.md).

## 11.1 Three points of a receiver antenna

* The **marker** is the point whose coordinates we want: a bolt in the ground or in a pillar.
* The **antenna reference point** (ARP) is a point of the antenna that can be touched and measured, usually the centre of the lower surface of its mount. The vector from the marker to the ARP is measured with a tape or a level and is written in the
  header of the observation file as *antenna height* (up) and *eccentricities* (east, north).
* The **phase centre** is the point at which the signal is, as it were, received. It lies inside the antenna and can only be determined by a calibration.

An ideal antenna would have a phase centre in the strict sense: its phase would be the same on every sphere around this point. Real antennas do not have such a point. The phase front that belongs to them is dented by some
millimetres. In addition, the position depends on the frequency, because the antenna consists of resonating elements that act differently at different wavelengths.

The way out is a description in two parts ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 17):

* a **phase centre offset** (PCO): a vector $\mathbf a$ from the ARP to a mean phase centre, one for each frequency, given in north, east and up;
* **phase centre variations** (PCV): small corrections $v(z,\alpha)$ for the remaining dependence on the direction, tabulated over the zenith angle and the azimuth.

![Marker, reference point and phase centres](figures/ch11-phase-centre.svg)

*Left: the points of a receiver antenna (the offsets of the two frequencies are drawn too large). Right: phase centre variations of a choke ring antenna from the IGS file, mean over the azimuth.*

The division between PCO and PCV is arbitrary. If one shifts the PCO by a small vector $\mathbf d$, one can compensate it by adding $\mathbf d\cdot\mathbf u$ to the PCV. **Only the sum has a meaning.** Never combine the PCO of one source with the PCV of another. In addition the PCV may contain
any constant, because a constant cannot be distinguished from the clock. By convention $v=0$ at the zenith.

## 11.2 The receiver correction and its sign

Let $\mathbf u$ be the unit vector from the receiver to the satellite, in local coordinates (north, east, up):

```math
\mathbf u = (\cos E\cos\alpha,\ \cos E\sin\alpha,\ \sin E)^\top . \tag{11.1}
```

We compute the distance $\rho$ from the ARP to the satellite. The signal ends at the phase centre, which is displaced by $\mathbf a$. As the satellite is very far away, the way becomes shorter by the projection of $\mathbf a$ onto the direction to the satellite. A phase centre 9 cm above the ARP
shortens the way of a signal from the zenith by 9 cm. Hence

```math
\rho_{\text{phase centre}} = \rho-\mathbf a\cdot\mathbf u+v(z,\alpha) . \tag{11.2}
```

The sign of the PCV is a convention. In the files of the IGS a positive $v$ makes the observed distance longer. The exchange format is called **ANTEX** ([Rothacher and Schmid, 2010][rothacher-schmid-2010]). It contains, for each type of antenna, the PCO in millimetres for every frequency and a table of the PCV, usually every 5° in zenith angle and azimuth; a row marked NOAZI is the
mean over all azimuths. Between the entries one interpolates bilinearly.

The type of the antenna includes its **radome**, the protecting cover. A cover delays the signal like a very dense atmosphere. The same antenna with and without radome differs by up to some centimetres in height.

How are such tables measured? A robot tilts and turns the antenna in the field while it receives the real satellites next to a fixed reference antenna, or the antenna is turned in an echo-free chamber opposite to a transmitter ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 17). The IGS publishes mean values of several specimens of each type ([Schmid et al., 2016][schmid-2016]).

We compute a correction by hand.

```python
import numpy as np
from pygnsslab import io

atx = io.read_antex("tests/data/igs20_sample.atx.gz")
antenna = atx.receiver("TRM29659.00     NONE")                       # a choke ring antenna
elevation, azimuth = np.radians(27.0), np.radians(133.0)
u = np.array([np.cos(elevation) * np.cos(azimuth), np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])

total = {}
for band, code in ((1, "G01"), (2, "G02")):
    offset, table = antenna.freqs[code].pco, antenna.freqs[code].azi  # table: rows every 5 deg azimuth, columns every 5 deg zenith angle
    i, wi = 133 // 5, 133 / 5 - 133 // 5
    j, wj = 63 // 5, 63 / 5 - 63 // 5
    v = (1 - wi) * ((1 - wj) * table[i, j] + wj * table[i, j + 1]) + wi * ((1 - wj) * table[i + 1, j] + wj * table[i + 1, j + 1])
    total[band] = -offset @ u + v
    print(f"L{band}: PCO {np.round(1000 * offset, 2)} mm, -a.u = {-1000 * offset @ u:.2f} mm, PCV {1000 * v:.2f} mm, sum {1000 * total[band]:.2f} mm")
    print(f"    software: PCV {1000 * float(antenna.pcv(code, np.pi / 2 - elevation, azimuth)):.2f} mm")
f1, f2 = 1575.42e6, 1227.60e6
a1, a2 = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
print(f"ionosphere-free: {1000 * (a1 * total[1] + a2 * total[2]):.2f} mm")
```

```text
L1: PCO [ 0.45  1.07 90.51] mm, -a.u = -41.51 mm, PCV -5.95 mm, sum -47.47 mm
    software: PCV -5.95 mm
L2: PCO [  0.22   0.68 117.71] mm, -a.u = -53.75 mm, PCV -3.10 mm, sum -56.85 mm
    software: PCV -3.10 mm
ionosphere-free: -32.96 mm
```

The corrections of the two frequencies are combined like the observations, with the factors 2.546 and $-1.546$. The phase centre of the ionosphere-free combination is not between those of L1 and L2. It lies at 48 mm above the ARP although the two offsets are 91 and 118 mm.

**Why the variations matter although they are small.** Their pattern depends on the elevation, as the columns for height, clock and zenith delay do. An error of this form goes into the coordinates with a magnification. We ask what happens if somebody uses the PCO only and forgets the PCV:

```python
def height_error(correction, mask=7.0, troposphere=True, n=2000):
    """Height error [m] caused by a neglected range effect correction(E), satellites uniform above the mask."""
    s0 = np.sin(np.radians(mask))
    s = s0 + (1 - s0) * (np.arange(n) + 0.5) / n
    columns = [-s, np.ones(n)] + ([1 / np.sqrt(s**2 + 0.0012)] if troposphere else [])   # height, clock, wet delay
    A, W = np.column_stack(columns), s**2
    return np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * correction(np.arcsin(s))))[0]

for name in ("TRM29659.00     NONE", "LEIAR20         NONE"):
    ant = atx.receiver(name)
    pcv = lambda E: a1 * ant.pcv("G01", np.pi / 2 - E) + a2 * ant.pcv("G02", np.pi / 2 - E)
    print(f"{name[:12]}: largest PCV above 7 deg {1000 * np.abs(pcv(np.radians(np.arange(7, 91)))).max():.0f} mm, height error without zenith delay "
          f"{1000 * height_error(pcv, troposphere=False):.0f} mm, with estimated zenith delay {1000 * height_error(pcv):.0f} mm")
```

```text
TRM29659.00 : largest PCV above 7 deg 13 mm, height error without zenith delay -4 mm, with estimated zenith delay -37 mm
LEIAR20     : largest PCV above 7 deg 6 mm, height error without zenith delay -4 mm, with estimated zenith delay -18 mm
```

Neglected variations of about one centimetre become up to four centimetres in height if the zenith delay is estimated. So antenna models are not a matter of the last millimetre. On a short baseline between two antennas of the *same* type, oriented to the north in the same way, the effect cancels. With different types it does not, not even over a distance of one metre.

## 11.3 Satellite antennas

The orbits of the analysis centres describe the motion of the **centre of mass**, because this is the point to which the laws of motion apply. The antenna is one to three metres away from it. The offset vector is given in a coordinate system that is fixed to the body of the satellite ([Rothacher and Schmid, 2010][rothacher-schmid-2010]; [Montenbruck et al., 2015][montenbruck-2015]): $z$ is the axis of the antenna and points to the Earth, $y$ is the axis around which the solar panels turn, $x$ completes the
right-handed system. How this system is oriented in space is the subject of the next section. With its unit vectors $\mathbf e_x$, $\mathbf e_y$, $\mathbf e_z$ and the offset $(a_x,a_y,a_z)$ the phase centre is at

```math
\mathbf r^s_{\text{PC}} = \mathbf r^s+a_x\mathbf e_x+a_y\mathbf e_y+a_z\mathbf e_z = \mathbf r^s+\mathbf a^s . \tag{11.3}
```

A displacement of the satellite along $\mathbf u$, away from the receiver, makes the distance longer. Therefore the sign is now positive:

```math
\rho_{\text{phase centre}} = \rho+\mathbf a^s\cdot\mathbf u+v^s(\eta) . \tag{11.4}
```

The variations depend on the **nadir angle** $\eta$, the angle at the satellite between the direction to the centre of the Earth and the direction to the receiver. The law of sines in the triangle Earth centre, receiver, satellite gives

```math
\sin\eta = \frac{R}{r^s}\cos E . \tag{11.5}
```

For GPS with $r^s=26\ 560$ km the largest value is 13.9°. All receivers on the Earth are seen inside a narrow cone.

**A z-offset is almost a clock error.** The offset is nearly parallel to the line of sight: $\mathbf a^s\cdot\mathbf u\approx-a_z\cos\eta$, and $\cos\eta$ lies between 1 and 0.971. So an error $\delta a_z$ is seen by all receivers as almost the same change of the distance, which is what an error of the satellite clock does as well. What remains, up to 3 % of $\delta a_z$, depends on the elevation and goes into the height:

```python
eta = lambda E: np.arcsin(6371 / 26560 * np.cos(E))
effect = height_error(lambda E: -1.0 * np.cos(eta(E)))
print(f"z offset of all satellites wrong by 1 m: height changes by {1000 * effect:.0f} mm")
```

```text
z offset of all satellites wrong by 1 m: height changes by 49 mm
```

A common error of 1 m in all satellites changes all heights by 5 cm, that is the scale of the whole network by about 8 parts in $10^9$ ([Zhu et al., 2003][zhu-2003]). The satellite offsets are therefore not measured by single users. They are estimated from global networks, together with a reference frame that fixes the scale.

**Orbits, clocks and antenna file belong together.** The analysis centre has estimated its satellite clocks with a certain set of offsets. If the user takes other values, the difference $\delta a_z$ appears in his observations. For a float solution this is not serious: a constant goes into the ambiguity. But an ambiguity that is to be fixed to an integer must not contain foreign constants. An example from practice: the offsets of the GPS satellite G28 were revised after
April 2024.

```python
old = io.read_antex("tests/data/igs20_2309_satellites_sample.atx.gz")
day = np.datetime64("2024-04-09")
change = [atx.satellite("G28", day).pco(code)[2] - old.satellite("G28", day).pco(code)[2] for code in ("G01", "G02")]
total_change = a1 * change[0] + a2 * change[1]
narrow_lane = 299792458 / (f1 + f2)
print(f"change of the z offset: L1 {1000 * change[0]:.1f} mm, L2 {1000 * change[1]:.1f} mm, ionosphere-free {1000 * total_change:.0f} mm = {total_change / narrow_lane:.2f} narrow-lane cycles")
```

```text
change of the z offset: L1 16.0 mm, L2 8.9 mm, ionosphere-free 27 mm = 0.25 narrow-lane cycles
```

A quarter of a cycle is enough to make the ambiguities of this satellite useless ([chapter 19](19-ppp-ar.md)). So one uses the version of the antenna file that was valid when the products were computed, at least for the satellites ([Kouba, 2015][kouba-2015], section 5.3.3).

## 11.4 How a satellite orients itself: yaw steering

A navigation satellite has two duties. Its antenna must point to the Earth, and its solar panels must point to the Sun. The panels can turn about one axis only, the $y$-axis. Both together determine the orientation completely.

1. The antenna looks at the centre of the Earth:

   ```math
   \mathbf e_z = -\frac{\mathbf r^s}{\lVert\mathbf r^s\rVert} . \tag{11.6}
   ```
2. The panels can be turned to face the Sun squarely only if their axis is perpendicular to the direction $\mathbf e_\odot$ from the satellite to the Sun. The $y$-axis is also perpendicular to $\mathbf e_z$. A vector that is perpendicular to two others is their cross product:

   ```math
   \mathbf e_y = \frac{\mathbf e_z\times\mathbf e_\odot}{\lVert\mathbf e_z\times\mathbf e_\odot\rVert} . \tag{11.7}
   ```
3. The third axis completes the system: $\mathbf e_x=\mathbf e_y\times\mathbf e_z$. It lies in the plane of Earth, satellite and Sun and points to the side of the Sun.

The satellite has to turn around its $z$-axis all the time to keep this orientation. This is called **yaw steering** ([Bar-Sever, 1996][bar-sever-1996]; [Montenbruck et al., 2015][montenbruck-2015]). To see how much it turns, we use two angles. The **beta angle** $\beta$ is the elevation of the Sun above the plane of the orbit. The angle $\mu$ is the position of the satellite in its orbit, counted from *orbit midnight*, the point farthest from the Sun. $\mu=180^\circ$ is *orbit noon*.

Let $\mathbf t$ be the direction of the motion, $\mathbf h$ the normal of the orbit and $\hat{\mathbf r}$ the radial direction. We want the components of the Sun direction along these axes. The Sun is so far away that its direction from the satellite equals that from the Earth. Its part in the orbital plane has the length $\cos\beta$ and points from the Earth to orbit noon, i.e. against $\hat{\mathbf r}$ at midnight. When the satellite has moved by $\mu$:

```math
\mathbf e_\odot\cdot\hat{\mathbf r} = -\cos\beta\cos\mu,\qquad \mathbf e_\odot\cdot\mathbf t=\cos\beta\sin\mu,\qquad \mathbf e_\odot\cdot\mathbf h=\sin\beta .
```

The $x$-axis is the part of $\mathbf e_\odot$ that is perpendicular to $\mathbf e_z=-\hat{\mathbf r}$, so it has the direction $\cos\beta\sin\mu \mathbf t+\sin\beta \mathbf h$. The **yaw angle** $\psi$ is the angle from $\mathbf t$ to $\mathbf e_x$, counted as a right-handed rotation about $\mathbf e_z$. In this sense the second axis is $\mathbf e_z\times\mathbf t=-\mathbf h$, hence

```math
\psi = \mathrm{atan2}(-\tan\beta,\ \sin\mu) . \tag{11.8}
```

```python
unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)

def attitude(sat, sun):
    ez = -unit(sat)
    ey = unit(np.cross(ez, unit(sun - sat)))
    return np.cross(ey, ez), ey, ez

from pygnsslab.models.satellite import nominal_attitude

beta = np.radians(20.0)
sun = 1.496e11 * np.array([-np.cos(beta), 0, np.sin(beta)])           # orbit in the x-y plane, midnight at +x
mu = np.radians([10.0, 60.0, 150.0, 200.0, 300.0])
sat = 26560e3 * np.stack([np.cos(mu), np.sin(mu), 0 * mu], axis=1)
ex, ey, ez = attitude(sat, sun)
along = np.stack([-np.sin(mu), np.cos(mu), 0 * mu], axis=1)
psi = np.degrees(np.arctan2(np.sum(ex * np.cross(ez, along), axis=1), np.sum(ex * along, axis=1)))
print("from the axes ", np.round(psi, 2))
print("formula (11.8)", np.round(np.degrees(np.arctan2(-np.tan(beta), np.sin(mu))), 2))
print("same axes as pygnsslab:", all(np.allclose(a, b, atol=1e-12) for a, b in zip((ex, ey, ez), nominal_attitude(sat, sun))))
```

```text
from the axes  [ -64.49  -22.8   -36.05 -133.22 -157.2 ]
formula (11.8) [ -64.49  -22.8   -36.05 -133.22 -157.2 ]
same axes as pygnsslab: True
```

## 11.5 Noon turns, midnight turns, eclipses

With a large $\beta$ the yaw angle swings gently. If $\beta$ is small, it stays near 0° or 180° for a long time, and changes by nearly 180° close to noon and to midnight. The speed follows from the derivative of (11.8) with respect to time:

```math
\dot\psi = \dot\mu\,\frac{\tan\beta\cos\mu}{\sin^2\mu+\tan^2\beta},\qquad \lvert\dot\psi\rvert_{\max} = \frac{\dot\mu}{\lvert\tan\beta\rvert}\ \text{at noon and midnight.} \tag{11.9}
```

![Orientation of the satellite along its orbit and yaw angle](figures/ch11-yaw.svg)

*Left: orbit seen from above, with the $x$-axis (orange), the $z$-axis (black) and the panels (blue) for a small positive beta angle. At noon and midnight the $x$-axis points out of the page; it has to change from one side to the other. The shadow of the Earth is grey. Right: yaw angle (11.8) for three beta angles.*

A GPS satellite moves with $\dot\mu=0.0084$°/s. For $\beta=1^\circ$ it would have to turn with 0.48°/s. The reaction wheels manage only some 0.1 to 0.2°/s, depending on the type ([Kouba, 2009][kouba-2009]). So for $\lvert\beta\rvert$ below some degrees the satellite lags behind during the **noon turn** and the **midnight turn**, for minutes up to half an hour, and its real orientation differs from (11.8) by up to 180°.

At midnight there is another problem. The satellite may be in the shadow of the Earth. It is, if the angle between its direction and the direction opposite to the Sun is smaller than the angular radius of the Earth, $\arcsin(6378/26560)=13.9^\circ$:

```math
\cos\beta\cos\mu > \cos13.9^\circ \quad(\text{cylindrical shadow}). \tag{11.10}
```

This occurs only when $\lvert\beta\rvert<13.9^\circ$, in two *eclipse seasons* of several weeks per year, and it lasts up to 55 minutes. In the dark the Sun sensors see nothing, and the satellite follows some internal programme that depends on its type. [Bar-Sever (1996)][bar-sever-1996] and [Kouba (2009)][kouba-2009] developed models for the GPS types; ([Montenbruck et al., 2015][montenbruck-2015]) give an overview for all systems.

Some satellites avoid the fast turns altogether. In **orbit-normal mode** the $y$-axis stays perpendicular to the plane of the orbit, i.e. $\psi=0$. BeiDou-2 and early QZSS satellites change to it when $\lvert\beta\rvert$ gets small, geostationary satellites use it always ([Montenbruck et al., 2015][montenbruck-2015]). The panels are then not perfectly illuminated.

What does a wrong yaw angle do? A horizontal offset of 0.4 m, as Block IIF satellites have ([Montenbruck et al., 2015][montenbruck-2015]), turns with the satellite. Seen under the nadir angle of up to 14°, it changes the distance by up to 0.4 m $\times\sin14^\circ$ = 10 cm. And the phase wind-up changes by the whole angle, as we will see in section 11.7.

## 11.6 Attitude files and quaternions

The safest way is to use the orientation that the analysis centre itself has used. It is published in **ORBEX** files ([Loyer et al., 2021][loyer-2021]), for every satellite every 30 seconds, as four numbers: a **quaternion**.

A rotation in space has three degrees of freedom. Three angles describe it, but for certain directions they become undefined, as the longitude does at the pole. A rotation matrix has no such places but nine elements. A quaternion is the compromise. Every rotation can be performed as a single turn by an angle $\theta$ about a fixed axis with the unit vector $\mathbf n$ (Euler's theorem). One writes

```math
\mathbf q = (q_0,q_1,q_2,q_3) = \left(\cos\tfrac\theta2,\ n_1\sin\tfrac\theta2,\ n_2\sin\tfrac\theta2,\ n_3\sin\tfrac\theta2\right),\qquad q_0^2+q_1^2+q_2^2+q_3^2=1 . \tag{11.11}
```

With this choice the matrix contains no trigonometric functions. We start from the formula of Rodrigues for the rotation of a vector $\mathbf v$ about $\mathbf n$, which one reads off from a drawing: the part along $\mathbf n$ stays, the part perpendicular to it turns.

```math
\mathbf v' = \cos\theta\,\mathbf v+\sin\theta\,(\mathbf n\times\mathbf v)+(1-\cos\theta)\,\mathbf n\,(\mathbf n\cdot\mathbf v) .
```

Let $\mathbf p=(q_1,q_2,q_3)=\mathbf n\sin\frac\theta2$. The formulas for the half angle give $\cos\theta=q_0^2-\mathbf p\cdot\mathbf p$, $\sin\theta \mathbf n=2q_0 \mathbf p$ and $(1-\cos\theta) \mathbf n (\mathbf n\cdot\mathbf v)=2\mathbf p (\mathbf p\cdot\mathbf v)$. This is why
half the angle appears. Everything is now quadratic in the four numbers, $\mathbf v'=(q_0^2-\mathbf p\cdot\mathbf p) \mathbf v+2q_0 \mathbf p\times\mathbf v+2\mathbf p (\mathbf p\cdot\mathbf v)$, and in components $\mathbf v'=\mathbf M\mathbf v$ with

```math
\mathbf M(\mathbf q) = \begin{pmatrix}
q_0^2+q_1^2-q_2^2-q_3^2 & 2(q_1q_2-q_0q_3) & 2(q_1q_3+q_0q_2)\\
2(q_1q_2+q_0q_3) & q_0^2-q_1^2+q_2^2-q_3^2 & 2(q_2q_3-q_0q_1)\\
2(q_1q_3-q_0q_2) & 2(q_2q_3+q_0q_1) & q_0^2-q_1^2-q_2^2+q_3^2
\end{pmatrix} . \tag{11.12}
```

It rotates a vector by $\theta$ about $\mathbf n$. Two properties are important in practice.

* **$\mathbf q$ and $-\mathbf q$ are the same rotation**, because all terms are quadratic. Two successive epochs of a file may have opposite signs. Before interpolating between them one has to compare the signs: if the scalar product $\mathbf q_a\cdot\mathbf q_b$ is negative, reverse one of them. Then a linear interpolation followed by a normalisation to the length 1 is good enough for intervals of 30 s.
* **The direction of the rotation is a matter of convention.** The quaternion of an ORBEX file describes the transition from the Earth-fixed system to the system of the satellite. Vectors are transformed into the satellite system with $\mathbf M(\mathbf q)$, and back with its transpose:

  ```math
  \mathbf v_{\text{body}} = \mathbf M(\mathbf q)\,\mathbf v_{\text{ECEF}},\qquad \mathbf v_{\text{ECEF}} = \mathbf M(\mathbf q)^\top\mathbf v_{\text{body}} . \tag{11.13}
  ```

  The columns of $\mathbf M^\top$, i.e. the rows of $\mathbf M$, are the axes $\mathbf e_x$, $\mathbf e_y$, $\mathbf e_z$ in the Earth-fixed system.

There is a simple test for the right convention and the right reference system: $\mathbf e_z$ must point to the centre of the Earth.

```python
from pygnsslab.orbits.sunmoon import sun_moon_ecef

att = io.read_orbex("tests/data/COD0OPSFIN_20241000000_ATT_sample.OBX.gz")
orbit = io.read_sp3("tests/data/COD0OPSFIN_20241000000_ORB_sample.SP3.gz")

def rotation(q):
    q0, q1, q2, q3 = q
    return np.array([[q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
                     [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
                     [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]])

t = np.datetime64("2024-04-09T00:05:00")
r = orbit.pos[np.flatnonzero(orbit.epochs == t)[0]]
sun_now = sun_moon_ecef(t)[0]
for sat in ("G05", "G06"):
    q = att.quaternions([sat], t)[0]
    ex, ey, ez = rotation(q)                                          # rows: body axes in the Earth-fixed frame
    p = r[list(orbit.sats).index(sat)]
    nx, ny, nz = attitude(p[None, :], sun_now)
    midnight = np.degrees(np.arccos(-unit(p) @ unit(sun_now)))
    yaw = np.degrees(np.arctan2(ex @ ny[0], ex @ nx[0]))
    print(f"{sat}: q = {np.round(q, 4)}, angle(z, Earth) {np.degrees(np.arccos(min(1, ez @ nz[0]))):.3f} deg, "
          f"yaw minus nominal {yaw:5.2f} deg, {midnight:.0f} deg from the anti-solar direction")
```

```text
G05: q = [0.0887 0.0182 0.948  0.3051], angle(z, Earth) 0.000 deg, yaw minus nominal -0.00 deg, 87 deg from the anti-solar direction
G06: q = [ 0.4503 -0.4403  0.4891  0.6034], angle(z, Earth) 0.000 deg, yaw minus nominal -5.92 deg, 10 deg from the anti-solar direction
```

G05 is in sunlight and follows the nominal law. G06 is in the shadow of the Earth (less than 13.9° from the direction opposite to the Sun), and its orientation differs by 6° from the nominal one.

## 11.7 Phase wind-up

Take a receiver and turn its antenna slowly about the vertical axis, without moving it. The phases of all satellites change, by exactly one cycle per turn. This is the **phase wind-up**. It exists because the signal is circularly polarised: the electric field at the antenna turns once per period, and the phase is nothing but the angle of this rotation relative to the antenna. If the antenna turns with the field, it sees the field turn more slowly.

The satellite turns too, by yaw steering and because it moves around the Earth. So wind-up occurs without anyone touching the receiver.

### The geometry

A circularly polarised antenna can be modelled as two **crossed dipoles** along $x$ and $y$, fed with the same signal but with a delay of a quarter of a period in $y$. We want the phase that such a receiver measures when the transmitter is of the same kind and both are oriented arbitrarily ([Wu et al., 1993][wu-1993]).

Let $\mathbf k$ be the unit vector from the satellite to the receiver. Only the components perpendicular to $\mathbf k$ propagate. In the plane perpendicular to $\mathbf k$ we represent vectors by complex numbers, where a multiplication by $i$ is a rotation by 90° about $\mathbf k$, i.e. $i \mathbf v \widehat= \mathbf k\times\mathbf v$. Let $X'$ and $Y'$ be the projections of the axes of the satellite, $X$ and $Y$ those of the receiver.

The transmitter radiates the electric field (in this section written $E$) $E(t)=X'\cos\theta+Y'\sin\theta$ with $\theta=\omega t$ plus a constant. With $\cos\theta=\frac12(e^{i\theta}+e^{-i\theta})$ and $\sin\theta=\frac1{2i}(e^{i\theta}-e^{-i\theta})$ we get

```math
E = \tfrac12\underbrace{(X'-iY')}_{D'}\,e^{i\theta}+\tfrac12(X'+iY')\,e^{-i\theta} .
```

The first part rotates in the positive sense about $\mathbf k$; this is the right-hand circular wave. For a satellite whose antenna points exactly at the receiver we have $Y'=iX'$ and therefore $D'=2X'$, and the second part vanishes. For other directions a weak left-hand part exists, which receivers suppress and which we leave out. ($D'$ is the *effective dipole* of the satellite.)

The receiver has its $z$-axis up, against $\mathbf k$. A field that rotates in the positive sense about $\mathbf k$ passes first the $x$-axis and a quarter of a period later the *negative* $y$-axis. The electronics delay the voltage of the $y$-dipole by a quarter period so that both add up. A dipole with the projection $X$ sees the voltage $\mathrm{Re}(\overline XE)$, where the bar is the conjugate complex number. A delay by a quarter of a period is a multiplication of $e^{i\theta}$ by $-i$. The sum is

```math
V = \mathrm{Re}\left[\tfrac12\left(\overline X-i\,\overline Y\right)D'e^{i\theta}\right] = \mathrm{Re}\left[\tfrac12\,\overline{D}\,D'\,e^{i\theta}\right],\qquad D=X+iY . \tag{11.14}
```

So the received signal has the additional phase $\arg(\overline DD')$, which is minus the angle from $D'$ to $D$. The phase observation of a receiver is defined so that it grows with the distance, that is, when the received signal lags behind. It therefore grows by the angle from $D'$ to $D$.

Back to vectors. The projection of $\mathbf e_x$ is $\mathbf e_x-\mathbf k(\mathbf k\cdot\mathbf e_x)$, and $iY$ becomes $\mathbf k\times\mathbf e_y$:

```math
\begin{aligned}
\mathbf D^s &= \mathbf e^s_x-\mathbf k\,(\mathbf k\cdot\mathbf e^s_x)-\mathbf k\times\mathbf e^s_y ,\\
\mathbf D_r &= \mathbf e_{x,r}-\mathbf k\,(\mathbf k\cdot\mathbf e_{x,r})+\mathbf k\times\mathbf e_{y,r} .
\end{aligned} \tag{11.15}
```

The wind-up in cycles is the angle between the two, with the sign of the rotation about $\mathbf k$:

```math
\omega = \mathrm{sign}\bigl(\mathbf k\cdot(\mathbf D^s\times\mathbf D_r)\bigr)\,\frac1{2\pi}\arccos\frac{\mathbf D^s\cdot\mathbf D_r}{\lVert\mathbf D^s\rVert\,\lVert\mathbf D_r\rVert} . \tag{11.16}
```

(In this formula $\omega$ is the wind-up, not a frequency.) For a fixed receiver, $\mathbf e_{x,r}$ points to the north and $\mathbf e_{y,r}$ to the west by convention. Any other choice changes all satellites by the same angle.

The arccos gives values between $-\frac12$ and $+\frac12$. The real rotation goes on without limits, so one adds the integer that makes the value closest to that of the previous epoch:

```math
\omega_k \leftarrow \omega_k+\mathrm{round}(\omega_{k-1}-\omega_k) . \tag{11.17}
```

The absolute integer is unknown. It disappears in the ambiguity.

### Its effect

The phase on each frequency changes by the same number of *cycles*, $L_j\to L_j+\lambda_j\omega$. In metres this is different on each frequency. The code does not change at all. For the combinations this means:

| combination | effect of one cycle of wind-up |
|---|---|
| L1, L2 | 19.0 cm, 24.4 cm |
| ionosphere-free, $c/(f_1+f_2)$ | 10.7 cm |
| wide lane $\phi_1-\phi_2$, Melbourne-Wübbena | 0 |
| geometry-free $L_1-L_2$ | −5.4 cm |

The second line follows from (10.9): $\dfrac{f_1^2\lambda_1-f_2^2\lambda_2}{f_1^2-f_2^2}=c \dfrac{f_1-f_2}{f_1^2-f_2^2}=\dfrac{c}{f_1+f_2}$.

A turn of the *receiver* antenna is the same for all satellites and is absorbed by the clock of the phase. A rotating car, however, then has a phase clock and a code clock that drift apart by 10.7 cm per turn. Turns of the *satellite* are different for each one and must be corrected. On short baselines two receivers see the satellite under the same angle, and the effect cancels.

We compute a pass.

```python
w_earth, n_orbit = 7.2921151467e-5, 2 * np.pi / 43082.0
inclination, node, lat, lon0 = np.radians([55.0, 20.0, 47.0, 60.0])
sun = 1.496e11 * unit(np.array([0.955, 0.296, 0.100]))
t = np.arange(0, 43200, 300.0)

arg = n_orbit * t                                                     # satellite on a circle, inertial frame
sat = 26560e3 * (np.cos(arg)[:, None] * np.array([np.cos(node), np.sin(node), 0])
                 + np.sin(arg)[:, None] * np.array([-np.cos(inclination) * np.sin(node), np.cos(inclination) * np.cos(node), np.sin(inclination)]))
lon = lon0 + w_earth * t                                              # the receiver turns with the Earth
up = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.full(t.size, np.sin(lat))], axis=1)
east = np.stack([-np.sin(lon), np.cos(lon), 0 * lon], axis=1)
north = np.cross(up, east)
los = unit(sat - 6371e3 * up)
el = np.degrees(np.arcsin(np.sum(los * up, axis=1)))

def windup(k, xr, yr, xs, ys):
    Ds = xs - k * np.sum(k * xs, axis=1, keepdims=True) - np.cross(k, ys)
    Dr = xr - k * np.sum(k * xr, axis=1, keepdims=True) + np.cross(k, yr)
    cosine = np.sum(unit(Ds) * unit(Dr), axis=1)
    w = np.sign(np.sum(k * np.cross(Ds, Dr), axis=1)) * np.arccos(np.clip(cosine, -1, 1)) / (2 * np.pi)
    for i in range(1, w.size):
        w[i] += np.round(w[i - 1] - w[i])
    return w

xs, ys, zs = attitude(sat, sun)
w = windup(-los, north, -east, xs, ys)
visible = np.flatnonzero(el > 5)
start = visible[0]
for i in visible[::9]:
    print(f"{(t[i] - t[start]) / 3600:4.2f} h  elevation {el[i]:5.1f}  wind-up {w[i] - w[start]:6.3f} cycles = {1000 * narrow_lane * (w[i] - w[start]):6.1f} mm")
turned = windup(-los, np.cos(1.0) * north + np.sin(1.0) * east, np.sin(1.0) * north - np.cos(1.0) * east, xs, ys)
print(f"receiver turned clockwise by 1 rad: change {(turned - w)[visible].mean():.4f} cycles (1 / 2 pi = {1 / (2 * np.pi):.4f})")
```

```text
0.00 h  elevation  18.3  wind-up  0.000 cycles =    0.0 mm
0.75 h  elevation  36.7  wind-up  0.270 cycles =   28.8 mm
1.50 h  elevation  55.3  wind-up  0.270 cycles =   28.9 mm
2.25 h  elevation  72.8  wind-up  0.250 cycles =   26.7 mm
3.00 h  elevation  78.6  wind-up  0.223 cycles =   23.9 mm
3.75 h  elevation  64.0  wind-up  0.194 cycles =   20.7 mm
4.50 h  elevation  46.6  wind-up  0.162 cycles =   17.3 mm
5.25 h  elevation  29.2  wind-up  0.122 cycles =   13.1 mm
6.00 h  elevation  12.1  wind-up -0.042 cycles =   -4.4 mm
receiver turned clockwise by 1 rad: change 0.1592 cycles (1 / 2 pi = 0.1592)
```

Over the whole pass (the table shows every ninth value) the effect varies by half a cycle, more than 5 cm. The largest changes come from the noon turn at the beginning and from the midnight turn before the set ($\beta$ is 5.5° here). In between the variation is slow and smooth, so that a careless processing hides it in the ambiguities, the zenith delay and the clock. The last line confirms the sign: a clockwise turn, seen from above, makes the observed phase longer.

![Wind-up during a pass](figures/ch11-windup.svg)

*Wind-up of the simulated pass, in cycles and as an error of the ionosphere-free phase. Dashed: the same for a satellite whose $x$-axis always points in the direction of motion.*

During a noon turn the satellite turns by up to 180° in half an hour, which is half a cycle or 5 cm. If the model turns in the wrong direction, the error is a full cycle. That is why the yaw attitude matters for ambiguity resolution ([Loyer et al., 2021][loyer-2021]), and why a satellite is sometimes left out during its turn ([Kouba, 2015][kouba-2015], section 5.1.2).

## 11.8 Multipath: the geometry

A signal can reach the antenna directly and, in addition, after a reflection at the ground, a wall or a car. The receiver measures the sum of both. This is **multipath** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 15). It is the largest error that no model removes, because it depends on every detail of the surroundings.

The simplest case is a horizontal reflecting ground, a height $h$ below the antenna. The reflected ray behaves as if it were received by a mirrored antenna at the depth $h$ below the ground. The mirror image is $2h$ below the real antenna, and the additional way is the projection of this distance onto the ray:

```math
\delta = 2h\sin E . \tag{11.18}
```

![Reflection at the ground](figures/ch11-multipath-geometry.svg)

*The reflected signal arrives as if at the mirror image of the antenna. Its way is longer by the orange piece.*

For an antenna on a tripod ($h=1.5$ m) the detour is between 0 and 3 m. For the delay of a signal reflected at a building it can be tens or hundreds of metres.

### Error of the phase

Let the direct signal have the amplitude 1 and the reflected one the amplitude $a<1$ and a phase lag of $\theta$, which consists of $2\pi\delta/\lambda$ and a phase jump at the reflection. The sum is, as a complex number, $1+a e^{-i\theta}$. Its angle is the error of the phase. In the direction of a longer distance it is

```math
\tan\Delta\varphi = \frac{a\sin\theta}{1+a\cos\theta} . \tag{11.19}
```

When $\theta$ runs through all values, the point $1+ae^{-i\theta}$ describes a circle with the radius $a$ around 1. Seen from the origin, the greatest angle belongs to the tangent of the circle, so that $\sin\Delta\varphi_{\max}=a$. As $a<1$, the error is always less than 90°, which is **a quarter of a wavelength**, 4.8 cm on L1. This bound cannot be exceeded as long as the direct signal is stronger. A typical good site with $a=0.1$ has up to 3 mm. In the ionosphere-free combination errors of both frequencies are multiplied by 2.5 and 1.5.

### Error of the code

The receiver finds the arrival of the code from the maximum of the correlation function, which is a triangle with the half width of one chip $T_c$ ([chapter 6](06-signals.md)). It compares two samples, an *early* and a *late* one at the distance $d$ (in units of length, like everything here), and shifts them until both are equal. The reflected signal adds a second triangle, delayed by $\delta$ and multiplied by $a\cos\theta$.

Let $e$ be the error. The early sample is on the rising side of both triangles, and the late sample on the falling side of both, if $\delta$ is smaller than about $d/2$. With the triangle $1-\lvert x\rvert/T_c$ the condition "early equals late" reads, after multiplying by $T_c$ and removing equal terms,

```math
\underbrace{e}_{\text{direct}}+a\cos\theta\,\underbrace{(e-\delta)}_{\text{reflected}}=0
\quad\Longrightarrow\quad
e = \frac{a\cos\theta}{1+a\cos\theta}\,\delta . \tag{11.20}
```

For longer detours the late sample lies on the *rising* side of the reflected triangle. The difference of the reflected contributions is then constant, and

```math
e = a\cos\theta\,\frac d2\qquad\left(\delta>\tfrac d2+e,\ \text{up to about one chip}\right) . \tag{11.21}
```

(exercise 11.7). So the error of the code is limited by the spacing of the samples. A simple receiver with $d$ = 1 chip of the C/A code (293 m) can be wrong by 70 m for $a=0.5$. With $d=0.1$ chips it is 7 m. This is the idea of the *narrow correlator* ([Van Dierendonck et al., 1992][van-dierendonck-1992]). Signals with a high chip rate have a short chip and therefore a smaller range of dangerous detours. Reflections that arrive later than one chip plus $d/2$, at most one and a half chips, have no effect.

For the ground reflection below a tripod $\delta$ is small and (11.20) applies: decimetres up to a metre. The ratio to the phase error is about 100. This is the reason why one trusts the phase.

```python
lam = 0.19029
a, h = 0.3, 1.5
E = np.radians(np.array([10, 12, 14, 20, 30, 50]))
delta = 2 * h * np.sin(E)
theta = 2 * np.pi * delta / lam
phase_error = lam / (2 * np.pi) * np.arctan2(a * np.sin(theta), 1 + a * np.cos(theta))
code_error = a * np.cos(theta) / (1 + a * np.cos(theta)) * delta
period = lam / (2 * h * np.cos(E) * 1.2e-4)                             # elevation changes by 1.2e-4 rad/s
for row in zip(np.degrees(E), delta, 1000 * phase_error, code_error, period / 60):
    print("E {:4.0f}  detour {:5.2f} m  phase error {:6.1f} mm  code error {:6.2f} m  period {:4.1f} min".format(*row))
print(f"bound of the phase error: {1000 * lam / (2 * np.pi) * np.arcsin(a):.1f} mm")
```

```text
E   10  detour  0.52 m  phase error   -9.0 mm  code error  -0.01 m  period  8.9 min
E   12  detour  0.62 m  phase error    9.2 mm  code error  -0.03 m  period  9.0 min
E   14  detour  0.73 m  phase error   -7.3 mm  code error   0.08 m  period  9.1 min
E   20  detour  1.03 m  phase error    7.3 mm  code error  -0.31 m  period  9.4 min
E   30  detour  1.50 m  phase error   -5.0 mm  code error   0.27 m  period 10.2 min
E   50  detour  2.30 m  phase error    3.3 mm  code error   0.48 m  period 13.7 min
bound of the phase error: 9.2 mm
```

### How it behaves in time

While the satellite rises, $\delta$ changes and the error oscillates. One oscillation is over when $\delta$ has changed by a wavelength. With $\dot\delta=2h\cos E \dot E$ the period is

```math
\Pi_{\text{mp}} = \frac{\lambda}{2h\cos E\,\lvert\dot E\rvert} . \tag{11.22}
```

A tripod gives periods of about 10 minutes; a wall at a distance of 50 m gives some 15 seconds. This is an important result: **the reflection from nearby surfaces is not noise that averages out in a few minutes.** Averaging over a session helps only if the session is much longer than the period.

A second consequence concerns the days. The geometry of GPS satellites and the ground repeats after one sidereal day, 4 minutes earlier every day. So the multipath of a permanent station repeats, too. It does not disappear in the mean of many days. One can use this: the residuals of yesterday, shifted by 4 minutes, are a prediction for today ([Genrich and Bock, 1992][genrich-bock-1992]). More exactly, each satellite has its own shift ([Choi et al., 2004][choi-2004]). Galileo repeats only after 10 days, BeiDou MEO after 7, GLONASS after 8 days ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapters 8 to 10).

![Multipath errors during a pass](figures/ch11-multipath-error.svg)

*Errors by a ground reflection 1.5 m below the antenna while a satellite rises (simulated; the reflected amplitude decreases from 0.4 at the horizon to 0.05 in the zenith). Top: code. Bottom: phase on L1.*

### What helps

* **The site.** An antenna close to the ground or far above it, free from walls and metal. Nothing else helps as much.
* **The polarisation.** If a signal hits the ground steeply, the reflection turns right-hand polarisation into left-hand polarisation. An antenna that rejects the latter suppresses it. This does not work for grazing incidence, at low elevations.
* **Choke rings** or a large ground plane. The concentric grooves, a little deeper than a quarter of a wavelength, prevent waves from travelling along the surface of the antenna, and lower the sensitivity for signals from below the horizon ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 17).
* **The receiver:** narrow spacing and more elaborate discriminators reduce (11.21) but not (11.20).
* **The elevation mask** and weights.

## 11.9 Errors that depend on the direction

Multipath and antenna have one property in common: their error is a function of the direction to the satellite. On a fixed site this function hardly changes. So even after a whole day there remains a mean error in every direction, and the least squares solution converts it into a constant error of the coordinates.

For the phase these are millimetres. The code has variations of the group delay with the direction, similar to the PCV but of some decimetres ([Wanninger et al., 2017][wanninger-2017]); in most calibrations they are missing. In precise positioning with two frequencies the code only gives the level of the clock, and its errors hardly matter. In positioning with *one* frequency, the difference between code and phase is needed all the time to separate the ionosphere
([chapter 16](16-uncombined-ppp.md)), and directional errors of the code enter the coordinates.

Measured with pygnsslab (studies/single_frequency/README.md): static PPP with one frequency over 24 hours has an RMS error of 24, 25 and 61 mm in east, north and up. At some stations the error is the same on every day. When the code was replaced by a code without multipath and antenna effects, constructed from the phases of two frequencies, the errors of the station SUTM changed from
18 / −39 / −143 mm to 3 / −6 / −8 mm. The limit is thus set by the direction-dependent errors of the code, and more data of the same kind do not help.

## 11.10 The elevation mask

Many things get worse at low elevations: the antenna is less sensitive, the PCV are larger, multipath from the ground is stronger, the tropospheric mapping is less certain, the signal is weaker. On the other hand, low satellites are indispensable for separating the zenith delay from the height (section 9.11).

The usual compromise consists of two parts. Observations below a *mask* are not used at all: 5 to 10° in precise positioning, 10 to 15° in navigation. Above it they get a weight that decreases with the elevation, for example

```math
\sigma(E) = \frac{\sigma_0}{\sin E} . \tag{11.23}
```

## 11.11 Common mistakes

* **Wrong sign of the offset.** The receiver offset is subtracted, the satellite offset added (11.2, 11.4), if $\mathbf u$ points to the satellite in both cases.
* **North, east, up versus east, north, up.** ANTEX gives north first. The horizontal offsets are only some millimetres, therefore the mistake stays unnoticed.
* **Antenna type without radome,** or a wrong type in the header: centimetres in height. If the calibration file does not know the type at all, nothing is corrected: in the file `igs20.atx` the phase centre on L1 is 9 cm above the ARP (median of 512 antennas), in 5 % of them more than 15 cm. The software warns.
* **Antenna height to the wrong point,** for example slant height or height of the phase centre instead of the height of the ARP.
* **Satellite antennas from another file version** than that of the products: no integer ambiguities.
* **Wind-up corrected for the code.** It affects the phase only.
* **"A long observation removes multipath."** Only the oscillating part. At a fixed site the constant part remains.

## Summary

* Coordinates refer to the marker, the measurement to the phase centre. The way leads over ARP, PCO and PCV. Only the sum of PCO and PCV is meaningful.
* Corrections to the computed distance: receiver $-\mathbf a\cdot\mathbf u+v(z,\alpha)$, satellite $+\mathbf a^s\cdot\mathbf u+v^s(\eta)$, with $\sin\eta=(R/r^s)\cos E$.
* Neglected PCV are magnified in the height. Satellite offsets must be those of the orbit and clock products.
* Yaw steering: $\mathbf e_z$ to the Earth, $\mathbf e_y\propto\mathbf e_z\times\mathbf e_\odot$; $\psi=\mathrm{atan2}(-\tan\beta,\sin\mu)$. For small $\beta$ the satellite cannot follow at noon and midnight. Attitude files give the orientation as quaternions.
* Wind-up is the relative rotation of the two antennas about the line of sight, the same number of cycles on all frequencies, 10.7 cm per cycle in the ionosphere-free phase of GPS, zero in the wide lane.
* A ground reflection has the detour $2h\sin E$. The phase error is less than $\lambda/4$; the code error can reach metres. Its period is minutes, and it repeats with the geometry.

## Exercises

**11.1** An antenna has the offset (0.6, 1.1, 90.4) mm on L1 and (0.2, 0.7, 118.0) mm on L2 (north, east, up). Compute the offset for the ionosphere-free combination and for the wide-lane phase $\frac{f_1L_1-f_2L_2}{f_1-f_2}$.

**11.2** Show that a horizontal offset of the receiver antenna that is not corrected moves the estimated position by exactly this offset, independently of the satellites.

**11.3** The largest nadir angle of GPS is 13.9°. Compute it for Galileo ($r^s=29\ 600$ km), for a geostationary satellite (42 164 km), and for a GPS receiver on a satellite at a height of 800 km. What follows for the antenna calibration?

**11.4** Compute the yaw rate at orbit noon for $\beta=0.5^\circ$, 3° and 20° (GPS). Below which $\lvert\beta\rvert$ does a satellite with a maximum rate of 0.11°/s fail to follow?

**11.5** A quaternion is $(0.9239, 0, 0, 0.3827)$. Which rotation is it? Compute the matrix (11.12) and apply it to the vector $(1,0,0)$. What is $\mathbf v_{\text{body}}$ of a fixed vector if the body system is turned by the same rotation relative to the Earth-fixed one?

**11.6** Show that the wind-up of the geometry-free combination is $(\lambda_1-\lambda_2) \omega$ and that it vanishes in the Melbourne-Wübbena combination. Which error of the wide-lane ambiguity results if it is forgotten?

**11.7** Derive (11.21): place the early sample at $e-d/2$ and the late sample at $e+d/2$, relative to the maximum of the direct triangle, and assume that the late sample is still before the maximum of the reflected triangle.

**11.8** (computer) Simulate a satellite that rises from 5° to 85° with $\dot E=1.2\times10^{-4}$ rad/s, $h=2$ m and $a=0.3 e^{-E/20^\circ}$. Compute the phase errors on L1 and L2 and the error of the ionosphere-free combination. Determine the mean of the error over sessions of 5, 20 and 60 minutes. How does it decrease?

## Where this is used

* `pygnsslab.io.antex`: `Antex`, `Antenna.pco`, `Antenna.pcv` (bilinear interpolation, substitute frequencies when a calibration is missing), `CombinedAntex` (satellite antennas from the version of the products, receiver antennas from the newest file).
* `pygnsslab.models.satellite`: `nominal_attitude` (11.6, 11.7), `sun_elevation_beta`, `in_eclipse` (11.10), `nadir_angle` (11.5), `phase_windup` (11.15 to 11.17).
* `pygnsslab.io.orbex`: `Orbex.axes`, `quaternion_to_matrix` (it returns $\mathbf M^\top$, the matrix from the satellite system to the Earth-fixed one), `nadir_misalignment` (the test of the $z$-axis).
* `pygnsslab.positioning.ppp`: antenna corrections of both frequencies, combined with the ionosphere-free factors; wind-up with $c/(f_1+f_2)$ per cycle; mask of 7° by default.
* Simplifications: without an attitude file the nominal yaw steering is used even during noon and midnight turns, and for all types of satellites; `exclude_eclipsed` drops satellites in the shadow on request. Multipath is not modelled, only weighted.

## Further reading

* [Rothacher and Schmid (2010)][rothacher-schmid-2010]: the ANTEX format.
* [Montenbruck et al. (2015)][montenbruck-2015]: geometry and attitude of all GNSS satellites, with the definitions of the body axes.
* [Bar-Sever (1996)][bar-sever-1996], [Kouba (2009)][kouba-2009]: yaw attitude of GPS satellites at noon and midnight. [Loyer et al. (2021)][loyer-2021]: exchange of attitude quaternions.
* [Wu et al. (1993)][wu-1993]: phase wind-up.
* [Petit and Luzum (2010)][petit-luzum-2010], [Kouba (2015)][kouba-2015]: the corrections in the context of precise positioning.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the handbook, with chapters on antennas and on multipath.

[bar-sever-1996]: appendix-e-bibliography.md#bar-sever-1996
[choi-2004]: appendix-e-bibliography.md#choi-2004
[genrich-bock-1992]: appendix-e-bibliography.md#genrich-bock-1992
[kouba-2009]: appendix-e-bibliography.md#kouba-2009
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[montenbruck-2015]: appendix-e-bibliography.md#montenbruck-2015
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[rothacher-schmid-2010]: appendix-e-bibliography.md#rothacher-schmid-2010
[schmid-2016]: appendix-e-bibliography.md#schmid-2016
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dierendonck-1992]: appendix-e-bibliography.md#van-dierendonck-1992
[wanninger-2017]: appendix-e-bibliography.md#wanninger-2017
[wu-1993]: appendix-e-bibliography.md#wu-1993
[zhu-2003]: appendix-e-bibliography.md#zhu-2003
