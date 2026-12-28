# 3. Coordinates and reference frames

"The position of the antenna is X = 4 075 580.242 m, Y = 931 854.128 m, Z = 4 801 568.326 m." What does this mean, how do we make latitude, longitude and height
out of it, and how do we compare it with another position in the direction north? And why do two correct positions of the same antenna differ by 90 cm? The first question
is one of geometry (sections 3.1 to 3.7), the second one of reference frames (sections 3.8 to 3.12). You need vectors, rotation matrices and the propagation of
covariances from [appendix A](appendix-a-mathematics.md), and from [chapter 2](02-time.md) only the decimal year and the sidereal time.

Our example throughout the chapter is the antenna WTZR at the geodetic observatory in Wettzell, in the Bavarian Forest in Germany.

## 3.1 Coordinates that rotate with the Earth

To describe a point with three numbers we need an origin and three axes. For points on the Earth it is convenient if the axes are attached to the Earth, so that a house has the same
coordinates today and tomorrow. The system used in satellite navigation is called **Earth-centred, Earth-fixed**, ECEF ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 2):

* the origin is the centre of mass of the whole Earth, including the oceans and the atmosphere; this is the point around which the satellites move;
* the Z axis points to the north pole;
* the X axis lies in the plane of the equator and points to the meridian of Greenwich, longitude zero;
* the Y axis completes a right-handed system: it lies in the equator and points to longitude 90 degrees east.

Coordinates of this kind are called **Cartesian**. All calculations of the previous chapters, distances above all, are done with them, because Pythagoras' theorem is all that is needed. But they do not tell us
where up is. For WTZR all three numbers are millions of metres, and none of them is the height.

Remember that these axes rotate in space. A point on the equator that is "at rest" in ECEF moves at 465 m/s around the axis of the Earth. For distances at one moment this is
irrelevant. For the path of a signal, which needs 0.07 s, and for the motion of the satellites it is not; [chapter 7](07-orbits.md) takes care of it.

## 3.2 The ellipsoid

The Earth is not a sphere. Because it rotates, it is flattened at the poles: the distance from the centre to the pole is 21 km shorter than to the equator.
The simplest body that describes this is an ellipsoid of revolution, an ellipse that has been rotated around its short axis. It is given by two numbers, the semi-major axis $a$ (at the equator) and the
semi-minor axis $b$ (at the pole). Instead of $b$ the **flattening** is used,

```math
f = \frac{a-b}{a} , \tag{3.1}
```

(in this chapter $f$ is not a frequency), or the square of the **eccentricity**

```math
e^2 = \frac{a^2 - b^2}{a^2} . \tag{3.2}
```

With $b = a(1-f)$ from (3.1) we find the relation $e^2 = 1 - (1-f)^2 = f(2-f)$. The ellipsoid of WGS 84, which is used for GPS and nearly everything else ([EPSG Geodetic Parameter Dataset][epsg]), has

```math
a = 6\,378\,137\ \text{m}, \quad \frac1f = 298.257\,223\,563, \quad b = 6\,356\,752.314\ \text{m}, \quad e^2 = 0.006\,694\,380 .
```

The ellipsoid is a mathematical surface. The real surface of the sea deviates from it by up to about 100 m; we come back to this in section 3.6.

## 3.3 Latitude, longitude and height

### Two kinds of latitude

The longitude $\lambda_g$ is easy: it is the angle in the equatorial plane between the X axis and the meridian of the point,

```math
\lambda_g = \mathrm{atan2}(Y, X) . \tag{3.3}
```

(The function atan2 is the arctangent of $Y/X$ that uses the signs of both numbers and so returns the right one of all four quadrants. The index $g$ distinguishes the longitude from a wavelength.)

For the latitude there are two possibilities. On a sphere we would take the angle at the centre of the Earth between the equator and the point. This is the **geocentric latitude** $\psi$. On an ellipsoid the line from the centre to the point is not
perpendicular to the surface. But "up" for a person who stands there is, nearly, the perpendicular direction. Therefore the usual latitude of maps and receivers is the
**geodetic latitude** $\varphi$: the angle between the equatorial plane and the *normal* of the ellipsoid through the point. The normal does not pass through the centre of the Earth.

![Section through the Earth along a meridian with the geocentric and the geodetic latitude](figures/ch03-ellipsoid.svg)

*Section through the Earth along the meridian of the point P. The flattening is exaggerated about a hundred times. The normal through P meets the ellipsoid in Q, the
equatorial plane at the angle of the geodetic latitude, and the axis of rotation in the point C. The distance from C to Q is the radius of curvature in the prime vertical.*

### From latitude to Cartesian coordinates

We work in the plane of the meridian, with the distance $p = \sqrt{X^2+Y^2}$ from the axis of rotation to the right and $Z$ upwards. The ellipse is the set of points with

```math
F(p, Z) = \frac{p^2}{a^2} + \frac{Z^2}{b^2} = 1 . \tag{3.4}
```

The gradient of $F$ is perpendicular to the line on which $F$ is constant. So the direction of the normal is $(2p/a^2, 2Z/b^2)$, and its slope is by definition the tangent of the geodetic latitude:

```math
\tan\varphi = \frac{Z/b^2}{p/a^2} = \frac{a^2}{b^2}\,\frac{Z}{p} = \frac{1}{1-e^2}\,\frac{Z}{p}
\quad\Rightarrow\quad Z = (1-e^2)\,p\,\tan\varphi . \tag{3.5}
```

For the ratio of the axes we have used $b^2/a^2 = 1 - e^2$, which is (3.2) written in another way. We insert $Z$ into (3.4), with $b^2 = a^2(1-e^2)$, and solve for $p$:

```math
\begin{aligned}
\frac{p^2}{a^2} + \frac{(1-e^2)^2 p^2\tan^2\varphi}{a^2(1-e^2)} &= 1\\
p^2\left[1 + (1-e^2)\tan^2\varphi\right] &= a^2 \\
p^2\left[\cos^2\varphi + (1-e^2)\sin^2\varphi\right] &= a^2\cos^2\varphi \\
p^2\left[1 - e^2\sin^2\varphi\right] &= a^2\cos^2\varphi .
\end{aligned}
```

In the third line we have multiplied by $\cos^2\varphi$, in the fourth we have used $\cos^2\varphi + \sin^2\varphi = 1$. With the abbreviation

```math
R_N = \frac{a}{\sqrt{1 - e^2\sin^2\varphi}} \tag{3.6}
```

the point Q on the ellipsoid has the coordinates $p = R_N\cos\varphi$ and, from (3.5), $Z = R_N(1-e^2)\sin\varphi$.

$R_N$ is called the **radius of curvature in the prime vertical**. In most books its symbol is $N$, which we keep for the ambiguities. The picture shows its meaning. A line from Q along the normal, with the length $R_N$, moves by $R_N\cos\varphi = p$ towards the axis. So it
ends exactly on the axis of rotation, at C. $R_N$ grows from $a$ at the equator to $a^2/b$ = 6 399 594 m at the pole.

A point P above the ellipsoid lies further out on the normal by the **ellipsoidal height** $h$. The unit vector of the normal is $(\cos\varphi, \sin\varphi)$, so we add $h\cos\varphi$ to $p$ and $h\sin\varphi$ to $Z$. Then we split $p$ into $X$ and $Y$ with the longitude:

```math
\begin{aligned}
X &= (R_N + h)\cos\varphi\cos\lambda_g\\
Y &= (R_N + h)\cos\varphi\sin\lambda_g\\
Z &= \left(R_N(1-e^2) + h\right)\sin\varphi .
\end{aligned} \tag{3.7}
```

**Example.** WTZR has $\varphi$ = 49.144 201 141°, $\lambda_g$ = 12.878 915 128°, $h$ = 666.0219 m. We need $\sin\varphi = 0.756\thinspace 358\thinspace 348$ and $\cos\varphi = 0.654\thinspace 157\thinspace 512$. Then
$1 - e^2\sin^2\varphi = 0.996\thinspace 170\thinspace 293$ and $R_N$ = 6 390 385.391 m. The distance from the axis is
$p = 6\thinspace 391\thinspace 051.413\cdot0.654\thinspace 157\thinspace 512$ = 4 180 754.289 m, and

```math
\begin{aligned}
X &= 4\,180\,754.289\cdot\cos\lambda_g = 4\,075\,580.242\ \text{m},\\
Y &= 4\,180\,754.289\cdot\sin\lambda_g = 931\,854.128\ \text{m},\\
Z &= (6\,347\,605.722 + 666.022)\cdot0.756\,358\,348 = 4\,801\,568.326\ \text{m}.
\end{aligned}
```

### How different are the two latitudes?

For a point on the ellipsoid $\tan\psi = Z/p = (1-e^2)\tan\varphi$. The difference is zero at the equator and at the poles and largest near 45 degrees, where it reaches 11.5 minutes of
arc. That is 21 km on the ground. If somebody confuses the two latitudes, the position is wrong by up to this distance.

### How far is a degree?

It is useful to know what the digits of a latitude mean. A change $d\varphi$ moves the point along the meridian by $(R_M + h)d\varphi$, where $R_M$ is the radius of curvature of the meridian ellipse, and a
change $d\lambda_g$ moves it along the parallel circle by $(R_N + h)\cos\varphi d\lambda_g$, since $(R_N+h)\cos\varphi$ is the radius of that circle. To find $R_M$ we differentiate $p = R_N\cos\varphi$ with respect to $\varphi$. With $W = 1 - e^2\sin^2\varphi$ and $R_N = aW^{-1/2}$,

```math
\begin{aligned}
\frac{dp}{d\varphi} &= a\left[e^2\sin\varphi\cos\varphi\,W^{-3/2}\cos\varphi - W^{-1/2}\sin\varphi\right]\\
&= -a\,W^{-3/2}\sin\varphi\left[W - e^2\cos^2\varphi\right] = -\frac{a(1-e^2)}{W^{3/2}}\sin\varphi .
\end{aligned}
```

A step of the length $ds$ to the north changes $p$ by $-\sin\varphi ds$, so the factor before $\sin\varphi$ is the length per radian:

```math
R_M = \frac{a(1-e^2)}{(1 - e^2\sin^2\varphi)^{3/2}} . \tag{3.8}
```

At WTZR $R_M$ = 6 372 009 m. One degree of latitude is 111.2 km, one degree of longitude 73.0 km. For quick estimates:

| angle | to the north | to the east at 49° latitude |
|---|---:|---:|
| 1° | 111 km | 73 km |
| 1′ | 1.85 km | 1.2 km |
| 1″ | 31 m | 20 m |
| 0.000 01° | 1.1 m | 0.7 m |
| 0.000 000 01° | 1.1 mm | 0.7 mm |

Coordinates in degrees with five decimals are good for one metre. For millimetres nine decimals are needed.

## 3.4 Back from Cartesian coordinates

The other direction is more difficult: given $X, Y, Z$, find $\varphi$ and $h$. In (3.7) the unknown latitude appears in $R_N$ and in the sine and cosine, and the equations cannot
be solved for it in a simple way. There are closed formulas and very good approximations, such as that of [Bowring (1976)][bowring-1976]. Here we use the simplest method, a **fixed-point iteration**.

From (3.7), $p = (R_N+h)\cos\varphi$ and $Z = (R_N + h)\sin\varphi - e^2R_N\sin\varphi$. We bring the last term to the left side and divide the second equation by the first. The factor $R_N + h$ cancels:

```math
\tan\varphi = \frac{Z + e^2 R_N\sin\varphi}{p} . \tag{3.9}
```

The latitude we look for appears on both sides. But on the right it is multiplied by the small number $e^2$. So take an approximate latitude, calculate the right side with it, and obtain a better latitude on the
left. Repeat until nothing changes. A good start is the value for a point with $h = 0$, equation (3.5): $\tan\varphi = Z/(p(1-e^2))$.

How fast does it converge? If the latitude on the right side is wrong by $\delta$, the one on the left is wrong by $\delta$ times the derivative of the right side. We differentiate $\varphi_{\text{new}} = \arctan\left((Z + e^2R_N\sin\varphi)/p\right)$ and use that the derivative of $R_N\sin\varphi$ with respect to $\varphi$ is $R_N\cos\varphi/W$:

```math
\frac{d\varphi_{\text{new}}}{d\varphi} = \cos^2\varphi\cdot\frac{e^2}{p}\cdot\frac{R_N\cos\varphi}{W} = \frac{e^2\cos^2\varphi}{W}\cdot\frac{R_N}{R_N+h} . \tag{3.10}
```

This is at most 0.0067, at WTZR 0.0029. Each step multiplies the error by about three thousandths, so every step gives two to three new digits. When the latitude is known, the height follows from $p = (R_N+h)\cos\varphi$:

```math
h = \frac{p}{\cos\varphi} - R_N . \tag{3.11}
```

Near the poles $\cos\varphi$ goes to zero and (3.11) becomes $0/0$; there one uses the third equation of (3.7) instead, $h = Z/\sin\varphi - R_N(1-e^2)$.

```python
import numpy as np

A, F = 6378137.0, 1.0 / 298.257223563
E2 = F * (2.0 - F)

def prime_vertical(lat):                                         # equation (3.6)
    return A / np.sqrt(1.0 - E2 * np.sin(lat) ** 2)

def geodetic_to_ecef(lat, lon, h):                               # equation (3.7)
    rn = prime_vertical(lat)
    return np.array([(rn + h) * np.cos(lat) * np.cos(lon),
                     (rn + h) * np.cos(lat) * np.sin(lon),
                     (rn * (1.0 - E2) + h) * np.sin(lat)])

wtzr = np.array([4075580.2420, 931854.1279, 4801568.3264])
p = np.hypot(wtzr[0], wtzr[1])
lat = np.arctan2(wtzr[2], p * (1.0 - E2))                        # start: height zero
for step in range(5):
    rn = prime_vertical(lat)
    print(f"step {step}: latitude {np.degrees(lat):.11f} deg   height {p / np.cos(lat) - rn:10.5f} m")
    lat = np.arctan2(wtzr[2] + E2 * rn * np.sin(lat), p)         # equation (3.9)
lon, h = np.arctan2(wtzr[1], wtzr[0]), p / np.cos(lat) - prime_vertical(lat)
there_and_back = geodetic_to_ecef(lat, lon, h) - wtzr
print("back again, difference in mm:", np.abs(1e3 * there_and_back).max().round(5))
```

```text
step 0: latitude 49.14422105071 deg   height  668.58233 m
step 1: latitude 49.14420119774 deg   height  666.02921 m
step 2: latitude 49.14420114066 deg   height  666.02187 m
step 3: latitude 49.14420114049 deg   height  666.02185 m
step 4: latitude 49.14420114049 deg   height  666.02185 m
back again, difference in mm: 0.0
```

Already the start is right to 2.2 m in latitude; its height is 2.6 m off. After three more steps nothing changes in the hundredths of a millimetre.

## 3.5 East, north, up

### Why we need a local system

If two solutions for the same antenna differ by $(-0.8, 0.3, 0.6)$ m in X, Y, Z, is the difference in the height or in the horizontal position? You cannot see it. All quality statements in GNSS are
therefore made in a **local system** at the point: east, north and up, ENU. East and north lie in the plane that touches the ellipsoid, and up is the normal.

### The three unit vectors

We can get the directions from (3.7) by asking in which direction the point moves when one of the coordinates grows a little. When the height grows, the point moves up. The derivative of (3.7) with respect to $h$ is

```math
\mathbf e_U = \begin{pmatrix}\cos\varphi\cos\lambda_g\\ \cos\varphi\sin\lambda_g\\ \sin\varphi\end{pmatrix} . \tag{3.12}
```

When the longitude grows, the point moves east. The derivative with respect to $\lambda_g$ is $(R_N+h)\cos\varphi\cdot(-\sin\lambda_g, \cos\lambda_g, 0)$. We want a vector of length one and leave out the factor:

```math
\mathbf e_E = \begin{pmatrix}-\sin\lambda_g\\ \cos\lambda_g\\ 0\end{pmatrix} . \tag{3.13}
```

North is perpendicular to both. In a right-handed system it is the cross product $\mathbf e_N = \mathbf e_U\times\mathbf e_E$:

```math
\mathbf e_N = \begin{pmatrix}\cos\varphi\sin\lambda_g\cdot0 - \sin\varphi\cos\lambda_g\\ \sin\varphi\cdot(-\sin\lambda_g) - \cos\varphi\cos\lambda_g\cdot0\\ \cos\varphi\cos^2\lambda_g + \cos\varphi\sin^2\lambda_g\end{pmatrix}
= \begin{pmatrix}-\sin\varphi\cos\lambda_g\\ -\sin\varphi\sin\lambda_g\\ \cos\varphi\end{pmatrix} . \tag{3.14}
```

The component of a difference vector $\Delta\mathbf r$ in a direction is the dot product with the unit vector of this direction. We write the three unit vectors as rows of a matrix, and the multiplication does all three dot products:

```math
\begin{pmatrix}\Delta e\\ \Delta n\\ \Delta u\end{pmatrix} = \mathbf R_{\text{ENU}}\,\Delta\mathbf r, \qquad
\mathbf R_{\text{ENU}} = \begin{pmatrix}
-\sin\lambda_g & \cos\lambda_g & 0\\
-\sin\varphi\cos\lambda_g & -\sin\varphi\sin\lambda_g & \cos\varphi\\
\cos\varphi\cos\lambda_g & \cos\varphi\sin\lambda_g & \sin\varphi
\end{pmatrix} . \tag{3.15}
```

![Left: the Earth with the axes X, Y, Z and the local directions east, north and up at a point. Right: azimuth and elevation of a satellite in the local system](figures/ch03-enu.svg)

*Left: the local system at a point of the Earth. Right: the direction to a satellite. The azimuth is counted in the horizontal plane from north over east, the elevation from the horizontal plane upwards.*

The rows are perpendicular to each other and have length one, so $\mathbf R_{\text{ENU}}\mathbf R_{\text{ENU}}^\top = \mathbf I$. Such a matrix is a rotation, and its inverse is its transpose. The way back is therefore

```math
\Delta\mathbf r = \mathbf R_{\text{ENU}}^\top \begin{pmatrix}\Delta e\\ \Delta n\\ \Delta u\end{pmatrix} . \tag{3.16}
```

The same matrix can be composed of rotations about single axes. $\mathbf R_1(\theta)$, $\mathbf R_2(\theta)$ and $\mathbf R_3(\theta)$ turn the *coordinate axes* by the angle $\theta$ about the first, second and third axis (derived in [appendix A](appendix-a-mathematics.md)):

```math
\begin{aligned}
\mathbf R_1(\theta) &= \begin{pmatrix}1&0&0\\0&\cos\theta&\sin\theta\\0&-\sin\theta&\cos\theta\end{pmatrix},\\[4pt]
\mathbf R_2(\theta) &= \begin{pmatrix}\cos\theta&0&-\sin\theta\\0&1&0\\\sin\theta&0&\cos\theta\end{pmatrix},\\[4pt]
\mathbf R_3(\theta) &= \begin{pmatrix}\cos\theta&\sin\theta&0\\-\sin\theta&\cos\theta&0\\0&0&1\end{pmatrix} .
\end{aligned} \tag{3.17}
```

First turn about the Z axis by $90^\circ + \lambda_g$; then the X axis points east. Then tilt about this new axis by $90^\circ - \varphi$; then the Z axis points up. So $\mathbf R_{\text{ENU}} = \mathbf R_1(90^\circ-\varphi)\mathbf R_3(90^\circ+\lambda_g)$. Exercise 3.4 asks you to multiply it out.

Two warnings. The matrix transforms *differences*, not positions; the X, Y, Z of a point multiplied by it have no useful meaning. And the plane is flat while the Earth is not: a point at the distance $d$ on the ellipsoid lies below the local horizontal plane by about
$d^2/(2R)$, which is 8 cm at 1 km and 7.8 m at 10 km. For longer baselines the difference of the ellipsoidal heights is not the up component.

### Azimuth and elevation

For a satellite, $\Delta\mathbf r = \mathbf r^s - \mathbf r_r$ is the vector from the receiver to the satellite. From its local components we get the azimuth $\alpha$, clockwise from north, and the elevation $E$ above the horizontal plane:

```math
\alpha = \mathrm{atan2}(\Delta e, \Delta n), \qquad E = \mathrm{atan2}\left(\Delta u, \sqrt{\Delta e^2 + \Delta n^2}\right) . \tag{3.18}
```

Note the order in the first formula: east comes first, because the azimuth is zero in the north and grows towards the east. Conversely, the unit vector to the satellite in the local system is

```math
\mathbf u_{\text{ENU}} = \begin{pmatrix}\sin\alpha\cos E\\ \cos\alpha\cos E\\ \sin E\end{pmatrix} . \tag{3.19}
```

**Example.** A satellite at $(2170, 20\thinspace 590, 16\thinspace 640)$ km seen from WTZR. The difference is $\Delta\mathbf r = (-1905.6, 19\thinspace 658.1, 11\thinspace 838.4)$ km. With $\sin\lambda_g = 0.2229$ and $\cos\lambda_g = 0.9748$ the east component is

```math
\Delta e = 0.2229\cdot1905.6 + 0.9748\cdot19\,658.1 = 19\,588\ \text{km},
```

and in the same way $\Delta n = 5835$ km and $\Delta u = 10\thinspace 605$ km. So $\alpha = \mathrm{atan2}(19\thinspace 588, 5835) = 73.4^\circ$, a little north of east, and
$E = \mathrm{atan2}(10\thinspace 605, 20\thinspace 439) = 27.4^\circ$.

```python
def enu_matrix(lat, lon):                                        # equation (3.15)
    sf, cf, sl, cl = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return np.array([[-sl, cl, 0.0], [-sf * cl, -sf * sl, cf], [cf * cl, cf * sl, sf]])

R_ENU = enu_matrix(lat, lon)
satellite = np.array([2170e3, 20590e3, 16640e3])
e, n, u = R_ENU @ (satellite - wtzr)
print(f"east {e / 1e3:.1f} km, north {n / 1e3:.1f} km, up {u / 1e3:.1f} km")
azimuth, elevation = np.degrees([np.arctan2(e, n), np.arctan2(u, np.hypot(e, n))])
print(f"azimuth {azimuth % 360:.3f} deg, elevation {elevation:.3f} deg")
```

```text
east 19588.3 km, north 5835.2 km, up 10605.2 km
azimuth 73.412 deg, elevation 27.423 deg
```

### The rotating Earth and the resting sky

The laws of motion of a satellite are simple only in axes that do not rotate. Such a system is called **inertial**. It has the same origin and the same Z axis as ECEF, but its X axis points to a fixed direction
in the sky, the vernal equinox. The ECEF axes are turned against it by the angle $\theta$ between the vernal equinox and Greenwich, which we know from section 2.5: it is the sidereal time. So the transformation is a rotation of the axes about Z,

```math
\mathbf r_{\text{ECEF}} = \mathbf R_3(\theta)\,\mathbf r_{\text{inertial}} , \qquad \theta = \text{GMST}, \qquad \dot\theta = \omega_E .
```

This is accurate enough for the directions of the Sun and the Moon. For orbits at the level of centimetres one must also know that the axis of the Earth is not at rest ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 2). In space it moves on a cone, once around in 26 000 years, with small additional oscillations
(precession and nutation). And the Earth's crust moves with respect to its axis, so that the pole walks on a curve with a diameter of some ten metres, with periods of one year and of about 14 months (**polar motion**). The analysis centres take all this into account when they convert their orbits to ECEF. The user is left with only one rotation: during
the travel time $\tau$ of a signal the ECEF axes turn by $\omega_E\tau$, about $5\times10^{-6}$ rad ([chapter 7](07-orbits.md)).

## 3.6 Heights: above the ellipsoid or above the sea?

GNSS gives the height $h$ above the ellipsoid. A map shows the height $H$ above the sea level. The two differ by up to 100 m, and confusing them is one of the most frequent mistakes in practice.

Water flows from high to low. That is a statement about gravity, not about geometry. The surface that the sea would take at rest, continued under the land, is called the **geoid**. It is everywhere perpendicular to the plumb line, and since the masses in the
Earth are unevenly distributed, it has bumps and hollows. With respect to the ellipsoid it reaches from about $-106$ m south of India to about $+85$ m near New Guinea ([Pavlis et al., 2012][pavlis-2012]). With the **geoid height** $h_g$ above the ellipsoid (often written $N$),

```math
H = h - h_g . \tag{3.20}
```

In central Europe $h_g$ is some 40 to 50 m. The ellipsoidal height of WTZR is 666 m; its height above the sea is lower by this amount. A second consequence is that two points with the same ellipsoidal height are not necessarily level: water in a canal between them can flow.

**Geoid models.** To convert heights one needs a table of $h_g$. It is computed from measurements of gravity: satellites feel the large bumps of the field, gravimeters on land and the height of the sea surface show the small ones. The result is published as a sum of spherical harmonics or as a grid. The global model EGM2008 ([Pavlis et al., 2012][pavlis-2012]) resolves details down to about
10 km. Where good gravity data exist, it agrees with levelled heights to 5 to 10 cm; in mountains and in regions without data the errors are larger. National models are better, and they contain one thing that no gravity measurement can supply: the zero of the national height system, which was once defined by the mean water level at some harbour and
differs from the global geoid by up to several decimetres. For heights that must fit an official map use the model of the country.

Between the nodes of the grid one interpolates. With the four surrounding values (bilinear) the error of a 5' grid of EGM2008 is 12 mm on average, with sixteen values and a cubic formula ([Keys, 1981][keys-1981]) 4 mm, both measured at 500 000 points with values computed directly from the harmonics.

```python
from pygnsslab.geoid import load_geoid

geoid = load_geoid("tests/data/egm2008_alps_sample.gtx")                # a small part of EGM2008
print(geoid)
lat, lon, h = 46.877100, 7.465277, 956.35                                # Zimmerwald, close to the station ZIMM
n = geoid.height(lat, lon)
print(f"geoid height {n:.2f} m, height above sea level {h - n:.2f} m")
```

```text
<Geoid egm2008_alps_sample: 46..48 deg north, 6..9 deg east, 5' x 5'>
geoid height 49.60 m, height above sea level 906.75 m
```

(`load_geoid("egm2008")` downloads the whole Earth.)

Except where it says otherwise, this book means ellipsoidal heights, and so does pygnsslab.

The plumb line is not exactly the ellipsoidal normal either. The angle between them, the deflection of the vertical, is a few seconds of arc, in mountains up to about a minute. "Up" in GNSS is the normal of the
ellipsoid. A spirit level shows the plumb line.

## 3.7 The uncertainty in the local system

### Rotating a covariance matrix

A solution comes with a covariance matrix $\mathbf Q_{XYZ}$ of the three coordinates ([chapter 4](04-least-squares.md)). For the local system we use the general rule for linear functions, derived in appendix A: if $\mathbf z = \mathbf B\mathbf x$, then $\mathbf Q_z = \mathbf B\mathbf Q_x\mathbf B^\top$. So

```math
\mathbf Q_{\text{ENU}} = \mathbf R_{\text{ENU}}\,\mathbf Q_{XYZ}\,\mathbf R_{\text{ENU}}^\top . \tag{3.21}
```

The square roots of its diagonal elements are the standard deviations east, north and up. It is wrong to rotate the three standard deviations of X, Y and Z like a vector. The covariances outside the diagonal are needed, and they are usually large, because the
least accurate direction, up, has components in all three axes.

### The error ellipse

Two standard deviations do not describe the horizontal uncertainty completely. How large is the uncertainty in another direction, for example to the northeast? The unit vector with the azimuth $\theta$ has the components $\sin\theta$ (east) and $\cos\theta$ (north). The variance of the position in this direction is, by the same rule,

```math
\sigma^2(\theta) = \sigma_e^2\sin^2\theta + \sigma_n^2\cos^2\theta + 2\sigma_{en}\sin\theta\cos\theta ,
```

where $\sigma_{en}$ is the covariance of east and north. With $\sin^2\theta = (1-\cos2\theta)/2$, $\cos^2\theta = (1+\cos2\theta)/2$ and $2\sin\theta\cos\theta = \sin2\theta$ this becomes

```math
\sigma^2(\theta) = \frac{\sigma_n^2+\sigma_e^2}{2} + \frac{\sigma_n^2-\sigma_e^2}{2}\cos2\theta + \sigma_{en}\sin2\theta . \tag{3.22}
```

A sum $A\cos x + B\sin x$ is a single wave with the amplitude $\sqrt{A^2+B^2}$ and its maximum at $x = \mathrm{atan2}(B, A)$. Therefore the largest and the smallest variance and the azimuth of the largest one are

```math
\sigma_{\max,\min}^2 = \frac{\sigma_n^2+\sigma_e^2}{2} \pm \sqrt{\left(\frac{\sigma_n^2-\sigma_e^2}{2}\right)^2 + \sigma_{en}^2}\,, \qquad
\theta_{\max} = \tfrac12\mathrm{atan2}\left(2\sigma_{en},\ \sigma_n^2-\sigma_e^2\right) . \tag{3.23}
```

They are the eigenvalues of the $2\times2$ covariance matrix, and $\theta_{\max}$ belongs to the eigenvector of the larger one. The ellipse with the semi-axes $\sigma_{\max}$ and $\sigma_{\min}$ in these directions is the **standard error ellipse** ([Ghilani, 2017][ghilani-2017], chapter 19).

Which probability does it have? Measure the errors along the two axes in units of their standard deviations. Then we have two independent normally distributed numbers with the standard deviation 1, and the ellipse is a circle with the radius $k = 1$. The probability density of the
distance $r$ from the centre is $r e^{-r^2/2}$ (the density $\tfrac{1}{2\pi}e^{-r^2/2}$ times the circumference $2\pi r$). The probability to be inside the radius $k$ is

```math
P(k) = \int_0^k r\,e^{-r^2/2}\,dr = 1 - e^{-k^2/2} . \tag{3.24}
```

For $k = 1$ this is only 39.3 %, not the 68 % of one dimension. For 95 % we need $k = \sqrt{-2\ln 0.05} = 2.45$. In three dimensions the standard ellipsoid contains only 19.9 %.

**Example.** A solution at WTZR has this covariance matrix in square millimetres:

```math
\mathbf Q_{XYZ} = \begin{pmatrix}39&1&30\\1&8&7\\30&7&59\end{pmatrix} .
```

The standard deviations of X, Y and Z are 6.2, 2.8 and 7.7 mm. What does this mean on the ground?

```python
Q_xyz = np.array([[39.0, 1.0, 30.0], [1.0, 8.0, 7.0], [30.0, 7.0, 59.0]])        # [mm^2]
Q_enu = R_ENU @ Q_xyz @ R_ENU.T
print("standard deviations east, north, up [mm]:", np.sqrt(np.diag(Q_enu)).round(2))
ve, vn, cov = Q_enu[0, 0], Q_enu[1, 1], Q_enu[0, 1]
mean, half = (vn + ve) / 2, np.hypot((vn - ve) / 2, cov)
major, minor = np.sqrt(mean + half), np.sqrt(mean - half)
azimuth = 0.5 * np.degrees(np.arctan2(2 * cov, vn - ve)) % 180
print(f"standard ellipse {major:.2f} x {minor:.2f} mm, azimuth {azimuth:.1f} deg")
print(f"95 % ellipse {2.4477 * major:.1f} x {2.4477 * minor:.1f} mm")

rng = np.random.default_rng(5)                                   # check by simulation
errors = rng.standard_normal((100_000, 2)) @ np.linalg.cholesky(Q_enu[:2, :2]).T
d2 = np.einsum("ij,jk,ik->i", errors, np.linalg.inv(Q_enu[:2, :2]), errors)
print(f"inside the standard ellipse: {100 * np.mean(d2 < 1):.1f} %")
print(f"inside the 95 % ellipse: {100 * np.mean(d2 < 2.4477 ** 2):.1f} %")
```

```text
standard deviations east, north, up [mm]: [3.02 4.05 8.97]
standard ellipse 4.31 x 2.64 mm, azimuth 25.4 deg
95 % ellipse 10.6 x 6.5 mm
inside the standard ellipse: 39.1 %
inside the 95 % ellipse: 95.0 %
```

The height is the weakest component with 9 mm, which could not be seen in the Cartesian numbers.

![Simulated horizontal errors with the standard ellipse and the 95 percent ellipse](figures/ch03-ellipse.svg)

*Simulated: 700 random errors with the covariance matrix of the example, the standard ellipse and the 95 % ellipse.*

## 3.8 What a reference frame is

### Nobody has seen the axes

So far we have pretended that the origin and the axes of ECEF are given. But there is no mark at the centre of the Earth, and the pole moves by metres every year. How does a receiver know
where the axes are? It knows it from the coordinates of the satellites. How do those know it? From stations on the ground, whose coordinates were given. The argument seems to go in a circle, and that is where reference frames come in.

There is a fundamental reason for the problem. GNSS measures distances. If we shift all stations *and* all satellites together by one metre, or rotate them together, no distance changes. **From
measurements of distances alone the origin and the orientation cannot be found**; they must be agreed. This is called the datum problem and appears again in [chapter 22](22-network-adjustment.md). (For the origin the laws of motion help: a satellite circles around the centre of mass of the Earth, so
its orbit, observed for a long time, shows where this point is. The orientation remains a matter of agreement.)

Two terms must be distinguished.

* A **reference system** is the definition on paper: the origin is the centre of mass of the Earth, the scale is that of the SI metre, the orientation is that of an older system, and it must not rotate with respect to the crust of the Earth as a whole ([Petit and Luzum, 2010][petit-luzum-2010], chapter 4).
* A **reference frame** is the realisation: a list of real points with numbers, namely their coordinates at a certain epoch and their velocities. Anybody who measures with respect to these points works in the frame.

The definition never changes, but the realisation is renewed when more and better data are available. The international system is the ITRS, and its realisations carry the year of the last data: ITRF97, ITRF2000, ..., ITRF2014, ITRF2020.

### How the ITRF is made

ITRF2020 combines the results of four space techniques ([Altamimi et al., 2023a][altamimi-2023a]). Radio telescopes observe distant quasars (VLBI), lasers measure distances to satellites (SLR), and the
satellite systems GNSS and DORIS contribute a dense network. Each has its strength. The paths of the laser satellites are controlled by gravity more purely than those of the others, therefore SLR determines the centre of mass, the origin. SLR and VLBI determine the
scale. GNSS connects everything, because its stations are everywhere. The stations at one observatory are connected by local surveying.

The result is, for each station, a position at the epoch 2015.0 and a velocity,

```math
\mathbf r(t) = \mathbf r(t_0) + \mathbf v\,(t-t_0) , \tag{3.25}
```

and, new in recent versions, also seasonal motions and the slow movement after large earthquakes.

### How the user gets into the frame

The International GNSS Service selects good GNSS stations from the ITRF and publishes its own realisation for them ([Kouba, 2015][kouba-2015], section 5.3.2): IGS20 belongs to ITRF2020 and has been used since 27 November 2022, IGS14 belonged to ITRF2014. The updates IGb20 (since February 2025) and IGc20 (announced in November 2025) contain new coordinates of single stations, but no change of origin, scale and orientation ([IGS, 2024][igs-2024]; [IGS, 2025][igs-2025]). The differences between an IGS frame and its ITRF are at the level of
the station uncertainties, and we treat them as equal. The analysis centres calculate orbits and satellite clocks with the coordinates of these stations.

* In **precise point positioning** the orbits and clocks carry the frame to the user. The position is in the frame of the products, for example IGS20, **at the epoch of the observations**.
* In **relative positioning** the base station carries the frame. The rover gets the frame and the epoch in which the coordinates of the base are given. If they are wrong by 10 cm, the rover is wrong by 10 cm, however well the baseline is determined.
* In **single point positioning** the orbits of the navigation message carry the frame. For GPS this is WGS 84. Its present realisations agree with the ITRF to a few centimetres ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 2), which is far below the accuracy of the method.

So the epoch belongs to the coordinates as the unit belongs to a number. "WTZR has $X$ = 4 075 580.242 m" is incomplete. "WTZR has $X$ = 4 075 580.242 m in IGS20 at the epoch 2024.27" is a complete statement.

## 3.9 From one frame to another

### Seven parameters

Two frames are two descriptions of the same points. What can differ? The origin (three translations), the orientation of the axes (three rotations) and the length of the metre (one scale). A transformation that allows exactly these differences leaves the shape of figures unchanged. It is called
**similarity transformation** or Helmert transformation ([Petit and Luzum, 2010][petit-luzum-2010], chapter 4):

```math
\mathbf x_2 = \mathbf T + (1 + D)\,\mathbf R\,\mathbf x_1 . \tag{3.26}
```

$\mathbf T$ is the translation, $D$ the difference of scale, a very small number, and $\mathbf R$ a rotation matrix. Between modern frames the numbers are tiny: millimetres to centimetres for $\mathbf T$, parts per billion for $D$, and
thousandths of a second of arc (milliarcseconds, mas) for the rotations. It is good to know what these units mean at the surface of the Earth, at 6371 km from the centre:

```math
1\ \text{ppb} = 10^{-9}: \ 6.4\ \text{mm}, \qquad 1\ \text{mas} = 4.848\times10^{-9}\ \text{rad}: \ 31\ \text{mm} . \tag{3.27}
```

### The rotation for small angles

We rotate the *points* by the small angles $R_X$, $R_Y$, $R_Z$ about the three axes. Take the third one. A point in the plane with the coordinates $(x, y)$ that is turned by $R_Z$ counter-clockwise gets the coordinates

```math
x' = x\cos R_Z - y\sin R_Z, \qquad y' = x\sin R_Z + y\cos R_Z .
```

For a small angle in radians $\cos R_Z \approx 1$ and $\sin R_Z \approx R_Z$. The errors of these approximations are $R_Z^2/2$ and $R_Z^3/6$; for 20 mas, which is $10^{-7}$ rad, that is $5\times10^{-15}$, or 0.03 micrometres at the surface of the Earth. So

```math
x' = x - R_Z\,y, \qquad y' = y + R_Z\,x .
```

For the rotations about the other two axes the same happens with cyclically exchanged letters: about X, $y' = y - R_Xz$ and $z' = z + R_Xy$; about Y, $z' = z - R_Yx$ and $x' = x + R_Yz$. If we perform all three one after the other, there are products such as $R_XR_Y$, which are again of the order $10^{-14}$, and we ignore them. Then
the order of the rotations does not matter, and all the changes add up:

```math
\mathbf R\,\mathbf x \approx \mathbf x + \begin{pmatrix}0&-R_Z&R_Y\\R_Z&0&-R_X\\-R_Y&R_X&0\end{pmatrix}\mathbf x = \mathbf x + \boldsymbol\rho_R\times\mathbf x, \qquad \boldsymbol\rho_R = \begin{pmatrix}R_X\\R_Y\\R_Z\end{pmatrix} . \tag{3.28}
```

A small rotation is a cross product with the vector of the rotation angles. We insert this into (3.26) and ignore the product of $D$ with the rotation as well:

```math
\boxed{\ \mathbf x_2 = \mathbf x_1 + \mathbf T + D\,\mathbf x_1 + \boldsymbol\rho_R\times\mathbf x_1\ } \tag{3.29}
```

### The trap: two conventions for the sign

We have rotated the points and left the axes where they are. Somebody else may leave the points and rotate the axes. Turning the axes by a positive angle changes the coordinates in the same way as turning the points by the negative angle. Both descriptions are in use, with the same symbols and names ([EPSG Geodetic Parameter Dataset][epsg]):

* **position vector convention**: points are rotated, matrix as in (3.28). It is used by the ITRF, by this book and by pygnsslab.
* **coordinate frame convention**: axes are rotated, all signs in the matrix are opposite.

![Left: the point is rotated by a positive angle and its y coordinate grows. Right: the axes are rotated by the same angle and the y coordinate of the point becomes smaller](figures/ch03-conventions.svg)

*The same angle with two meanings. Left: the point turns, its y coordinate grows. Right: the axes turn, the y coordinate of the fixed point in the new axes becomes smaller. The angle is strongly exaggerated.*

A mistake here doubles the rotation instead of removing it. For our European example below the error would be 1.75 m. How can you recognise the convention of a set of parameters?

1. Look at the matrix, if it is given. $-R_Z$ in the first row, second column: position vector.
2. Look for a worked example with numbers, and calculate it.
3. Think physically. Take a point on the X axis. A positive $R_Z$ in the position vector convention moves it to positive $y$, to the east.
4. Never trust the name "Helmert transformation". It says nothing about the sign.

### Fourteen parameters

The frames are realised by moving stations, and their origins, scales and orientations can drift with respect to each other. So each of the seven parameters gets a rate ([Altamimi and Collilieux, 2024][altamimi-collilieux-2024]), and there are fourteen numbers, valid for a reference epoch $t_P$:

```math
P(t) = P(t_P) + \dot P\,(t - t_P) , \qquad P \in \{T_X, T_Y, T_Z, D, R_X, R_Y, R_Z\} . \tag{3.30}
```

**The epoch to insert is that of the coordinates**, not today and not the reference epoch of the parameters.

Velocities have to be transformed as well. We differentiate (3.29) with respect to time. $\mathbf x_1$ and the parameters depend on $t$:

```math
\mathbf v_2 = \mathbf v_1 + \dot{\mathbf T} + \dot D\,\mathbf x_1 + \dot{\boldsymbol\rho}_R\times\mathbf x_1 + \underbrace{D\,\mathbf v_1 + \boldsymbol\rho_R\times\mathbf v_1}_{\text{negligible}} . \tag{3.31}
```

The last terms are $10^{-7}$ of some centimetres per year.

Transformations in the opposite direction use the inverse. Because the parameters are small, it is nearly the same formula with all signs changed. Exactly, one solves (3.29), which is a linear system $(\mathbf I + \mathbf M)\mathbf x_1 = \mathbf x_2 - \mathbf T$ with the matrix $\mathbf M$ of $D$ and $\boldsymbol\rho_R$.
Transformations between two frames A and B, for which no direct parameters exist, go through a common third one, usually the newest ITRF.

## 3.10 The plates move

The crust of the Earth consists of some large and many small plates that move over the mantle by a few centimetres per year ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 37). In the ITRF, which does not rotate with any of them, the coordinates of every station therefore change. WTZR moves by 20 mm to the
east and 15 mm to the north every year.

A stiff plate on a sphere can move in only one way: it rotates about an axis through the centre of the Earth. This is a theorem of Euler, and a consequence of the fact that a motion that preserves distances and keeps the centre fixed is a rotation. We already have the
formula. In the time $\Delta t$ the plate turns by the small angle vector $\boldsymbol\omega\Delta t$, and equation (3.28) says $\mathbf x(t+\Delta t) = \mathbf x + \boldsymbol\omega\Delta t\times\mathbf x$. Divided by $\Delta t$:

```math
\mathbf v = \boldsymbol\omega\times\mathbf x = \begin{pmatrix}\omega_Y Z - \omega_Z Y\\ \omega_Z X - \omega_X Z\\ \omega_X Y - \omega_Y X\end{pmatrix} . \tag{3.32}
```

(Here $\boldsymbol\omega$ is the rotation vector of the plate, not the phase wind-up.) Three numbers describe the horizontal motion of a whole continent. They are determined from the measured velocities of stations far from the plate boundaries. For ITRF2020 this has been done for 13 plates ([Altamimi et al., 2023b][altamimi-2023b]).

**Example.** The Eurasian plate has $\boldsymbol\omega = (-0.085, -0.519, 0.753)$ mas per year. In radians this is $(-4.121, -25.162, 36.506)\times10^{-10}$ per year. For WTZR

```math
\begin{aligned}
v_X &= (-25.162\cdot4\,801\,568 - 36.506\cdot931\,854)\times10^{-10} = -15.5\ \text{mm/yr}\\
v_Y &= (36.506\cdot4\,075\,580 + 4.121\cdot4\,801\,568)\times10^{-10} = \phantom{-}16.9\ \text{mm/yr}\\
v_Z &= (-4.121\cdot931\,854 + 25.162\cdot4\,075\,580)\times10^{-10} = \phantom{-1}9.9\ \text{mm/yr} .
\end{aligned}
```

With (3.15) this is 19.9 mm to the east, 15.0 mm to the north and 0.05 mm up. A rotation cannot move a point up on a sphere; the small rest comes from the flattening.

The model has limits. Near the boundaries the plates are not stiff. Large parts of Turkey, Greece and Italy, for example, move differently from the interior of Eurasia ([McClusky et al., 2000][mcclusky-2000]; [Nocquet and Calais, 2003][nocquet-calais-2003]). And vertical motion is not contained at all. For precise work one uses the velocity of the station itself, from a coordinate
time series ([chapter 24](24-time-series.md)). At six European stations the model agrees with the published horizontal velocities to 1 mm per year (measured with pygnsslab, see its documentation).

## 3.11 A frame that moves with Europe: ETRS89

For a land register it is a nuisance if the coordinates of all houses change by 2.5 cm every year. Therefore Europe has a system of its own, **ETRS89**. It was defined to coincide with the ITRS at the epoch 1989.0 and to move with the stable part of the Eurasian plate from
then on. Its realisations are called ETRF, for example ETRF2000, ETRF2014 and ETRF2020 ([Altamimi and Collilieux, 2024][altamimi-collilieux-2024]). In ETRS89 the interior of Europe is at rest. Many national coordinate systems in Europe rest on it. Other continents have done the same for their plates.

The transformation from ITRF2020 to ETRF2020 shows the idea in pure form. Its parameters, for the reference epoch 2015.0, are zero except for the rotations ([Altamimi and Collilieux, 2024][altamimi-collilieux-2024]):

| | $R_X$ | $R_Y$ | $R_Z$ |
|---|---:|---:|---:|
| value at 2015.0 [mas] | 2.236 | 13.494 | $-19.578$ |
| rate [mas per year] | 0.086 | 0.519 | $-0.753$ |

Compare the rates with the rotation of the Eurasian plate: they are the same numbers with the opposite sign (the difference of 0.001 is rounding). The transformation turns the plate back. And the values are the rates times 26 years, for example $0.519\cdot26 = 13.494$. 26 years before 2015 is 1989. At the
epoch 1989.0 all rotations are zero, and the two frames coincide, exactly as defined.

![Horizontal coordinates of WTZR in ITRF2020 and in ETRF2020 between 1989 and 2030](figures/ch03-drift.svg)

*Calculated with the plate motion model and the parameters of the table: horizontal coordinates of WTZR with respect to 1989.0. In ITRF2020 the station moves with the plate, in ETRF2020 it is at rest.*

This also answers the question at the beginning of the chapter. A position in IGS20 from PPP and the official position in ETRS89 differ because the plate has moved since 1989: at WTZR by 0.88 m in April 2024 if the official position is in ETRF2020, and by 0.92 m if it is in ETRF2000. Both positions are right.

The older ETRF2000 has in addition translations and a scale, because it is connected to an older ITRF. It is important in practice because many countries have adopted it. National versions of ETRS89 can differ from it by some centimetres; the national surveying agency provides the last step.

## 3.12 A complete example

### Another frame, same epoch

WTZR was determined on 9 April 2024 in IGS20. We want ETRF2000. The parameters from ITRF2020 to ETRF2000 at 2015.0 and their rates per year ([Altamimi and Collilieux, 2024][altamimi-collilieux-2024]) are, from the [EPSG Geodetic Parameter Dataset][epsg] (a public collection of the parameters of coordinate transformations),

| | $T_X$ [mm] | $T_Y$ [mm] | $T_Z$ [mm] | $D$ [ppb] | $R_X$ [mas] | $R_Y$ [mas] | $R_Z$ [mas] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2015.0 | 53.8 | 51.8 | $-82.2$ | 2.25 | 2.106 | 12.740 | $-20.592$ |
| rate | 0.1 | 0.0 | $-1.7$ | 0.11 | 0.081 | 0.490 | $-0.792$ |
| 2024.2705 | 54.727 | 51.800 | $-97.960$ | 3.270 | 2.857 | 17.283 | $-27.934$ |

*Step 1, the epoch.* 9 April is day 100 of a leap year, so $t = 2024 + 99/366 = 2024.2705$ and $t - 2015.0 = 9.2705$ years. The last row of the table is the first plus 9.2705 times the second.

*Step 2, the scale.* $D\mathbf x$ = $3.270\times10^{-9}\cdot(4\thinspace 075\thinspace 580, 931\thinspace 854, 4\thinspace 801\thinspace 568)$ m = $(13.3, 3.0, 15.7)$ mm.

*Step 3, the rotation.* In radians, $\boldsymbol\rho_R = (1.3851, 8.3788, -13.5429)\times10^{-8}$. The cross product with $\mathbf x$ is

```math
\begin{aligned}
R_Y Z - R_Z Y &= (8.3788\cdot4\,801\,568 + 13.5429\cdot931\,854)\times10^{-8} = \phantom{-}528.5\ \text{mm}\\
R_Z X - R_X Z &= (-13.5429\cdot4\,075\,580 - 1.3851\cdot4\,801\,568)\times10^{-8} = -618.5\ \text{mm}\\
R_X Y - R_Y X &= (1.3851\cdot931\,854 - 8.3788\cdot4\,075\,580)\times10^{-8} = -328.6\ \text{mm} .
\end{aligned}
```

*Step 4, the sum* with the translation:

```math
\mathbf x_2 - \mathbf x_1 = \begin{pmatrix}54.7 + 13.3 + 528.5\\51.8+3.0-618.5\\-98.0+15.7-328.6\end{pmatrix} = \begin{pmatrix}\phantom{-}596.5\\-563.7\\-410.9\end{pmatrix}\ \text{mm} .
```

The length of this vector is 0.918 m. In the local system it is 68 cm to the west, 61 cm to the south and 1 cm down. Most of it is the way that the plate has made since 1989, backwards: 70 cm to the west and 53 cm to the south, the shift to ETRF2020. The remaining 9 cm come from the translations, the scale and the slightly different rotation of ETRF2000.

### Another epoch

Now suppose that somebody needs the coordinates in ITRF2014 at the epoch 2010.0, to compare with an old solution. Two things have to change: the frame, and the time. **A transformation between frames does not change the time.** To go from 2024.27 to 2010.0 we need the velocity of the station, equation (3.25). The
safe order is:

1. bring the coordinates to the new epoch with a velocity in the *same* frame, $\mathbf x(2010.0) = \mathbf x(2024.27) + \mathbf v(2010.0 - 2024.27)$;
2. transform to the other frame with the parameters of the *new* epoch, 2010.0.

The opposite order, first the frame at 2024.27 and then the time, gives the same result if the velocity is transformed too, with (3.31). That must be so, because (3.31) is the derivative of (3.29).

```python
from pygnsslab import frames

MAS = np.pi / 180 / 3600e3
def helmert(x, t, value, rate):                                  # equations (3.29) and (3.30)
    """value: T [mm], D [ppb], R [mas] at 2015.0; rate: the same per year"""
    par = np.array(value) + np.array(rate) * (t - 2015.0)
    return x + 1e-3 * par[:3] + 1e-9 * par[3] * x + np.cross(par[4:] * MAS, x)

to_etrf2000 = ((53.8, 51.8, -82.2, 2.25, 2.106, 12.740, -20.592),
               (0.1, 0.0, -1.7, 0.11, 0.081, 0.490, -0.792))
to_itrf2014 = (-1.4, -0.9, 1.4, -0.42, 0, 0, 0), (0, -0.1, 0.2, 0, 0, 0, 0)
t = 2024 + 99 / 366

x_etrf = helmert(wtzr, t, *to_etrf2000)
print("ETRF2000 at 2024.27:", x_etrf.round(4))
print("  shift east, north, up [mm]:", (1e3 * R_ENU @ (x_etrf - wtzr)).round(1))
software = frames.transform(wtzr, "IGS20", "ETRF2000", "2024-04-09")[0]
print("  difference to pygnsslab [mm]:", np.abs(1e3 * (x_etrf - software)).max().round(4))

v = np.cross(np.array([-0.085, -0.519, 0.753]) * MAS, wtzr)      # Eurasian plate, (3.32)
print("velocity [mm/yr]:", (1e3 * v).round(2), "  east, north, up:", (1e3 * R_ENU @ v).round(2))
x_2014 = helmert(wtzr + v * (2010.0 - t), 2010.0, *to_itrf2014)
print("ITRF2014 at 2010.0: ", x_2014.round(4))
software = frames.transform(wtzr, "IGS20", "ITRF2014", "2024-04-09", plate="EURA",
                            target_epoch=2010.0)[0]
print("  difference to pygnsslab [mm]:", np.abs(1e3 * (x_2014 - software)).max().round(4))
```

```text
ETRF2000 at 2024.27: [4075580.8386  931853.5643 4801567.9156]
  shift east, north, up [mm]: [-682.4 -613.6  -12.5]
  difference to pygnsslab [mm]: 0.0
velocity [mm/yr]: [-15.48  16.86   9.87]   east, north, up: [19.88 15.03  0.05]
ITRF2014 at 2010.0:  [4075580.4598  931853.8865 4801568.1839]
  difference to pygnsslab [mm]: 0.0
```

The two frames ITRF2020 and ITRF2014 differ by only 4 mm at this place ([Altamimi et al., 2023a][altamimi-2023a]). Forgetting the epoch would cost 14.27 years times 25 mm, that is 36 cm.

## 3.13 Coordinates on a map

A surveyor wants neither X, Y, Z nor angles, but two numbers in metres on a plane: an **easting** $E$ and a **northing** $N$ (in this section these letters do not mean elevation and ambiguity). The surface of an ellipsoid cannot be spread out on a plane without distortion; try it with the peel of an orange. One can choose, however, what is to be preserved. For surveying one preserves the *angles*: a small triangle keeps its shape and only changes its
size. Such a map is called **conformal** ([Snyder, 1987][snyder-1987]).

### A first conformal map

A small step on the ellipsoid has the length $ds$ with

```math
ds^2=R_M^2\,d\varphi^2+R_N^2\cos^2\varphi\,d\lambda_g^2 , \tag{3.33}
```

$R_M$ in the direction of the meridian and $R_N\cos\varphi$, the radius of the parallel, across it. If one plots latitude and longitude directly as $x$ and $y$, squares become rectangles, because the two factors differ. We repair this with a new variable $q$ instead of the latitude, which grows just so that both factors become equal:

```math
dq=\frac{R_M}{R_N\cos\varphi}\,d\varphi\qquad\Rightarrow\qquad ds^2=R_N^2\cos^2\varphi\,(dq^2+d\lambda_g^2) . \tag{3.34}
```

In the plane with the coordinates $q$ and $\lambda_g$ a small step is the same multiple of the true length in all directions. This is a conformal map, the famous one of Mercator. With $R_M=a(1-e^2)/(1-e^2\sin^2\varphi)^{3/2}$ and $R_N$ from section 3.3 the integral can be solved (check it by differentiation):

```math
q=\mathrm{artanh}(\sin\varphi)-e\,\mathrm{artanh}(e\sin\varphi) . \tag{3.35}
```

Its scale $1/(R_N\cos\varphi)$ depends strongly on the latitude. Greenland appears as large as Africa. For surveying this is useless.

### All others: complex functions

Now a piece of mathematics that seems made for maps. Take $q$ and $\lambda_g$ as one complex number $w=q+\mathrm i\lambda_g$ and apply a function $F$ that can be differentiated:

```math
z=x+\mathrm iy=F(q+\mathrm i\lambda_g) . \tag{3.36}
```

A small step $dw$ becomes $dz=F'(w) dw$. Multiplying by a complex number means to stretch by its magnitude and to turn by its angle. Both are the same for all directions of $dw$. So the map $F$ is conformal again, *whatever* function we take (where $F'$ is not zero). We may choose $F$ such that it does what we want on one line.

What do we want? A zone extends a few degrees to the east and west of a **central meridian**. On this meridian ($\lambda_g=0$, counted from it) lengths should be true: the northing is the distance $G$ from the equator along the meridian. This fixes $F$ for real arguments, $F(q)=G(\varphi(q))$, and with it everywhere, because a differentiable complex function is determined by its values
on a line. The result is the **Transverse Mercator projection**, also named after Gauss and Krüger.

### How to compute it

The function $G(\varphi(q))$ is not elementary. [Krüger (1912)][kruger-1912] found the way in two steps.

*Step 1: a sphere.* Define a latitude $\chi$ by $q=\mathrm{artanh}(\sin\chi)$, the formula (3.35) for a sphere ($e=0$). This **conformal latitude** differs from $\varphi$ by at most 0.19°. On a sphere of radius 1 the meridian distance is simply $\chi$, so $F$ is the function $\chi(q)$, $\sin\chi=\tanh q$, now with a complex argument. Its result $\zeta'=\xi'+\mathrm i\eta'$ can be separated into

```math
\xi'=\mathrm{atan2}(\tan\chi,\ \cos\lambda_g),\qquad \eta'=\mathrm{arsinh}\frac{\sin\lambda_g}{\sqrt{\tan^2\chi+\cos^2\lambda_g}} . \tag{3.37}
```

*Step 2: back to the ellipsoid.* The true meridian distance is not proportional to $\chi$, but nearly. Write $G=R_m\mu$, where $R_m=6367.449$ km is the mean radius of the meridian and $\mu$ the **rectifying latitude**, which runs from 0 to 90° like $\chi$. The difference $\mu-\chi$ is a smooth function that is zero at the equator and at the pole and repeats itself over the globe. So it is a Fourier series of sines:

```math
\mu=\chi+\sum_{j=1}^{\infty}\alpha_j\sin2j\chi\qquad\Rightarrow\qquad \xi+\mathrm i\eta=\zeta'+\sum_{j}\alpha_j\sin2j\zeta' . \tag{3.38}
```

On the right the complex number $\zeta'$ has taken the place of $\chi$; that is all. The coefficients fall by a factor of 600 to 1100 from one to the next, $\alpha_1=8.4\times10^{-4}$, $\alpha_2=7.6\times10^{-7}$, $\alpha_3=1.2\times10^{-9}$. Krüger gave formulas for them; the program below simply computes them from the definition, as the sums that belong to a Fourier series. Finally

```math
E=E_0+k_0R_m\eta,\qquad N=N_0+k_0R_m\xi . \tag{3.39}
```

$k_0$ is the scale on the central meridian, $E_0$ and $N_0$ are constants that avoid negative numbers. With more terms of the series the errors are only some nanometres up to 3900 km from the central meridian ([Karney, 2011][karney-2011]).

### Zones

| | width | $k_0$ | $E_0$ | $N_0$ |
|---|---:|---:|---:|---:|
| UTM (Universal Transverse Mercator), zones 1 to 60 | 6° | 0.9996 | 500 km | 0, in the south 10 000 km |
| 3-degree zones, for example TM30 in Turkey | 3° | 1 | 500 km | 0 |

UTM zone $Z$ has the central meridian $6Z-183$ degrees ([EPSG Geodetic Parameter Dataset][epsg]). An easting without the zone is worthless: every zone contains the point $E=600$ km, $N=4500$ km.

### Scale and direction

The scale factor is $k=\lvert F'\rvert/(R_N\cos\varphi)$, by (3.34) and (3.36). On a sphere it is $k_0\cosh\eta'$, and with the distance $y=E-E_0$ from the central meridian, for small $y$,

```math
k\approx k_0\left(1+\frac{y^2}{2R^2}\right) . \tag{3.40}
```

At 50, 100 and 180 km this is 31, 123 and 400 parts per million. Now the number 0.9996 of UTM becomes clear: the scale is 400 ppm too small in the middle and correct at 180 km, so that the error stays within about 0.1 % over 6°. With 3-degree zones and $k_0=1$ it is at most about 200 ppm at 40° latitude.

The meridians are curved lines on the map, except the central one. The angle between true north and the northing axis is the **meridian convergence** ([Karney, 2011][karney-2011]) $\gamma$, the angle of $F'$. Approximately

```math
\gamma\approx\Delta\lambda_g\sin\varphi , \tag{3.41}
```

positive to the east of the central meridian in the northern hemisphere. An azimuth $\alpha$ on the ellipsoid becomes the grid bearing $\alpha-\gamma$.

![Left: meridians and parallels in a Transverse Mercator map; right: scale error against the distance from the central meridian for UTM and for a zone with scale one](figures/ch03-mercator.svg)

*Left: a wide strip of the northern hemisphere in the Transverse Mercator projection, lines every 10°. The central meridian is straight; the others bend towards it. Right: how much longer a line is on the map than on the ellipsoid.*

**Distances on the map are not distances on the ground.** A baseline of exactly 1 km between two points at a height of 1000 m loses 157 mm when it is projected down to the ellipsoid (factor $R/(R+h)$), and on the central meridian of UTM another 400 mm. A builder who takes the distance from UTM coordinates and measures it with a tape misses it by half a metre. Use the factor
$k R/(R+h)$, or the local system of section 3.5.

### Our own projection

```python
import numpy as np
from pygnsslab import projection

a, f = 6378137.0, 1 / 298.257223563
e = np.sqrt(f * (2 - f))

def iso(lat):
    """(3.35)"""
    return np.arctanh(np.sin(lat)) - e * np.arctanh(e * np.sin(lat))

# meridian distance by numerical integration, on a fine grid of latitudes
fine = np.linspace(0, np.pi / 2, 200001)
r_m = a * (1 - e ** 2) / (1 - e ** 2 * np.sin(fine) ** 2) ** 1.5
G = np.concatenate([[0], np.cumsum(0.5 * (r_m[1:] + r_m[:-1]) * np.diff(fine))])
radius = G[-1] / (np.pi / 2)
chi = np.arcsin(np.tanh(iso(fine[:-1])))                                 # without the pole, where q is infinite
chi, mu = np.append(chi, np.pi / 2), G / radius

# Fourier coefficients of mu - chi, with values at equally spaced chi
x = (np.arange(1000) + 0.5) / 1000 * np.pi / 2
d = np.interp(x, chi, mu - chi)
alpha = [2 * np.mean(d * np.sin(2 * j * x)) for j in (1, 2, 3)]
print(f"R_m = {radius:.3f} m, alpha =", " ".join(f"{v:.4e}" for v in alpha))

def transverse_mercator(lat, lon, lon0, k0, e0):
    chi_, dl = np.arcsin(np.tanh(iso(np.radians(lat)))), np.radians(lon - lon0)
    z = np.arctan2(np.tan(chi_), np.cos(dl)) + 1j * np.arcsinh(np.sin(dl) / np.hypot(np.tan(chi_), np.cos(dl)))
    z = z + sum(v * np.sin(2 * (j + 1) * z) for j, v in enumerate(alpha))
    return e0 + k0 * radius * z.imag, k0 * radius * z.real

lat, lon = 41.0151, 28.9795                                              # Istanbul
for name, lon0, k0 in (("utm35n", 27, 0.9996), ("tm30", 30, 1.0)):
    E, N = transverse_mercator(lat, lon, lon0, k0, 500000.0)
    p = projection.get_projection(name)
    E_, N_ = p.forward(lat, lon)
    gamma, k = p.factors(lat, lon)
    print(f"{p.name:12s}  E {E:.4f}  N {N:.4f} m   difference to pygnsslab {1e3 * np.hypot(E - E_, N - N_):.3f} mm")
    print(f"              scale {1e6 * (k - 1):+.1f} ppm, by (3.40) {1e6 * (k0 * (1 + (E - 5e5) ** 2 / 2 / 6.37e6 ** 2) - 1):+.1f};"
          f"   convergence {gamma:+.4f} deg, by (3.41) {(lon - lon0) * np.sin(np.radians(lat)):+.4f}")
```

```text
R_m = 6367449.146 m, alpha = 8.3773e-04 7.6085e-07 1.1976e-09
UTM zone 35N  E 666445.6391  N 4542320.6159 m   difference to pygnsslab 0.009 mm
              scale -59.0 ppm, by (3.40) -58.8;   convergence +1.2994 deg, by (3.41) +1.2991
TM30          E 414159.0025  N 4542751.9194 m   difference to pygnsslab 0.009 mm
              scale +90.7 ppm, by (3.40) +90.8;   convergence -0.6698 deg, by (3.41) -0.6697
```

The same point has eastings that differ by 250 km in the two zones, and a line of one kilometre is 150 mm longer in one than in the other. Nothing is wrong; it is the meaning of the numbers that differs.

## 3.14 Common mistakes

* **Forgetting the epoch.** An ITRF coordinate without an epoch is incomplete. After ten years it is 25 cm wrong in Europe, in Australia or on Pacific islands even 70 cm.
* **Mixing frames in one calculation.** The base station in ETRS89 and the PPP solution of a second point in IGS20 give a baseline that is wrong by 90 cm. For relative positioning the orbits are in the ITRF; the base should strictly be too. An error of the base position of 1 m changes a baseline of 10 km by
  about 1 m times 10 km / 20 000 km, half a millimetre, and the rotation between the frames, $1.6\times10^{-7}$ rad, turns it by 1.6 mm. So the baseline *vector* nearly survives, but the position of the rover inherits the frame of the base.
* **"My receiver works in WGS 84, so my coordinates are WGS 84."** The label in the display says little. What counts is the source of the frame: the orbits, or the base station. WGS 84 is the frame of the GPS navigation message. Coordinates that differ from it by up to 90 cm because they are in ETRS89 are often labelled "WGS 84" as well, since the ellipsoids are nearly the same.
* **Confusing ellipsoid and frame.** An ellipsoid is only a rule for calculating latitude and height from X, Y, Z, equations (3.7) and (3.9). Changing the ellipsoid changes these numbers, but it does not move the point.
* **Wrong sign of the rotations.** See section 3.9.
* **Ellipsoidal height taken as height above sea level.** Section 3.6.
* **Distances calculated from map coordinates** without the scale factor and the height, or map coordinates without their zone. Section 3.13.
* **Swapping the arguments of atan2.** Azimuth is atan2(east, north), the mathematical angle would be atan2(north, east).

## Summary

* ECEF: origin at the centre of mass, Z to the pole, X to Greenwich, rotating with the Earth.
* Geodetic latitude is the angle of the ellipsoidal normal. Equation (3.7) gives X, Y, Z from latitude, longitude and height with $R_N = a/\sqrt{1-e^2\sin^2\varphi}$; the way back is the iteration (3.9), which gains more than two digits per step.
* The matrix $\mathbf R_{\text{ENU}}$ with the rows east, north and up, equation (3.15), rotates differences into the local system; its transpose rotates back. $\alpha = \mathrm{atan2}(\Delta e,\Delta n)$, $E = \mathrm{atan2}(\Delta u, \sqrt{\Delta e^2+\Delta n^2})$.
* Covariances are rotated by $\mathbf R\mathbf Q\mathbf R^\top$. The standard error ellipse contains 39 %, the ellipse 2.45 times larger 95 %.
* GNSS heights are ellipsoidal. The height above sea level is $H = h - h_g$ with a geoid model.
* A reference system is a definition, a reference frame its realisation by points with coordinates at an epoch and velocities. GNSS results are in the frame of the orbits or of the base station.
* $\mathbf x_2 = \mathbf x_1 + \mathbf T + D\mathbf x_1 + \boldsymbol\rho_R\times\mathbf x_1$ with parameters at the epoch of the coordinates; check the sign convention of the rotations.
* Plates rotate: $\mathbf v = \boldsymbol\omega\times\mathbf x$. ETRS89 rotates with Eurasia and coincided with the ITRS in 1989.
* Changing the frame does not change the epoch; that needs a velocity.
* Transverse Mercator coordinates keep angles. Lengths change by $k\approx k_0(1+y^2/2R^2)$, directions by the meridian convergence. UTM: $k_0=0.9996$, zones of 6°.

## Exercises

**3.1** Calculate X, Y and Z for a point at latitude 0°, longitude 90°, height 100 m, and for the north pole with height 0, without a calculator as far as possible.

**3.2** Two solutions for the same antenna differ by 0.000 000 3° in latitude and 0.000 000 3° in longitude at 60° latitude. How large are the differences in millimetres?

**3.3** Show that the height of a point follows without knowledge of $h$ from $h = p\cos\varphi + Z\sin\varphi - a\sqrt{1-e^2\sin^2\varphi}$ if the latitude is known. Why is this formula good at the equator and at the poles?

**3.4** Multiply $\mathbf R_1(90^\circ-\varphi)\mathbf R_3(90^\circ+\lambda_g)$ and show that the result is (3.15).

**3.5** A station in Australia at $\varphi = -23.67^\circ$, $\lambda_g = 133.89^\circ$ moves with the Australian plate, $\boldsymbol\omega = (1.487, 1.175, 1.223)$ mas per year. Calculate its velocity in X, Y, Z and in east, north, up (a sphere of 6371 km is sufficient). How far has it moved since 2000?

**3.6** The covariance matrix of a horizontal position is $\sigma_e^2 = 25$, $\sigma_n^2 = 16$, $\sigma_{en} = 12$ mm². Calculate the axes and the azimuth of the standard ellipse, and the standard deviation in the direction with the azimuth 135°. What does the result say about the geometry?

**3.7** Prove that the two orders of section 3.12, first the epoch and then the frame, or first the frame and then the epoch, give the same result, if (3.31) is used with the "negligible" terms and the velocity and the rates are constant. Which term remains?

**3.8** (computer) Find the plates' speeds: calculate for each plate in `pygnsslab.frames.PLATES` the largest possible speed of a point on it, $\lvert\boldsymbol\omega\rvert\cdot6371$ km, and the position of the pole of rotation. Which is the fastest plate?

**3.9** (computer) Transform WTZR with the rotations in the wrong convention. How large is the error in ETRF2000? Where on the Earth would it be largest?

**3.10** A road of 5 km runs from west to east at 800 m above the ellipsoid, 90 km from the central meridian of its UTM zone. How long is it in the map? At which distance from the central meridian would map and ground agree at this height?

**3.11** Show that (3.37) satisfies $\sin(\xi'+\mathrm i\eta')=\tanh(q+\mathrm i\lambda_g)$ on the central meridian and on the equator ($q=0$). What happens on the equator at $\lambda_g=90^\circ$?

Solutions are in [appendix D](appendix-d-solutions.md).

## Where this is used

* `pygnsslab.coords`: `geodetic_to_ecef` (3.7), `ecef_to_geodetic` (3.9) with eight iterations, `enu_rotation` (3.15), `ecef_to_enu`, `enu_to_ecef`, `azimuth_elevation` (3.18), `rot1`, `rot2`, `rot3` (3.17).
* `pygnsslab.frames`: `transform` (3.29) to (3.31) between ITRF2020, 2014, 2008, 2005, 2000, 97, 96, 94 and ETRF2020, 2014, 2000, always through ITRF2020; `plate_velocity` (3.32); `PARAMETERS` and `PLATES` contain the numbers. IGS frames are treated as equal to their ITRF, and the negligible terms of (3.31) are left out.
* `positioning.adjustment`: `ellipse` calculates the error ellipse of section 3.7 from the eigenvalues. The factor for 95 % is 2.45 only if the variance factor is well known; with few redundant observations it is larger ([chapter 22](22-network-adjustment.md)). `PositionSolution.enu` gives solutions in the local system.
* `pygnsslab.projection`: `TransverseMercator` computes (3.37) to (3.39) with eight coefficients, found numerically as in our program; `utm`, `tm` and `get_projection` make the zones, `factors` gives scale and convergence without approximation.
* `pygnsslab.geoid`: `load_geoid`, `read_geoid` and `Geoid.height`, section 3.6. Other projections than Transverse Mercator are not included.
* On the command line: `pygnsslab transform` for frames and epochs, `pygnsslab coords` for the kinds of coordinates, and the options `--map` and `--geoid` of all commands that compute positions. Heights are ellipsoidal unless `--geoid` is given.

## Further reading

* [Altamimi et al. (2023a)][altamimi-2023a]: how ITRF2020 was made.
* [Altamimi et al. (2023b)][altamimi-2023b]: the plate motion model.
* [Altamimi and Collilieux (2024)][altamimi-collilieux-2024]: definition of ETRS89 and the parameters between ITRF and ETRF.
* EPSG: the dataset with the parameters of coordinate transformations.
* Petit and Luzum (eds) (2010): the conventions of the terrestrial reference system.
* [Bowring (1976)][bowring-1976]: a fast formula for the latitude.
* [Karney (2011)][karney-2011] and [Krüger (1912)][kruger-1912]: the Transverse Mercator projection.
* [Pavlis et al. (2012)][pavlis-2012]: the geoid model EGM2008.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[altamimi-collilieux-2024]: appendix-e-bibliography.md#altamimi-collilieux-2024
[bowring-1976]: appendix-e-bibliography.md#bowring-1976
[epsg]: appendix-e-bibliography.md#epsg
[ghilani-2017]: appendix-e-bibliography.md#ghilani-2017
[igs-2024]: appendix-e-bibliography.md#igs-2024
[igs-2025]: appendix-e-bibliography.md#igs-2025
[karney-2011]: appendix-e-bibliography.md#karney-2011
[keys-1981]: appendix-e-bibliography.md#keys-1981
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kruger-1912]: appendix-e-bibliography.md#kruger-1912
[mcclusky-2000]: appendix-e-bibliography.md#mcclusky-2000
[nocquet-calais-2003]: appendix-e-bibliography.md#nocquet-calais-2003
[pavlis-2012]: appendix-e-bibliography.md#pavlis-2012
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[snyder-1987]: appendix-e-bibliography.md#snyder-1987
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
