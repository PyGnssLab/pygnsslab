# 12. The Earth is not rigid: tides and loading

The ground under our feet rises and sinks twice a day by some decimetres. Nobody notices it, because everything around us moves along. A satellite notices it. This
chapter explains where the motion comes from, derives the displacement by the Moon and the Sun, treats the smaller motions caused by the wobble of the axis of rotation and by the
weight of the oceans, and says which motions remain in the coordinates.

It builds on the coordinate systems of [chapter 3](03-coordinates.md) and on the positions of celestial bodies in inertial and Earth-fixed systems ([chapter 7](07-orbits.md)).

## 12.1 Coordinates of a moving point

The coordinates in a catalogue are those of a point that moves only slowly, with the plates ([chapter 24](24-time-series.md)). The instantaneous position of the marker is

```math
\mathbf r(t) = \mathbf r_0+\dot{\mathbf r}\,(t-t_0)+\Delta\mathbf r_{\text{tide}}(t)+\Delta\mathbf r_{\text{pole}}(t)+\Delta\mathbf r_{\text{ocean}}(t)+\dots \tag{12.1}
```

The corrections $\Delta\mathbf r$ are computed with models that all users have agreed on: the **IERS Conventions** ([Petit and Luzum, 2010][petit-luzum-2010]). In the processing, the marker coordinates $\mathbf r_0$ are the unknowns. For every epoch the corrections are added before the distance to the satellite is computed.

| cause | size | periods |
|---|---|---|
| Moon and Sun deform the solid Earth | in height up to 55 cm at the equator and 45 cm in central Europe, horizontal up to 15 cm (peak to peak) | half a day, a day, two weeks, half a year |
| polar motion changes the centrifugal force | up to 2 cm | a year, 14 months |
| ocean tides load the crust | up to several cm at coasts, some mm inland | as the first |
| atmosphere, water, snow load the crust | some mm up to 2 cm | days to a year, irregular |

## 12.2 The tidal force

The gravitation of the Moon holds the Earth and the Moon on their common orbit. If the Moon attracted all parts of the Earth with the same force, all would be accelerated in the same way, and we would notice nothing, like an astronaut in free fall. But the attraction decreases with the distance. The side
facing the Moon is attracted more strongly than the centre, the far side more weakly. **The tidal force is the difference between the attraction at a point and the attraction at the centre of the Earth.**

Take a body with the mass $M_b$ at the distance $d$ from the centre of the Earth, and consider the point below it, at the radius $r$. The difference of the accelerations is

```math
\Delta a = \frac{GM_b}{(d-r)^2}-\frac{GM_b}{d^2} \approx \frac{GM_b}{d^2}\left(1+\frac{2r}{d}\right)-\frac{GM_b}{d^2} = \frac{2GM_br}{d^3} ,
```

directed towards the body, i.e. upwards. For the opposite point, $r$ is replaced by $-r$. The result is $-2GM_br/d^3$: a force *away* from the body, which is upwards again. So there are two bulges, one below the body and one on the opposite side. **This is why there are two high tides per day,** while the Earth turns once below them.

![Tidal accelerations](figures/ch12-forces.svg)

*Tidal acceleration at the surface of the Earth caused by a body on the right (computed; the length of the arrows is relative). At the two points on the line to the body it is directed upwards, on the circle in between downwards with half the size.*

For the Moon, $\Delta a=1.1\times10^{-6}$ m/s², one part in nine million of the gravity. For the Sun it is half of that. The Sun attracts the Earth almost 200 times more strongly than the Moon does, but the tidal force depends on $1/d^3$, and the Sun is 390 times farther away.

## 12.3 The tidal potential

For a general point it is easier to work with a potential, a scalar function whose gradient is the acceleration. The potential of the attraction of the body at the point $\mathbf r$ is $GM_b/\lVert\mathbf r_b-\mathbf r\rVert$. From this we have to subtract the constant acceleration of the centre, $GM_b \mathbf r_b/d^3$, whose potential is $GM_b \mathbf r\cdot\mathbf r_b/d^3$. And a constant may be subtracted so that the potential is zero at the centre:

```math
W = GM_b\left(\frac{1}{\lVert\mathbf r_b-\mathbf r\rVert}-\frac1d-\frac{\mathbf r\cdot\mathbf r_b}{d^3}\right) . \tag{12.2}
```

Let $\zeta$ be the angle at the centre of the Earth between the point and the body, i.e. $\cos\zeta=\hat{\mathbf r}\cdot\hat{\mathbf r}_b$. By the law of cosines $\lVert\mathbf r_b-\mathbf r\rVert=\sqrt{d^2-2dr\cos\zeta+r^2}$. We expand the reciprocal in powers of the small ratio $r/d$ (1/60 for the Moon). With $(1+\epsilon)^{-1/2}=1-\frac12\epsilon+\frac38\epsilon^2-\frac5{16}\epsilon^3+\dots$ and $\epsilon=-2\frac rd\cos\zeta+\frac{r^2}{d^2}$, and sorted by powers:

```math
\frac{1}{\lVert\mathbf r_b-\mathbf r\rVert} = \frac1d\left[1+\frac rd\cos\zeta+\frac{r^2}{d^2}\,\frac{3\cos^2\zeta-1}{2}+\frac{r^3}{d^3}\,\frac{5\cos^3\zeta-3\cos\zeta}{2}+\dots\right] . \tag{12.3}
```

The polynomials in $\cos\zeta$ are the **Legendre polynomials** $P_2$, $P_3$. The first two terms are exactly those that (12.2) subtracts. What remains is

```math
W = \frac{GM_b\,r^2}{d^3}P_2(\cos\zeta)+\frac{GM_b\,r^3}{d^4}P_3(\cos\zeta)+\dots \tag{12.4}
```

The tide begins with degree 2. The function $P_2(\cos\zeta)=\frac12(3\cos^2\zeta-1)$ is 1 at $\zeta=0$ and at $\zeta=180^\circ$, and $-\frac12$ at $\zeta=90^\circ$: the two bulges and the belt between them. The term of degree 3 is smaller by the factor $r/d$, 1/60 for the Moon.

**How high would the water rise?** The surface of an ocean that follows the forces at once would be a surface of equal total potential. Going up by the height $\mathcal H$ costs $g\mathcal H$, so that $g \mathcal H=W$. With $g=GM_E/R^2$ we get the **equilibrium tide**

```math
\mathcal H = \frac Wg = \underbrace{\frac{M_b}{M_E}\,R\left(\frac Rd\right)^3}_{\mathcal H_b}\,P_2(\cos\zeta) . \tag{12.5}
```

The numbers: $\mathcal H_{\text{Moon}}=0.36$ m, $\mathcal H_{\text{Sun}}=0.16$ m.

## 12.4 How the solid Earth responds

The Earth is not an ocean, but it is not rigid either. Under the tidal force it deforms elastically, like a rubber ball. Because the periods of the tides are much longer than those of the free oscillations of the Earth (below one hour), it follows practically without delay. The deformation is therefore proportional to the potential. The factors of proportionality are the **Love number** $h$ for the vertical and the **Shida number** $l$ for the horizontal displacement:

```math
u_r = h_2\,\frac{W_2}{g},\qquad \mathbf u_{\text{horizontal}} = \frac{l_2}{g}\,\nabla_\zeta W_2 , \tag{12.6}
```

where $\nabla_\zeta$ is the derivative along the unit sphere. For a rigid body $h_2=l_2=0$. A surface that follows the equilibrium tide has $h_2=1$. (If the whole Earth were fluid, the number would be even larger, because the displaced masses attract each other. We neglected this in (12.5).) The numbers of the real Earth follow from models of its interior, which seismology provides, and they are confirmed by measurements: $h_2\approx0.61$, $l_2\approx0.085$ ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7). So the ground moves by 60 % of the equilibrium tide.

To write the result as a vector we need the derivative of $\cos\zeta=\hat{\mathbf r}\cdot\hat{\mathbf r}_b$ along the sphere. If the point moves by the small horizontal vector $\mathbf t$, then $\cos\zeta$ changes by $\mathbf t\cdot\hat{\mathbf r}_b$. The gradient is therefore the horizontal part of $\hat{\mathbf r}_b$, that is $\hat{\mathbf r}_b-\cos\zeta \hat{\mathbf r}$. With $dP_2/d\cos\zeta=3\cos\zeta$:

```math
\Delta\mathbf r_{(2)} = \sum_{b}\mathcal H_b\left[h_2\,\frac{3\cos^2\zeta-1}{2}\,\hat{\mathbf r}+3\,l_2\cos\zeta\,\bigl(\hat{\mathbf r}_b-\cos\zeta\,\hat{\mathbf r}\bigr)\right] . \tag{12.7}
```

The sum goes over Moon and Sun. In the IERS Conventions this formula is called *step 1*. All we need are the directions and distances of Moon and Sun in the Earth-fixed system.

Three refinements belong to it.

**Latitude.** Because of the flattening and the rotation of the Earth the numbers depend slightly on the latitude ([Mathews et al., 1997][mathews-1997]):

```math
h_2 = 0.6078-0.0006\,P_2(\sin\varphi),\qquad l_2=0.0847+0.0002\,P_2(\sin\varphi) . \tag{12.8}
```

**Degree 3.** By the same way as (12.7), with $dP_3/d\cos\zeta=\frac{15}{2}\cos^2\zeta-\frac32$, $h_3=0.292$, $l_3=0.015$, and the additional factor $R/d$:

```math
\Delta\mathbf r_{(3)} = \sum_b\mathcal H_b\,\frac Rd\left[h_3\,\frac{5\cos^3\zeta-3\cos\zeta}{2}\,\hat{\mathbf r}+l_3\left(\frac{15}{2}\cos^2\zeta-\frac32\right)\bigl(\hat{\mathbf r}_b-\cos\zeta\,\hat{\mathbf r}\bigr)\right] . \tag{12.9}
```

It reaches about 1.7 mm for the Moon and is negligible for the Sun.

**Resonance (step 2).** The Earth has a liquid core, which can rotate about a slightly different axis than the mantle. This possible motion has a period of nearly one day in the Earth-fixed system. Tides with periods close to it excite it, and for them the Love number is different ([Mathews et al., 1997][mathews-1997]): for the largest one, the constituent $K_1$, $h_2$ is 0.52 instead of 0.61. The conventions correct this for each constituent separately, with four numbers in millimetres ([Petit and Luzum, 2010][petit-luzum-2010], table 7.3a): $R_i$ and $R_o$ for the height, in phase and out of phase with the tide, and $T_i$ and $T_o$ for the horizontal components. With the phase $\chi$ of the constituent at the place of the station the diurnal ones give

```math
\begin{aligned}
\Delta u_r&=(R_i\sin\chi+R_o\cos\chi)\,\sin 2\varphi ,\\
\Delta u_n&=(T_i\sin\chi+T_o\cos\chi)\,\cos 2\varphi ,\\
\Delta u_e&=(T_i\cos\chi-T_o\sin\chi)\,\sin\varphi .
\end{aligned}
```

The correction for $K_1$ is by far the largest, $R_i=12.00$ mm. Its phase is $\chi=\theta_G+\lambda_g+\pi$, so

```math
\Delta u_r = -0.0240\,\sin\varphi\cos\varphi\,\sin(\theta_G+\lambda_g)\ \text{m} \tag{12.10}
```

with the Greenwich sidereal time $\theta_G$. The maximum is 12 mm at the latitude 45°. (Older texts have 0.025, for example [Kouba (2015)][kouba-2015], because they start from older Love numbers.) The next ones are the neighbour of $K_1$ that comes from the turning node of the Moon's orbit, 1.73 mm, and $P_1$ with $-1.23$ mm. Without them and the others of the table, but with $K_1$, the height at 45° is wrong by 1.7 mm (RMS) and at most 5 mm; in the mean of a whole day less than 0.1 mm remains. Three more parts are below 1 mm: five long-period constituents (table 7.3b), which do not vanish in the mean of a day, a dependence of the horizontal motion on the latitude, and a small lag in time, because the Earth is not perfectly elastic. We do not derive the resonance; the numbers come from the conventions.

## 12.5 Computing the tide of a day

We need the positions of the Sun and the Moon. For tides an accuracy of 1 % is enough: 1 % of 30 cm is 3 mm. Short series of trigonometric functions fulfil this. The Sun moves on an ellipse, and the largest term of its longitude is the difference between this motion and a uniform one. The Moon is disturbed strongly by the Sun and needs more terms ([Montenbruck and Gill, 2000][montenbruck-gill-2000]). $l$, $l'$, $F$, $D$ are the angles from which all theories of the motion of the Moon are built: mean anomaly of Moon and Sun, distance of the Moon from its node, and from the Sun.

```python
import numpy as np

AU, EARTH_RADIUS = 1.495978707e11, 6378136.6
MASS = {"sun": 332946.0482, "moon": 0.0123000371}                    # relative to the Earth

def sun_and_moon(days):
    """Earth-fixed positions [m] at days since 2000-01-01 12:00 (array of n), each (n, 3); sidereal time [rad]."""
    T, rad = days / 36525, np.pi / 180
    l, ls, F, D = ((a + b * T) * rad for a, b in ((134.963, 477198.868), (357.528, 35999.050), (93.272, 483202.018), (297.850, 445267.112)))
    # ecliptic longitude, latitude and distance
    lon_s = (280.460 + 36000.770 * T + 1.915 * np.sin(ls) + 0.020 * np.sin(2 * ls)) * rad
    r_s = AU * (1.00014 - 0.01671 * np.cos(ls) - 0.00014 * np.cos(2 * ls))
    lon_m = (218.32 + 481267.883 * T + 6.29 * np.sin(l) - 1.27 * np.sin(l - 2 * D) + 0.66 * np.sin(2 * D)
             + 0.21 * np.sin(2 * l) - 0.19 * np.sin(ls) - 0.11 * np.sin(2 * F)) * rad
    lat_m = (5.13 * np.sin(F) + 0.28 * np.sin(l + F) - 0.28 * np.sin(F - l) - 0.17 * np.sin(F - 2 * D)) * rad
    parallax = (0.9508 + 0.0518 * np.cos(l) + 0.0095 * np.cos(l - 2 * D) + 0.0078 * np.cos(2 * D) + 0.0028 * np.cos(2 * l)) * rad
    r_m = 6378137 / np.sin(parallax)
    eps = (23.4393 - 0.0130 * T) * rad                                # inclination of the ecliptic
    gmst = (280.46062 + 360.98564737 * days) * rad                    # angle between equinox and Greenwich
    out = []
    for lon, lat, r in ((lon_s, 0 * lon_s, r_s), (lon_m, lat_m, r_m)):
        x, y, z = r * np.cos(lat) * np.cos(lon), r * np.cos(lat) * np.sin(lon), r * np.sin(lat)
        y, z = np.cos(eps) * y - np.sin(eps) * z, np.sin(eps) * y + np.cos(eps) * z       # to the equator
        x, y = np.cos(gmst) * x + np.sin(gmst) * y, -np.sin(gmst) * x + np.cos(gmst) * y  # to the Earth-fixed frame
        out.append(np.stack([x, y, z], axis=1))
    return out[0], out[1], gmst

def solid_tide(xyz, days):
    """Displacement (n, 3) [m] of an Earth-fixed point: degree 2 and 3 and the K1 correction."""
    sun, moon, gmst = sun_and_moon(days)
    up = xyz / np.linalg.norm(xyz)
    p2 = 1.5 * up[2]**2 - 0.5
    h2, l2, h3, l3 = 0.6078 - 0.0006 * p2, 0.0847 + 0.0002 * p2, 0.292, 0.015
    total = np.zeros((days.size, 3))
    for position, mass in ((sun, MASS["sun"]), (moon, MASS["moon"])):
        d = np.linalg.norm(position, axis=1, keepdims=True)
        body = position / d
        c = (body @ up)[:, None]
        H = mass * EARTH_RADIUS * (EARTH_RADIUS / d)**3
        side = body - c * up
        total += H * (h2 * (3 * c**2 - 1) / 2 * up + 3 * l2 * c * side)
        total += H * EARTH_RADIUS / d * (h3 * (5 * c**3 - 3 * c) / 2 * up + l3 * (7.5 * c**2 - 1.5) * side)
    lon = np.arctan2(xyz[1], xyz[0])
    return total - 0.0240 * (up[2] * np.hypot(up[0], up[1]) * np.sin(gmst + lon))[:, None] * up

def local(lat, lon):
    """Rows: east, north, up."""
    return np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                     [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

lat, lon = np.radians([46.9, 7.5])                                    # a place near Bern
frame = local(lat, lon)
station = 6371e3 * frame[2]
start = 8864.5                                                        # 2024-04-09 0 h: 8864.5 days after 2000-01-01 12 h
hours = np.arange(0, 24.01, 0.25)
enu = 1000 * solid_tide(station, start + hours / 24) @ frame.T
print("hour    east   north      up  [mm]")
for h in range(0, 25, 3):
    print("{:4d} {:7.1f} {:7.1f} {:7.1f}".format(h, *enu[4 * h]))
print(f"range of the height {np.ptp(enu[:, 2]):.0f} mm, mean of the day: north {enu[:-1, 1].mean():.0f} mm, up {enu[:-1, 2].mean():.0f} mm")
```

```text
hour    east   north      up  [mm]
   0    -7.2   -69.8    -6.9
   3   -36.0   -28.7  -113.6
   6    24.0     2.1  -156.4
   9    63.7   -36.9    33.8
  12    -0.5   -70.8   172.8
  15   -63.8   -34.8    24.7
  18   -26.3     2.9  -167.4
  21    28.5   -26.2  -136.6
  24     4.1   -61.8   -46.5
range of the height 355 mm, mean of the day: north -32 mm, up -46 mm
```

The height changes by 36 cm within hours. This day is one day after a new moon (there was a solar eclipse on 2024-04-08), when Moon and Sun act together.

![Tidal displacement during two weeks](figures/ch12-day.svg)

*Displacement by the solid Earth tide at 46.9° N, 7.5° E, computed with the functions of the example. Top: height during 16 days, from new moon to full moon. Bottom: the three components on 2024-04-09.*

We compare with pygnsslab, which uses all corrections of section 12.4 and somewhat more exact series for Sun and Moon, and with the test example that the IERS distributes with its own programme ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7). That programme contains all corrections of step 2.

```python
from pygnsslab import gtime
from pygnsslab.models.tides import solid_earth_tide
from pygnsslab.orbits.sunmoon import sun_moon_ecef

worst = 0
for h, own in zip(hours, enu):
    t = np.datetime64("2024-04-09") + np.timedelta64(int(h * 3600), "s")
    s, m = sun_moon_ecef(t)
    worst = max(worst, np.abs(1000 * frame @ solid_earth_tide(station, s, m, t=t) - own).max())
print(f"largest difference to pygnsslab during the day: {worst:.1f} mm")

xyz = np.array([4075578.385, 931852.890, 4801570.154])                # IERS test: 2009-04-13 0 h UTC, given Sun and Moon
s = np.array([137859926952.015, 54228127881.435, 23509422341.696])
m = np.array([-179996231.920, -312468450.132, -169288918.592])
result = solid_earth_tide(xyz, s, m, t=np.datetime64("2009-04-13T00:00:15"))                # GPS time was 15 s ahead of UTC
print("pygnsslab", np.round(1000 * result, 2), "mm; IERS programme [77.00 63.04 55.17] mm")
```

```text
largest difference to pygnsslab during the day: 1.6 mm
pygnsslab [77.02 63.04 55.19] mm; IERS programme [77.00 63.04 55.17] mm
```

The terms that our short function leaves out, together with its simpler series for Sun and Moon, amount to at most 1.6 mm on this day. pygnsslab agrees with the programme of the IERS to 0.03 mm.

## 12.6 Where the periods come from

The angle $\zeta$ changes while the Earth turns. Let $\delta$ be the declination of the body (its latitude on the sky) and $H$ its hour angle (the difference in longitude between body and station). Then $\cos\zeta=\sin\varphi\sin\delta+\cos\varphi\cos\delta\cos H$. We insert this into $P_2$ and use $\cos^2H=\frac12(1+\cos2H)$:

```math
P_2(\cos\zeta) = \underbrace{P_2(\sin\varphi)\,P_2(\sin\delta)}_{\text{long periods}}+\underbrace{\tfrac34\sin2\varphi\,\sin2\delta\,\cos H}_{\text{once a day}}+\underbrace{\tfrac34\cos^2\varphi\,\cos^2\delta\,\cos2H}_{\text{twice a day}} . \tag{12.11}
```

This decomposition explains the behaviour in all places.

* **Twice a day:** the largest part, strongest at the equator, zero at the poles.
* **Once a day**: strongest at 45° latitude, and only if the body is not above the equator. It makes the two high tides of a day unequal.
* **Long periods**: no dependence on the rotation of the Earth. It changes with the declination of the body, for the Moon with a period of two weeks and for the Sun of half a year. It is strongest at the poles.

![The three groups of the tide as a function of the latitude](figures/ch12-latitude.svg)

*Vertical amplitudes of the three groups of (12.11) for the largest effect of Moon and Sun together. The green band is the range in which the slow part moves while the declination changes between 0° and 23.4°.*

At new and full moon the Sun and the Moon act in the same direction, 0.36 + 0.16 m (**spring tide**). At half moon they act against each other, 0.36 − 0.16 m (**neap tide**).

Declination, distance and relative position of the bodies vary in a complicated way, but all variations are periodic. So one can write the tide as a sum of many pure oscillations, the **constituents**. They have traditional names. $M_2$ is the semi-diurnal tide of a Moon that moves uniformly in the plane of the equator. $S_2$ is that of the Sun. $K_1$, $O_1$ and $P_1$ together describe the diurnal part. We need them for ocean loading in section 12.9.

## 12.7 The mean is not zero

In (12.11) the average of the long-period part is not zero. The hour angle drops out, and $\langle P_2(\sin\delta)\rangle=\frac32\langle\sin^2\delta\rangle-\frac12$. The Sun moves on a circle that is inclined by $\varepsilon=23.44^\circ$ to the equator, so that $\sin\delta=\sin\varepsilon\sin\lambda_\odot$ and $\langle\sin^2\delta\rangle=\frac12\sin^2\varepsilon=0.079$. The Moon has nearly the same average. Hence $\langle P_2(\sin\delta)\rangle=-0.381$, and the mean displacement in height is

```math
\bar u_r = 0.6078\times(0.36+0.16)\times(-0.381)\,P_2(\sin\varphi)\approx-0.12\,P_2(\sin\varphi)\ \text{m} . \tag{12.12}
```

In words: Moon and Sun are always near the plane of the equator, and therefore attract the Earth into a slightly flatter form, for ever. This is the **permanent tide**. The conventions give ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7)

```math
\bar u_r = \bigl[-0.1206+0.0001\,P_2(\sin\varphi)\bigr]P_2(\sin\varphi),\qquad
\bar u_{\text{north}} = \bigl[-0.0252-0.0001\,P_2(\sin\varphi)\bigr]\sin2\varphi \quad[\text m] . \tag{12.13}
```

The poles are 12 cm lower and the equator is 6 cm higher than without Moon and Sun.

Should this constant part be contained in the coordinates or in the correction? Both are possible, and both exist.

* **Tide-free coordinates:** the whole displacement (12.7), including its mean, is a correction. The coordinates describe an Earth without Moon and Sun, which nobody can observe. The international reference frame ITRF and all products of the IGS use this definition, for historical reasons ([Petit and Luzum, 2010][petit-luzum-2010]). ("Conventional tide free" is the precise name, because the Earth would respond to a permanent force with other Love numbers than to a periodic one.)
* **Mean-tide coordinates:** only the variable part is a correction. The coordinates describe the mean position of the point.

At the latitude 47° the two heights differ by 36 mm. If one compares coordinates or heights from different sources, one must know which definition they use.

```python
def yearly_mean(latitude, years=18.6):
    fr = local(np.radians(latitude), 0.0)
    days = 8400 + np.arange(0, years * 365.25, 0.31)                   # the step avoids any resonance with the day
    return 1000 * (solid_tide(6371e3 * fr[2], days) @ fr.T).mean(axis=0)

for latitude in (0, 46.9, 90):
    p2 = 1.5 * np.sin(np.radians(latitude))**2 - 0.5
    mean = yearly_mean(latitude)
    print(f"latitude {latitude:4.1f}: mean of 18.6 years north {mean[1]:6.1f}, up {mean[2]:7.1f} mm; formula north "
          f"{1000 * (-0.0252 - 0.0001 * p2) * np.sin(2 * np.radians(latitude)):6.1f}, up {1000 * (-0.1206 + 0.0001 * p2) * p2:7.1f} mm")
```

```text
latitude  0.0: mean of 18.6 years north   -0.0, up    60.3 mm; formula north   -0.0, up    60.3 mm
latitude 46.9: mean of 18.6 years north  -25.2, up   -36.1 mm; formula north  -25.2, up   -36.1 mm
latitude 90.0: mean of 18.6 years north    0.0, up  -120.5 mm; formula north   -0.0, up  -120.5 mm
```

The 18.6 years are the period in which the plane of the orbit of the Moon turns once around.

## 12.8 The pole tide

The axis of rotation is not fixed in the Earth. It wanders within a circle of some ten metres diameter around a slowly drifting mean position ([chapter 3](03-coordinates.md)). With the axis the centrifugal force changes, and the Earth deforms.

The potential of the centrifugal force for the rotation vector $\boldsymbol\Omega$ is $V=\frac12\lVert\boldsymbol\Omega\times\mathbf r\rVert^2=\frac12\bigl(\Omega^2r^2-(\boldsymbol\Omega\cdot\mathbf r)^2\bigr)$. If the pole is displaced by the small angles $m_1$ towards Greenwich and $m_2$ towards 90° East, then $\boldsymbol\Omega=\Omega (m_1,m_2,1)$. A point with the colatitude $\theta=90^\circ-\varphi$ and the longitude $\lambda_g$ is at $\mathbf r=r(\sin\theta\cos\lambda_g,\sin\theta\sin\lambda_g,\cos\theta)$, therefore

```math
(\boldsymbol\Omega\cdot\mathbf r)^2 = \Omega^2r^2\bigl(\cos\theta+\sin\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\bigr)^2
\approx\Omega^2r^2\bigl(\cos^2\theta+\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\bigr) .
```

The change of the potential is the negative half of the second term:

```math
\Delta V = -\frac{\Omega^2r^2}{2}\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g) . \tag{12.14}
```

This is a function of degree 2, and the Earth answers as before: $u_r=h_2\Delta V/g$, and the horizontal components are $l_2/g$ times the derivatives. The factor is $\Omega^2r^2/(2g)\approx11.0\times10^3$ m. With $m_1$, $m_2$ in arc seconds, 1″ = $4.848\times10^{-6}$, it is 53.4 mm per arc second. Multiplied by $h_2=0.62$ and by $2l_2=0.167$ (the factor 2 comes from the derivative of $\sin2\theta$) we get 33 mm and 9 mm:

```math
\begin{aligned}
u_r &= -33\,\sin2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\ \text{mm}\\
u_{\text{south}} &= -9\,\cos2\theta\,(m_1\cos\lambda_g+m_2\sin\lambda_g)\ \text{mm}\\
u_{\text{east}} &= +9\,\cos\theta\,(m_1\sin\lambda_g-m_2\cos\lambda_g)\ \text{mm}
\end{aligned} \tag{12.15}
```

These are the formulas of the conventions ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7). The coordinates of the pole $x_p$, $y_p$ come from the files of the Earth rotation parameters. Their $y$-axis points to 90° *West*. And one counts them from a mean pole, because a permanent displacement shall be part of the coordinates:

```math
m_1 = x_p-x_s(t),\qquad m_2=-(y_p-y_s(t)) . \tag{12.16}
```

The **secular pole** is a straight line: $x_s=55.0+1.677 (t-2000)$, $y_s=320.5+3.460 (t-2000)$ milliarcseconds, $t$ in years. It replaced an earlier formula in 2018, which was cubic until 2010 and linear afterwards. The change matters: using different mean poles in the software and in the products gives a slowly growing difference of the coordinates. For a pole 0.3″ away from the secular one the height changes by up to 10 mm.

```python
def pole_tide(lat, lon, xp, yp, year):
    """East, north, up [mm]; pole coordinates in arc seconds."""
    m1 = xp - (55.0 + 1.677 * (year - 2000)) / 1000
    m2 = -(yp - (320.5 + 3.460 * (year - 2000)) / 1000)
    theta, a, b = np.pi / 2 - lat, m1 * np.cos(lon) + m2 * np.sin(lon), m1 * np.sin(lon) - m2 * np.cos(lon)
    return np.array([9 * np.cos(theta) * b, 9 * np.cos(2 * theta) * a, -33 * np.sin(2 * theta) * a])

omega, g = 7.292115e-5, 9.80
arcsec = np.pi / 180 / 3600
print(f"factor {1000 * omega**2 * 6371e3**2 / (2 * g) * arcsec:.1f} mm per arc second")
print("pole tide (east, north, up):", np.round(pole_tide(lat, lon, 0.250, 0.150, 2024.27), 2), "mm")

from pygnsslab.models import tides
own = frame @ tides.pole_tide(station, np.datetime64("2024-04-09"), 0.250 * arcsec, 0.150 * arcsec)
print("pygnsslab                  :", np.round(1000 * own, 2), "mm")
```

```text
factor 53.4 mm per arc second
pole tide (east, north, up): [-1.53  0.11 -6.13] mm
pygnsslab                  : [-1.53  0.1  -6.13] mm
```

(The software computes the displacement along the ellipsoidal normal, the example along the radius; for effects of this size this does not matter.) Polar motion consists of an annual oscillation and of the free wobble with a period of about 14 months ([Kouba, 2015][kouba-2015], section 5.2.2). The two interfere, so that the pole tide becomes large and small again in a cycle of about six years.

## 12.9 Ocean tide loading

The oceans respond to the tidal forces in a much more complicated way than the solid Earth. The continents stop the water, and basins and bays resonate. At some coasts the tide is 10 m, at others hardly noticeable. All this water has weight: one metre of water presses with $10^4$ N on every square metre, as much as a tenth of the atmosphere. **The crust sinks below the high tide and rises at low tide.** It is not the direct effect of the Moon, which section 12.4 has already dealt with, but a second, indirect one.

The deformation is calculated in two steps.

1. Seismology and elasticity theory answer the question how the surface moves if a mass of 1 kg is placed at a point. The answer depends only on the distance and is called a **Green's function**. Near the load the ground sinks, and it is pulled towards the load. The effect decreases roughly with the inverse of the distance.
2. A model of the ocean tides gives the height of the water everywhere at every time, one map per constituent. [Lyard et al. (2021)][lyard-2021] describe a modern one, obtained from satellite altimetry and hydrodynamics. The displacement of a station is the sum over all surface elements of the oceans:

   ```math
   u(\mathbf r,t) = \rho_w\int_{\text{oceans}}G\bigl(\psi(\mathbf r,\mathbf r')\bigr)\,\mathcal Z(\mathbf r',t)\,dA' \tag{12.17}
   ```

   with the density of the water $\rho_w$, the height of the tide $\mathcal Z$, the distance $\psi$ and the Green's function $G$.

[Scherneck (1991)][scherneck-1991] and [Bos and Scherneck (2013)][bos-scherneck-2013] explain this computation. A user need not carry it out. Because the response is linear, a tide with one frequency causes a displacement with the same frequency. For every station and constituent it is sufficient to know an amplitude $A$ and a phase lag $\phi$ for each of three components. Services on the internet compute them for any place ([Bos and Scherneck, 2026][bos-scherneck-2026]). They are delivered in the **BLQ** format: six lines of eleven numbers, the amplitudes in metres in the directions *up, west, south*, then the phases in degrees, for the eleven constituents

| | $M_2$ | $S_2$ | $N_2$ | $K_2$ | $K_1$ | $O_1$ | $P_1$ | $Q_1$ | $M_f$ | $M_m$ | $S_{sa}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| period | 12.42 h | 12.00 h | 12.66 h | 11.97 h | 23.93 h | 25.82 h | 24.07 h | 26.87 h | 13.66 d | 27.55 d | 182.6 d |
| origin | Moon | Sun | Moon, distance | both, declination | both, declination | Moon | Sun | Moon, distance | Moon, declination | Moon, distance | Sun, declination |

The displacement of a component is ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7)

```math
u(t) = \sum_{j=1}^{11}A_j\cos\bigl(\chi_j(t)-\phi_j\bigr) . \tag{12.18}
```

**The astronomical argument** $\chi_j(t)$ is the phase of the constituent at Greenwich. It is a combination of only a few angles that change uniformly: the solar time $t$, and the mean longitudes $s$ of the Moon, $h$ of the Sun, $p$ of the perigee of the Moon. Let us derive that of $M_2$. The mean Sun passes the meridian of Greenwich once in 24 h; its hour angle is $15^\circ t$ (counted from midnight, which for the double angle makes no difference). The Moon lags behind the Sun on the sky by $s-h$. Its hour angle is therefore $15^\circ t+h-s$. The semi-diurnal tide has the double angle:

```math
\chi_{M_2} = 2\,(15^\circ/\text h\cdot t+h-s) . \tag{12.19}
```

The angular velocity is $2 (15+0.0411-0.5490)=28.984^\circ$ per hour, that is a period of 12.42 h. This is why high tide comes 50 minutes later every day. $S_2$ is simply $2\cdot15^\circ t$. The others contain $p$, or multiples of $h$ and $s$, and constant multiples of 90° that belong to the convention.

A computation with (12.18) neglects the influence of the plane of the lunar orbit, which turns once in 18.6 years. It changes the amplitudes of some lunar constituents by 4 % ($M_2$) up to 19 % ($O_1$) and more. It also neglects hundreds of small constituents. At stations with a large loading this causes errors of some millimetres. A more complete calculation interpolates the small constituents from the large ones ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7).

```python
#              rate [rad/s]  h   s   p   constant [cycles]
ARGUMENTS = np.array([[1.40519e-4, 2, -2, 0, 0], [1.45444e-4, 0, 0, 0, 0], [1.37880e-4, 2, -3, 1, 0], [1.45842e-4, 2, 0, 0, 0],
                      [0.72921e-4, 1, 0, 0, 0.25], [0.67598e-4, 1, -2, 0, -0.25], [0.72523e-4, -1, 0, 0, -0.25], [0.64959e-4, 1, -3, 1, -0.25],
                      [0.53234e-5, 0, 2, 0, 0], [0.26392e-5, 0, 1, -1, 0], [0.03982e-5, 2, 0, 0, 0]])

def ocean_loading(day, seconds, amplitude, phase):
    """Sum of the constituents; day = midnight (datetime64[D]), h, s, p are taken at midnight."""
    n = (day - np.datetime64("1975-01-01")).astype(int) + 1
    T = (27392.500528 + 1.000000035 * n) / 36525                      # Julian centuries since 1900
    h = 279.69668 + 36000.768930485 * T + 3.03e-4 * T**2
    s = 270.434358 + 481267.88314137 * T - 0.001133 * T**2 + 1.9e-6 * T**3
    p = 334.329653 + 4069.0340329577 * T - 0.010325 * T**2 - 1.2e-5 * T**3
    chi = ARGUMENTS[:, 0] * seconds + np.radians(ARGUMENTS[:, 1:4] @ [h, s, p]) + 2 * np.pi * ARGUMENTS[:, 4]
    return np.sum(amplitude * np.cos(chi - np.radians(phase)))

print("periods [h]:", np.round(2 * np.pi / ARGUMENTS[:, 0] / 3600, 2))
# invented coefficients of the size that is found at an Atlantic coast [mm, degrees]
A = np.array([42.0, 15.0, 9.0, 4.0, 4.5, 3.5, 1.5, 0.8, 0.9, 0.5, 0.4])
PHI = np.array([-60.0, -30.0, -78.0, -32.0, -70.0, -110.0, -71.0, -160.0, 10.0, 15.0, 5.0])
day = np.datetime64("2024-04-09")
height = [ocean_loading(day, 3600 * h, A, PHI) for h in range(25)]
print("height every 3 h [mm]:", np.round(height[::3], 1))

blq_amplitude, blq_phase = np.zeros((3, 11)), np.zeros((3, 11))
blq_amplitude[0], blq_phase[0] = A / 1000, PHI
t = np.datetime64("2024-04-09T06:00:18")                              # GPS time; the arguments use UTC, 18 s less
up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
print(f"at 6 h: {height[6]:.3f} mm, pygnsslab {1000 * tides.ocean_loading(station, t, blq_amplitude, blq_phase) @ up:.3f} mm")
```

```text
periods [h]: [  12.42   12.     12.66   11.97   23.93   25.82   24.07   26.87  327.86
  661.31 4383.05]
height every 3 h [mm]: [ 48.1 -46.7 -47.1  47.3  54.3 -41.4 -57.9  35.7  61.5]
at 6 h: -47.133 mm, pygnsslab -47.133 mm
```

![Ocean loading over a month](figures/ch12-loading.svg)

*Vertical displacement by ocean loading during 30 days with the invented coefficients of the example. The beats between $M_2$ and $S_2$ produce spring and neap tides. The orange dots are the means of the days.*

Measured with pygnsslab ([guide](../docs/guide/ppp-corrections.md#ocean-tide-loading)): at the station BRST (Brest) the modelled height changes by 59 mm on 2026-11-16. A kinematic solution without the correction follows this motion with a factor of 1.03; with the correction the factor is 0.03. The zenith delays profit as well: at BRST the RMS difference from CODE decreases from 8.8 to 5.0 mm.

## 12.10 Why the average over a day does not remove everything

It is tempting to argue that a day contains two high and two low tides, so that a daily solution needs no tidal model. This is wrong for four reasons.

1. **The permanent tide.** The mean displacement (12.13) remains completely: up to 12 cm in height.
2. **Long periods.** The constituents with periods of two weeks, a month, half a year hardly change during a day. The daily mean of the solid tide varies by some centimetres during a month.
3. **The day does not contain a whole number of periods.** The mean of an oscillation $\cos(\omega t-\phi)$ over the time $\mathcal T$ has the amplitude

   ```math
   \frac{\sin(\omega\mathcal T/2)}{\omega\mathcal T/2} . \tag{12.20}
   ```

   For $M_2$ and 24 h this is 3.5 %. The phase of the rest shifts from day to day by $2\times360^\circ-24\times28.984^\circ=24.4^\circ$, so that the daily coordinates contain a spurious oscillation with a period of 14.8 days. The diurnal and semi-diurnal constituents $K_1$ and $K_2$, whose periods are close to a day and half a day, appear with periods of a year and half a year, exactly like seasonal motions ([Penna and Stewart, 2003][penna-stewart-2003]).
4. **An estimation is not a mean.** A daily solution estimates the height together with the ambiguities and the zenith delay. A periodic error enters the coordinates with weights that depend on the geometry of the satellites, which itself repeats after a sidereal day. The part that remains may be larger than (12.20). [Ray et al. (2008)][ray-2008] discuss periodic signals in the coordinates of permanent stations.

```python
T_day = 86400.0
for name, rate in (("M2", 1.40519e-4), ("N2", 1.37880e-4), ("O1", 0.67598e-4), ("K1", 0.72921e-4), ("Mf", 0.53234e-5)):
    x = rate * T_day / 2
    alias = 2 * np.pi / abs((rate * T_day + np.pi) % (2 * np.pi) - np.pi)
    print(f"{name}: {100 * abs(np.sin(x) / x):5.1f} % of the amplitude remains in a daily mean, apparent period {alias:5.1f} days")
days = start + np.arange(0, 365, 1 / 24)
daily = (1000 * solid_tide(station, days) @ frame[2]).reshape(-1, 24).mean(axis=1)
print(f"daily means of the solid tide in height, one year: {daily.min():.0f} to {daily.max():.0f} mm")
```

```text
M2:   3.5 % of the amplitude remains in a daily mean, apparent period  14.8 days
N2:   5.4 % of the amplitude remains in a daily mean, apparent period   9.6 days
O1:   7.5 % of the amplitude remains in a daily mean, apparent period  14.2 days
K1:   0.3 % of the amplitude remains in a daily mean, apparent period 365.5 days
Mf:  99.1 % of the amplitude remains in a daily mean, apparent period  13.7 days
daily means of the solid tide in height, one year: -60 to -15 mm
```

## 12.11 Baselines

Two neighbouring stations move almost in the same way. For a baseline only the difference counts. It grows with the distance, because $\zeta$ and the directions differ:

```python
hours30 = start + np.arange(0, 30, 1 / 24)
for km in (1, 10, 100, 1000):
    other = local(lat, lon + km / (6371 * np.cos(lat)))               # east of the first station
    difference = 1000 * (solid_tide(6371e3 * other[2], hours30) @ other.T - solid_tide(station, hours30) @ frame.T)
    print(f"{km:5d} km: largest difference east {np.abs(difference[:, 0]).max():6.2f}, north {np.abs(difference[:, 1]).max():6.2f}, up {np.abs(difference[:, 2]).max():6.2f} mm")
```

```text
    1 km: largest difference east   0.03, north   0.02, up   0.08 mm
   10 km: largest difference east   0.28, north   0.17, up   0.77 mm
  100 km: largest difference east   2.78, north   1.69, up   7.74 mm
 1000 km: largest difference east  27.64, north  16.42, up  76.34 mm
```

On 10 km the difference stays below 1 mm. From some tens of kilometres on, a model is necessary. Ocean loading changes faster near a coast: a station at the shore and one 100 km inland can differ by centimetres.

In precise point positioning, where nothing cancels, the full displacement counts at any time.

## 12.12 What is not modelled

* **Atmospheric loading.** A high-pressure area presses the crust down, by about 0.3 to 0.5 mm per hPa inland. With pressure variations of 30 hPa this makes about 1 cm in height within days; [Petrov and Boy (2004)][petrov-boy-2004] found up to 2 cm. Close to the sea the effect is smaller, because the water gives way below the higher pressure.
* **Hydrological loading.** Rain, snow, groundwater and lakes: some millimetres with an annual period in Europe, some centimetres in the Amazon basin or in monsoon regions ([van Dam et al., 2001][van-dam-2001]).
* **Non-tidal ocean loading.** Wind and currents pile up water: some millimetres near shallow seas.

These effects are irregular, so that they cannot be written as a sum of known oscillations. One needs weather and water data of the actual day. The IERS conventions do not recommend correcting them at the level of the observations; they give a model only for the regular daily and half-daily variation of the air pressure, an effect of about 1 mm ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7). The irregular effects remain in the coordinates, and so do other motions such as the thermal expansion of a pillar. In time series they appear as an annual oscillation, mostly in height, and as a scatter that is correlated over days. [Chapter 24](24-time-series.md) shows how one deals with them. For the interpretation it is good to know that they are not "errors": the station really moved.

## 12.13 Common mistakes

* **Wrong sign.** The displacement is added to the marker coordinates to get the instantaneous position. It is not added to the result.
* **Mixing tide-free and mean-tide coordinates**: centimetres in height.
* **Moon and Sun in the inertial system,** the station in the Earth-fixed one. The scalar product $\hat{\mathbf r}\cdot\hat{\mathbf r}_b$ needs both in the same system. An error of one hour in time turns the tide by 15°, which are some centimetres.
* **Components of the BLQ files.** They are up, *west*, *south*.
* **Ocean loading is the tide of the sea.** It is the motion of the ground, also far from the coast.
* **Correcting twice.** Some products contain a part of the displacements already, for example the correction for the centre of mass of the Earth in the ocean loading coefficients. Coefficients and orbits must fit.

## Summary

* The tidal force is the difference of the attraction at a point and at the centre of the Earth. It decreases with $1/d^3$ and causes two bulges. The Sun's part is half of the Moon's.
* The potential of degree 2, divided by $g$, is the equilibrium tide $\mathcal H_bP_2(\cos\zeta)$ with 0.36 m (Moon) and 0.16 m (Sun). The solid Earth follows with $h_2=0.61$ and $l_2=0.085$.
* The displacement vector is (12.7), plus degree 3 (2 mm) and the resonance correction, mainly of $K_1$ (up to 12 mm).
* The mean of the tide is not zero. ITRF coordinates are tide free: the whole displacement, including its mean, is a correction.
* The pole tide follows from the change of the centrifugal potential: 33 mm and 9 mm per arc second.
* Ocean loading is a sum of eleven oscillations with amplitudes and phases from BLQ files.
* A daily mean removes neither the permanent and long-period parts nor all of the short ones. $M_2$ leaves an apparent period of 14.8 days, $K_1$ one of a year.
* Loading by atmosphere and water is not corrected and appears in the time series.

## Exercises

**12.1** Compute the tidal acceleration that Venus causes at its smallest distance (mass 0.815 Earth masses, distance $4.1\times10^{10}$ m), relative to that of the Moon.

**12.2** The distance of the Moon varies between 356 500 km and 406 700 km. By which factor does the tide change?

**12.3** Verify the terms up to the second order in $r/d$ of the expansion (12.3).

**12.4** Derive (12.11) from $\cos\zeta=\sin\varphi\sin\delta+\cos\varphi\cos\delta\cos H$.

**12.5** The Moon stands in the zenith of a station at the equator, the Sun at the horizon. Compute the vertical and the horizontal displacement with (12.7), $\mathcal H=0.358$ m and 0.165 m. What changes when the Sun moves to the zenith too?

**12.6** A height in a tide-free system is 1234.567 m at the latitude 60°. What is the mean-tide height? Which height difference between a station at 60° and one at 45° results in the two systems from the permanent tide alone?

**12.7** With (12.15): at which latitudes is the pole tide in height largest, at which is it zero? Compute the largest possible vertical displacement if the pole is 0.4″ away from the secular pole.

**12.8** (computer) Compute the solid tide at your own place for one month every hour. Determine the amplitudes of $M_2$, $S_2$, $O_1$ and $K_1$ by least squares with sine and cosine terms. Why can $K_1$ and $P_1$ not be separated in one month?

## Where this is used

* `pygnsslab.models.tides`: `solid_earth_tide` (12.7 to 12.10; with `remove_permanent` also 12.13), `pole_tide` and `mean_pole` (12.15, 12.16; the older mean pole can be selected), `ocean_loading` (12.18).
* `pygnsslab.orbits.sunmoon`: positions of Sun and Moon as in section 12.5. `pygnsslab.io.blq`: reader of the coefficients.
* `pygnsslab.positioning.ppp` adds the three displacements to the marker coordinates at every epoch. The pole tide needs a file of Earth rotation parameters, ocean loading a BLQ file; without them the correction is skipped.
* Relative positioning applies the difference of the solid Earth tides between the two stations.
* `solid_earth_tide` contains step 1 with the parts out of phase and step 2 with the numbers of the tables 7.3a and 7.3b of the conventions. During one year, at five latitudes, it differs from an independent program (pyTMD 3.1.0) by at most 0.2 mm. Simplification of the ocean loading: eleven constituents without the 18.6-year modulation. Atmospheric and hydrological loading are not modelled.

## Further reading

* [Petit and Luzum (2010)][petit-luzum-2010], chapter 7: the conventions for all displacements, with the complete step 2.
* [Mathews et al. (1997)][mathews-1997]: the Love numbers and their dependence on latitude and frequency.
* [Montenbruck and Gill (2000)][montenbruck-gill-2000]: positions of the Sun and the Moon.
* [Scherneck (1991)][scherneck-1991], [Bos and Scherneck (2013)][bos-scherneck-2013]: ocean loading and Green's functions. [Bos and Scherneck (2026)][bos-scherneck-2026]: the service for coefficients. [Lyard et al. (2021)][lyard-2021]: a model of the ocean tides.
* [Ray et al. (2008)][ray-2008]: periodic signals in coordinate series.

[bos-scherneck-2013]: appendix-e-bibliography.md#bos-scherneck-2013
[bos-scherneck-2026]: appendix-e-bibliography.md#bos-scherneck-2026
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[lyard-2021]: appendix-e-bibliography.md#lyard-2021
[mathews-1997]: appendix-e-bibliography.md#mathews-1997
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[penna-stewart-2003]: appendix-e-bibliography.md#penna-stewart-2003
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[petrov-boy-2004]: appendix-e-bibliography.md#petrov-boy-2004
[ray-2008]: appendix-e-bibliography.md#ray-2008
[scherneck-1991]: appendix-e-bibliography.md#scherneck-1991
[van-dam-2001]: appendix-e-bibliography.md#van-dam-2001
