# 10. The ionosphere

Between 60 km and some 1000 km above the ground the radiation of the Sun knocks electrons out of the atoms. The free electrons change the speed of radio
waves. For GNSS signals the effect corresponds to a few metres, sometimes to more than 50 m. This chapter explains
how it arises, why the code is delayed while the phase is advanced, how two frequencies eliminate nearly all of it, what remains, and what
a receiver with a single frequency can do.

It builds on the signals of [chapter 6](06-signals.md) and the combinations of [chapter 8](08-observation-equations.md). How the electron content is *measured*
with GNSS is the subject of [chapter 23](23-atmosphere-sounding.md).

Some letters have a second meaning here. In section 10.1 $I$ is the intensity of the sunlight, $n$ the density of the atoms and $z$ a height; from section 10.3 on $n$ is the refractive index, and from
section 10.5 on $I$ is the ionospheric delay as usual. In sections 10.3 and 10.7 $E$ is the strength of the electric field; from section 10.10 on it is the elevation of the satellite. $\omega$ is an angular frequency, not the wind-up. $N_e$ is the density of the electrons.

## 10.1 What the ionosphere is

High above the ground the air is so thin that an electron, once separated from its atom, needs a long time to find a new partner. So a part of
the atoms stays ionised. Two processes compete:

* **Production.** The ultraviolet radiation of the Sun ionises atoms. It needs radiation and atoms.
* **Loss.** Electrons and ions meet and recombine. This is the more frequent, the denser both are.

High up there is much radiation but there are few atoms. Further down there are many atoms, but the radiation has been absorbed above. In between there is a height with the
greatest production. This idea can be calculated; the result is the **Chapman layer** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 6).

Let the density of the neutral atoms fall with the scale height $H$, $n(h)=n_0e^{-h/H}$. Each atom absorbs radiation with the cross-section $\sigma_a$. The Sun
stands at the zenith angle $\chi$, so that the ray crosses a layer on the length $dh/\cos\chi$. The intensity $I$ of the ray decreases on its way
down according to $dI = \sigma_a n I dh/\cos\chi$. The solution is

```math
I(h) = I_\infty\exp\left(-\frac{\sigma_a n(h) H}{\cos\chi}\right) ,
```

as one verifies by differentiation. The production rate is proportional to $n I$. We measure the height from the point $h_0$ where $\sigma_a nH=1$, in units of $H$: $z=(h-h_0)/H$. Then $\sigma_anH=e^{-z}$, and

```math
q = q_0\exp\left(1-z-\frac{e^{-z}}{\cos\chi}\right) .
```

The loss is proportional to the number of electrons times the number of ions, and as both are equal, to $N_e^2$, where $N_e$ is the density of electrons. In equilibrium the production
equals the loss, so $N_e\propto\sqrt q$:

```math
N_e(z) = N_0\exp\frac12\left(1-z-\frac{e^{-z}}{\cos\chi}\right) . \tag{10.1}
```

For the Sun in the zenith the maximum $N_0$ is at $z=0$. When the Sun is lower, the maximum moves up to $z=\ln(1/\cos\chi)$ and becomes smaller by the factor $\sqrt{\cos\chi}$
(exercise 10.1).

The real ionosphere consists of several layers, called D, E and F, because different gases absorb different radiation. For GNSS the uppermost, the F2 layer, is decisive. Its maximum lies between
250 and 400 km. There, equation (10.1) is a picture rather than a model: diffusion, winds and electric fields move the electrons. But it explains the form, a steep lower
side and a long tail above.

![Electron density as a function of the height](figures/ch10-chapman.svg)

*Chapman layers (10.1) with $h_0=350$ km and a scale height of 60 km, for the Sun in the zenith and at 70° from it. The maxima lie at 350 and 414 km. The area between the curve and the vertical axis is the electron content. It is 25 and 15 TECU.*

The quantity that matters for a radio signal is the number of electrons along its way, the **total electron content**

```math
\text{TEC} = \int N_e\,ds ,\qquad 1\ \text{TECU} = 10^{16}\ \text{electrons per m}^2 . \tag{10.2}
```

Along the slanted path to the satellite it is the *slant* TEC (STEC), on a vertical line the *vertical* TEC (VTEC).

## 10.2 A restless layer

The electron content depends on almost everything ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 39):

* **Time of day.** The production starts at sunrise. The maximum is reached at about 14 h local time. After sunset the electrons recombine slowly; the minimum comes before sunrise.
  VTEC at middle latitudes: some 5 TECU at night, 20 to 60 TECU at noon.
* **Solar activity.** The ultraviolet radiation follows the sunspot number with its cycle of about 11 years. Between minimum and maximum the VTEC changes by a factor of 3 to 5. The years 2023 to 2026 are close to a maximum.
* **Season.** The changing height of the Sun and the changing composition of the air act together. The content is often greatest around the equinoxes.
* **Latitude.** One would expect the maximum below the Sun, at the equator. Instead there are two maxima, about 15° north and south of the *magnetic* equator. During the day an electric field that points to the east
  acts together with the magnetic field, which is horizontal at the magnetic equator, and lifts the electrons to great heights. From there they slide down along the field lines to the north and to the south. This is the **equatorial anomaly**.
* **Storms.** When clouds of particles from the Sun hit the magnetic field of the Earth, the TEC can double or halve within hours, also at middle latitudes.
* **Scintillation.** After sunset, near the magnetic equator, bubbles of low density rise through the layer. At high latitudes particles that fall in along the field lines create structures too. If the structures are some hundreds of metres in size, they
  diffract the signal: amplitude and phase fluctuate within seconds. Receivers lose lock, and cycle slips are frequent ([chapter 14](14-data-quality.md)).

![Map of the vertical electron content](figures/ch10-map.svg)

*Vertical electron content on 2024-04-09 at 1 h UT from the global map of CODE (tests/data). It is noon at 165° E, and the greatest content is found two hours later, at 165° W. The two maxima lie on both sides of the magnetic equator (white line, computed with the IGRF).*

## 10.3 An electron in the field of a wave

Now we derive the refractive index. The model is simple: free electrons that a wave shakes, no collisions, no magnetic field. The ions are at least 1800 times heavier
and stay practically at rest.

The electric field of the wave at the place of an electron is $E=E_0\cos\omega t$, with $\omega=2\pi f$. The force on the electron with the charge $-e$ and the mass $m_e$ gives the equation of motion

```math
m_e\,\ddot x = -e\,E_0\cos\omega t \quad\Longrightarrow\quad x = \frac{e\,E_0}{m_e\,\omega^2}\cos\omega t = \frac{e}{m_e\omega^2}\,E . \tag{10.3}
```

The displacement has the same sign as the field, although the force has the opposite sign. This is typical of a free body: at the moment of the greatest force to the left it is farthest to the
right. In air it is the other way round. There the electrons are bound to their atoms like by springs, whose own frequency is far higher than that of the wave, and they follow the force. **This difference in sign is the reason why air
slows down the phase of a wave and the ionosphere speeds it up.**

A displaced charge makes a dipole. $N_e$ electrons per volume, displaced by $x$, give the polarisation $P=-N_e e x$. From electrodynamics we take the relation between polarisation and refractive index, $n^2=1+P/(\varepsilon_0E)$, with the electric constant $\varepsilon_0$. Therefore

```math
n^2 = 1-\frac{N_e\,e^2}{\varepsilon_0m_e\,\omega^2} = 1-\frac{f_p^2}{f^2},\qquad
f_p = \frac{1}{2\pi}\sqrt{\frac{N_ee^2}{\varepsilon_0m_e}} . \tag{10.4}
```

The **plasma frequency** $f_p$ is the frequency at which the electrons would oscillate by themselves. For $N_e=10^{12}\ \text{m}^{-3}$ it is 9 MHz. Waves below this frequency cannot
propagate ($n^2<0$) and are reflected; this is how short-wave radio gets around the Earth. GNSS frequencies are more than 100 times higher, so that the last term is of the order $10^{-5}$ and we can expand the root:

```math
n \approx 1-\frac12\frac{f_p^2}{f^2} = 1-\frac{\kappa\,N_e}{f^2},\qquad
\kappa = \frac{e^2}{8\pi^2\varepsilon_0m_e} = 40.308\ \text{m}^3\text{s}^{-2} . \tag{10.5}
```

The famous number 40.3 consists only of constants of nature.

```python
import numpy as np

C = 299792458.0
q_e, m_e, eps0 = 1.602176634e-19, 9.1093837e-31, 8.8541878e-12
KAPPA = q_e**2 / (8 * np.pi**2 * eps0 * m_e)
print(f"kappa = {KAPPA:.4f} m^3/s^2, plasma frequency for 1e12 electrons per m^3: {np.sqrt(2 * KAPPA * 1e12) / 1e6:.2f} MHz")
```

```text
kappa = 40.3082 m^3/s^2, plasma frequency for 1e12 electrons per m^3: 8.98 MHz
```

## 10.4 Phase velocity and group velocity

The refractive index (10.5) is *smaller* than 1. So the crests of the wave travel faster than light in vacuum, with $v_\varphi=c/n$. This does not contradict the theory of relativity. An infinitely long, regular wave carries no
information. To send a message one has to change the wave, for example with the chips of the code. The change travels with another speed.

We see this with the simplest signal that is not regular: two waves with slightly different frequencies $\omega\pm\delta\omega$ and wave numbers $k\pm\delta k$, where $k=2\pi/\lambda=n \omega/c$. Their sum is

```math
\cos\bigl((\omega+\delta\omega)t-(k+\delta k)x\bigr)+\cos\bigl((\omega-\delta\omega)t-(k-\delta k)x\bigr)
= 2\cos(\omega t-kx)\,\cos(\delta\omega\,t-\delta k\,x) .
```

The first factor is the carrier. Its crests, $\omega t-kx=\text{const}$, move with $v_\varphi=\omega/k=c/n$. The second one is the envelope, the pattern of beats. It moves with $\delta\omega/\delta k$. In the limit this is the **group velocity** $v_g=d\omega/dk$.
We write it as $c/n_g$ with a **group index** $n_g$ and differentiate $k=n\omega/c$:

```math
n_g = c\,\frac{dk}{d\omega} = n+\omega\frac{dn}{d\omega} = n+f\,\frac{dn}{df} . \tag{10.6}
```

If $n$ does not depend on the frequency, as in air, both indices are equal. In the ionosphere $n=1-\kappa N_ef^{-2}$ gives $f dn/df=+2\kappa N_ef^{-2}$, and

```math
n_g = 1+\frac{\kappa\,N_e}{f^2} . \tag{10.7}
```

The deviation from 1 has the same size and the opposite sign. The code travels with the group velocity. It arrives late by the same amount by which the phase arrives early.

![The envelope is late, the carrier is early](figures/ch10-wave-group.svg)

*A wave packet after a long way through a plasma (simulated, dispersion strongly exaggerated). The envelope arrives later than in vacuum (dashed), the marked crest of the carrier earlier.*

We check this with a numerical experiment. A pulse is composed of many frequencies, each of which travels with its own phase velocity. We work in units with $c=1$ and a carrier frequency of 1.

```python
f = 1 + np.linspace(-0.05, 0.05, 401)
amplitude = np.exp(-((f - 1) / 0.015) ** 2)
kn = 0.01                                            # kappa * N_e in these units: exaggerated
index = np.sqrt(1 - 2 * kn / f**2)
way = 1000.0
t = np.linspace(-40, 40, 8001)                       # time relative to the arrival in vacuum
phase = 2 * np.pi * (f[:, None] * (t + way) - (f * index)[:, None] * way)
envelope = np.abs((amplitude[:, None] * np.exp(1j * phase)).sum(axis=0))
print(f"arrival of the envelope {t[envelope.argmax()]:+.2f}, arrival of a crest {way * (np.sqrt(1 - 2 * kn) - 1):+.2f}, kappa N way = {kn * way:.2f}")
```

```text
arrival of the envelope +10.16, arrival of a crest -10.05, kappa N way = 10.00
```

The two small deviations from $\pm10$ come from the higher terms of the expansion, which are as large as this only because the example is exaggerated.

## 10.5 Delay and electron content

The observed distance is $\int n ds$ for the phase and $\int n_g ds$ for the code ([section 9.1](09-troposphere.md)). With (10.2) the ionospheric effect on frequency $f$ is

```math
\text{code: } +I_f,\qquad \text{phase: } -I_f,\qquad I_f = \frac{\kappa}{f^2}\,\text{STEC} . \tag{10.8}
```

This is the origin of the signs of $I$ in the observation equations of [chapter 8](08-observation-equations.md), where $I$ is the delay on the first frequency and $\mu_jI$ with $\mu_j=(f_1/f_j)^2$ that on the frequency $j$.

```python
for name, freq in (("L1/E1", 1575.42e6), ("B1I", 1561.098e6), ("E6", 1278.75e6), ("L2", 1227.60e6), ("L5/E5a", 1176.45e6)):
    per_tecu = KAPPA * 1e16 / freq**2
    print(f"{name:7s} 1 TECU = {per_tecu:.4f} m;  10 / 50 / 200 TECU = {10 * per_tecu:5.2f} / {50 * per_tecu:5.2f} / {200 * per_tecu:5.1f} m;  mu = {(1575.42e6 / freq)**2:.4f}")
```

```text
L1/E1   1 TECU = 0.1624 m;  10 / 50 / 200 TECU =  1.62 /  8.12 /  32.5 m;  mu = 1.0000
B1I     1 TECU = 0.1654 m;  10 / 50 / 200 TECU =  1.65 /  8.27 /  33.1 m;  mu = 1.0184
E6      1 TECU = 0.2465 m;  10 / 50 / 200 TECU =  2.47 / 12.33 /  49.3 m;  mu = 1.5178
L2      1 TECU = 0.2675 m;  10 / 50 / 200 TECU =  2.67 / 13.37 /  53.5 m;  mu = 1.6469
L5/E5a  1 TECU = 0.2912 m;  10 / 50 / 200 TECU =  2.91 / 14.56 /  58.2 m;  mu = 1.7933
```

Remember: **1 TECU delays L1 by 16 cm.** On a quiet night in Europe the effect is 1 m in the zenith, on a day at the equator at solar maximum 15 m in the zenith and almost three times as much at low elevations.

In terms of the phase, 1 TECU corresponds to 0.85 cycles on L1. So a change of the electron content by 1 TECU from one epoch to the next is hard to tell from a cycle slip.

## 10.6 Two frequencies eliminate it

Because the delay is proportional to $1/f^2$, we can compute it away. With $P_1=\tilde\rho+I$ and $P_2=\tilde\rho+\mu_2I$, where $\tilde\rho$ contains everything that is the same on both frequencies, multiply the first equation by $\mu_2$ and subtract the second one:

```math
P_{IF} = \frac{\mu_2P_1-P_2}{\mu_2-1} = \frac{f_1^2P_1-f_2^2P_2}{f_1^2-f_2^2} = \tilde\rho . \tag{10.9}
```

This is the **ionosphere-free combination** of [chapter 8](08-observation-equations.md). It works for the phase too, because there both signs change. The price is a noise that is about three times larger. The difference of the two frequencies gives the delay itself:

```math
I = \frac{P_2-P_1}{\mu_2-1} . \tag{10.10}
```

For GPS $\mu_2-1=0.647$. So 1 TECU changes $P_2-P_1$ by 10.5 cm.

Two frequencies thus remove the largest single error of satellite positioning without any knowledge of the ionosphere. That was the reason to give GPS a second frequency in the first place. The remainder is less than 1 cm. For millimetre accuracy we have to look at it.

## 10.7 The magnetic field: the second-order effect

The electrons do not move in empty space but in the magnetic field of the Earth. A moving charge is deflected by a magnetic field, so that the motion (10.3) changes a little. We repeat the derivation with the field.

Let the wave travel in the direction $z$, and let the magnetic field have the component $B_\parallel$ in this direction. (The components perpendicular to the ray have an effect only at the next order. We do not derive this.) GNSS signals are **right-hand circularly polarised**: the electric field has a constant magnitude and rotates, seen along the direction of propagation, clockwise, i.e. from $x$ to $y$. It is convenient to join the two components to a
complex number, $E=E_x+iE_y=E_0e^{i\omega t}$, and the same for the position of the electron, $\zeta=x+iy$.

The magnetic force on the electron is $-e \mathbf v\times\mathbf B$. With $\mathbf B=(0,0,B_\parallel)$ the cross product has the components $(v_yB_\parallel, -v_xB_\parallel)$, which as a complex number is $v_yB_\parallel-iv_xB_\parallel=-iB_\parallel(v_x+iv_y)=-iB_\parallel\dot\zeta$. The equation of motion is

```math
m_e\ddot\zeta = -eE_0e^{i\omega t}+ieB_\parallel\dot\zeta .
```

We look for a solution that rotates with the wave, $\zeta=\zeta_0e^{i\omega t}$, so that $\dot\zeta=i\omega\zeta$ and $\ddot\zeta=-\omega^2\zeta$:

```math
-m_e\omega^2\zeta_0 = -eE_0-eB_\parallel\omega\,\zeta_0
\quad\Longrightarrow\quad
\zeta_0 = \frac{e\,E_0}{m_e\omega^2\,(1-Y)},\qquad Y=\frac{eB_\parallel}{m_e\omega}=\frac{f_g}{f} . \tag{10.11}
```

The new quantity is the **gyration frequency** $f_g=eB_\parallel/(2\pi m_e)$, with which an electron circles around a field line. It is 28 GHz per tesla, or 0.8 MHz for a field of 30 µT. Compared with (10.3) the displacement is larger by $1/(1-Y)$. The rest of the derivation stays as it was:

```math
n^2 = 1-\frac{X}{1-Y},\qquad X=\frac{f_p^2}{f^2} . \tag{10.12}
```

This is the formula of Appleton and Hartree for a wave along the magnetic field. We expand to first order in the small quantity $Y$ (about $5\times10^{-4}$):

```math
n \approx 1-\frac X2(1+Y) = 1-\frac{\kappa N_e}{f^2}-\frac{\kappa N_e}{f^3}\,\frac{e\,B_\parallel}{2\pi m_e} . \tag{10.13}
```

There is the second-order term, proportional to $1/f^3$. For the group index we apply (10.6) again. A term $-b f^{-3}$ in $n$ becomes $-bf^{-3}+3bf^{-3}=+2bf^{-3}$. So the effect on the observations is

```math
\text{phase: } -\frac{s}{f^3},\qquad \text{code: } +\frac{2s}{f^3},\qquad
s = \kappa\,\frac{e}{2\pi m_e}\int N_e\,\mathbf B\cdot\mathbf k\,ds . \tag{10.14}
```

$\mathbf k$ is the unit vector in the direction of propagation, from the satellite to the receiver, and $\mathbf B\cdot\mathbf k=B_\parallel$. [Bassiri and Hajj (1993)][bassiri-hajj-1993] introduced this correction into GPS, and the IERS Conventions ([Petit and Luzum, 2010][petit-luzum-2010]) recommend it. Three properties are important.

**It does not cancel in the ionosphere-free combination.** Insert $-s/f_j^3$ into (10.9):

```math
\delta L_{IF} = -s\,\frac{f_1^{-1}-f_2^{-1}}{f_1^2-f_2^2} = -s\,\frac{f_2-f_1}{f_1f_2\,(f_1^2-f_2^2)} = +\frac{s}{f_1f_2(f_1+f_2)} ,\qquad
\delta P_{IF} = -\frac{2s}{f_1f_2(f_1+f_2)} . \tag{10.15}
```

**It is small.** The integral need not be computed along the ray, because most electrons are in a layer of some 100 km. One takes the field at the point where the ray crosses the layer, and multiplies by the STEC.

```python
GYRO = q_e / (2 * np.pi * m_e)                        # gyration frequency per tesla [Hz/T]
f1, f2 = 1575.42e6, 1227.60e6
for stec, field in ((20, 20e-6), (100, 30e-6)):
    s = KAPPA * GYRO * stec * 1e16 * field
    print(f"STEC {stec:3d} TECU, B.k = {field * 1e6:.0f} uT: phase L1 {-1000 * s / f1**3:6.2f} mm, L2 {-1000 * s / f2**3:6.2f} mm, "
          f"ionosphere-free phase {1000 * s / (f1 * f2 * (f1 + f2)):5.2f} mm, code {-2000 * s / (f1 * f2 * (f1 + f2)):6.2f} mm")
```

```text
STEC  20 TECU, B.k = 20 uT: phase L1  -1.15 mm, L2  -2.44 mm, ionosphere-free phase  0.83 mm, code  -1.67 mm
STEC 100 TECU, B.k = 30 uT: phase L1  -8.66 mm, L2 -18.30 mm, ionosphere-free phase  6.24 mm, code -12.49 mm
```

**Its sign depends on the direction.** Near the equator the magnetic field is horizontal and points to the north. Signals from the northern sky travel southwards, against the field ($\mathbf B\cdot\mathbf k<0$), those from the southern sky along it. The error has opposite signs in the north and in the south, like the
effect of a displacement of the station. No clock and no troposphere parameter can absorb this.

We simulate it. The field is that of a **dipole**, a bar magnet at the centre of the Earth, which is a good first approximation of the real one. With the unit vector $\hat{\mathbf r}$ to the point and the unit vector $\hat{\mathbf z}$ along the axis

```math
\mathbf B = B_0\left(\frac{R}{r}\right)^3\left(\hat{\mathbf z}-3(\hat{\mathbf z}\cdot\hat{\mathbf r})\,\hat{\mathbf r}\right),\qquad B_0\approx3.0\times10^{-5}\ \text T . \tag{10.16}
```

```python
def second_order_shift(latitude, vtec, n=3000):
    """Error of north, up and clock [mm] of an ionosphere-free phase solution."""
    phi, R, layer = np.radians(latitude), 6371e3, 6371e3 + 450e3
    up = np.array([np.cos(phi), 0, np.sin(phi)])
    north, east = np.array([-np.sin(phi), 0, np.cos(phi)]), np.array([0, 1.0, 0])
    s0 = np.sin(np.radians(7))
    se = s0 + (1 - s0) * (np.arange(n) + 0.5) / n                   # satellites uniform above 7 degrees
    az = np.radians(137.50776) * np.arange(n)
    ce = np.sqrt(1 - se**2)
    u = np.outer(ce * np.sin(az), east) + np.outer(ce * np.cos(az), north) + np.outer(se, up)
    point = R * up + u * (np.sqrt((R * se)**2 - R**2 + layer**2) - R * se)[:, None]
    ph = point / layer
    B = 30e-6 * (R / layer)**3 * (np.array([0, 0, 1.0]) - 3 * ph[:, 2:] * ph)
    stec = vtec * 1e16 / np.sum(u * ph, axis=1)
    s = KAPPA * GYRO * stec * np.sum(B * -u, axis=1)
    error = s / (f1 * f2 * (f1 + f2))
    A = np.column_stack([-u @ east, -u @ north, -u @ up, np.ones(n)])
    W = se**2
    x = np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * error))
    return 1000 * x[1:]

for latitude in (0, 20, 47, -47):
    print(f"latitude {latitude:4d}: north {second_order_shift(latitude, 50.0)[0]:5.1f} mm, up {second_order_shift(latitude, 50.0)[1]:5.1f} mm, clock {second_order_shift(latitude, 50.0)[2]:5.1f} mm")
```

```text
latitude    0: north   3.0 mm, up  -0.0 mm, clock  -0.0 mm
latitude   20: north   2.8 mm, up   0.3 mm, clock   2.0 mm
latitude   47: north   2.1 mm, up   0.7 mm, clock   4.4 mm
latitude  -47: north   2.1 mm, up  -0.7 mm, clock  -4.4 mm
```

For a VTEC of 50 TECU the position at the equator moves 3 mm to the north, on *both* hemispheres to the north, and the effect grows with the electron content. This is what one finds in real data. Measured with pygnsslab at twelve stations over four years ([guide](../docs/guide/ppp-corrections.md#second-order-effect-of-the-ionosphere)): without the
correction the north coordinate differs from that of CODE by 3.0 to 4.7 mm at four stations at low latitudes (Cocos Islands, Kourou, Libreville, Port Vila), with the correction by $-0.1$ to 2.3 mm. At the Cocos Islands the correlation of the difference with the TEC falls from 0.71 to 0.04. At the eight other stations the
differences are smaller, 0.3 to 1.8 mm without the correction. East and height hardly change. As the solar activity changes over the years, the neglected effect also falsifies velocities, here by up to 0.4 mm per year in north.

In Europe the measured effect is about 1 mm. This agrees with the simulation: the mean VTEC over the day is 15 to 25 TECU there (studies/coordinate_series/results/north_tec.txt), so that the 2.1 mm for 50 TECU shrink to 0.6 to 1.0 mm.

The orbits and clocks used here were computed by CODE with the correction. If an analysis centre leaves it out, its orbits and satellite clocks take over a part of the effect. This leads to an important rule: use the correction only with products that were computed with it. [Fritsche et al. (2005)][fritsche-2005] and [Hernández-Pajares et al. (2007)][hernandez-pajares-2007] investigated the influence on networks and orbits.

## 10.8 A model of the magnetic field

For (10.14) we need the magnetic field at the point where the signal crosses the layer. A dipole is not enough: the axis of the real field is inclined by about 10° to the axis of rotation, and there are regional anomalies such as the weak field over the South Atlantic.

The standard is the **International Geomagnetic Reference Field**, IGRF ([Alken et al., 2021][alken-2021]; [Beggan et al., 2026][beggan-2026]). It describes the field by a potential $V$ with $\mathbf B=-\nabla V$, which is a sum of **spherical harmonics**:

```math
V(r,\varphi,\lambda_g) = a\sum_{n=1}^{13}\left(\frac ar\right)^{n+1}\sum_{m=0}^{n}\bigl(g_n^m\cos m\lambda_g+h_n^m\sin m\lambda_g\bigr)\,P_n^m(\sin\varphi) \tag{10.17}
```

with $a=6371.2$ km. In this formula and in the maps of section 10.12 $\varphi$ is the *geocentric* latitude, the angle between the equator and the line to the centre of the Earth. The idea is that of a Fourier series. Any periodic function on a circle is a sum of sines and cosines of increasing frequency. Any function on a sphere is a sum of functions that are waves in longitude ($\cos m\lambda_g$, $\sin m\lambda_g$) and certain polynomials in latitude (the associated Legendre functions $P_n^m$, here with the scaling that is called Schmidt semi-normalised). The **degree** $n$ determines the fineness of the pattern: a wavelength of
about 40 000 km divided by $n$ on the surface. The factor $(a/r)^{n+1}$ says that fine patterns fade more quickly with the distance from the source, which lies in the core. The same functions describe the gravity field in [chapter 7](07-orbits.md), the coefficients of the mapping function in [chapter 9](09-troposphere.md), and the maps of section 10.12.

The term $n=1$ is the dipole. Its largest coefficient is $g_1^0\approx-29\ 350$ nT (2025; [Beggan et al., 2026][beggan-2026]). The minus sign says that the magnetic south pole of the bar magnet is in the north, which is why the north end of a compass needle points there. The numerical values are given every five years; between them one interpolates linearly, because the field changes by up to some 100 nT per year. Degree 13 needs 195 coefficients.

```python
from pygnsslab.models.geomagnetic import MagneticField

field = MagneticField("2024-04-09")
for latitude in (0, 47, 80):
    phi, lam = np.radians([latitude, 8.0])
    up = np.array([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)])
    north = np.array([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)])
    B = 1e6 * field(6821e3 * up)
    dipole = 30 * (6371 / 6821)**3 * np.array([np.cos(phi), -2 * np.sin(phi)])
    print(f"latitude {latitude:2d}, longitude 8 E, 450 km: IGRF north {B @ north:5.1f}, up {B @ up:6.1f} uT; dipole north {dipole[0]:5.1f}, up {dipole[1]:6.1f} uT")
```

```text
latitude  0, longitude 8 E, 450 km: IGRF north  22.7, up   11.3 uT; dipole north  24.4, up   -0.0 uT
latitude 47, longitude 8 E, 450 km: IGRF north  17.9, up  -34.8 uT; dipole north  16.7, up  -35.8 uT
latitude 80, longitude 8 E, 450 km: IGRF north   5.2, up  -45.5 uT; dipole north   4.2, up  -48.1 uT
```

## 10.9 What is left then

* **Third order.** The next term in the expansion of the root (10.4) is $-X^2/8$. It gives a phase effect of $-\frac{\kappa^2}{2f^4}\int N_e^2 ds$ (exercise 10.4). For a STEC of 100 TECU this is about 0.3 mm on L1, only in extreme conditions more than 1 mm.
* **Bending.** As the index changes with the height, the ray is curved, differently on each frequency. The path becomes longer, and the two signals pass different electrons. This matters below 10° elevation at high TEC, where it reaches some millimetres to a centimetre ([Petit and Luzum, 2010][petit-luzum-2010], chapter 9).
* **Diffraction** during scintillation. Here the picture of a single ray fails, and no combination of frequencies helps.

## 10.10 A thin layer instead of a volume

With one frequency we need a value for the electron content from outside. Maps cannot contain the density at every height. One therefore imagines that all electrons are concentrated in an infinitely thin shell at the height $H_I$, usually 350 to 450 km. This is the **single layer model** ([Schaer, 1999][schaer-1999]). A signal then has a well-defined **pierce point**, where it crosses the shell, and at this point a
zenith angle $z'$ that is smaller than the zenith angle $z=90^\circ-E$ at the receiver.

![Geometry of the single layer model](figures/ch10-single-layer.svg)

*Receiver, pierce point and centre of the Earth form a triangle. (Not to scale.)*

In the triangle of the figure the angle at the receiver is $180^\circ-z$, that at the pierce point $z'$, and that at the centre $\psi$. The law of sines, with $R$ the radius of the Earth, says $\sin z'/R=\sin(180^\circ-z)/(R+H_I)$, therefore

```math
\sin z' = \frac{R}{R+H_I}\sin z,\qquad \psi = z-z' . \tag{10.18}
```

A slanted path through a thin layer is longer than the vertical one by $1/\cos z'$. This is the mapping function of the ionosphere:

```math
\text{STEC} = F(E)\cdot\text{VTEC},\qquad F(E) = \frac{1}{\cos z'} = \frac{1}{\sqrt{1-\left(\frac{R}{R+H_I}\cos E\right)^2}} . \tag{10.19}
```

It is formula (9.24) of the troposphere for one single, high layer. Because the layer is so high, $F$ stays below 3 even at the horizon.

For the position of the pierce point we write its direction from the centre of the Earth as a vector. We go from the direction $\hat{\mathbf r}$ of the receiver by the angle $\psi$ into the azimuth $\alpha$:

```math
\hat{\mathbf p} = \cos\psi\,\hat{\mathbf r}+\sin\psi\,(\cos\alpha\,\hat{\mathbf n}+\sin\alpha\,\hat{\mathbf e})
```

with the unit vectors $\hat{\mathbf n}$ to the north and $\hat{\mathbf e}$ to the east. The component along the axis of the Earth is the sine of the latitude, the component along $\hat{\mathbf e}$ gives the difference of the longitudes:

```math
\sin\varphi_p = \sin\varphi\cos\psi+\cos\varphi\sin\psi\cos\alpha,\qquad
\sin(\lambda_p-\lambda_g) = \frac{\sin\psi\,\sin\alpha}{\cos\varphi_p} . \tag{10.20}
```

At an elevation of 20° the pierce point is almost 9° away from the receiver, some 950 km. A satellite in the south thus "sees" the ionosphere of a quite different region.

The real layer is thick, and its electrons are not concentrated at the height of the maximum. The analysis centre CODE therefore uses a slightly changed function, the *modified single layer model*:

```math
F(z) = \frac{1}{\sqrt{1-\left(\frac{R}{R+H_m}\sin(\alpha_mz)\right)^2}},\qquad H_m=506.7\ \text{km},\quad\alpha_m=0.9782 . \tag{10.21}
```

The two numbers were chosen so that the function agrees best with an integration through a thick layer. [Schaer (1999)][schaer-1999] treats these mapping functions in detail.

```python
R = 6371e3
print("elevation   pierce point at   F (450 km)   F (modified)")
for el in (90, 60, 30, 20, 10, 5):
    z = np.radians(90 - el)
    zp = np.arcsin(R / (R + 450e3) * np.sin(z))
    modified = 1 / np.sqrt(1 - (R / (R + 506.7e3) * np.sin(0.9782 * z))**2)
    print(f"{el:6d} {np.degrees(z - zp):14.1f} deg {1 / np.cos(zp):12.3f} {modified:12.3f}")
```

```text
elevation   pierce point at   F (450 km)   F (modified)
    90            0.0 deg        1.000        1.000
    60            2.2 deg        1.131        1.122
    30            6.0 deg        1.701        1.636
    20            8.6 deg        2.087        1.971
    10           13.1 deg        2.549        2.374
     5           16.5 deg        2.730        2.547
```

The single layer is the weakest point of all models with one frequency. At low elevations a wrong height of the layer or a horizontal gradient of the density causes errors of several TECU.

## 10.11 The Klobuchar model

GPS satellites broadcast eight numbers from which every receiver can compute a delay ([Klobuchar, 1987][klobuchar-1987]). The model was designed for the processors of the 1970s. It describes the vertical delay on L1 as a constant at night and one half of a cosine wave during the day, with the maximum at 14 h local time. Amplitude $A$ and period $\Pi$ depend on the magnetic latitude.

The angles are in **semicircles**: 1 semicircle is 180°. The steps are those of the interface specification ([IS-GPS-200][is-gps-200]):

1. Angle at the centre of the Earth between receiver and pierce point, for a layer at 350 km. This is an approximation of (10.18):

   ```math
   \psi = \frac{0.0137}{E+0.11}-0.022 . \tag{10.22}
   ```
2. Latitude and longitude of the pierce point, in a plane approximation. The latitude is limited to $\pm0.416$ (75°):

   ```math
   \varphi_i = \varphi+\psi\cos\alpha,\qquad \lambda_i = \lambda_g+\frac{\psi\sin\alpha}{\cos\varphi_i} .
   ```
3. Magnetic latitude. The magnetic pole lies at 291° E (1.617 semicircles), 11.5° (0.064) from the geographic one:

   ```math
   \varphi_m = \varphi_i+0.064\cos(\lambda_i-1.617) .
   ```
4. Local time at the pierce point in seconds, taken modulo 86 400: $t = 43\ 200 \lambda_i+t_{\text{GPS}}$.
5. Slant factor, an approximation of (10.19): $F=1+16 (0.53-E)^3$.
6. Amplitude and period from the eight broadcast coefficients $\alpha_n$, $\beta_n$:

   ```math
   A=\sum_{n=0}^{3}\alpha_n\varphi_m^n\ \ (\ge0),\qquad \Pi=\sum_{n=0}^{3}\beta_n\varphi_m^n\ \ (\ge72\,000\ \text s) .
   ```
7. Phase of the cosine, zero at 14 h: $x = 2\pi (t-50\ 400)/\Pi$.
8. Delay. The cosine is replaced by its series, and 5 ns (1.5 m) are the value at night:

   ```math
   I = c\,F\left(5\times10^{-9}+A\left(1-\frac{x^2}{2}+\frac{x^4}{24}\right)\right)\ \text{for}\ |x|<1.57,\qquad I = c\,F\cdot5\times10^{-9}\ \text{otherwise}. \tag{10.23}
   ```

For another frequency the result is multiplied by $\mu_j$. We calculate an example: Hawaii, 21.3° N, 157.9° W, on 2024-04-09 at 1:00 GPS time, a satellite at the elevation 40° in the azimuth 210°. The coefficients are those broadcast on this day.

```python
alpha = [2.142e-08, 1.490e-08, -1.192e-07, -5.960e-08]
beta = [1.208e+05, 3.277e+04, -2.621e+05, 1.311e+05]
latitude, longitude, elevation, azimuth, seconds = 21.3 / 180, -157.9 / 180, 40 / 180, np.radians(210), 3600.0

psi = 0.0137 / (elevation + 0.11) - 0.022
lat_i = np.clip(latitude + psi * np.cos(azimuth), -0.416, 0.416)
lon_i = longitude + psi * np.sin(azimuth) / np.cos(lat_i * np.pi)
lat_m = lat_i + 0.064 * np.cos((lon_i - 1.617) * np.pi)
local = (43200 * lon_i + seconds) % 86400
F = 1 + 16 * (0.53 - elevation)**3
A = max(sum(a * lat_m**n for n, a in enumerate(alpha)), 0)
period = max(sum(b * lat_m**n for n, b in enumerate(beta)), 72000)
x = 2 * np.pi * (local - 50400) / period
delay = F * (5e-9 + (A * (1 - x**2 / 2 + x**4 / 24) if abs(x) < 1.57 else 0))
print(f"psi {180 * psi:.2f} deg, pierce point {180 * lat_i:.2f} N {180 * lon_i:.2f} E, magnetic latitude {180 * lat_m:.2f} deg")
print(f"local time {local / 3600:.2f} h, F {F:.3f}, amplitude {A * 1e9:.1f} ns, period {period / 3600:.1f} h, x {x:.3f}")
print(f"delay {delay * 1e9:.1f} ns = {C * delay:.2f} m")

from pygnsslab.models.ionosphere import klobuchar
model = lambda az, el: float(klobuchar(np.datetime64("2024-04-09T01:00"), np.radians(21.3), np.radians(-157.9), az, el, alpha, beta))
print(f"pygnsslab: {model(azimuth, np.radians(40)):.2f} m; in the zenith {model(0, np.pi / 2):.2f} m")
```

```text
psi 3.46 deg, pierce point 18.30 N -159.72 E, magnetic latitude 18.14 deg
local time 14.35 h, F 1.466, amplitude 21.6 ns, period 33.8 h, x 0.065
delay 39.0 ns = 11.70 m
pygnsslab: 11.70 m; in the zenith 7.89 m
```

Eight numbers cannot describe the ionosphere. The design goal was to remove about half of the error (as RMS; [Klobuchar, 1987][klobuchar-1987]), and this is what it does. The global map of the same hour gives 13.1 m for the vertical delay at this place (computed in section 10.12), the Klobuchar model 7.9 m. Galileo broadcasts the parameters of another, more elaborate model (NeQuick G), BeiDou has its own ones ([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]); both are not treated in this book.

![Klobuchar model and global map over the local time](figures/ch10-klobuchar.svg)

*Vertical delay on L1 along the parallel 21.3° N on 2024-04-09, 1 h UT: Klobuchar model with the coefficients of the day and global ionosphere map of CODE.*

## 10.12 Global ionosphere maps

Several hundred permanent stations with two frequencies cover the Earth (about 300 in the maps of CODE). Each of them measures the slant TEC to 10 or 30 satellites. From these data the analysis centres compute **global ionosphere maps** (GIM) of the VTEC, usually one every one or two hours ([Hernández-Pajares et al., 2009][hernandez-pajares-2009]). The observation equation follows from (10.10), (10.19) and the code biases:

```math
P_2-P_1 = (\mu_2-1)\,\frac{\kappa}{f_1^2}\,F(E)\;\text{VTEC}(\varphi_p,\lambda_p,t)+(b_{r,2}-b_{r,1})+(b^s_2-b^s_1) . \tag{10.24}
```

For VTEC one inserts a sum of spherical harmonics, in a system of coordinates that rotates with the Sun and is aligned with the magnetic field, because the ionosphere is steadiest there ([Schaer, 1999][schaer-1999]). CODE uses degree and order 15, i.e. 256 coefficients per map. Coefficients and biases are estimated together by least squares. In the equation a constant bias differs from the ionosphere only through the factor $F(E)$, which is different for every
observation. The biases of the satellites are determined up to a common constant; one demands that their sum is zero.

The maps are distributed in the **IONEX** format ([Schaer et al., 1998][schaer-1998]): VTEC on a grid of 2.5° in latitude and 5° in longitude, in units of 0.1 TECU, for a layer at 450 km.

**Interpolation in space** is bilinear as in (9.34).

**Interpolation in time.** Between two maps the ionosphere does not stand still over the Earth. It stays below the Sun, while the Earth rotates beneath it by 15° per hour. The IONEX description therefore recommends to rotate both neighbouring maps to the time of the observation before the interpolation:

```math
\text{VTEC}(\varphi,\lambda_g,t) = \frac{t_2-t}{t_2-t_1}\,V_1\bigl(\varphi,\lambda_g+\omega_S(t-t_1)\bigr)+\frac{t-t_1}{t_2-t_1}\,V_2\bigl(\varphi,\lambda_g+\omega_S(t-t_2)\bigr) \tag{10.25}
```

with $\omega_S=360^\circ$ per day. The sign: at the time $t>t_1$ our place has a later local time than at $t_1$. At $t_1$ this local time was found further *east*, so the longitude is increased.

Is this better? We test it with real maps for 0, 1 and 2 h: predict the map for 2 h from that for 0 h, and the map for 1 h from its two neighbours.

```python
from pygnsslab import io

maps = io.read_ionex("tests/data/COD0OPSFIN_20241000000_GIM_sample.INX.gz")
grid_lat = maps.lats[:, None]
weight = np.cos(np.radians(grid_lat)) * np.ones(72)                 # area of the grid cells
local_time = (1 + maps.lons[:-1] / 15) % 24

def rotated(k, hours):
    """Map k at the longitudes increased by 15 degrees per hour (3 grid steps)."""
    return np.roll(maps.tec[k][:, :-1], -int(3 * hours), axis=1)

def rms(d, where=slice(None)):
    return np.sqrt(np.sum((weight * d**2)[:, where]) / np.sum(weight[:, where]))

print(f"Hawaii at 1 h: {0.1624 * float(maps.vtec(maps.epochs[1], np.radians(21.3), np.radians(-157.9))):.1f} m of delay on L1 in the zenith")
m0, m1, m2 = (maps.tec[k][:, :-1] for k in range(3))
print(f"0 h -> 2 h:       map unchanged {rms(m0 - m2):.1f} TECU, rotated {rms(rotated(0, 2) - m2):.1f} TECU")
plain, turned = (m0 + m2) / 2 - m1, (rotated(0, 1) + rotated(2, -1)) / 2 - m1
print(f"0 h, 2 h -> 1 h:  linear {rms(plain):.1f} TECU, rotated and linear {rms(turned):.1f} TECU")
for a, b in ((4, 8), (8, 20), (20, 24)):
    k = (local_time >= a) & (local_time < b)
    print(f"   local time {a:2d} to {b} h: linear {rms(plain, k):.1f}, rotated {rms(turned, k):.1f} TECU")
```

```text
Hawaii at 1 h: 13.1 m of delay on L1 in the zenith
0 h -> 2 h:       map unchanged 9.7 TECU, rotated 8.7 TECU
0 h, 2 h -> 1 h:  linear 1.6 TECU, rotated and linear 2.9 TECU
   local time  4 to 8 h: linear 1.9, rotated 0.9 TECU
   local time  8 to 20 h: linear 1.8, rotated 1.9 TECU
   local time 20 to 24 h: linear 1.1, rotated 5.9 TECU
```

The result is instructive. If only one map is available, the rotation helps. For the interpolation it helps in the morning, where the rising TEC follows the Sun. After sunset it does harm: the crests of the anomaly follow the magnetic equator, which is not parallel to the geographic one, and what remains of them after sunset stays over the same place on the Earth. One
hour of one day proves nothing in general, but whole days show the same. From the hourly maps of 2024-04-09, 2025-11-27 and 2026-06-15 every second one was left out and predicted from its two neighbours: the errors are 1.9, 1.6 and 0.9 TECU (RMS) without the rotation, 2.2, 2.1 and 1.2 TECU with it, and 1.3, 1.3 and 0.7 TECU with *half* of it. So the ionosphere follows the Sun, but not entirely, and (10.25) is a recommendation, not a law. With maps every hour the interval is half as long, and for a smooth variation the error of a linear interpolation is four times smaller.

Outside the time of the maps (10.25) must not be continued: the weights become negative and larger than one, and after a few hours the result has no meaning. For a short time the nearest map, rotated, is the better choice. One hour beyond the last map, on the same three days, its error is 4.3, 4.3 and 2.5 TECU (RMS); the continued (10.25) gives 4.7, 4.5 and 2.8 TECU.

**Accuracy.** A map is an average over hundreds of kilometres and an hour. Its error is a few TECU, larger near the equator, over the oceans, where stations are rare, and at solar maximum. [Hernández-Pajares et al. (2009)][hernandez-pajares-2009] describe the comparison of the maps with independent data. On L1 this is 0.3 to 1 m in the zenith and twice as much at low elevations. This is good for a position with one metre accuracy. For centimetres
the map can only serve as a starting value or as a constraint for an estimated delay ([chapter 16](16-uncombined-ppp.md)). Measured with pygnsslab: in PPP with one frequency the map reduces the error of the height by a third in 24-hour sessions, from 93 to 61 mm RMS (studies/single_frequency/README.md).

## 10.13 Rate of change: ROT and ROTI

The phases on two frequencies measure *changes* of the electron content with a precision of a few hundredths of a TECU. From $L_1-L_2=(\mu_2-1)I+\text{const}$, valid while no cycle slip occurs, one obtains the **rate of TEC**

```math
\text{ROT}_k = \frac{\text{STEC}(t_k)-\text{STEC}(t_{k-1})}{t_k-t_{k-1}}\quad[\text{TECU/min}] ,\qquad
\text{STEC} = \frac{L_1-L_2}{\kappa\,(f_2^{-2}-f_1^{-2})}+\text{const} . \tag{10.26}
```

The ambiguities and all constant biases drop out in the difference. A smooth ROT comes from the motion of the satellite and the daily variation. Irregularities make it fluctuate. As a measure of the disturbance [Pi et al. (1997)][pi-1997] defined the **ROTI**, the standard deviation of ROT in a window of five minutes:

```math
\text{ROTI} = \sqrt{\langle\text{ROT}^2\rangle-\langle\text{ROT}\rangle^2} . \tag{10.27}
```

Values below 0.05 TECU/min are quiet; above 0.5 one usually speaks of irregularities (compare [Ma and Maruyama, 2006][ma-maruyama-2006]). [Chapter 23](23-atmosphere-sounding.md) applies it.

## 10.14 Whom to trust how much

| method | what remains, zenith, L1 | remarks |
|---|---|---|
| nothing | 1 to 20 m | |
| Klobuchar | about half of it | always available, no files |
| global map | some 0.3 to 1 m | final maps after some days, predicted ones in advance |
| difference of two receivers 10 km apart | about 1 cm, in storms decimetres | [chapter 18](18-baselines.md) |
| two frequencies | below 1 cm | noise three times larger |
| two frequencies and second order | below 1 mm, more at low elevation | needs a map and a field model |

## 10.15 Common mistakes

* **The same sign for code and phase.** The most frequent programming error. The code is late, the phase is early.
* **A phase faster than light** violates nothing: the phase of a regular wave carries no information.
* **A smooth ionosphere-free residual means no ionospheric effect.** The second-order term is hidden in the coordinates.
* **VTEC multiplied by the mapping function of the troposphere.** $1/\sin E$ would give a factor of 11.5 at 5° instead of 2.7.
* **Geocentric or geodetic latitude.** The grid of the maps is geocentric. The two latitudes differ by up to 0.19°, which matters little compared with the grid spacing.
* **TEC from the code difference without the biases.** They amount to tens of TECU.

## Summary

* Solar radiation creates free electrons. They are densest at a height between 250 and 400 km. The content follows the time of day, the solar cycle and the magnetic field.
* Free electrons lower the refractive index: $n=1-\kappa N_e/f^2$, $\kappa=40.308\ \text{m}^3\text s^{-2}$. The phase is faster, the group is slower, $n_g=n+f dn/df$.
* Delay of the code, advance of the phase: $I_f=\kappa \text{STEC}/f^2$. 1 TECU is 16.2 cm on L1.
* The ionosphere-free combination removes the $1/f^2$ part. The magnetic field leaves $+s/(f_1f_2(f_1+f_2))$ in the phase, a few millimetres, which move positions near the equator to the north.
* Single layer model: $\sin z'=\frac{R}{R+H_I}\sin z$, $F=1/\cos z'$.
* The Klobuchar model halves the error with eight numbers. Global maps reach some TECU.
* ROTI is the standard deviation of the rate of the TEC over five minutes.

## Exercises

**10.1** Show that the electron density (10.1) has its maximum at $z=\ln(1/\cos\chi)$ and that the maximum is $N_0\sqrt{\cos\chi}$. Compute both for $\chi=70^\circ$.

**10.2** A code observation on L1 is 6.8 m shorter than the one on L2 to the same satellite (biases are known and removed). Compute the delay on L1, the STEC, and the ionosphere-free distance if $P_1=22\ 345\ 678.90$ m.

**10.3** Show directly from (10.4) that $n\cdot n_g=1$ holds exactly for a plasma without a magnetic field.

**10.4** Derive the third-order phase effect $-\frac{\kappa^2}{2f^4}\int N_e^2ds$ from (10.4), and the third-order effect on the code. Estimate both on L1 for STEC = 200 TECU, if $\int N_e^2ds\approx0.66 N_{\max} \text{STEC}$ and $N_{\max}=3\times10^{12}\ \text m^{-3}$.

**10.5** With three frequencies one can form a combination $\sum a_jL_j$ that is free of the terms $1/f^2$ and $1/f^3$. Write down the three equations for $a_1,a_2,a_3$. (Computer) Solve them for L1, L2, L5 and compute the noise factor $\sqrt{\sum a_j^2}$. Is this combination useful?

**10.6** At which elevation is the slant TEC twice the vertical one, for a layer at 450 km? Where does the pierce point of a satellite lie that a receiver at 47° N, 8° E sees at this elevation exactly in the south?

**10.7** (computer) Add an observation from the south with an elevation of 15° to the worked example of section 10.11 and compute the delays for all hours of the day. Between which local times does the model differ from its night value?

**10.8** (computer) Simulate one hour of STEC values every 30 s as a smooth parabola plus a random walk with 0.3 TECU per step during the second half. Compute ROT and ROTI. What does a cycle slip of one cycle on both frequencies do to ROTI?

## Where this is used

* `pygnsslab.models.ionosphere`: `klobuchar` (section 10.11), `slm_mapping` (10.19), `pierce_point` (10.18, 10.20), `tec_to_delay` (10.8), `SecondOrderIonosphere` (10.14: field and VTEC at the pierce point, mapping $1/\cos z'$ at the layer).
* `pygnsslab.models.geomagnetic.MagneticField`: IGRF-14 to degree 13 (10.17), with recursions in Cartesian coordinates that have no singularity at the poles.
* `pygnsslab.io.ionex.Ionex`: `vtec` (10.25), `slant_delay` with the plain single layer function (10.19). `pygnsslab.atmosphere.ionosphere`: `slant_factor` (10.21), `roti` (10.26, 10.27), `total_electron_content`.
* The second-order correction is off by default (`--second-order`). It is applied to code and phase, and also to the combinations used for the ambiguities. The third order and the bending are not modelled.
* The magnetic latitude of the anomaly and the storms are not modelled anywhere: with two frequencies this is not necessary, with one the delay is estimated on top of the map.

## Further reading

* [Klobuchar (1987)][klobuchar-1987]: the broadcast model and its reasons.
* [Bassiri and Hajj (1993)][bassiri-hajj-1993], [Petit and Luzum (2010)][petit-luzum-2010], chapter 9: higher-order effects. [Fritsche et al. (2005)][fritsche-2005], [Hernández-Pajares et al. (2007)][hernandez-pajares-2007]: their influence on coordinates and orbits.
* [Schaer (1999)][schaer-1999]: the mapping of the ionosphere with GPS, in depth. [Schaer et al. (1998)][schaer-1998]: the IONEX format.
* [Hernández-Pajares et al. (2009)][hernandez-pajares-2009]: the global maps of the IGS and their quality.
* [Pi et al. (1997)][pi-1997]: ROTI.
* [Alken et al. (2021)][alken-2021], [Beggan et al. (2026)][beggan-2026]: the magnetic field model.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the handbook, with chapters on the ionosphere and on signal propagation.

[alken-2021]: appendix-e-bibliography.md#alken-2021
[bassiri-hajj-1993]: appendix-e-bibliography.md#bassiri-hajj-1993
[beggan-2026]: appendix-e-bibliography.md#beggan-2026
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[fritsche-2005]: appendix-e-bibliography.md#fritsche-2005
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[hernandez-pajares-2007]: appendix-e-bibliography.md#hernandez-pajares-2007
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[klobuchar-1987]: appendix-e-bibliography.md#klobuchar-1987
[ma-maruyama-2006]: appendix-e-bibliography.md#ma-maruyama-2006
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[pi-1997]: appendix-e-bibliography.md#pi-1997
[schaer-1998]: appendix-e-bibliography.md#schaer-1998
[schaer-1999]: appendix-e-bibliography.md#schaer-1999
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
