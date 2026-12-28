# 6. Signals and observations

A satellite 20 000 km away sends each of its signals with some tens of watts, about the power of a car headlight (all together 20 to 265 W, depending on the type; [Steigenberger et al., 2018][steigenberger-2018]). A receiver no
larger than a matchbox measures the distance to it with an error of some decimetres, and changes of the distance with an
error of a few millimetres. This chapter explains how that is possible: what a radio wave is, which satellites send on which
frequencies, what is written on the waves, how a receiver finds the signal in the noise and what it finally writes into
a file. It builds on [chapter 1](01-the-idea.md) (positioning from distances) and [chapter 2](02-time.md) (clocks and
time scales). At the end you can read an observation file and say what each number in it is.

## 6.1 Waves: frequency, wavelength, phase

Throw a stone into calm water. A cork on the water moves up and down, always at the same place, while the pattern of
crests runs outwards. A radio wave behaves in the same way, only that nothing material moves: the electric and the
magnetic field oscillate, and the pattern runs with the speed of light.

At a fixed place the field of a simple wave is

```math
s(t) = A\cos\big(2\pi f t + \varphi_0\big).
\tag{6.1}
```

$A$ is the **amplitude** and $f$ the **frequency**, the number of oscillations per second, measured in hertz (Hz).
The angle in the brackets is the **phase**. It grows by $2\pi$ with every oscillation. In satellite positioning we
prefer to count the phase in **cycles**: one cycle is one full oscillation, $2\pi$ rad or 360°. We write

```math
\phi(t) = f\, t + \phi_0 \quad\text{[cycles]}, \qquad s(t) = A\cos 2\pi\phi(t).
\tag{6.2}
```

The frequency is the rate of change of the phase, $f = d\phi/dt$. This small statement carries most of this
chapter.

Now let the wave travel. What we see at the distance $x$ from the transmitter at time $t$ has left the transmitter
at $t - x/c$, with $c$ = 299 792 458 m/s in vacuum. So the phase at $x$ is

```math
\phi(x,t) = f\Big(t - \frac{x}{c}\Big) + \phi_0 = f t - \frac{x}{\lambda} + \phi_0,
\qquad \lambda = \frac{c}{f}.
\tag{6.3}
```

$\lambda$ is the **wavelength**, the distance between two crests at one moment. For the best-known GPS signal,
$f$ = 1575.42 MHz, it is

```math
\lambda = \frac{299\,792\,458\ \text{m/s}}{1\,575\,420\,000\ \text{1/s}} = 0.1903\ \text{m}.
```

Equation (6.3) already contains the idea of precise positioning. Between the satellite and the receiver there are
$x/\lambda$ cycles, about 110 million. If the distance grows by one wavelength, 19 cm, the received phase falls behind by
one cycle. A receiver can compare two phases to about one hundredth of a cycle. That is 2 mm. The wave is a very
fine ruler. The only trouble is that all its graduation marks look the same. We come back to this in section 6.9.

**Why these frequencies?** All navigation satellites send between 1.1 and 1.7 GHz (the *L band*), a few also at 2.5 GHz.
This is a compromise:

* Below about 1 GHz the ionosphere delays the signal strongly. The delay is proportional to $1/f^2$
  ([chapter 10](10-ionosphere.md)): at 150 MHz it would be a hundred times larger than at 1.5 GHz.
* Above about 5 GHz rain and clouds weaken the signal, and an antenna that receives from all directions at once collects
  less power, because its effective area is proportional to $\lambda^2$.
* At 1.5 GHz a receiving antenna is about as large as a hand, and leaves of trees and light clouds hardly matter.
  Walls and the ground still stop the signal.

The waves are *circularly polarised*: the direction of the electric field turns like a corkscrew, once per cycle. A
receiver does not have to be aligned with the satellite. The price is a small effect called wind-up, which
[chapter 11](11-antennas.md) treats.

## 6.2 The satellite systems

Four systems cover the whole Earth, others a region ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapters 7 to 12). All of them work according to the same principle and use very similar
signals, so that one receiver can use all of them together. The usual collective name is **GNSS**, global navigation
satellite systems. Observation files denote each system by a letter.

| system | letter | operated by | orbits (nominal) | semi-major axis | inclination | multiple access |
|---|---|---|---|---|---|---|
| GPS | G | USA | 24 to 32 satellites in 6 planes | 26 560 km | 55° | CDMA |
| GLONASS | R | Russia | 24 in 3 planes | 25 510 km | 64.8° | FDMA, new signals CDMA |
| Galileo | E | European Union | 24 and spares in 3 planes | 29 600 km | 56° | CDMA |
| BeiDou (BDS-3) | C | China | 24 in 3 planes | 27 910 km | 55° | CDMA |
| BeiDou | C | China | some inclined geosynchronous (IGSO) and geostationary (GEO) | 42 160 km | 55° and near 0° | CDMA |
| QZSS | J | Japan | some IGSO on slightly elliptic orbits, and GEO | 42 160 km | about 40° and near 0° | CDMA |
| NavIC | I | India | some IGSO and GEO | 42 160 km | 29° and near 0° | CDMA |
| SBAS | S | several regions | GEO | 42 160 km | near 0° | CDMA |

Some words of the table are new:

* **MEO** (medium Earth orbit): the satellites of the first four rows, 19 000 to 23 000 km above the ground. They circle the
  Earth in 11 to 14 hours.
* **GEO**: circular orbit above the equator with a period of one sidereal day. Seen from the Earth the satellite stands still.
* **IGSO**: the same period, but an inclined orbit. Seen from the Earth the satellite describes a figure of eight north
  and south of the equator, always at the same longitude. [Chapter 7](07-orbits.md) computes these tracks.
* **SBAS**, satellite-based augmentation systems: geostationary satellites that send corrections for GPS and a warning if
  something is wrong with it, for aviation. Their signals can also be used for ranging.
* **CDMA** and **FDMA** are two ways of sharing the radio spectrum, see section 6.6.

From a place in the open we see 8 to 12 satellites of one global system at any time, and 30 to 45 of all together.
Each satellite has a number. In observation files the letter of the system comes first: `G05` is GPS satellite 5, `E11` a
Galileo satellite, `R07` a GLONASS satellite. For GPS, the number is the one of the *code* that the satellite sends (PRN,
section 6.4), not of the hardware. When a satellite is replaced, its successor can take over the number. That matters
as soon as we need a property of the individual satellite, for example the position of its antenna.

## 6.3 The frequencies

All signals of one satellite are derived from one atomic clock. The clock of GPS runs at the fundamental frequency
$f_0$ = 10.23 MHz, and the carrier frequencies are multiples of it ([IS-GPS-200][is-gps-200]; [IS-GPS-705][is-gps-705]): L1 is $154 f_0$, L2 is $120 f_0$, L5 is
$115 f_0$. The other systems use simple multiples of the same $f_0$, too; only the classical signals of GLONASS do not (section 6.6). Several systems use exactly the same frequencies as GPS, on
purpose, so that receivers can be built more easily and systems can be combined.

The table lists the bands with open or commonly used signals ([Gini and Hauschild, 2024][gini-hauschild-2024], section 5.2.17). The *band digit* is the number that observation files
use (section 6.10).

| system | band digit | name | frequency [MHz] | wavelength [m] |
|---|---|---|---|---|
| GPS, QZSS | 1 | L1 | 1575.42 | 0.1903 |
| | 2 | L2 | 1227.60 | 0.2442 |
| | 5 | L5 | 1176.45 | 0.2548 |
| GLONASS | 1 | G1 | $1602 + 0.5625k$ | 0.187 |
| | 2 | G2 | $1246 + 0.4375k$ | 0.241 |
| | 4, 6, 3 | G1a, G2a, G3 (CDMA) | 1600.995, 1248.06, 1202.025 | 0.1873, 0.2402, 0.2494 |
| Galileo | 1 | E1 | 1575.42 | 0.1903 |
| | 5 | E5a | 1176.45 | 0.2548 |
| | 7 | E5b | 1207.14 | 0.2483 |
| | 8 | E5 (a and b together) | 1191.795 | 0.2515 |
| | 6 | E6 | 1278.75 | 0.2344 |
| BeiDou | 2 | B1I | 1561.098 | 0.1920 |
| | 1 | B1C | 1575.42 | 0.1903 |
| | 5 | B2a | 1176.45 | 0.2548 |
| | 7 | B2I, B2b | 1207.14 | 0.2483 |
| | 8 | B2 (a and b together) | 1191.795 | 0.2515 |
| | 6 | B3I | 1268.52 | 0.2363 |
| QZSS | 6 | L6 | 1278.75 | 0.2344 |
| NavIC | 5, 9, 1 | L5, S, L1 | 1176.45, 2492.028, 1575.42 | 0.2548, 0.1203, 0.1903 |
| SBAS | 1, 5 | L1, L5 | 1575.42, 1176.45 | 0.1903, 0.2548 |

![The carrier frequencies of the systems between 1160 and 1620 MHz](figures/ch06-frequencies.svg)

*The carriers of the global systems. Two groups are visible: the lower L band from 1176 to 1279 MHz and the upper one
from 1561 to 1605 MHz. The systems share the frequencies 1176.45, 1207.14 and 1575.42 MHz. For GLONASS the range of the
14 channels is drawn.*

Why does each satellite send on two or more frequencies? The ionosphere delays them differently. From two of them we can compute the
delay and remove it ([chapter 8](08-observation-equations.md)). This is the most important reason.

Let us check the table: are the frequencies multiples of $f_0$, and do they agree with those of a program?

```python
import numpy as np

c = 299792458.0                                   # speed of light [m/s]
f0 = 10.23e6                                      # fundamental frequency [Hz]
multiple = {"L1/E1/B1C": 154, "B1I": 152.6, "E6/L6": 125, "B3I": 124, "L2": 120, "E5b/B2b": 118, "E5": 116.5,
            "L5/E5a/B2a": 115, "S": 243.6}
print("band         f [MHz]   wavelength [m]")
for name, m in multiple.items():
    print(f"{name:11s} {m * f0 / 1e6:9.3f} {c / (m * f0):10.4f}")
k = np.arange(-7, 7)                              # GLONASS channels
g1, g2 = 1602e6 + k * 562.5e3, 1246e6 + k * 437.5e3
print(f"GLONASS G1 {g1[0] / 1e6} ... {g1[-1] / 1e6} MHz, 7 G1/G2 = {(7 * g1 / g2).min():.6f} ... {(7 * g1 / g2).max():.6f}")

from pygnsslab.gnss import FREQUENCIES
own = {round(m * f0) for m in multiple.values()}
used = {round(f) for s in "GECJIS" for f in FREQUENCIES[s].values()}
print("same frequencies as pygnsslab.gnss:", own == used)
```

```text
band         f [MHz]   wavelength [m]
L1/E1/B1C    1575.420     0.1903
B1I          1561.098     0.1920
E6/L6        1278.750     0.2344
B3I          1268.520     0.2363
L2           1227.600     0.2442
E5b/B2b      1207.140     0.2483
E5           1191.795     0.2515
L5/E5a/B2a   1176.450     0.2548
S            2492.028     0.1203
GLONASS G1 1598.0625 ... 1605.375 MHz, 7 G1/G2 = 9.000000 ... 9.000000
same frequencies as pygnsslab.gnss: True
```

The ratio of the two GLONASS frequencies is 9 : 7 for every channel. This is important when both are combined.

## 6.4 What is on the wave: carrier, code, message

A pure wave (6.1) carries no information. We could measure its phase, but not know which of the many crests we see, which satellite it comes
from, or when it was sent. So the satellite *modulates* the wave: it writes a pattern on it.

A GNSS signal has three layers ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 4):

1. The **carrier** is the wave itself, with the frequency of the table above.
2. The **code** is a fixed sequence of the numbers $+1$ and $-1$ that looks random but is known. Each number is called a
   **chip** (not a bit, because it carries no information). Each satellite has its own sequence, the *pseudo-random noise* code or
   **PRN** code.
3. The **navigation message** consists of bits with data, among other things the orbit and the clock error of the satellite.

All three are multiplied:

```math
s(t) = \sqrt{2C}\; m(t)\; x(t)\; \cos\big(2\pi f t + \varphi_0\big), \qquad m(t),\, x(t) \in \{+1, -1\},
\tag{6.4}
```

where $C$ is the power of the signal, $x(t)$ the code and $m(t)$ the message, that is the data bits. Multiplying a cosine by $-1$ is the same as shifting its
phase by half a cycle, because $\cos(\alpha+\pi) = -\cos\alpha$. So the code turns the phase by 180° at every change of its sign. This
is called *binary phase shift keying* (BPSK).

![Data bit, code chips, carrier and their product](figures/ch06-signal-structure.svg)

*The three layers of a signal, not to scale. In the bottom line the carrier flips by half a cycle wherever the product
of data and code changes its sign. At the change of the data bit the code happens to change its sign too, so nothing
happens there. In reality one chip of the C/A code of GPS contains 1540 cycles of the carrier and one data bit
contains 20 460 chips.*

For the oldest civil signal, the **C/A code** (coarse/acquisition) of GPS on L1 ([IS-GPS-200][is-gps-200]), the numbers are:

| layer | rate | duration of one element | length in space |
|---|---|---|---|
| carrier | 1575.42 MHz | 0.63 ns | 0.19 m |
| code chip | 1.023 million chips per second | 0.98 µs | 293 m |
| code period | 1023 chips | 1 ms | 300 km |
| data bit | 50 bits per second | 20 ms | 6 000 km |
| subframe | 300 bits | 6 s | |

Newer signals have faster and longer codes ([IS-GPS-705][is-gps-705]). L5 of GPS sends 10.23 million chips per second (chip length 29.3 m) with a period of
10 230 chips. The military P(Y) code on L1 and L2 has the same rate and is encrypted ([IS-GPS-200][is-gps-200]). Geodetic receivers can nevertheless use it ([Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 8)
with tricks that cost signal strength (*semi-codeless* tracking). Signals such as Galileo E1 or GPS L1C multiply the code in addition by a
rectangular wave. This *binary offset carrier* (BOC) moves power away from the centre of the band: two systems can then
share one frequency with less mutual disturbance, and the timing becomes sharper ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 4).

**What is in the message?** The main contents are ([IS-GPS-200][is-gps-200]):

* the **ephemeris**: numbers from which the position of this satellite can be computed for the next hours ([chapter 7](07-orbits.md)),
* the **clock correction** of this satellite and its internal delays (chapter 7),
* the time of transmission, so that the receiver knows which period of the code it is receiving,
* parameters of a simple model of the ionosphere ([chapter 10](10-ionosphere.md)),
* the difference between system time and UTC (chapter 2),
* a health flag, and rough orbits of all the satellites (the *almanac*), with which a receiver knows where to search.

At 50 bits per second the message is slow. The ephemeris and the clock of the satellite take 18 s and are repeated every 30 s. That is the reason why a receiver that was switched off for a long
time needs about half a minute for its first position.

## 6.5 Finding a signal below the noise

### How weak is the signal?

The specified power of the C/A signal at the ground is at least $-158.5$ dBW ([IS-GPS-200][is-gps-200]). The decibel is a logarithmic measure of
power: $-158.5$ dBW means $10^{-15.85}$ W, or $1.4\times10^{-16}$ W.

Every warm object radiates noise. Its power in the bandwidth $B$ is $N_0 B$ with $N_0 = k_B T_n$, where
$k_B = 1.38\times10^{-23}$ J/K is the Boltzmann constant and $T_n$ the noise temperature, of the order of 290 K. So
$N_0 = 4\times10^{-21}$ W/Hz, which is $-204$ dBW/Hz. The C/A signal needs a bandwidth of about 2 MHz. In it the noise has

```math
N_0 B = 4\times10^{-21} \cdot 2\times10^{6} = 8\times10^{-15}\ \text{W}.
```

This is almost 60 times the power of the signal. On the screen of an oscilloscope we would see noise only. How can one measure
anything at all?

### Correlation

The answer is that we know what we are looking for. The receiver generates the same code $x$ itself. It multiplies
the received signal with its own code, shifted by a delay $\tau$, and averages:

```math
R(\tau) = \frac{1}{T}\int_0^T x(t)\, x(t-\tau)\, dt .
\tag{6.5}
```

If the shift is right, each product is $(+1)(+1)$ or $(-1)(-1)$, that is $+1$, and the average is 1. If the shift is wrong by more than
one chip, $+1$ and $-1$ occur equally often and the average is close to 0. The function $R(\tau)$ is the **autocorrelation** of the code.

What happens for shifts smaller than one chip? Let $T_c$ be the duration of a chip and $0 < \tau < T_c$. During the fraction
$\tau/T_c$ of each chip the shifted code still has the value of the previous chip; there the products average to 0. During the remaining
fraction $1-\tau/T_c$ both codes agree, and the products are 1. Together, and by symmetry for negative $\tau$,

```math
R(\tau) = \begin{cases} 1 - \dfrac{\lvert\tau\rvert}{T_c}, & \lvert\tau\rvert \le T_c, \\[2mm] \approx 0, & \text{otherwise.} \end{cases}
\tag{6.6}
```

This is a triangle, two chips wide. The position of its peak tells the delay of the received code.

Why does the noise disappear? Let the received samples be $y_i = a x_i + n_i$ with the amplitude $a$ and independent noise $n_i$ of
standard deviation $\sigma$. The average of $N$ products with the right shift is

```math
\frac1N\sum_i x_i y_i = a\,\frac1N\sum_i x_i^2 + \frac1N\sum_i x_i n_i = a + \bar n, \qquad
\sigma_{\bar n} = \frac{\sigma}{\sqrt N}.
\tag{6.7}
```

The signal keeps its size. The noise is reduced by $\sqrt N$ like in every average ([chapter 4](04-least-squares.md)). In terms of
power the ratio of signal to noise improves by the factor $N$. With the 1023 chips of one period this is a factor of 1000, or
30 dB: more than enough against a factor of 60.

The other satellites are treated in the same way as the noise: their codes are uncorrelated with ours. This is why all satellites can send on
the same frequency.

### A signal found with a few lines of code

The C/A codes are not random numbers. They are made by two shift registers of ten cells each, as described in [IS-GPS-200][is-gps-200]. Each step, a register gives
out its last cell, all cells move by one, and the first cell becomes the sum (modulo 2) of some cells. The code of a satellite is
the sum of the output of register 1 and of two cells of register 2. Which two decides about the satellite. Codes of this
kind are called *Gold codes*, and it can be proved that they are almost uncorrelated with each other ([Gold, 1967][gold-1967]).

```python
def ca_code(prn):
    """One period of the GPS C/A code of PRN 1 to 10 as +1/-1."""
    taps = {1: (2, 6), 2: (3, 7), 3: (4, 8), 4: (5, 9), 5: (1, 9), 6: (2, 10), 7: (1, 8), 8: (2, 9), 9: (3, 10), 10: (2, 3)}
    a, b = taps[prn]
    g1, g2 = [1] * 10, [1] * 10
    chips = []
    for _ in range(1023):
        chips.append(g1[9] ^ g2[a - 1] ^ g2[b - 1])
        g1 = [g1[2] ^ g1[9]] + g1[:9]
        g2 = [g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]] + g2[:9]
    return 1 - 2 * np.array(chips)                # 0 -> +1, 1 -> -1

def correlate(y, x):
    """Average of y(i) x(i - k) for all shifts k (cyclic), with the fast Fourier transform."""
    return np.fft.ifft(np.fft.fft(y) * np.conj(np.fft.fft(x))).real / y.size

x5 = ca_code(5)
r = correlate(x5, x5) * 1023
print("first chips of PRN 5:", (1 - x5[:10]) // 2)
print("autocorrelation x 1023: ", round(r[0]), "at shift 0, other values", np.unique(r[1:].round().astype(int)))
print("cross-correlation with PRN 7 x 1023:", np.unique((correlate(x5, ca_code(7)) * 1023).round().astype(int)))
```

```text
first chips of PRN 5: [1 0 0 1 0 1 1 0 1 1]
autocorrelation x 1023:  1023 at shift 0, other values [-65  -1  63]
cross-correlation with PRN 7 x 1023: [-65  -1  63]
```

The first ten chips are those which [IS-GPS-200][is-gps-200] lists for PRN 5 (1133 in octal notation). The autocorrelation is 1023 for the shift 0, and its absolute value is at most 65 for all others. The correlation with another satellite is never larger
than 65, that is 6 percent.

Now we simulate the antenna: three satellites with different delays and noise whose standard deviation is 5 times the amplitude of a signal, that is 25
times its power. We sample four times per chip and use ten periods, 10 ms.

```python
rng = np.random.default_rng(6)
per_chip, periods = 4, 10
truth = {5: 611.25, 7: 87.50, 9: 300.75}          # delay of the code [chips]
n = 1023 * per_chip
one_period = sum(np.roll(np.repeat(ca_code(p), per_chip), int(d * per_chip)) for p, d in truth.items())
received = np.tile(one_period, periods) + 5.0 * rng.standard_normal(n * periods)

folded = received.reshape(periods, n).mean(axis=0)      # add up the periods
for prn in range(4, 11):
    corr = correlate(folded, np.repeat(ca_code(prn), per_chip))
    k = int(np.argmax(corr))
    scatter = np.std(np.delete(corr, np.arange(k - 4, k + 5) % n))
    verdict = f"found, delay {k / per_chip:6.2f} chips = {k / per_chip * c / 1.023e6 / 1000:7.3f} km" if corr[k] > 6 * scatter else "not there"
    print(f"PRN {prn:2d}: peak {corr[k]:.2f} = {corr[k] / scatter:4.1f} x scatter, {verdict}")
```

```text
PRN  4: peak 0.16 =  3.3 x scatter, not there
PRN  5: peak 0.96 = 18.5 x scatter, found, delay 611.25 chips = 179.128 km
PRN  6: peak 0.18 =  3.4 x scatter, not there
PRN  7: peak 1.06 = 21.0 x scatter, found, delay  87.50 chips =  25.642 km
PRN  8: peak 0.19 =  3.7 x scatter, not there
PRN  9: peak 1.08 = 21.2 x scatter, found, delay 300.75 chips =  88.135 km
PRN 10: peak 0.22 =  4.2 x scatter, not there
```

Seven codes were tried and exactly the three satellites that were in the signal are found, each at its true delay, although the
signal is invisible in the samples.

![Received samples and their correlation with the code](figures/ch06-correlation.svg)

*Simulated. Top: 60 chips of the received signal (grey) and the code that is hidden in it (blue). Bottom: the correlation over
10 ms for all delays. The peak sticks out clearly; the small picture shows that it is a triangle two chips wide.*

This is the principle of **spread spectrum** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 4). The 50 bits per second of the message could be sent in a bandwidth of 100 Hz. The code spreads
them over 2 MHz, and the correlation in the receiver collects the power again. The gain in signal to noise ratio is the ratio of the
bandwidths. At the same time the fast code gives what we want: a sharp mark in time.

### C/N0, the strength of a signal

The ratio of signal to noise depends on the bandwidth in which we look. A measure that does not depend on it is the ratio of the
signal power $C$ to the noise power *per hertz*, $N_0$. It is called **C/N0** (*carrier to noise density*) and is given in dB-Hz:

```math
(C/N_0)_{\text{dB-Hz}} = 10\log_{10}\frac{C}{N_0} .
\tag{6.8}
```

With the numbers from above: $-158.5 - (-204) = 45.5$ dB-Hz. Typical values are 50 dB-Hz for a satellite high in the sky, 35 to 40
near the horizon, and below 30 under trees. After averaging over the time $T$ the ratio of signal power to noise power is
about $(C/N_0) T$: with 45 dB-Hz, or 32 000 Hz, and 1 ms this is 32; with 20 ms it is 630. Observation files contain C/N0 for each
signal. It is the best simple indicator of the quality of an observation, and it is used for weighting ([chapter 13](13-single-point-positioning.md)).

## 6.6 Sharing the air: CDMA and FDMA

Many people talk in one room. They can still understand each other if each pair speaks a different language: everybody hears all
voices, but follows only his own language. This is **CDMA**, *code division multiple access*. All satellites of GPS, Galileo, BeiDou, QZSS and NavIC send on
the same frequency, each with its own code, and the receiver separates them by correlation.

In the other solution each pair goes to its own room. This is **FDMA**, *frequency division multiple access*, the way of the classical GLONASS
signals. All satellites use the same code, but slightly different frequencies ([GLONASS ICD][glonass-icd]):

```math
f_{G1} = 1602\ \text{MHz} + k\cdot 0.5625\ \text{MHz}, \qquad f_{G2} = 1246\ \text{MHz} + k\cdot 0.4375\ \text{MHz}, \qquad k = -7, \dots, +6 .
\tag{6.9}
```

There are 14 channels for 24 satellites. Two satellites on opposite sides of the Earth get the same channel, because no receiver on
the ground can see both of them.

FDMA has a consequence for precise positioning. In a receiver each GLONASS
satellite gets its own small error, which depends on its frequency ([Wanninger, 2012][wanninger-2012]). And the wavelengths differ from satellite to satellite, so differences of ambiguities are
not integers in a simple way. [Chapter 20](20-glonass.md) is devoted to these two problems. The channel number of each satellite must be known
before its phase, counted in cycles, can be converted to metres. It is in the navigation message and in the header of
most observation files.

## 6.7 Acquisition and tracking

### Acquisition: a search in two dimensions

When a receiver is switched on it knows neither the delay of the code nor the exact frequency ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 14; [Kaplan and Hegarty, 2017][kaplan-hegarty-2017], chapter 8). The motion of the satellite shifts the frequency by up to
5 kHz (next section), and the oscillator of the receiver adds its own error. If the replica of the carrier has the wrong frequency by $\delta f$, the product
turns through $\delta f T$ cycles during the averaging time $T$ and partly cancels itself. The average of a rotating pointer is

```math
\left\lvert\frac1T\int_0^T e^{\,i 2\pi\,\delta f\, t} dt\right\rvert = \left\lvert\frac{\sin(\pi\,\delta f\, T)}{\pi\,\delta f\, T}\right\rvert .
\tag{6.10}
```

For $T$ = 1 ms and $\delta f$ = 500 Hz this is 0.64, for 1000 Hz it is 0. So the receiver searches a table: all 1023 chips of delay in steps of half a
chip, and all frequencies between $-5$ and $+5$ kHz in steps of about 500 Hz. That gives some 40 000 cells per satellite. This is the **acquisition**.
Longer averaging finds weaker signals, but needs a finer frequency grid.

### Tracking the code: the delay lock loop

After the acquisition the delay is known to half a chip, 150 m. From here on the receiver *tracks*. It does not search any more, but follows the peak.

At the top of a hill one cannot see where the middle is, because the ground is flat. But if we stand with one foot on each side of the summit and
both feet are at the same height, we are in the middle. The receiver does the same. It correlates with an **early** replica (shifted by $-d/2$ chips) and with a
**late** one ($+d/2$), where $d$ is a fraction of a chip. Let $\epsilon$ be the error of the current delay in chips. From (6.6) with $\lvert\epsilon\rvert < d/2$,

```math
C_E - C_L = a\Big[1-\Big(\frac d2-\epsilon\Big)\Big] - a\Big[1-\Big(\frac d2+\epsilon\Big)\Big] = 2a\,\epsilon .
\tag{6.11}
```

The difference is proportional to the error. The receiver moves its replica until the difference is zero, all the time. This control circuit is the
**delay lock loop** (DLL).

How precise is it ([Van Dierendonck et al., 1992][van-dierendonck-1992])? The two averages $C_E$ and $C_L$ contain noise of standard deviation $\sigma_n$. The two replicas overlap in most of the chip, so their noise is correlated,
with the correlation coefficient $R(d) = 1-d$. The variance of the difference is $2\sigma_n^2 - 2\sigma_n^2(1-d) = 2 d \sigma_n^2$. Dividing by the slope $2a$ gives

```math
\sigma_\epsilon = \sqrt{\frac{d}{2}}\;\frac{\sigma_n}{a} = \sqrt{\frac{d\, B_n}{2\, C/N_0}}\quad\text{[chips]} .
\tag{6.12}
```

In the last step we used $\sigma_n^2/a^2 = B_n/(C/N_0)$. A loop that reacts within the time $T = 1/(2B_n)$ averages the noise over this time. $B_n$ is called the
*noise bandwidth* of the loop. According to the text below (6.8) the ratio of signal to noise is then $(C/N_0) T$; a tracking loop does better by a factor of 2, because the noise is spread evenly over the two components of (6.13), and the loop uses only the one that contains the signal. So $a^2/\sigma_n^2 = 2 (C/N_0) T = (C/N_0)/B_n$. Numbers for the C/A code: $d$ = 0.1, $B_n$ = 1 Hz, C/N0 = 45 dB-Hz give $\sigma_\epsilon$ = 0.0013 chips, or 0.37 m. As an
order of magnitude, remember **one hundredth to one thousandth of the length of a chip**: decimetres to metres for the C/A code,
better for the ten times faster codes of L5 and E5.

### Tracking the phase: the phase lock loop

In parallel the receiver tracks the carrier. It multiplies the signal by a cosine and by a sine of its own oscillator and averages. After removal of the code
(the replica is now aligned) this yields two numbers, the *in-phase* and the *quadrature* component,

```math
I_p = \frac A2\, m\cos(2\pi\,\delta\phi) + n_I, \qquad Q_p = \frac A2\, m\sin(2\pi\,\delta\phi) + n_Q ,
\tag{6.13}
```

where $\delta\phi$ is the difference between the phase of the received carrier and that of the replica, in cycles. The angle follows from
$\tan 2\pi\delta\phi = Q_p/I_p$. The receiver changes the frequency of its replica until the angle is zero. This is the **phase lock loop** (PLL). From then on the replica
is a clean copy of the received carrier, and its phase can be read at any time.

The data bit $m=\pm1$ cancels in the quotient $Q_p/I_p$. A loop that uses the quotient (a *Costas loop*) does not mind the unknown bits. But it cannot distinguish
$\delta\phi$ from $\delta\phi+\tfrac12$, and must find out later, from known bits of the message, whether it has locked half a cycle off. Before that is done, the
phase has a **half-cycle ambiguity**.

The precision follows from a small triangle. When the loop is locked, $I_p$ is the amplitude and $Q_p$ consists of noise only. The angle is
then $\delta\phi = n_Q/(2\pi I_p)$, thus

```math
\sigma_\phi = \frac{1}{2\pi}\sqrt{\frac{B_n}{C/N_0}}\ \text{[cycles]}, \qquad \sigma_L = \lambda\,\sigma_\phi .
\tag{6.14}
```

With $B_n$ = 15 Hz and 45 dB-Hz: $\sigma_\phi$ = 0.0035 cycles, and $\sigma_L$ = 0.7 mm. Real observations of geodetic receivers have a noise of 1 to 3 mm ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 19),
about **one hundredth of the wavelength**. The phase is some hundred times more precise than the code. That is the reason for all the effort of the later chapters.

Both formulas can be checked by simulating the averages directly:

```python
cn0 = 10 ** (45 / 10)                             # 45 dB-Hz as a ratio [Hz]
m = 200_000

d, bn = 0.1, 1.0                                  # code: early-late spacing [chips], bandwidth [Hz]
sn = np.sqrt(bn / cn0)                            # noise of early and late for the amplitude 1
e_noise = rng.standard_normal(m)
l_noise = (1 - d) * e_noise + np.sqrt(1 - (1 - d) ** 2) * rng.standard_normal(m)
eps = sn * (e_noise - l_noise) / 2                # equation (6.11) solved for the error
print(f"code : simulated {eps.std():.5f}, formula {np.sqrt(d * bn / 2 / cn0):.5f} chips = {eps.std() * c / 1.023e6:.2f} m")

bn = 15.0                                         # phase
sn = np.sqrt(bn / cn0)
angle = np.arctan2(sn * rng.standard_normal(m), 1 + sn * rng.standard_normal(m)) / (2 * np.pi)
print(f"phase: simulated {angle.std():.5f}, formula {np.sqrt(bn / cn0) / (2 * np.pi):.5f} cycles = {angle.std() * c / 1575.42e6 * 1000:.2f} mm")
```

```text
code : simulated 0.00126, formula 0.00126 chips = 0.37 m
phase: simulated 0.00346, formula 0.00347 cycles = 0.66 mm
```

If a signal is weak or the antenna moves abruptly, the PLL loses the phase before the DLL loses the code, because the noise of the phase must stay far
below a quarter of a cycle. When the PLL locks again, it does so at another cycle: a **cycle slip** ([chapter 14](14-data-quality.md)).

## 6.8 The Doppler shift

An ambulance that comes closer sounds higher than one that drives away. The same happens to the signals of the satellites. We derive it from the phase, because this
shows at once how phase and frequency are connected.

Let the satellite send the phase $\phi^s(t) = f t$. The receiver gets at time $t$ what was sent earlier by the travel time $\rho(t)/c$ (equation 6.3):

```math
\phi_{\text{rec}}(t) = f\Big(t-\frac{\rho(t)}{c}\Big) .
```

The received frequency is the derivative,

```math
f_{\text{rec}} = \frac{d\phi_{\text{rec}}}{dt} = f\Big(1-\frac{\dot\rho}{c}\Big) ,
\qquad D = f_{\text{rec}} - f = -\frac{f}{c}\dot\rho = -\frac{\dot\rho}{\lambda} .
\tag{6.15}
```

$\dot\rho$ is the rate of change of the distance, the *range rate*, and $D$ is the **Doppler shift**. It is positive when the satellite approaches ($\dot\rho<0$).
That is also the sign convention of observation files ([Romero, 2020][romero-2020], section 4.4).

How large can it become? A GPS satellite moves with $v$ = 3.87 km/s. Only the component towards the receiver counts. For a satellite at the horizon the line of
sight is tangential to the Earth. The angle at the satellite between the direction to the receiver and the direction to the Earth's centre is then $\eta$
with $\sin\eta = R/a$ = 6371/26 560, or 13.9°. The velocity is perpendicular to the direction to the Earth's centre, so at most $v\sin\eta = 930$ m/s point towards the
receiver. This gives $D$ = 930/0.1903 = 4.9 kHz. The rotation of the Earth carries the receiver along in roughly the same direction as the satellite, and for a receiver at rest about 800 m/s, or 4 kHz, remain. For a satellite at its highest point $D$ is zero, because it moves
perpendicular to the line of sight.

The Doppler shift is an observation of its own: it gives the velocity of the receiver ([chapter 13](13-single-point-positioning.md)). And its integral is something
familiar. From (6.15)

```math
-\int_{t_1}^{t_2} D\, dt = \frac{1}{\lambda}\int_{t_1}^{t_2}\dot\rho\, dt = \frac{\rho(t_2)-\rho(t_1)}{\lambda} .
\tag{6.16}
```

The sum of the Doppler cycles is the change of the distance in wavelengths. The carrier phase observation is nothing else than this running sum, the **integrated Doppler**.

An excerpt of a real file shows it. The station ANKR recorded, among other things, the phase `L1` in cycles and the Doppler shift `D1` in hertz. For three satellites
at two epochs, 30 s apart, in April 2010:

```python
from pygnsslab import io
obs = io.read_rinex_obs("tests/data/ankr1000_20min.10o.gz")
print("sat     D1(0 s)    D1(30 s)   mean      -(change of L1)/30 s   range rate [m/s]")
for sat in ("G30", "G05", "G02"):
    L, D = obs.series(sat, "L1C")[:2], obs.series(sat, "D1C")[:2]
    rate = -(L[1] - L[0]) / 30
    print(f"{sat} {D[0]:11.3f} {D[1]:11.3f} {D.mean():11.3f} {rate:15.3f} {-rate * c / 1575.42e6:20.2f}")
```

```text
sat     D1(0 s)    D1(30 s)   mean      -(change of L1)/30 s   range rate [m/s]
G30   -1882.191   -1899.368   -1890.780       -1890.975               359.84
G05     327.286     308.768     318.027         317.767               -60.47
G02   -3481.766   -3488.715   -3485.240       -3485.458               663.26
```

The mean Doppler shift and the change of the phase agree to about 0.2 Hz, or 4 cm/s. The remaining difference is almost the same for the three satellites. An effect that is common
to all satellites belongs to the receiver, for example to the way in which its clock is steered.

## 6.9 How the observations are formed

### The pseudorange

The DLL knows where the received code stands compared with the clock of the receiver. For a distance this is not enough: the code repeats every millisecond, and light travels 300 km
in a millisecond. The receiver therefore has to find out *which* millisecond it is. The message helps. Every 6 seconds it contains the time (a count of
subframes since the beginning of the week). From there on the receiver counts bits (20 ms each), code periods (1 ms), chips (about 1 µs) and the
fraction of a chip. All together this is the time $\tilde t^s$ that the satellite's clock showed when the signal was sent, like the postmark on a letter.

The receiver compares it with the reading $\tilde t_r$ of its own clock at the moment of reception and multiplies the difference by the speed of light:

```math
P = c\,(\tilde t_r - \tilde t^{\,s}) .
\tag{6.17}
```

This is the **pseudorange** or **code observation** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 19). *Pseudo*, because both clocks are wrong. An error of the receiver clock of 1 µs changes the
pseudorange by 300 m, but it is the same for all satellites and can be estimated ([chapter 1](01-the-idea.md)). Signals of the MEO satellites travel 64 to 96 ms, so
pseudoranges are 19 000 to 29 000 km. For GEO and IGSO satellites they are 36 000 to 42 000 km, on the elliptic orbits of QZSS 33 000 to 45 000 km.

### The carrier phase and its ambiguity

The PLL delivers the phase of the received carrier. The receiver subtracts it from the phase of its own oscillator. The result, the *beat phase*, grows by one cycle each time the distance grows by one
wavelength. The receiver counts whole cycles and measures the fraction.

But where does the count begin? At the moment of the first lock the receiver sees a fraction of a cycle, for example 0.32. It does not see how many whole cycles are between it and the
satellite. A sine wave has no postmark. The receiver starts with an arbitrary integer. From then on it counts correctly, as long as the signal is not interrupted. So

```math
\phi(t) = \frac{\rho(t)}{\lambda} + N + \dots
\tag{6.18}
```

with an unknown whole number $N$, the **ambiguity**. It is one number per satellite, per frequency and per uninterrupted arc. (The dots stand for the clocks and the other terms that
[chapter 8](08-observation-equations.md) adds. There we also define the sign of $N$.)

![Distance, phase observation and the constant between them](figures/ch06-ambiguity.svg)

*Simulated. The phase observation (blue) follows the change of the distance (grey) exactly, shifted by a constant. After the interruption the receiver starts to count again with
another integer: the constant is a new one.*

A comparison: you want to know how far a car has driven since it was built, but its odometer has been set to zero at an unknown moment. All distances since then are known to the
metre. The total is not, until you find the one missing number. Finding the ambiguities, and making sure that they are the right integers, is the subject of chapters 15 to 19.

The two observations complement each other:

| | code $P$ | phase $L=\lambda\phi$ |
|---|---|---|
| ruler | chip, 30 to 300 m | wavelength, 0.19 to 0.25 m |
| noise | 0.1 to 1 m | 1 to 3 mm |
| reflections (multipath) | up to many metres, typically below 1 m | at most a quarter of a wavelength, typically below 1 cm ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 15) |
| absolute? | yes | no, unknown constant $N$ |
| after an interruption | continues | new constant |

Typically a receiver writes both for all satellites and frequencies once per second or every 30 seconds, all for the same moment of its clock.

## 6.10 Components, tracking modes and observation codes

### Data and pilot

A modern signal has two components on the same carrier frequency: one with the message (**data** component) and one with a known code and nothing else (**pilot** component). The pilot has no unknown
sign changes, so it can be averaged over long times and tracked down to lower signal strength, and there is no half-cycle problem.

The two components can be separated in different ways. In L5 of GPS the carrier of the pilot is shifted by a quarter of a cycle ([IS-GPS-705][is-gps-705]): the one modulates a cosine (I, *in phase*), the other a sine
(Q, *quadrature*). In L2C the chips of data and pilot alternate in time ([IS-GPS-200][is-gps-200]). In E1 of Galileo they are added on the same phase ([Galileo OS SIS ICD][galileo-icd]). A receiver can track the data component, the pilot
or both together. The results differ a little, so the file must say which one was used.

### The three characters of RINEX 3

The common exchange format for observations, RINEX, describes each observation by three characters since its version 3 ([Romero, 2020][romero-2020]):

1. **Type**: `C` code (pseudorange) in metres, `L` carrier phase in cycles, `D` Doppler shift in Hz, `S` signal strength, usually C/N0 in dB-Hz.
2. **Band**: the digit from the table of section 6.3.
3. **Attribute**: the signal component or the way of tracking.

Examples:

| code | meaning |
|---|---|
| `C1C` | GPS: pseudorange from the C/A code on L1. Galileo: from the pilot component C of E1 |
| `L1C` | the carrier phase tracked with the same signal |
| `C2W` | GPS: pseudorange from the encrypted P(Y) code on L2, semi-codeless tracking |
| `C2L`, `C2S`, `C2X` | GPS L2C: from the pilot (L), the data component (S), both (X) |
| `C5Q`, `L5Q` | GPS L5 or Galileo E5a: pilot component (Q); `I` is the data component, `X` both |
| `C2I`, `C6I` | BeiDou B1I and B3I |
| `C1P`, `C5P` | BeiDou B1C and B2a, pilot (P), also `D` for data and `X` for both |
| `S1C` | C/N0 of the signal `C1C` |

The meaning of the band digit depends on the system: `C2I` of BeiDou is measured at 1561.098 MHz, `C2W` of GPS at 1227.60 MHz. The older version 2 of the format had only two characters (`C1`, `P1`, `P2`, `L1`,
`L2`, ...) and did not record the way of tracking ([Gurtner and Estey, 2007][gurtner-estey-2007]).

### Signals of the same band are not equal

If `C1C` and `C1W` are measured on the same frequency, from the same satellite, by the same antenna, are they equal? No:

* **Code biases.** Each signal takes its own way through the electronics of the satellite and of the receiver. In the bias file of the analysis centre CODE ([Dach et al., 2026][dach-2026]) for the day of the next section, the C/A code of the GPS satellites
  differs from the P(Y) code on L1 by $-1.2$ to $+2.3$ ns, a spread of one metre between satellites. We
  cannot measure how long the signals are delayed absolutely, only differences. Bias files list them, and [chapter 8](08-observation-equations.md) shows how to use them.
* **Quarter cycles in the phase.** If two components are in quadrature, their carriers differ by a quarter of a cycle. In RINEX 3 the phases of all signals of one band must be aligned to one reference signal ([Romero, 2020][romero-2020], section 5.2.12).
  The header records which shift the software that wrote the file has applied (`SYS / PHASE SHIFT`).
* **Noise.** Slow codes and semi-codeless tracking are noisier than fast codes with full power.

Do not mix code observations with different attributes, and do not switch between them within a time series. For phases, a change of the signal within a band is allowed only if the alignment is certain and the
ambiguity is set up again.

## 6.11 A look into an observation file

Here is the beginning of a file of the Swiss station Zimmerwald (ZIMM) of 9 April 2024, with some lines left out:

```
     3.04           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE
ZIMM                                                        MARKER NAME
5429R49141          TRIMBLE NETR9       5.56                REC # / TYPE / VERS
99390               TRM29659.00     NONE                    ANT # / TYPE
  4331297.3480   567555.6390  4633133.7280                  APPROX POSITION XYZ
        0.0000        0.0000        0.0000                  ANTENNA: DELTA H/E/N
G   12 C1C L1C S1C C2W L2W S2W C2X L2X S2X C5X L5X S5X      SYS / # / OBS TYPES
    30.000                                                  INTERVAL
G L2X -0.25000                                              SYS / PHASE SHIFT
                                                            END OF HEADER
> 2024  4  9  0  0  0.0000000  0 10        .000000000000
G16  24592558.78106 129234731.17806        36.800    24592562.30101 100702451.16002        15.600
G07  20917789.75008 109923865.23508        50.700    20917793.98808  85655029.07108        53.300 ...
```

The header contains what is needed to use the data: the station, the type of receiver and antenna (needed for the calibration, [chapter 11](11-antennas.md)), rough coordinates, the distance between
the mark on the ground and the antenna, and the list of the observation types per system.

Each epoch begins with `>`: the time, a flag (0 means that everything is normal) and the number of satellites, here 10. Then follows one line per satellite. After the name each observation occupies 16 columns: 14 for the
number with three decimals, one for the *loss-of-lock indicator* (LLI) and one for the signal strength on a scale from 1 to 9 ([Romero, 2020][romero-2020], section 6.7). The LLI is blank or 0 if nothing happened. The value 1 (or any
odd number) says that the receiver has lost the phase since the last epoch, so a cycle slip is possible.

The first number, 24592558.781, is the pseudorange `C1C`. Do not read the two digits `06` as part of it: 0 is the LLI and 6 the signal strength. The next number is the phase `L1C` in cycles.
All epochs are in the time scale that the header names, here GPS time, as shown by the *clock of the receiver*.

We take two epochs of satellite G07 and do what every program does first:

```python
row0 = "G07  20917789.75008 109923865.23508        50.700    20917793.98808  85655029.07108        53.300    20917794.66408  85655017.06808        51.200"
row1 = "G07  20918536.53108 109927789.40008        50.700    20918540.71908  85658086.86108        53.400    20918541.40208  85658074.87308        50.800"
names = "C1C L1C S1C C2W L2W S2W C2X L2X S2X".split()

def parse(row):
    return {n: float(row[3 + 16 * i:17 + 16 * i]) for i, n in enumerate(names)}

o0, o1 = parse(row0), parse(row1)
lam1, lam2 = c / 1575.42e6, c / 1227.60e6
print(f"travel time C1C / c        {o0['C1C'] / c * 1000:10.4f} ms")
print(f"L1 phase in metres         {o0['L1C'] * lam1:14.3f} m, code minus phase {o0['C1C'] - o0['L1C'] * lam1:8.3f} m")
print(f"C2W - C1C                  {o0['C2W'] - o0['C1C']:10.3f} m")
print(f"C2X - C2W                  {o0['C2X'] - o0['C2W']:10.3f} m")
print(f"L2X - L2W                  {o0['L2X'] - o0['L2W']:10.3f} and {o1['L2X'] - o1['L2W']:.3f} cycles")
print(f"change of C1C in 30 s      {o1['C1C'] - o0['C1C']:10.3f} m")
print(f"change of L1C in 30 s      {(o1['L1C'] - o0['L1C']) * lam1:10.3f} m, Doppler {-(o1['L1C'] - o0['L1C']) / 30:.2f} Hz")
print(f"change of L2W in 30 s      {(o1['L2W'] - o0['L2W']) * lam2:10.3f} m")
```

```text
travel time C1C / c           69.7742 ms
L1 phase in metres           20917816.044 m, code minus phase  -26.294 m
C2W - C1C                       4.238 m
C2X - C2W                       0.676 m
L2X - L2W                     -12.003 and -11.988 cycles
change of C1C in 30 s         746.781 m
change of L1C in 30 s         746.744 m, Doppler -130.81 Hz
change of L2W in 30 s         746.744 m
```

What do we learn from these few numbers?

* The signal has travelled 69.8 ms. The satellite is high in the sky.
* The phase in metres is close to the code. This receiver chooses the arbitrary starting integer such that both agree roughly at the beginning of an arc. The difference of $-26$ m is the unknown
  constant (plus twice the ionospheric delay, chapter 8). It says nothing about the true ambiguity.
* The code on L2 is 4.2 m longer than on L1. One reason is the ionosphere, which delays the lower frequency more. But at midnight it explains less than half of the number. The larger part are code biases, above all that of the receiver. [Chapter 8](08-observation-equations.md) finds both parts for this station (section 8.8).
* The codes `C2X` and `C2W` of the same frequency differ by 0.7 m: biases and noise.
* The phases `L2X` and `L2W` differ by a whole number of cycles up to 0.01. Two arbitrary starting integers, and no fraction: the quarter cycle has been removed, as the header says.
* Within 30 s the distance (including the clocks) has grown by 746.7 m according to all of them. The two phases agree to some millimetres, the code differs by centimetres. This is the noise of the code.

## 6.12 The files of satellite geodesy

Observations alone give no position. We need orbits, clocks, antenna calibrations and more, and all of these are exchanged as text files whose formats are agreed internationally. The table is a map for the rest of the
book. You do not have to remember it now.

| format | contains | made by | needed in chapter |
|---|---|---|---|
| RINEX observation ([Romero, 2020][romero-2020]) | code, phase, Doppler, C/N0 per epoch and satellite; station, receiver, antenna | receiver, station | this one, all later ones |
| RINEX navigation ([Romero, 2020][romero-2020]) | broadcast ephemerides, satellite clocks, group delays, Klobuchar coefficients | satellites, collected by stations | [7](07-orbits.md), [13](13-single-point-positioning.md) |
| RINEX meteorological ([Romero, 2020][romero-2020]) | pressure, temperature, humidity at the station | weather sensors | [9](09-troposphere.md), [23](23-atmosphere-sounding.md) |
| SP3 ([Hilla, 2016][hilla-2016]) | precise positions of the satellites every 5 or 15 minutes, with clocks | analysis centres of the IGS | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| RINEX clock ([Ray et al., 2017][ray-2017]) | precise clock errors of satellites and stations every 30 s or 5 s | analysis centres | [7](07-orbits.md), [15](15-precise-point-positioning.md) |
| ERP ([IGS, 1998][igs-1998]) | pole coordinates, UT1, length of day | IERS, analysis centres | [2](02-time.md), [3](03-coordinates.md), [12](12-tides.md) |
| ANTEX ([Rothacher and Schmid, 2010][rothacher-schmid-2010]) | phase centres of the antennas of satellites and receivers | calibration laboratories, IGS | [11](11-antennas.md) |
| ORBEX ([Loyer et al., 2021][loyer-2021]) | orientation of the satellites as quaternions | analysis centres | [11](11-antennas.md) |
| SINEX_BIAS ([Schaer, 2018][schaer-2018]) | code and phase biases of the satellites (OSB, DSB) | analysis centres | [8](08-observation-equations.md), [19](19-ppp-ar.md) |
| IONEX ([Schaer et al., 1998][schaer-1998]) | maps of the electron content of the ionosphere | analysis centres | [10](10-ionosphere.md), [16](16-uncombined-ppp.md) |
| BLQ | amplitudes and phases of the ocean tide loading of a station ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7) | loading services | [12](12-tides.md) |
| SINEX ([Rothacher and Thaller, 2006][rothacher-thaller-2006]) | station coordinates with their covariance matrix | analysis centres | [22](22-network-adjustment.md), [24](24-time-series.md) |
| SINEX_TRO ([Pacione and Douša, 2020][pacione-dousa-2020]) | zenith delays and gradients of the troposphere | analysis centres | [23](23-atmosphere-sounding.md) |

The *IGS* (International GNSS Service) is a voluntary federation of agencies and universities. It operates more than 400 stations and makes the products of the table freely available ([Johnston et al., 2017][johnston-2017]).

### Compact RINEX: storing differences

One day of observations at 30 s intervals of a modern receiver takes some 30 MB as RINEX text. The numbers are long, but they change smoothly. [Hatanaka (2008)][hatanaka-2008] therefore stores differences. The method is easy to
understand with the phases of G07 at consecutive epochs. We write them as integers in units of 0.001 cycles and take differences again and again:

```python
obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.rnx.gz")
L = np.round(obs.series("G07", "L1C")[:9] * 1000).astype(np.int64)
print("phase         ", L)
for order in (1, 2, 3):
    print(f"difference {order}  ", np.diff(L, order))
start = [np.diff(L, order)[0] for order in (0, 1, 2)]      # what the file stores once
back = np.diff(L, 3)
for first in reversed(start):                               # sum up three times
    back = np.concatenate([[first], first + np.cumsum(back)])
print("recovered exactly:", bool(np.all(back == L)))
```

```text
phase          [109923865235 109927789400 109932174243 109937019286 109942322839
 109948084299 109954302250 109960976492 109968106967]
difference 1   [3924165 4384843 4845043 5303553 5761460 6217951 6674242 7130475]
difference 2   [460678 460200 458510 457907 456491 456291 456233]
difference 3   [ -478 -1690  -603 -1416  -200   -58]
recovered exactly: True
```

The phase needs twelve digits, its third difference four or fewer. A file stores the first values and then only the third differences; summing up three times recovers the original exactly, without any loss. Text that does
not change between two epochs, for example the list of the satellites, is replaced by blanks. For the file of this example the text shrinks from 561 to 192 kB, and an ordinary compression program makes 72 kB of it (166 kB without the differences). Such files have the extension
`.crx` (or `d` instead of `o` in the old names), and programs decompress them while reading. Hatanaka compression therefore changes nothing in the data.

## 6.13 Common misunderstandings

* **"The satellite measures where I am."** The satellites only send. All measuring and computing happens in the receiver. Any number of users can use the signals.
* **"C/N0 is the signal to noise ratio."** It has the unit dB-Hz and is a ratio per hertz of bandwidth. A signal to noise ratio needs a bandwidth or an averaging time in addition.
* **"The phase is more accurate than the code."** It is more *precise*. Without the ambiguity it says nothing about the absolute distance.
* **"`L1` is a distance."** Phases in RINEX files are in cycles. Multiply by the wavelength, for GLONASS by the wavelength of the channel of the satellite.
* **"The time in the file is the true time."** It is the time of the receiver clock. Some receivers keep it within a microsecond, others only within a millisecond ([chapter 14](14-data-quality.md)).
* **"`C1C` and `C1W` are two measurements of the same thing, so I take the mean."** They have different biases. The mean belongs to neither of the two.
* **"The digit behind the decimals belongs to the number."** The two characters after the third decimal are the LLI and the signal strength.

## Summary

* A wave of frequency $f$ has the wavelength $\lambda = c/f$, 19 to 25 cm for GNSS. Between satellite and receiver lie $\rho/\lambda$ cycles.
* A signal is the product of carrier, code and data. The code is known, looks random and is different for each satellite (CDMA) or the same on different frequencies (FDMA, GLONASS).
* Correlation with the known code raises a signal out of noise that is much stronger. The autocorrelation is a triangle, $R(\tau) = 1-\lvert\tau\rvert/T_c$, and its peak marks the delay.
* The DLL tracks the code, $\sigma_\epsilon = \sqrt{d B_n/(2 C/N_0)}$ chips; the PLL tracks the carrier, $\sigma_\phi = \sqrt{B_n/(C/N_0)}/2\pi$ cycles. As orders of magnitude: decimetres for the code, millimetres for the phase.
* The pseudorange is $P = c(\tilde t_r-\tilde t^s)$, the difference of two clock readings.
* The Doppler shift is $D = -\dot\rho/\lambda$. The phase observation is the integrated Doppler, with an unknown integer $N$ at the beginning of each arc.
* RINEX 3 describes each observation by type, band and attribute, for example `L5Q`. Signals of the same band have different code biases; their phases are aligned to each other.

## Exercises

**6.1** Compute the wavelength of the carrier at 1176.45 MHz and the length of one chip of the code with 10.23 million chips per second. How many cycles of the carrier fit into one chip?

**6.2** The signal of a satellite is received with 38 dB-Hz. (a) What is C/N0 as a plain number? (b) How large is the signal to noise ratio after averaging over 1 ms and over 20 ms? (c) What is the noise of the phase on L1, in
millimetres, for a loop bandwidth of 15 Hz?

**6.3** In section 6.11 the line of satellite G16 begins with `G16  24592558.78106 129234731.17806        36.800`. Write down the pseudorange, the LLI and the signal strength digit of `C1C`, and convert the phase to metres.

**6.4** A phase observation of L1 increases by 54 689.977 cycles within 30 s. (a) By how many metres has the distance (including clocks) changed? (b) What is the mean Doppler shift, with its sign? (c) Does the satellite approach?

**6.5** Show from (6.10) that the correlation loses at most 1 dB of power if the frequency error is at most $0.26/T$. What does this mean for the number of frequency steps when the averaging time is increased from 1 ms to 20 ms?

**6.6** Prove that the period average of the product of two independent random codes of $N$ chips ($\pm1$ with equal probability) has the expectation 0 and the standard deviation $1/\sqrt N$. Compare with the largest value 65/1023 of
the C/A codes.

**6.7** (Computer.) Extend the simulation of section 6.5 by an unknown Doppler shift: let the received signal be a complex number, $y = x(t-\tau) e^{i2\pi\delta f t}$ plus noise, with $\delta f$ = 2300 Hz and one period of 1 ms.
Search over delay and frequency and show the largest correlation for each frequency step of 500 Hz.

**6.8** Two receivers use the same antenna. Which parts of the pseudorange error are identical in both, and which are different? What would you compute from their data to measure the noise of the receivers? (We do it in
[chapter 8](08-observation-equations.md).)

## Where this is used

* `pygnsslab.gnss`: letters of the systems, `FREQUENCIES`, `frequency()` (with the GLONASS channel), `wavelength()`, the order of preference of the tracking attributes (`ATTRIBUTE_PRIORITY`, `pick_signal`) and the translation of RINEX 2 names.
* `pygnsslab.constants`: the speed of light and all other constants.
* `pygnsslab.io`: one reader for each format of the table in section 6.12 (`read_rinex_obs`, `read_rinex_nav`, `read_sp3`, `read_rinex_clk`, `read_antex`, `read_orbex`, `read_bias`, `read_ionex`, `read_erp`, `read_blq`, `read_sinex`,
  `read_sinex_tro`); `read` recognises the format. `io.hatanaka` decompresses Compact RINEX.
* `pygnsslab.positioning.observables.select_signals`: chooses for each satellite the tracking mode with the best coverage and converts phases to metres.
* `pygnsslab.positioning.weighting`: standard deviations of the code from elevation, signal type or C/N0.

The software begins where the receiver ends: it reads observation files and does not process raw signals. RINEX 2 files do not say which tracking mode was used; the software assumes the most common one.

## Further reading

* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: handbook with chapters on all systems, signals and receivers.
* The interface control documents define the signals and messages exactly: [IS-GPS-200][is-gps-200] (L1, L2) and [IS-GPS-705][is-gps-705] (L5) for GPS, [Galileo OS SIS ICD][galileo-icd], [BeiDou ICD][beidou-icd], [GLONASS ICD][glonass-icd], [IS-QZSS-PNT][is-qzss-pnt] and [NavIC ICD][navic-icd].
* [Romero (2020)][romero-2020]; [Gini and Hauschild (2024)][gini-hauschild-2024]: the RINEX formats 3.05 and 4.02 with the tables of all observation codes.
* [Hatanaka (2008)][hatanaka-2008]: the compression format.
* [Kaplan and Hegarty (2017)][kaplan-hegarty-2017]: textbook on GPS and GNSS; section 2.6 treats the velocity from Doppler observations.
* [Johnston et al. (2017)][johnston-2017]: the International GNSS Service and its products.

[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[dach-2026]: appendix-e-bibliography.md#dach-2026
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[gold-1967]: appendix-e-bibliography.md#gold-1967
[gurtner-estey-2007]: appendix-e-bibliography.md#gurtner-estey-2007
[hatanaka-2008]: appendix-e-bibliography.md#hatanaka-2008
[hilla-2016]: appendix-e-bibliography.md#hilla-2016
[igs-1998]: appendix-e-bibliography.md#igs-1998
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-gps-705]: appendix-e-bibliography.md#is-gps-705
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kaplan-hegarty-2017]: appendix-e-bibliography.md#kaplan-hegarty-2017
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[navic-icd]: appendix-e-bibliography.md#navic-icd
[pacione-dousa-2020]: appendix-e-bibliography.md#pacione-dousa-2020
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[ray-2017]: appendix-e-bibliography.md#ray-2017
[romero-2020]: appendix-e-bibliography.md#romero-2020
[rothacher-schmid-2010]: appendix-e-bibliography.md#rothacher-schmid-2010
[rothacher-thaller-2006]: appendix-e-bibliography.md#rothacher-thaller-2006
[schaer-1998]: appendix-e-bibliography.md#schaer-1998
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[steigenberger-2018]: appendix-e-bibliography.md#steigenberger-2018
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[van-dierendonck-1992]: appendix-e-bibliography.md#van-dierendonck-1992
[wanninger-2012]: appendix-e-bibliography.md#wanninger-2012
