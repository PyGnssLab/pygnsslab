# 2. Time

Satellite navigation measures distances with clocks, as [chapter 1](01-the-idea.md) has shown. This chapter answers the questions that follow
from this: what does a clock show, and how wrong is it? Which time do the satellites use, and how is it related to the time on
our wall? How do we write down a moment so that a computer does not lose nanoseconds? And why do clocks in orbit run at another
rate than clocks on the ground? The chapter uses only chapter 1 and, for derivatives and integrals, [appendix A](appendix-a-mathematics.md).

## 2.1 What a clock measures

### Counting oscillations

Every clock has two parts: something that oscillates evenly, and something that counts. In a pendulum clock the pendulum swings
and the wheels count. In a wrist watch a quartz crystal vibrates 32 768 times per second and a small circuit
counts. In an atomic clock the oscillation is that of the radiation which atoms absorb or emit when they change between two energy
states. All caesium atoms are identical, so this frequency is the same everywhere; it cannot wear out or be adjusted wrongly. Therefore it defines
the unit: **one second is the duration of 9 192 631 770 periods** of the radiation of a certain transition of the caesium-133 atom ([BIPM, 2019][bipm-2019]).

A clock shows the number of oscillations it has counted, divided by the frequency that the oscillator is *supposed* to have, $f_0$. A
real oscillator has the frequency $f = f_0(1 + a)$, where $a$ is a very small number, the **relative frequency error**. In the true
time $\Delta t$ the clock counts $f\Delta t$ oscillations and therefore shows

```math
\frac{f\,\Delta t}{f_0} = (1+a)\,\Delta t = \Delta t + a\,\Delta t . \tag{2.1}
```

The error grows with time, by $a$ seconds per second. If $a$ is constant and the clock had the error $a_0$ at the moment $t_0$, the error at $t$ is $a_0 + a (t-t_0)$.
If the frequency itself drifts, $a(t) = a_1 + 2a_2(t-t_0)$, we add up the errors of all small time intervals, which is an integral:

```math
dt(t) = a_0 + \int_{t_0}^{t} a(t')\,dt' = a_0 + a_1\,(t-t_0) + a_2\,(t-t_0)^2 . \tag{2.2}
```

(On the left, $dt$ is the usual symbol for a clock error, not a differential. It is unfortunate, but everybody writes it so.) Our sign convention is
that of the whole book: $dt > 0$ means that **the clock is ahead**; it shows $t_{\text{clock}} = t_{\text{true}} + dt$.

Equation (2.2) is exactly what a GPS satellite sends about its own clock: three numbers $a_0$, $a_1$, $a_2$ and the reference time $t_0$, which the interface specification
calls clock data reference time ([IS-GPS-200][is-gps-200]). On 9 April 2024 at 0 hours the satellite G01 sent $a_0 = 1.787501\times10^{-4}$ s,
$a_1 = 2.387\times10^{-12}$ and $a_2 = 0$. Two hours later, at $t - t_0 = 7200$ s, its clock error was

```math
1.787501\times10^{-4}\ \text{s} + 2.387\times10^{-12}\cdot 7200\ \text{s} = 1.787673\times10^{-4}\ \text{s} .
```

Multiplied by $c$ this is 53.59 km. A receiver that ignored the clock correction of this satellite would be wrong by tens of kilometres. The change within
the two hours, 17.2 nanoseconds, is still 5.2 m.

### How good are clocks?

The next table gives typical values of the relative frequency error ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 5), after calibration as far as this is usual, and what follows from them. They are orders of magnitude, individual clocks
differ a lot.

| clock | relative frequency error | time error after one day | as a distance |
|---|---:|---:|---:|
| quartz in a wrist watch | $10^{-5}$ | 0.9 s | 260 000 km |
| temperature-compensated quartz in a receiver | $10^{-6}$ | 0.09 s | 26 000 km |
| oven-controlled quartz | $10^{-9}$ | 90 µs | 26 km |
| rubidium or caesium clock in a satellite | $10^{-13}$ | 9 ns | 2.6 m |
| hydrogen maser | $10^{-14}$ | 0.9 ns | 26 cm |

Two conclusions. The receiver clock is hopeless at the level of metres, so its error is estimated anew at every
epoch, as in chapter 1. And even the clocks in the satellites wander by metres in a day, so the correction that the satellites send must
be renewed again and again, normally every few hours. For centimetres that is not enough. Precise point
positioning uses satellite clock corrections that analysis centres have computed afterwards from observations, every 30 seconds or more often ([chapter 7](07-orbits.md)).

### Frequency errors are not constant: the idea of the Allan deviation

If the frequency error were constant, we could measure it once and correct it forever. What matters is how much it *changes*. This is
described as follows. Divide the time into intervals of length $\tau$, and let $\bar a_k$ be the mean frequency error in the interval $k$. The **Allan deviation**
compares neighbouring intervals ([Allan, 1966][allan-1966]):

```math
\sigma_a(\tau) = \sqrt{\tfrac12\,\overline{(\bar a_{k+1} - \bar a_k)^2}} , \tag{2.3}
```

where the bar means the average over all pairs. The factor $\tfrac12$ is there because the variance of a difference of two independent
values is twice the variance of one. The number $\tau\sigma_a(\tau)$ tells about how well the clock error can be predicted over the time $\tau$: use the frequency of the last interval for
the next one, and the prediction is wrong by roughly this amount.

If the frequency errors in neighbouring moments are independent of each other (white frequency noise), averaging over a time $\tau$ four times as long halves the error, so $\sigma_a \propto 1/\sqrt\tau$. This is seen in atomic clocks over minutes and hours. A
simulation shows it.

```python
import numpy as np

rng = np.random.default_rng(3)
a = rng.normal(0.0, 1e-11, 400_000)        # frequency error of every second (simulated)
print("tau [s]   Allan deviation   prediction error [ns]   [mm]")
for tau in (1, 16, 256, 4096):
    means = a[: a.size // tau * tau].reshape(-1, tau).mean(axis=1)
    allan = np.sqrt(0.5 * np.mean(np.diff(means) ** 2))
    print(f"{tau:6d}  {allan:15.1e}  {1e9 * tau * allan:18.3f}  {299792458e3 * tau * allan:12.1f}")
```

```text
tau [s]   Allan deviation   prediction error [ns]   [mm]
     1          1.0e-11               0.010           3.0
    16          2.5e-12               0.040          12.0
   256          6.2e-13               0.158          47.4
  4096          1.7e-13               0.677         203.1
```

The deviation falls by a factor of four when $\tau$ grows by sixteen, yet the prediction error grows all the same, as $\sqrt\tau$. No clock can
be predicted for ever.

## 2.2 Time scales: atomic time, UTC and leap seconds

A **time scale** is an agreement on two things: how long the second is and from which moment we count ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 2).

**TAI**, the international atomic time, is the mean of several hundred atomic clocks in laboratories all over the
world. Its second is that of the caesium atom, realised as well as technology allows. TAI knows nothing about
day and night.

**UT1**, the universal time, is the opposite. It is the angle by which the Earth has rotated, expressed as a time. At noon UT1 the mean Sun is above Greenwich. But the
Earth is a poor clock. It is slowed down by the tides and changes its speed when masses move in the atmosphere, the oceans and the core. At present a rotation with respect
to the Sun lasts about a millisecond more or less than 86 400 atomic seconds, and in the long run the Earth falls behind.

**UTC**, coordinated universal time, is the compromise that our wall clocks show (plus the time zone). It ticks in atomic seconds, but it is kept
within 0.9 seconds of the Earth's rotation:

```math
\lvert \text{UT1} - \text{UTC} \rvert < 0.9\ \text{s} . \tag{2.4}
```

When the difference threatens to become larger, a **leap second** is inserted at the end of June or December: after 23:59:59 comes 23:59:60, and
only then 00:00:00. So the difference between TAI and UTC is always a whole number of seconds, and it grows in steps. It was 10 s on 1 January 1972, when the
system began, and it has been 37 s since 1 January 2017. Leap seconds cannot be calculated in advance, because nobody can predict the rotation of the
Earth for years; they are announced about half a year before. In 2022 the member states of the Metre Convention ([CGPM, 2022][cgpm-2022]) decided to
allow a larger difference than 0.9 s from 2035 at the latest, so leap seconds will become rare or disappear.

![Steps of UTC with respect to the atomic time since 1972, and the constant differences of GPS and BeiDou time](figures/ch02-scales.svg)

*TAI minus the other time scales. UTC falls behind the atomic time by one second at every leap second. GPS time agreed with UTC in
1980 and has kept its distance to TAI since; BeiDou time agreed with UTC in 2006.*

**TT**, terrestrial time, is used for the positions of the Sun, the Moon and the planets. It has the same rate as TAI and an offset that exists for historical reasons ([Petit and Luzum, 2010][petit-luzum-2010], chapter 10):

```math
\text{TT} = \text{TAI} + 32.184\ \text{s} . \tag{2.5}
```

## 2.3 The times of the navigation systems

A navigation system must not have leap seconds. During a leap second the time of day would be ambiguous, and every distance measured
across it would be wrong by 300 000 km. The systems therefore use atomic time scales of their own, which run through. When such a system was started, its time was set to the UTC of that
moment. After that UTC made its leap seconds, and the navigation time did not.

**GPS time** (GPST) began on 6 January 1980 at 0 hours UTC ([IS-GPS-200][is-gps-200]). At that time TAI minus UTC was 19 s. GPS time has kept this distance to TAI:

```math
\text{GPST} = \text{TAI} - 19\ \text{s}, \qquad
\text{GPST} - \text{UTC} = (\text{TAI} - \text{UTC}) - 19\ \text{s} . \tag{2.6}
```

Since 2017 this is $37 - 19 = 18$ s. A GPS receiver that shows GPS time is 18 s ahead of the official time.

**Galileo system time** was defined so that it agrees with GPS time in its seconds; its week count begins on 22 August 1999 ([Galileo OS SIS ICD][galileo-icd]).
**BeiDou time** (BDT) began on 1 January 2006 at 0 hours UTC ([BeiDou ICD][beidou-icd]), when TAI minus UTC was 33 s:

```math
\text{BDT} = \text{TAI} - 33\ \text{s} = \text{GPST} - 14\ \text{s} . \tag{2.7}
```

**GLONASS time** is the exception. It follows the UTC of Russia, with leap seconds, plus three hours (the time of Moscow; [GLONASS ICD][glonass-icd]). In files in the RINEX format, the usual format of observation files ([chapter 6](06-signals.md)), the epochs of GLONASS messages, and of observations if the file contains GLONASS alone, are given in UTC ([Gini and Hauschild, 2024][gini-hauschild-2024], section 4.1), without the
three hours. QZSS and NavIC use the seconds of GPS time ([IS-QZSS-PNT][is-qzss-pnt]; [NavIC ICD][navic-icd]).

Here is one and the same moment in all scales:

| scale | 9 April 2024, noon GPS time | difference from GPST |
|---|---|---:|
| GPS, Galileo, QZSS | 12:00:00.000 | 0 |
| BeiDou | 11:59:46.000 | $-14$ s |
| UTC | 11:59:42.000 | $-18$ s |
| GLONASS (Moscow) | 14:59:42.000 | $+3$ h $-18$ s |
| TAI | 12:00:19.000 | $+19$ s |
| TT | 12:00:51.184 | $+51.184$ s |

What happens if somebody confuses GPS time and UTC? The satellites move at 3.9 km/s. In 18 s they cover 70 km. A program that evaluates the orbit
at the wrong time puts each satellite 70 km away from its true place, and the position is nonsense. Mistakes of this size are at least noticed. The dangerous ones are smaller.

### Whole seconds are only half the story

The relations above are exact as definitions of the whole seconds. In reality each system has its own clocks, and they are steered to agree. Differences of some nanoseconds up to some tens of
nanoseconds remain between the systems ([Gini and Hauschild, 2024][gini-hauschild-2024], section 4.1), and 10 ns are 3 m. In addition each receiver delays the signals of the systems by different amounts in its electronics. Therefore a program that
combines several systems estimates one receiver clock for each system, or one clock and a difference, the **inter-system bias** ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 21). This costs one more unknown per system and
is the reason why a second system with only one satellite in view brings nothing ([chapter 13](13-single-point-positioning.md)).

## 2.4 How to write down a moment

### Weeks and seconds of week

GPS counts time in weeks since 6 January 1980, which was a Sunday. A moment is given as the **GPS week** $w$ and the **seconds of week** $s$, from 0 to 604 799:

```math
\text{seconds since 6 January 1980} = 604\,800\,w + s . \tag{2.8}
```

The satellites repeat this notation in their messages. In the original message of GPS there were only 10 bits for the week number, that is 1024 values ([IS-GPS-200][is-gps-200]). After 1023 the count starts again with 0,
which is called the **week rollover**. $1024$ weeks are 19.6 years. It happened on 22 August 1999 and on 7 April 2019, and the next one is on
21 November 2038. Old receivers then show a date 19.6 years in the past. The cure is to know the approximate date from another source. If $w_{\text{a}}$ is an approximate week, for example from the
date of a file, and $w_{10}$ the transmitted number, the full number is

```math
w = w_{10} + 1024\cdot\mathrm{round}\!\left(\frac{w_{\text a} - w_{10}}{1024}\right) , \tag{2.9}
```

which is right as long as the approximate date is wrong by less than 9.8 years. The newer messages of GPS and those of Galileo and BeiDou have more bits: with 12 bits the
count of Galileo lasts 78 years and with 13 bits that of BeiDou 157 years ([Galileo OS SIS ICD][galileo-icd]; [BeiDou ICD][beidou-icd]).

### Counting days: the Julian date

Calendar dates are bad for calculations, because months and years have different lengths. Astronomers therefore number the days ([Montenbruck and Gill, 2000][montenbruck-gill-2000], appendix A). The **Julian date** JD counts days since a
moment far in the past (noon on 1 January 4713 BC in the Julian calendar). The numbers are large, and the day begins at noon. For practical use there is the **modified Julian date**,

```math
\text{MJD} = \text{JD} - 2\,400\,000.5 , \tag{2.10}
```

which begins at midnight and is zero on 17 November 1858. 6 January 1980 has MJD 44 244, so that

```math
w = \left\lfloor \frac{\text{MJD} - 44\,244}{7} \right\rfloor , \qquad s = 86\,400\,(\text{MJD} - 44\,244 - 7w) . \tag{2.11}
```

($\lfloor x \rfloor$ is the largest integer that is not greater than $x$.)

### From the calendar to the number of the day

How many days lie between two dates? The difficulty is February. The trick is to let the year begin on 1 March, so that the leap day comes
at the very end and does not disturb the months before. Count the year as $y' = y$ for March to December and $y' = y - 1$ for January and February, and the months as $m' = 0$ for March to $m' = 11$ for February.

*Days of the years.* A year has 365 days. Every fourth year has one more, except every hundredth, but again every four-hundredth. The number of days in $y'$ years is

```math
365\,y' + \lfloor y'/4 \rfloor - \lfloor y'/100 \rfloor + \lfloor y'/400 \rfloor .
```

*Days of the months.* From March on, the lengths are 31, 30, 31, 30, 31, 31, 30, 31, 30, 31, 31 and the rest. The first five add up to 153 days, and then the pattern repeats. The number of days before the month $m'$ is therefore about $153m'/5$, and
the right rounding is

```math
\left\lfloor \frac{153\,m' + 2}{5} \right\rfloor = 0, 31, 61, 92, 122, 153, 184, 214, 245, 275, 306, 337 \tag{2.12}
```

for $m' = 0, 1, \dots, 11$.

You can check a few values: before June ($m' = 3$) lie March, April and May with $31 + 30 + 31 = 92$ days.

Together, with the day $d$ of the month and a constant that sets the zero to 17 November 1858:

```math
\begin{aligned}
\text{MJD} ={}& 365\,y' + \lfloor y'/4 \rfloor - \lfloor y'/100 \rfloor + \lfloor y'/400 \rfloor\\
& + \left\lfloor \frac{153\,m'+2}{5} \right\rfloor + d - 678\,882 .
\end{aligned} \tag{2.13}
```

**Example.** 9 April 2024: $y' = 2024$, $m' = 1$, $d = 9$. The years give $738\thinspace 760 + 506 - 20 + 5 = 739\thinspace 251$, the month gives 31. So
MJD $= 739\thinspace 251 + 31 + 9 - 678\thinspace 882 = 60\thinspace 409$. Subtract 44 244: 16 165 days, that is 2309 weeks and 2 days. It is the GPS week 2309, day 2 (Tuesday, if Sunday is 0). Noon is $2\cdot86\thinspace 400 + 43\thinspace 200 = 216\thinspace 000$ seconds of week.

### Day of year and decimal year

File names of GNSS data contain the **day of year**, from 1 to 365 or 366. 9 April 2024 is day $31 + 29 + 31 + 9 = 100$.
For the slow motion of stations a **decimal year** is convenient: the year plus the elapsed part of it,

```math
\text{decimal year} = y + \frac{\text{days since 1 January, 0 hours}}{\text{days of this year}} . \tag{2.14}
```

Noon on 9 April 2024 is $2024 + 99.5/366 = 2024.27186$. Note the 99.5: on 1 January at 0 hours no part of the year has passed. An error of one day in this number changes a station that
moves by 25 mm per year by only 0.07 mm, so the exact definition is not critical.

### Do not store time as a floating-point number

A computer stores a floating-point number with about 16 significant digits. That sounds like plenty. But the Julian date 2 460 410.0 has already used 7 of them before the decimal point. The
smallest step that can be represented is then $4.7\times10^{-10}$ days, or 40 microseconds. In that time light travels 12 km. The modified Julian date is better, 0.6 microseconds, but
still far from a nanosecond.

There are two good solutions: keep the week or the day as an integer and only the seconds as a floating-point number, or count nanoseconds in a 64-bit integer. The integer reaches
$2^{63}$ ns, which is 292 years in both directions, and is exact. Differences of two such integers are exact too, and only then are they converted to seconds.

```python
from pygnsslab import gtime

def mjd_from_date(year, month, day):                                # equation (2.13)
    y, m = (year, month - 3) if month > 2 else (year - 1, month + 9)
    return 365 * y + y // 4 - y // 100 + y // 400 + (153 * m + 2) // 5 + day - 678882

mjd = mjd_from_date(2024, 4, 9)
week, day_of_week = divmod(mjd - 44244, 7)
print("MJD", mjd, "  week", week, "  seconds of week at noon", 86400 * day_of_week + 43200)

t = gtime.from_calendar(2024, 4, 9, 12)                             # the same with the software
week, sow = gtime.gps_week_sow(t)
year, doy = gtime.year_doy(t)
print("pygnsslab:", float(gtime.mjd(t)), int(week), float(sow), " day of year", int(doy))
for scale in ("UTC", "BDT", "TAI", "TT"):
    print(f"{scale:4s}", gtime.format_epoch(gtime.convert(t, "GPS", scale)))

jd = mjd + 2400000.5 + (12 * 3600 + 1e-6) / 86400                   # one microsecond after noon
back = (jd - 2400000.5 - mjd) * 86400 - 12 * 3600
print("one microsecond in a floating-point Julian date:", back * 1e6, "microseconds")
```

```text
MJD 60409   week 2309   seconds of week at noon 216000
pygnsslab: 60409.5 2309 216000.0  day of year 100
UTC  2024-04-09 11:59:42.000
BDT  2024-04-09 11:59:46.000
TAI  2024-04-09 12:00:19.000
TT   2024-04-09 12:00:51.184
one microsecond in a floating-point Julian date: 0.0 microseconds
```

The last line shows that the microsecond has disappeared completely.

## 2.5 The rotation of the Earth as a clock

### Why a day is not a rotation

Look at the Sun at noon, and again at the next noon. Between the two the Earth has turned once with respect to the Sun: this is the **solar day** of 86 400 s. But in this
day the Earth has also moved on along its path around the Sun, by about one degree. To bring the Sun back to the south, it had to turn one degree more than a full circle. With respect to the stars, a full rotation is
therefore finished earlier. This is the **sidereal day** ([Montenbruck and Gill, 2000][montenbruck-gill-2000], chapter 5).

![The Earth at two positions of its path around the Sun; after one full rotation it must turn about one degree more until the Sun is in the south again](figures/ch02-sidereal.svg)

*The arrow marks a place on the Earth where it is noon on day 1. After one full rotation with respect to the stars the arrow has the old direction (grey), but the
Sun is not yet above the place. The Earth has to turn on by the angle that it has moved around the Sun (angle strongly exaggerated).*

How much earlier? In one year the Earth makes 365.2422 rotations with respect to the Sun. In the same time its motion around the Sun adds exactly one: 366.2422 rotations with respect to the stars. The ratio is

```math
\frac{366.2422}{365.2422} = 1.0027379 , \tag{2.15}
```

and the sidereal day has $86\thinspace 400/1.0027379 = 86\thinspace 164.1$ s, or 23 h 56 min 4.1 s. The angular velocity of the Earth is

```math
\omega_E = \frac{2\pi}{86\,164.1\ \text{s}} = 7.2921\times10^{-5}\ \text{rad/s} . \tag{2.16}
```

The value in the GPS specification is $7.2921151467\times10^{-5}$ rad/s ([IS-GPS-200][is-gps-200]). It carries a point on the equator eastwards with $\omega_E\cdot 6\thinspace 378\thinspace 137\ \text{m} = 465$ m/s.

You can see the sidereal day in GNSS data. A GPS satellite goes around the Earth twice in one sidereal day. Its track above the ground repeats after nearly this time, so
the same constellation stands over your antenna about four minutes earlier every day. (The real orbits repeat about nine seconds faster than the stars, and every satellite a little differently; [Choi et al., 2004][choi-2004].) Errors that depend on the direction of the satellites, such as reflections from a nearby wall, repeat with the same rhythm.

### Sidereal time

To calculate where the Sun and the Moon are above the rotating Earth, we need the angle between the zero meridian and a fixed direction in space, the vernal
equinox (the direction to the Sun at the beginning of spring). This angle is the **Greenwich mean sidereal time**, GMST. It is traditionally given as a time: 24 hours are a full circle. The definition of 1982 ([Aoki et al., 1982][aoki-1982])
starts with the value at 0 hours UT1 of the day,

```math
\begin{aligned}
\text{GMST}_0 ={}& 24\,110.548\,41 + 8\,640\,184.812\,866\,T_u\\
& + 0.093\,104\,T_u^2 - 6.2\times10^{-6}\,T_u^3 ,
\end{aligned} \tag{2.17}
```

in seconds, where $T_u$ is the number of Julian centuries (36 525 days) from 1 January 2000, 12 hours UT1, to 0 hours UT1 of the day in question. To this one adds the rotation since midnight,

```math
\text{GMST} = \text{GMST}_0 + 1.002\,737\,909\,35\;\text{UT1} , \tag{2.18}
```

with UT1 in seconds since midnight. We can understand every number. The first one is GMST minus UT1 at the origin of $T_u$, 6 h 41 min 50.5 s. The second one, divided by 36 525, is
236.555 s: the 3 min 56 s that sidereal time gains every day. The two small terms come from the slow change of the axis of the Earth (precession); they are measured, not derived. The factor in (2.18) is our ratio (2.15), with more digits.

**Example.** For 9 April 2024, 0 hours, $T_u = 8864.5/36\thinspace 525 = 0.242\thinspace 696\thinspace 783$ and

```math
\text{GMST}_0 = 24\,110.548 + 2\,096\,945.059 + 0.005 = 2\,121\,055.613\ \text{s} .
```

Without the 24 full circles of 86 400 s this is 47 455.613 s, or 13 h 10 min 55.6 s, an angle of 197.73 degrees.

### How exactly do we need UT1?

If UT1 is wrong by one millisecond, the calculated orientation of the Earth is wrong by $7.29\times10^{-8}$ rad. At the equator this is 46 cm, at the distance of a GPS satellite 1.9 m. Whoever calculates orbits in space
and stations on the ground must know UT1 much better than a millisecond, and it can only be measured, not predicted for long. The analysis centres do this, and they convert
their orbits to the rotating Earth before they publish them. So the user of the orbits does not have to care about UT1. GMST is needed only for the
direction of the Sun and the Moon, which control the tides and the orientation of the satellites. For this purpose even the full 0.9 s of equation (2.4) does no harm: it turns the Moon by 13.5 seconds of arc, and
the tide, about 30 cm high, changes by a few hundredths of a millimetre.

## 2.6 Moving clocks run slow

Clocks in satellites do not run at the same rate as clocks on the ground, even if they are perfect. This is not a technical
weakness but a property of time, described by the theory of relativity ([Ashby, 2003][ashby-2003]). There are two effects with opposite signs. The first comes from the velocity.

### A clock made of light

Imagine a clock that consists of two mirrors at the distance $\ell$, one above the other, between which a flash of light runs up and down. For an observer who rests beside it, one way
takes $\Delta t_0 = \ell/c$. Now the clock flies past us sideways with the velocity $v$. While the light goes up, the upper mirror moves
on by $v\Delta t$, so for us the light runs along a slanted line, the hypotenuse of a right-angled triangle. The speed of light is the same for every observer: that is the experimental fact on
which the theory rests. So

```math
(c\,\Delta t)^2 = \ell^2 + (v\,\Delta t)^2 = (c\,\Delta t_0)^2 + (v\,\Delta t)^2 .
```

We solve for $\Delta t$:

```math
\Delta t = \frac{\Delta t_0}{\sqrt{1 - v^2/c^2}} > \Delta t_0 . \tag{2.19}
```

We see the moving clock tick more slowly. While our clock advances by $\Delta t$, the moving one advances only by $\Delta t_0 = \Delta t\sqrt{1 - v^2/c^2}$. For velocities far below that of light, $\sqrt{1-\epsilon} \approx 1 - \epsilon/2$, and the relative frequency error of the moving clock is

```math
a_v = -\frac{v^2}{2c^2} . \tag{2.20}
```

### The number for a GPS satellite

How fast is the satellite? On a circular orbit with the radius $r$, the acceleration towards the centre, $v^2/r$, is caused by gravity, $GM/r^2$, where $GM = 3.986\thinspace 004\thinspace 418\times10^{14}\ \text{m}^3/\text{s}^2$ is
the gravitational constant times the mass of the Earth ([Petit and Luzum, 2010][petit-luzum-2010], chapter 1). So

```math
v = \sqrt{\frac{GM}{r}} . \tag{2.21}
```

With $r = 26\thinspace 560$ km this is 3874 m/s, and

```math
a_v = -\frac{(3874)^2}{2\cdot(2.998\times10^8)^2} = -8.35\times10^{-11} .
```

Per day (86 400 s) the satellite clock loses 7.2 microseconds. The clock on the ground moves too, because the Earth rotates. At the equator it has 465 m/s and loses 0.1 microseconds per day. Compared
with a clock on the equator, the satellite clock loses 7.1 microseconds per day.

## 2.7 Clocks in a valley run slow

The second effect comes from gravity: the deeper a clock is in the gravity field, the slower it runs. We derive it with a thought experiment of Einstein.

### The accelerated lift

In a closed cabin nobody can tell whether the cabin stands on the Earth or is accelerated upwards in empty space with $g = 9.81\ \text{m/s}^2$. Everything falls to the floor in the same way. This is
the **equivalence principle**. So we may calculate in the accelerated cabin, where no gravity exists, and transfer the result.

At the ceiling, at the height $H$ above the floor, a lamp sends light with the frequency $f$. The light needs the time $H/c$ to the floor. During this time the floor has become faster by $\Delta v = gH/c$, and it moves *towards* the light.
Somebody who moves towards a source sees a higher frequency, by the fraction $\Delta v/c$ (the Doppler effect, [chapter 6](06-signals.md)). An observer on the floor therefore measures the frequency

```math
f\left(1 + \frac{gH}{c^2}\right) . \tag{2.22}
```

Because of the equivalence principle the same happens on the Earth. The oscillations of the lamp are a clock. Seen from the floor, **the clock at the ceiling runs fast**, by the fraction $gH/c^2$. For one metre this is
$1.1\times10^{-16}$. The best laboratory clocks can see it.

### From the lift to the satellite

A satellite is so high that $g$ is not constant on the way: $g(r) = GM/r^2$. We divide the way into short pieces $dr$, on each of which $g$ is constant, and add up. From the surface at the radius $R$ to the orbit at $r$ this is

```math
a_g = \int_R^r \frac{GM}{r'^2 c^2}\,dr' = \frac{GM}{c^2}\left(\frac1R - \frac1r\right) . \tag{2.23}
```

With $GM/c^2 = 4.435$ mm, $R = 6371$ km and $r = 26\thinspace 560$ km:

```math
a_g = 4.435\times10^{-3}\ \text{m}\cdot\left(1.5696\times10^{-7} - 3.7651\times10^{-8}\right)\ \text{m}^{-1} = 5.29\times10^{-10} .
```

Per day the satellite clock gains 45.7 microseconds.

### Both together

The clocks in GPS satellites run fast by $45.7 - 7.1 = 38.6$ microseconds per day. With (2.20), (2.21) and (2.23) the sum for a circular orbit is

```math
a = \frac{GM}{c^2}\left(\frac1R - \frac{3}{2r}\right) + \frac{(\omega_E R)^2}{2c^2} . \tag{2.24}
```

![Relative rate of a clock in a circular orbit as a function of the height, split into the effect of velocity and of gravity](figures/ch02-relativity.svg)

*Calculated with equations (2.20) to (2.24). In low orbits the velocity dominates and the clocks run slow; above about 3200 km gravity dominates and they run fast.*

Without the last small term the sum is zero for $r = \tfrac32R$, at a height of 3186 km. The clock in a space station at a height of 400 km loses 25 microseconds per day, a clock
in a navigation satellite gains about 40.

The Earth is not a sphere, and a clock at the pole is closer to the centre than one at the equator but does not rotate with the same speed. The two differences cancel. All clocks at sea level run at the same rate, because
the surface of the sea is a surface on which gravity and rotation together have the same potential. With this potential, $W_0 = 62\thinspace 636\thinspace 856\ \text{m}^2/\text{s}^2$ ([Petit and Luzum, 2010][petit-luzum-2010]), formula (2.24) becomes
more precise:

```math
a = \frac{1}{c^2}\left(W_0 - \frac{3\,GM}{2r}\right) . \tag{2.25}
```

For GPS the result is $4.465\times10^{-10}$. The engineers have solved the problem before launch. The clocks are built to run slow by this amount on the ground: instead of
10.23 MHz they produce 10.229 999 995 43 MHz ([IS-GPS-200][is-gps-200]). In orbit they appear to an observer on the ground to have exactly 10.23 MHz.

```python
C, GM, W0 = 299792458.0, 3.986004418e14, 62636856.0
R, OMEGA = 6371000.0, 7.2921151467e-5
day = 86400e6                                                    # microseconds per day
orbits = {"400 km": 6.771e6, "GLONASS": 25.510e6, "GPS": 26.560e6, "BeiDou MEO": 27.906e6,
          "Galileo": 29.600e6, "geostationary": 42.164e6}
print("orbit         radius [km]  speed [m/s]   effect per day [microseconds]:")
print("                                         velocity    gravity       sum")
for name, r in orbits.items():
    v = np.sqrt(GM / r)
    slow = (-(v ** 2) + (OMEGA * 6378137.0) ** 2) / (2 * C ** 2) # relative to the equator
    fast = GM / C ** 2 * (1 / R - 1 / r)
    total = slow + fast
    print(f"{name:14s} {r / 1e3:9.0f}  {v:11.0f} {day * slow:11.1f} {day * fast:10.1f} {day * total:9.1f}")
a = (W0 - 1.5 * GM / 26.560e6) / C ** 2
print(f"GPS with the potential at sea level: {a:.4e}, {day * a:.2f} microseconds per day,")
print(f"clock set to {10.23e6 * (1 - a):.5f} Hz")
```

```text
orbit         radius [km]  speed [m/s]   effect per day [microseconds]:
                                         velocity    gravity       sum
400 km              6771         7673       -28.2        3.6     -24.6
GLONASS            25510         3953        -7.4       45.1      37.7
GPS                26560         3874        -7.1       45.7      38.6
BeiDou MEO         27906         3779        -6.8       46.4      39.7
Galileo            29600         3670        -6.4       47.2      40.8
geostationary      42164         3075        -4.4       51.1      46.6
GPS with the potential at sea level: 4.4646e-10, 38.57 microseconds per day,
clock set to 10229999.99543 Hz
```

### The orbit is not a circle

The factory setting is right for a circular orbit of the planned size. Real orbits are slightly elliptic. Close to the Earth the satellite is deeper in the gravity field *and* faster, and both make its clock slow. Far
from the Earth the opposite is true. The clock error therefore swings back and forth once per revolution. [Chapter 7](07-orbits.md) derives the formula

```math
\Delta t_{\text{rel}} = -\frac{2\,\sqrt{GM\,a_{\text{orb}}}}{c^2}\;e\,\sin E_{\text{k}} , \tag{2.26}
```

where $a_{\text{orb}}$ is the semi-major axis of the orbit, $e$ its eccentricity and $E_{\text k}$ the angle called eccentric anomaly; exercise 2.7 finds the amplitude in a simpler way. For GPS the
factor before $e$ is 2.29 microseconds. With $e = 0.01$ the swing is $\pm23$ ns, that is $\pm6.9$ m. GPS satellites do not send this term, the receiver must calculate it ([IS-GPS-200][is-gps-200]). (Only the clock data of GLONASS contain it already.)

There are two more effects of relativity, on the way of the signal instead of the clock: the rotation of the Earth while the signal travels (Sagnac effect, up to 40 m, [chapter 7](07-orbits.md)), and the delay of light in the gravity
field (Shapiro effect, up to 2 cm, [chapter 8](08-observation-equations.md)).

## 2.8 Common mistakes and misunderstandings

* **Confusing GPS time and UTC.** The difference is 18 s since 2017, and it is not constant over the years. Log files of cameras and computers are in UTC, observation files in GPS time.
* **Applying the 14 s of BeiDou twice, or never.** Epochs in observation files are in the time scale named in the header, normally GPS time. The times in BeiDou navigation messages are in BeiDou time.
* **Counting the day of year from zero.** 1 January is day 1. In the decimal year 1 January, 0 hours, is the fraction 0.
* **Taking differences of seconds of week across midnight on Saturday.** From 604 790 to 10 are 20 s, not $-604\thinspace 780$. If a difference is larger than half a week, add or subtract 604 800.
* **"Without the correction of relativity, GPS positions would drift by 11 km per day."** The number is right for the *clocks*: 38.6 µs times $c$ is 11.6 km. But the error would be the same for all satellites of a system, and
  a common error of all satellite clocks is absorbed by the estimated receiver clock. The position would suffer in a more subtle way: the satellites would be calculated at the wrong moment, after one day 38.6 µs times 3.9 km/s = 15 cm away, and every day 15 cm
  more. What cannot be ignored is the *periodic* term (2.26), because it differs from satellite to satellite.
* **"Clock corrections are small because the clocks are good."** They are up to a millisecond, 300 km. The clocks are good because their errors can be *predicted*.

## Summary

* A clock counts oscillations. A relative frequency error $a$ makes it wrong by $a\Delta t$ after the time $\Delta t$. The satellites describe their clock errors by $a_0 + a_1(t-t_0) + a_2(t-t_0)^2$.
* 1 ns is 30 cm. Receiver clocks must be estimated at every epoch; satellite clocks can be predicted to metres for hours.
* TAI is pure atomic time, UT1 the rotation of the Earth, UTC an atomic time with leap seconds that stays within 0.9 s of UT1.
* GPST = TAI $-$ 19 s; GPST $-$ UTC = 18 s since 2017. BDT = GPST $-$ 14 s. Galileo uses the seconds of GPST. GLONASS follows UTC.
* A moment is written as week and seconds of week, or as MJD; in the computer as an integer number of nanoseconds. A floating-point Julian date resolves only 40 µs.
* The Earth turns once in 86 164.1 s with respect to the stars. GMST gives the angle, equations (2.17) and (2.18).
* Clocks in GPS satellites lose 7.1 µs per day by their velocity and gain 45.7 µs per day by their height; together $+38.6$ µs per day, corrected in the factory. The ellipticity of the orbit adds a periodic term, 14 m for an eccentricity of 0.02, which the user must correct.

## Exercises

**2.1** The oscillator of a receiver is too fast by $0.5\times10^{-6}$. How large is its error after one hour, in microseconds and in kilometres? After what time is it wrong by one millisecond?

**2.2** Convert 27 December 2026, 06:30:00 UTC by hand to GPS time, MJD, GPS week, seconds of week and day of year. (Assume that no leap second has been added since 2017.)

**2.3** An old receiver shows the 10-bit week number 285. The file was written about 2024. Which date is the Sunday of that week? Which date does a receiver show that does not know about the rollover of 2019?

**2.4** You observe a reflection that disturbs satellite G05 today at 10:00:00. When do you expect it in ten days?

**2.5** Calculate the effect of velocity and gravity on the clock in a satellite at the radius 29 600 km by hand with equation (2.24). Then show that the sum without the rotation of the Earth is zero at $r = \tfrac32R$.

**2.6** A caesium clock is carried from sea level to a mountain at 2000 m and stays there for a day. By how many nanoseconds is it ahead when it returns (ignore the journey)? Which clocks of the table in section 2.1 are good enough to show the effect?

**2.7** (demanding) Derive the amplitude of (2.26) for a nearly circular orbit. Use the conservation of energy, $v^2 = GM(2/r - 1/a_{\text{orb}})$, to show that the deviation of the clock rate from its mean is $-\tfrac{2GM}{c^2}(1/r - 1/a_{\text{orb}})$. Insert
$1/r \approx (1 + e\cos nt)/a_{\text{orb}}$ with $n = \sqrt{GM/a_{\text{orb}}^3}$ and integrate over the time.

**2.8** (computer) Write a function for GMST from equations (2.17) and (2.18) and compare it with `pygnsslab.gtime.gmst` for ten dates between 1990 and 2030. How large is the change of GMST if you confuse GPS time with UTC?

Solutions are in [appendix D](appendix-d-solutions.md).

## Where this is used

* `pygnsslab.gtime`: epochs are `numpy.datetime64[ns]`, 64-bit integers of nanoseconds in GPS time. `from_calendar`, `mjd`, `gps_week_sow`, `from_gps_week`, `year_doy`, `decimal_year` and `convert` implement sections 2.2 to 2.4, `gmst` equations (2.17) and (2.18). The factor in (2.18) is treated as constant; its tiny change with time
  amounts to about a microsecond.
* The leap second table is built in and can be replaced (`set_leap_seconds`). The leap second itself, 23:59:60 UTC, has no representation of its own in `datetime64` and appears as 00:00:00.
* The readers of files convert BeiDou time and UTC to GPS time while loading. Galileo, QZSS and NavIC time are taken as equal to GPS time; the remaining nanoseconds are part of the inter-system biases that the engines estimate.
* `constants.F_REL` is the factor $-2\sqrt{GM}/c^2$ of (2.26); `orbits.broadcast` applies the clock polynomial (2.2) and the periodic term.
* `gmst` is called with UT1 $-$ UTC from the Earth rotation parameters in PPP and with zero in relative positioning, which is allowed for the reason given at the end of section 2.5.

## Further reading

* [IS-GPS-200][is-gps-200]: the clock model of GPS, the week count and the frequency offset of the satellite clocks.
* Petit and Luzum (eds) (2010): the conventions of the International Earth Rotation and Reference Systems Service, with time scales, Earth rotation and relativity.
* [Aoki et al. (1982)][aoki-1982]: the definition of the sidereal time formula.
* Teunissen and Montenbruck (eds) (2017): chapters on time, clocks and relativity in the handbook.

[allan-1966]: appendix-e-bibliography.md#allan-1966
[aoki-1982]: appendix-e-bibliography.md#aoki-1982
[ashby-2003]: appendix-e-bibliography.md#ashby-2003
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[bipm-2019]: appendix-e-bibliography.md#bipm-2019
[cgpm-2022]: appendix-e-bibliography.md#cgpm-2022
[choi-2004]: appendix-e-bibliography.md#choi-2004
[galileo-icd]: appendix-e-bibliography.md#galileo-icd
[gini-hauschild-2024]: appendix-e-bibliography.md#gini-hauschild-2024
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[is-qzss-pnt]: appendix-e-bibliography.md#is-qzss-pnt
[montenbruck-gill-2000]: appendix-e-bibliography.md#montenbruck-gill-2000
[navic-icd]: appendix-e-bibliography.md#navic-icd
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
