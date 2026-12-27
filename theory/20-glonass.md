# 20. GLONASS and other special cases

Chapters [17](17-integer-ambiguities.md) to [19](19-ppp-ar.md) rest on two silent assumptions: all satellites of a constellation
transmit on the same frequency, and all of them pass through the receiver in the same way. For most satellites this is
true. This chapter is about the exceptions: GLONASS, where every satellite has its own frequency; the older BeiDou
satellites, whose code and clocks behave differently; one series of GPS satellites with a restless third frequency; and receivers
that track satellites of one constellation in different ways. For each case we ask the same three questions. What is different?
What does it do to the equations? How can it be repaired?

You need the combinations of [chapter 8](08-observation-equations.md), integer estimation from [chapter 17](17-integer-ambiguities.md),
baselines from [chapter 18](18-baselines.md), and for section 20.9 the integer ambiguities of PPP from [chapter 19](19-ppp-ar.md).

## 20.1 Two ways to tell satellites apart

A receiver hears all satellites at once. There are two ways to separate the voices.

* **Code division** (CDMA): all satellites transmit on the same frequency, each with its own code. The receiver finds a satellite by
  correlating with its code ([chapter 6](06-signals.md)). GPS, Galileo, BeiDou and QZSS do this.
* **Frequency division** (FDMA): all satellites use the same code, each on its own frequency, as radio stations do. The older
  signals of GLONASS, called G1 and G2 here, work this way.

A GLONASS satellite has a *frequency channel number* $k$ between $-7$ and $+6$. It transmits on ([GLONASS ICD][glonass-icd])

```math
f_1(k) = 1602\ \mathrm{MHz} + k\cdot 562.5\ \mathrm{kHz}, \qquad f_2(k) = 1246\ \mathrm{MHz} + k\cdot 437.5\ \mathrm{kHz} \tag{20.1}
```

There are 24 satellites, but only 14 channel numbers. Two satellites on opposite sides of the same orbit share one number ([GLONASS ICD][glonass-icd]). The
Earth is always between them, so a user on the ground never receives both. In orbit this would be a problem, on the ground it is not.

It is useful to write the frequency with a relative step $\delta$:

```math
f(k) = f_0(1+k\delta), \qquad \delta = \frac{562.5\ \mathrm{kHz}}{1602\ \mathrm{MHz}} = \frac{437.5\ \mathrm{kHz}}{1246\ \mathrm{MHz}} = \frac{1}{2848} = 3.511\times10^{-4} \tag{20.2}
```

Both bands have the same $\delta$, and it is the inverse of a whole number. This small coincidence will be useful in section 20.3.
The ratio of the two frequencies is $f_1/f_2 = 1602/1246 = 9/7$ for every channel.

The wavelength follows from $\lambda = c/f$. Because $k\delta$ is at most 0.0025, we may expand $1/(1+k\delta)\approx 1-k\delta$:

```math
\lambda(k) = \frac{\lambda_0}{1+k\delta} \approx \lambda_0 - \lambda_0\delta\,k \tag{20.3}
```

| band | $\lambda_0$ at $k=0$ | $\lambda$ at $k=-7$ | $\lambda$ at $k=+6$ | step $\lambda_0\delta$ per channel |
|---|---:|---:|---:|---:|
| G1 | 187.136 mm | 187.597 mm | 186.743 mm | 0.0657 mm |
| G2 | 240.604 mm | 241.197 mm | 240.098 mm | 0.0845 mm |

The wavelengths of neighbouring channels differ by less than a tenth of a millimetre. This looks harmless. The next section shows
why it is not.

The newer GLONASS satellites also transmit CDMA signals, on frequencies common to all satellites ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 8). For these, nothing in the next
sections is needed.

## 20.2 First consequence: the double difference is not a multiple of one wavelength

We take a baseline between two receivers and form the difference rover minus base for one satellite $i$ (the *single difference* of
[chapter 18](18-baselines.md)). To keep the formulas short we assume that the geometry and the atmosphere are already removed, and we
leave out the sign $\Delta$: **in sections 20.2 to 20.7 all quantities are differences between the two receivers.** What remains
in the phase, in metres, is

```math
x_i = \lambda_i N_i + d + \varepsilon_i \tag{20.4}
```

where $N_i$ is an integer, and $d$ contains the clock difference and the difference of the phase biases of the receivers. $d$ is the same
for all satellites.

With code division all wavelengths are equal, $\lambda_i=\lambda$. The difference between satellite $i$ and a reference
satellite $r$ is

```math
x_i - x_r = \lambda(N_i-N_r)
```

(here and below without the noise). One unknown integer, $N_i-N_r$, and one known wavelength: this is what the methods of chapter 17 need.

With frequency division the same step gives

```math
x_i - x_r = \lambda_i N_i - \lambda_r N_r = \lambda_i(N_i-N_r) + (\lambda_i-\lambda_r)N_r \tag{20.5}
```

The common part $d$ is gone, as before. But the integer $N_r$ of the reference satellite did not disappear ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 26). It stands there with a
tiny factor, $\lambda_i-\lambda_r$. And $N_r$ is not a small number that one could neglect: it is the arbitrary count with which the two receivers
started. If it is $10^6$, the last term is 66 m for neighbouring channels.

**An example with numbers.** Let satellite $r$ have channel $0$ and $N_r=1000$, and satellite $i$ channel $+5$ and $N_i=1007$. Then
$\lambda_r = 187.1364$ mm and $\lambda_i=186.8084$ mm. The double difference is $186.8084\times1007-187.1364\times1000 = 979.7$ mm. Divided by $\lambda_i$ this gives
5.24. We expected the 7 and got a number that is not even close to an integer. The missing part is $(\lambda_i-\lambda_r)\times1000=-328$ mm.

### The datum integer

The remedy: we give the reference integer a value. The single difference of the code tells us $d$ to about a metre, because the code has no ambiguity.
So

```math
n_r = \mathrm{round}\left(\frac{x_r - \hat d}{\lambda_r}\right) \tag{20.6}
```

is close to the true $N_r$, though usually not equal to it. We call $n_r$ the *datum integer* (a datum is something you agree on in order to
measure everything else from it). We insert it in (20.5) in place of $N_r$ and move it to the left side:

```math
\frac{x_i - x_r + \lambda_r n_r}{\lambda_i} = n_i \tag{20.7}
```

If $n_r=N_r$, the right side is the integer $N_i$. What happens if the datum is wrong by $M$ cycles, $n_r=N_r+M$? The value $n_i$ will then
come out as $N_i+M$ plus a rest. We insert $N_i=n_i-M$ and $N_r=n_r-M$ into (20.5):

```math
x_i - x_r = \lambda_i n_i - \lambda_r n_r - M(\lambda_i-\lambda_r)
\approx \lambda_i n_i - \lambda_r n_r + M\lambda_0\delta\,(k_i-k_r) \tag{20.8}
```

The last step uses (20.3). A wrong datum therefore leaves an error that is **linear in the channel number**. Per channel and per cycle it is
0.066 mm on G1 and 0.085 mm on G2. With $M=5$ (one metre of code error) and the largest possible distance of 13 channels this is
4 mm, or 0.02 cycles. Nobody would notice it.

So the datum does not have to be correct. It only has to remain the same: while the arc continues, $n_r$ must not be changed.

## 20.3 Which integers can be estimated at all?

It seems strange that we may choose an integer that we do not know. Is information lost? This section gives the exact answer. ([Teunissen, 2019][teunissen-2019], treats the question in full generality: he formulates the double differences
of a frequency-division system so that they look almost like those of a code-division system and their integers can be estimated.) You can skip the section at first reading.

By (20.2) every frequency is a whole multiple of the channel step $F$ (562.5 kHz on G1): $f_i = q_iF$ with the integer $q_i=2848+k_i$. Let
$\Lambda=c/F$; this is 532.96 m on G1. Then $\lambda_i=\Lambda/q_i$. We write (20.4) in cycles:

```math
\phi_i = \frac{x_i}{\lambda_i} = N_i + q_i\,\frac{d}{\Lambda} \tag{20.9}
```

The unknown real number $d$ shifts every satellite by an amount proportional to $q_i$. We look for combinations $\sum_i c_i\phi_i$ with integer
coefficients $c_i$ from which $d$ disappears. The condition is

```math
\sum_i c_i q_i = 0 \tag{20.10}
```

and then $\sum_i c_i\phi_i=\sum_i c_iN_i$ is an integer that can be estimated without any assumption.

**Two satellites.** Condition (20.10) requires $c_i q_i=-c_r q_r$. If $q_i$ and $q_r$ have no common divisor, the smallest solution is $c_i=q_r$, $c_r=-q_i$. The
combination $q_rN_i-q_iN_r$ is an integer indeed. But the coefficients are about 2848. They multiply the noise of the phases by
$2848\sqrt2\approx4000$: from 0.01 cycles we get 40 cycles. In metres, the values that the double difference (20.5) can take are only
$\Lambda/(q_iq_r)=0.066$ mm apart. The integer exists, but no receiver will ever find it.

**Three satellites.** Now there is a much better solution. Take

```math
c_i = k_j-k_l,\qquad c_j=k_l-k_i,\qquad c_l=k_i-k_j \tag{20.11}
```

The sum of the three is zero, and so is $c_ik_i+c_jk_j+c_lk_l$ (multiply it out). Because $q=2848+k$, condition (20.10) holds. The
coefficients are small numbers. For the channels $1, 2, 3$ we get, after a change of sign, $\phi_1-2\phi_2+\phi_3$, whose noise is only $\sqrt6$
times that of one phase.

**Many satellites.** With $m$ satellites there are $m-1$ independent combinations free of $d$. We can choose $m-2$ of them free of
both a constant and a part linear in $k$, with small coefficients. The last one is hopeless: if it changes by one, the phases change by only 0.066 mm per
channel, far less than their noise. Compare this with code
division, where all $m-1$ double differences are useful integers. **Frequency division costs one integer.** This is the integer whose place is taken
by the datum.

This count holds if nothing is known about $d$. In section 20.2 we knew $d$ from the code. In (20.9) an error of 1 m in $d$ is 0.002 cycles per channel, so that the difference $\phi_i-\phi_r$
of any two satellites is close to an integer, too, and all $m-1$ differences can be used. But this works only as long as no other unknown is linear in the channel number.

The same thing can be said in another way. Replace all integers according to

```math
N_i \rightarrow N_i + M + n\,k_i, \qquad M, n\ \text{integer} \tag{20.12}
```

By (20.3), the change of $x_i$ is $\lambda_0M+(n\lambda_0-M\lambda_0\delta)k_i$, plus a term with $n\lambda_0\delta k_i^2$ that is a few millimetres. It consists of a
constant, which hides in $d$, and a part linear in $k_i$. As soon as the model contains an unknown linear in $k$ ([Banville et al., 2013][banville-2013]), the data cannot tell the two
sets of integers apart. We shall meet such an unknown now.

## 20.4 Second consequence: receivers of different makes

If both receivers are of the same make, the methods above are sufficient. With different makes, GLONASS ambiguities refuse to become
integers even if everything is done as described. The double differences contain an additional part that is, to a very good approximation, linear in the channel
number ([Wanninger, 2012][wanninger-2012]):

```math
x_i = \lambda_i N_i + d + \gamma\,k_i \tag{20.13}
```

$\gamma$ is the *inter-frequency bias rate* of the baseline, in metres per channel: the rate $\gamma_{\mathrm{rover}}$ of one receiver minus the rate
$\gamma_{\mathrm{base}}$ of the other. Between receivers of the same make the rates cancel. Between different makes they
differ by up to some centimetres per channel ([Wanninger, 2012][wanninger-2012]). Over 13 channels, 25 mm per channel become 33 cm, almost two wavelengths.

### Where it comes from

One would first suspect the filters of the receivers, which delay different frequencies differently. [Sleewaegen et al. (2012)][sleewaegen-2012] showed
that the main cause is much simpler: the code and the phase of a receiver do not refer to exactly the same instant. We can derive the effect with what we already
know.

Let the common part of the phases be $d$ and the common part of the codes $d_P$. If code and phase were measured at the same instant, both would be the same
clock difference. Suppose they are not, and let $B=d-d_P$, in metres. In (20.6) we take $\hat d$ from the
code. The datum integer is then not $N_r$ but

```math
n_r = \frac{x_r-d_P}{\lambda_r} = N_r + \frac{B}{\lambda_r}, \qquad\text{that is}\quad M=\frac{B}{\lambda_r} \tag{20.14}
```

(up to rounding). And (20.8) tells us what a wrong datum does: it creates a term linear in the channel number with the rate $M\lambda_0\delta$. With
$M\approx B/\lambda_0$ the wavelength cancels:

```math
\gamma = B\,\delta = 3.511\times10^{-4}\,B \tag{20.15}
```

The receiver does not delay the channels differently at all. It delays the phase against the code, by the same time for all satellites. The rate appears
because we count the cycles from a starting point that we read off the code. A receiver with $B=72$ m, that is 0.24 microseconds, produces a rate of
25 mm per channel, the same on G1 and G2. In cycles, the datum is off by $M=72/0.1871=385$.

This also explains a detail that will occur in the results: two estimates of the same rate can differ by some tenths of a millimetre up to a
millimetre per channel. The code from which the datum is taken has errors of some metres (the GLONASS code has inter-frequency biases of its own), and every cycle
changes the rate by 0.066 mm.

Since version 3.02 the observation files can contain this offset in the header record `GLONASS COD/PHS/BIS` ([Romero, 2020][romero-2020], section 5.2.16). By the rule of the format the phases
have to be corrected by this offset before the file is written, and the record only documents it. In the files that we examined the offset was
still in the phases. Then the rate between two receivers is
predicted from their values $B_{\mathrm{hdr}}$ as

```math
\gamma = -\delta\,(B_{\mathrm{hdr,rover}}-B_{\mathrm{hdr,base}}) \tag{20.16}
```

The header gives code minus phase, hence the minus sign. In our tests the values were right for three makes and wrong by 6 mm per
channel for a fourth (section 20.7). So the prediction is a first guess that the data must confirm. If there is none, the rate must be found from the data
alone.

![Error of a double difference against the difference of the channel numbers](figures/ch20-linear-errors.svg)

*Everything that disturbs the integers of GLONASS is linear in the difference of the channel numbers. A datum that is wrong by five cycles is harmless. A
rate of 6 mm per channel already falsifies satellites that are far apart in frequency, and 24 mm per channel falsify nearly all. (Computed for G1.)*

## 20.5 How to find the rate from the data

We assume that the position, the clock difference and the atmosphere are known to a few millimetres. In the next section we shall see how to get there. Then the double
differences with the datum integer removed are

```math
a_i(\gamma) = \frac{x_i-x_r-\gamma(k_i-k_r)+\lambda_rn_r}{\lambda_i} \tag{20.17}
```

If $\gamma$ is right, all $a_i$ are integers except for the noise. If it is wrong, their fractional parts are spread. So we measure how far the values are from
integers,

```math
J(\gamma) = \frac1m\sum_{i=1}^{m}\bigl(a_i(\gamma)-\mathrm{round}\,a_i(\gamma)\bigr)^2 \tag{20.18}
```

and look for the $\gamma$ with the smallest $J$. $J$ is not a parabola: the rounding creates many local minima. Therefore we do not iterate, we simply try all values on
a fine grid. This is cheap, since there is only one unknown.

Four properties of $J$ decide how the search is done.

**1. How large is $J$ for a wrong rate?** Then the fractional parts are spread evenly between $-0.5$ and $+0.5$. The mean square of such a number is

```math
\int_{-0.5}^{0.5}u^2\,du = \frac1{12} \tag{20.19}
```

The RMS distance from integers is $1/\sqrt{12}=0.29$ cycles. For the right rate it is the noise, perhaps 0.02 cycles. An RMS near 0.29 means "nothing found".

**2. How wide must the grid be?** Let $\gamma$ grow by $\lambda_0$. Then $a_i$ changes by very nearly $k_i-k_r$, an integer, and $J$ stays the same: this is (20.12) with $n=1$. All
different values of $J$ therefore lie in an interval of one wavelength, from $-9.4$ to $+9.4$ cm per channel on G1.

**3. How fine must the grid be?** The satellite farthest from the reference, 13 channels away, reaches half a cycle when $\gamma$ is wrong by
$\lambda_0/(2\times13)=7$ mm. The minimum is a few millimetres wide. A step of 0.2 mm is more than fine enough.

**4. Can the smallest value be the wrong one?** Yes. Four satellites give three values $a_i$, and among a thousand trial rates there is easily one that brings
three numbers close to integers by chance. As a measure of the danger we use the *contrast*: the smallest $J$ outside the neighbourhood of the
minimum, divided by the minimum. A contrast near 1 means that two rates explain the data equally well.

The following simulation shows it. The true rate is $-24.3$ mm per channel. The phases have two kinds of errors: noise of 3 mm that is new at every epoch, and an
error of 8 mm that stays the same for each satellite, as remains of the ionosphere or multipath do over some minutes.

```python
import numpy as np

c = 299792458.0
delta = 1 / 2848                                  # relative step per channel
wavelength = lambda k: c / (1602e6 * (1 + np.asarray(k) * delta))

grid = np.arange(-0.0936, 0.0936, 0.0002)         # trial rates [m per channel]

def scan(a0, dk, lam):
    """J of (20.18) for all trial rates; a0: double differences [cycles] at rate zero."""
    a = a0 - grid[:, None] * dk / lam
    return np.mean((a - np.round(a)) ** 2, axis=1)

def result(J, neighbourhood=0.004):
    """Best rate, RMS distance from integers, contrast."""
    i = np.argmin(J)
    second = J[np.abs(grid - grid[i]) > neighbourhood].min()
    return grid[i], np.sqrt(J[i]), second / J[i]

def simulate(rng, k, epochs, rate=-0.0243, noise=0.003, constant=0.008):
    """Mean of J over the epochs; the first satellite is the reference."""
    k = np.asarray(k)
    lam = wavelength(k)
    N = rng.integers(-1000, 1000, k.size)
    datum = N[0] + 3                              # wrong by three cycles
    arc = lam * N + rate * k + 159.0 + rng.normal(0, constant, k.size)
    J = 0.0
    for _ in range(epochs):
        x = arc + rng.normal(0, noise, k.size)
        a0 = (x[1:] - x[0] + lam[0] * datum) / lam[1:]
        J = J + scan(a0, k[1:] - k[0], lam[1:]) / epochs
    return result(J)

few, many = [1, -4, 5, 6], [1, -4, 5, 6, -7, 0, 4, -3, 2]
for k, epochs in ((few, 1), (few, 20), (few, 100), (many, 20)):
    rng = np.random.default_rng(20)
    rates = np.array([simulate(rng, k, epochs)[0] for _ in range(200)])
    wrong = np.sum(np.abs(rates + 0.0243) > 0.002)
    print(f"{len(k)} satellites, {epochs:3d} epochs: more than 2 mm per channel wrong in {wrong:2d} of 200 cases")
```

```text
4 satellites,   1 epochs: more than 2 mm per channel wrong in 43 of 200 cases
4 satellites,  20 epochs: more than 2 mm per channel wrong in 42 of 200 cases
4 satellites, 100 epochs: more than 2 mm per channel wrong in 33 of 200 cases
9 satellites,  20 epochs: more than 2 mm per channel wrong in  1 of 200 cases
```

With four satellites the search goes wrong in every fifth case, no matter how long we observe. The integers and the constant errors stay the same while the
arcs last. A combination that fits by chance at one epoch fits at the next epoch, too. More epochs reduce the noise, but only more satellites, on other channels, remove
the false minima.

A sensible rule for accepting a rate therefore has three parts: enough data (for example 20 epochs over 5 minutes), a small RMS (below 0.12 cycles),
and a clear minimum (contrast at least 2.5). If a prediction such as (20.16) exists, much less is needed. It is enough to check that the double differences are
close to integers at the predicted rate, and that the best rate of the search is within 3 mm per channel. Three epochs are sufficient for that, because the
question is not "which of a thousand rates?" but only "is it this one?".

Once the integers are known, the last tenths of a millimetre follow from a straight line. By (20.13), $x_i-\lambda_iN_i$ against $k_i$ is a line with the intercept $d$
and the slope $\gamma$. For a line with equally accurate points ([chapter 4](04-least-squares.md)) the standard deviation of the slope is

```math
\sigma_\gamma=\frac{\sigma_x}{\sqrt{\sum_i(k_i-\bar k)^2}} \tag{20.20}
```

With $\sigma_x=2$ mm and the nine channels of the example ($\sum(k_i-\bar k)^2 = 156-16/9 = 154.2$) this is 0.16 mm per channel.

### Two real receivers

Now with real data: two receivers of different makes at Wettzell, connected to the same antenna. On such a *zero baseline* the geometry, the
atmosphere and even the multipath are the same for both receivers and cancel in the single difference. Equation (20.13) is all that remains.

```python
from pygnsslab import io
from pygnsslab.positioning.glonass import channel_table

rover = io.read_rinex_obs("tests/data/WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz")
base = io.read_rinex_obs("tests/data/WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz")
channel = channel_table(rover, base, io.read_rinex_nav("tests/data/BRDC00IGS_R_20262850400_04H_GR.rnx.gz"))
sats = [str(s) for s in rover.systems["R"].sats]
assert sats == [str(s) for s in base.systems["R"].sats]

k = np.array([channel[s] for s in sats])
lam = wavelength(k)
x = (rover.grid("R", "L1C") - base.grid("R", "L1C")) * lam          # phase, rover minus base [m]
d_code = rover.grid("R", "C1C") - base.grid("R", "C1C")             # code, rover minus base [m]

dd = x - x[:, [0]]                                                  # double differences against the first satellite
jump = np.nanmax(np.abs(np.diff(dd, axis=0)), axis=0)
use = (np.isfinite(dd).sum(axis=0) > 60) & (jump < 0.05)            # long arcs without a cycle slip
print("satellites", [s for s, u in zip(sats, use) if u])
print("channels  ", k[use])

datum = np.round(np.nanmean(x[:, 0] - d_code[:, 0]) / lam[0])
others = use & (np.arange(k.size) > 0)
dk = k[others] - k[0]

def estimate(datum):
    a0 = (np.nanmean(dd[:, others], axis=0) + lam[0] * datum) / lam[others]
    rate, rms, contrast = result(scan(a0, dk, lam[others]))
    n = np.round(a0 - rate * dk / lam[others])                      # integers, then the straight line
    fit = np.polyfit(k[use], np.append(0.0, (a0 - n) * lam[others]), 1)[0]
    return a0, rate, rms, contrast, fit

a0, rate, rms, contrast, fit = estimate(datum)
print("fractional parts at rate 0:", np.round(a0 - np.round(a0), 2))
print(f"scan: {1e3 * rate:.1f} mm per channel, RMS {rms:.3f} cycles, contrast {contrast:.0f}")
print(f"straight line: {1e3 * fit:.2f} mm per channel, predicted by the headers: {-1e3 * delta * (0.0 + 71.94):.2f}")
for shift in (10, 384):
    print(f"datum {shift:3d} cycles larger: {1e3 * estimate(datum + shift)[4]:.2f} mm per channel")
```

```text
satellites ['R01', 'R02', 'R08', 'R10', 'R11', 'R17', 'R18', 'R24']
channels   [ 1 -4  6 -7  0  4 -3  2]
fractional parts at rate 0: [-0.34  0.36  0.06  0.13 -0.38 -0.47 -0.13]
scan: -24.6 mm per channel, RMS 0.011 cycles, contrast 82
straight line: -24.48 mm per channel, predicted by the headers: -25.26
datum  10 cycles larger: -23.83 mm per channel
datum 384 cycles larger: 0.76 mm per channel
```

At rate zero the double differences look like random numbers. At one single rate all of them are within 0.03 cycles of integers. No other
rate comes close.

The last two lines test our explanation of the bias. The header of the base receiver states $-71.94$ m for the offset between code and phase. By (20.14) this
corresponds to 384 cycles of the datum. If we add them, the rate disappears except for less than a millimetre. The receivers do not treat the channels differently. They only start
to count at different places.

![Double differences of a zero baseline in cycles, before and after the correction of the bias](figures/ch20-fractions.svg)

*Seven double differences of the zero baseline (measured, one hour). Left: distance from the nearest integer without a bias rate. Right: the same with the rate found by
the search.*

![Cost function of the search for the inter-frequency bias rate](figures/ch20-scan.svg)

*RMS distance from integers for all trial rates, same data. With all satellites there is one deep minimum. With only four satellites (dashed) others appear at $+48$ and $+90$ mm per channel. On this zero
baseline the right one is still deeper, but errors of a centimetre could make them equal. The grey line marks 0.29 cycles, the value for random numbers.*

## 20.6 The order of the steps

The search needs GLONASS ambiguities that are known to a small part of a cycle. At the start of a session they are known to some decimetres. Where
does the precision come from? From the other constellations.

**Step 1. Fix GPS, Galileo and BeiDou** with the methods of chapter 18. They have neither of the two problems.

**Step 2. Condition the solution on these integers.** The position, the clocks and the atmosphere are now known to millimetres or centimetres, and with them the GLONASS
ambiguities, although their integers are still unknown. Chapter 17 derived the formula for the position, (17.6) and (17.7). It holds in the same way for any other unknowns. For the ambiguities $\hat{\mathbf a}_2$ that are
not yet fixed, given the fixed ones $\check{\mathbf a}_1$,

```math
\hat{\mathbf a}_{2|1}=\hat{\mathbf a}_2-\mathbf Q_{21}\mathbf Q_{11}^{-1}(\hat{\mathbf a}_1-\check{\mathbf a}_1),\qquad
\mathbf Q_{2|1}=\mathbf Q_{22}-\mathbf Q_{21}\mathbf Q_{11}^{-1}\mathbf Q_{12} \tag{20.21}
```

**Step 3. Find or confirm the rate**, separately for each band and each pair of tracking modes, from the ambiguities that are now known to 2 cm or better.

**Step 4. Fix everything together** in one integer search with the ambiguities of all constellations. Before the search, the known offsets

```math
o_i=\gamma(k_i-k_r)-\lambda_rn_r+\lambda_in_i^0 \tag{20.22}
```

are subtracted from $x_i-x_r$, and the result is divided by $\lambda_i$. The integers $n_i^0$ only make the numbers small; any value will do.

**Step 5. Compare** the position with the one from step 2.

The last step is a safety net. If the rate were wrong, GLONASS would be fixed to wrong integers and would pull the position away. How large may the difference be? Let
$\mathbf x_1$ with the covariance matrix $\mathbf Q_1$ be the solution without GLONASS and $\mathbf x_2$ the one that uses the same data plus additional ones. We need the covariance matrix
of the difference. In the combination of normal equations (chapter 4) the second solution is

```math
\mathbf x_2=\mathbf Q_2(\mathbf Q_1^{-1}\mathbf x_1+\mathbf A^\top\mathbf W\mathbf y)
```

with the new observations $\mathbf y$, which are independent of $\mathbf x_1$. The covariance of $\mathbf x_2$ with $\mathbf x_1$ is therefore $\mathbf Q_2\mathbf Q_1^{-1}\mathbf Q_1=\mathbf Q_2$, and

```math
\mathrm{Cov}(\mathbf x_1-\mathbf x_2)=\mathbf Q_1+\mathbf Q_2-2\mathbf Q_2=\mathbf Q_1-\mathbf Q_2 \tag{20.23}
```

A remarkable result: the difference between a solution and the same solution with more data has a *smaller* variance than the first solution alone. If we test with $\mathbf Q_1$ in place of
$\mathbf Q_1-\mathbf Q_2$, we are generous, which allows for the errors that the formal matrices do not contain. The rule is to accept GLONASS if

```math
(\mathbf x_1-\mathbf x_2)^\top\mathbf Q_1^{-1}(\mathbf x_1-\mathbf x_2)\le 4^2 \tag{20.24}
```

For normally distributed errors the left side exceeds 16 in 0.1 % of the cases or fewer (chi-square distribution with three degrees of freedom,
[appendix A](appendix-a-mathematics.md)).

If the other constellations cannot be fixed, for example because buildings hide most of the sky, but the rate is already known, step 4 can be done alone. Here GLONASS helps most.

## 20.7 What was measured

The following numbers were measured with pygnsslab on twelve zero and short baselines between permanent stations in Europe, in kinematic mode, four sessions of six
hours each.

**Rates.** Relative to one make (A), the others had these rates. They were the same at different places: the loop A to C, C to D, D to A closed within 0.3 mm per
channel.

| receivers | rate relative to A, G1 | predicted by the headers |
|---|---:|---:|
| make A | 0 | 0 |
| make B | $-0.8$ mm per channel | 0 |
| make C | $+24.0$ mm per channel | $+25.3$ |
| make D | $-5.9$ mm per channel | 0, or no value |

The prediction for D is wrong by 6 mm per channel. For two satellites eight channels apart this is 48 mm, a quarter of a wavelength. Whoever trusts the header here will not find the
integers, or will find wrong ones. For the same reason one should not assume a rate of zero with different makes. In a test with this assumption the comparison (20.24) rejected GLONASS at about half
of the epochs. No wrong solution got through, but nothing was gained either.

**Benefit.** With a free sky GPS alone is enough on such short baselines. The gain shows when only satellites above 30° are used, as between buildings. Epochs more than 5 cm wrong although "fixed", out
of about 34 500:

| constellations | fixed epochs | wrong ones |
|---|---:|---:|
| GPS | 97.6 % | 588 |
| GPS + GLONASS | 99.6 % | 33 |
| GPS + Galileo | 99.9 % | 36 |
| GPS + Galileo + GLONASS | 100.0 % | 0 |

More satellites make wrong integers visible. This is the best argument for the effort of this chapter.

**Stability.** The rate of a pair of receivers stayed the same within half a millimetre per channel over a day and even over two and a half years. A user with a fixed pair of receivers can determine it
once and then use GLONASS from the first epoch on.

## 20.8 The code of GLONASS

The code observations have inter-frequency biases as well, and they are not as regular as those of the phase ([Geng and Bock, 2016][geng-bock-2016]; [Kouba, 2015][kouba-2015]). You can see them in the zero baseline above: print
`np.nanmean(d_code, axis=0)`, and you will find values that decrease from 160.3 m at channel $-7$ to 157.6 m at channel $+6$, about 0.2 m per channel. Between other makes they reach metres.

They cannot be separated from the clock and the position by a single unknown, and the model "linear in $k$" is not always good. The usual remedy is modest: the GLONASS code gets a
smaller weight, for example a standard deviation three times that of GPS ([Kouba, 2015][kouba-2015], section 3). After a few minutes the phase dominates the solution anyway ([chapter 15](15-precise-point-positioning.md)).

## 20.9 GLONASS integers in PPP

In PPP there is no base receiver, and the phase biases of the satellites do not cancel. Chapter 19 showed the way out: an analysis centre estimates them
and publishes them together with the clocks. For GPS, Galileo and BeiDou this is done ([Geng et al., 2022a][geng-2022a]). For GLONASS we found no centre that does it. One can, however, estimate the biases with a network of stations
with known coordinates ([Ge et al., 2008][ge-2008]; [Geng and Bock, 2016][geng-bock-2016]). We show the principle, because it contains every idea of this chapter once more.

**The equations.** As in chapter 19, (19.5), the ionosphere-free ambiguity is split into a wide lane and a narrow lane. With $N_{WL}=N_1-N_2$,

```math
A_{IF}=\frac{f_1^2\lambda_1N_1-f_2^2\lambda_2N_2}{f_1^2-f_2^2}
=\frac{c\,(f_1N_1-f_2N_2)}{f_1^2-f_2^2}
=\lambda_{NL}N_1+\beta_{WL} N_{WL},\qquad \lambda_{NL}=\frac{c}{f_1+f_2},\quad \beta_{WL}=\frac{c\,f_2}{f_1^2-f_2^2} \tag{20.25}
```

The narrow-lane wavelength $\lambda_{NL}$ is 10.5 cm. Every station $r$ delivers two values for every satellite $s$: the mean of the Melbourne-Wübbena combination ([Melbourne, 1985][melbourne-1985]; [Wübbena, 1985][wubbena-1985]) $M_r^s$, and the
ionosphere-free ambiguity $A_r^s$ of a PPP solution in which GPS and Galileo are already fixed. With the biases of the satellites and the receivers these are

```math
\begin{aligned}
M_r^s &= N_{WL} + w^s + w_r + c_r\,k^s\\
\frac{A_r^s-\beta_{WL} N_{WL}}{\lambda_{NL}} &= N_1 + d^s(t) + o_r + \frac{\gamma_r k^s}{\lambda_{NL}}
\end{aligned} \tag{20.26}
```

$w^s$ and $d^s$ are the biases of the satellite, which we want. $w_r$, $o_r$ are the biases of the receiver, and $c_r$ (in cycles per channel) and $\gamma_r$ (in metres per channel) its inter-frequency
bias rates in the wide lane and the narrow lane.

**The solution.** In (20.26) nobody knows the integers. But if many stations see the same satellite, the *fractional parts* of their values must agree after the receiver biases are removed. The first equation is
solved in turns: given the satellite biases, find rate and offset of every receiver by a search as in section 20.5; given the receiver biases, take the mean fractional part of
every satellite; repeat. Fractional parts must be averaged on a circle, because 0.49 and $-0.49$ are neighbours: one takes the mean of $\cos 2\pi u$ and $\sin 2\pi u$ and
converts it back to an angle. With the wide-lane integers known, the second equation is solved by least squares, in turns with rounding to the nearest integers.

**What cannot be determined.** A constant can be moved from all $w^s$ to all $w_r$. A part linear in the channel number can be moved from $w^s$ to $c_rk^s$. And an integer can be moved from $w^s$ to $N_{WL}$. These are the
free directions of section 20.3 again. They are fixed by a convention, for example that a group of receivers with small biases has the mean rate zero. Whoever uses the biases later, estimates his own receiver biases,
which absorb the convention.

**The moving target.** For GPS the narrow-lane biases of a satellite are nearly constant over a day, if the analysis centre computes its clocks with fixed integers ([chapter 19](19-ppp-ar.md)). For GLONASS they are not constant. The reason is the clocks: the analysis centres estimate the GLONASS clocks
with real-valued ambiguities, so they are not tied to an integer clock and drift against it by a few hundredths of a cycle per hour. $d^s$ must therefore be a function of time, here a
polygon with a corner every hour. With one constant per day the residuals had an RMS of 0.16 to 0.17 cycles, with the polygon 0.05 to 0.07.

**Does it work, and is it worth it?** Measured with pygnsslab, with a network of 56 stations and 14 other stations as users:

* It works. In static mode over 24 hours, receivers of three makes had GLONASS fixed at 92 to 99 % of the epochs, with narrow-lane rates that agree with those of section 20.7. Receivers of two other makes mostly failed, because their wide-lane
  biases are not linear in the channel number. The model (20.26) does not fit them.
* It brought no gain. In kinematic sessions of three hours the share of fixed epochs, the time to the first fix and the accuracy were the same as with real-valued GLONASS ambiguities.

The second result deserves an explanation, because it is typical. Integers help as long as the ambiguities are poorly known: at the start of a session. But at the start GLONASS cannot be fixed yet, since
the receiver's own rates must be found first, and that requires that GPS and Galileo are already fixed. By then the position is accurate to a centimetre, and fixing further ambiguities removes
an uncertainty that is no longer there. The gain of GLONASS in PPP comes from its *observations*. They strengthen the real-valued solution from the first epoch on, and GPS and Galileo are fixed
sooner: with GPS alone the median time to the first fix was 24 minutes, with GPS and real-valued GLONASS 18.5 minutes.

## 20.10 BeiDou: two generations, three kinds of orbits

BeiDou consists of two generations of satellites. For a user they are almost two systems.

* **BeiDou-2** was built for Asia, mainly between 2007 and 2012 ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 10), with satellites in geostationary (GEO), inclined geosynchronous (IGSO) and medium orbits (MEO). After renewals there are 5 GEO, 7 IGSO and 3 MEO satellites.
* **BeiDou-3**, launched since 2017, serves the whole world, mainly with about 24 satellites in medium orbits, plus three of each other kind ([BeiDou ICD][beidou-icd]).

Both transmit the signals B1I and B3I ([BeiDou ICD][beidou-icd]), so a receiver can use them together.

**The orbits.** Kepler's third law ([chapter 7](07-orbits.md)), $a=\sqrt[3]{GM(T/2\pi)^2}$, gives the radius for a period $T$. For one sidereal day, 23 h 56 min, it is 42 164 km. A satellite in such an orbit above the equator
stands still in the sky (GEO). If the orbit is inclined, the satellite follows a figure of eight on the ground (IGSO). A MEO satellite needs 12 h 53 min and has a radius of
27 900 km.

A satellite that stands still has two disadvantages in precise positioning. Its geometry does not change, so its ambiguity and the position separate slowly, and the multipath at the
site is constant and does not average out. The analysis centres have the same difficulty: the geometry between the satellite and their stations hardly changes, so the orbits and clocks of
GEO satellites are the least accurate ones; [Steigenberger et al. (2013)][steigenberger-2013] found several decimetres for them and one to two decimetres for IGSO satellites. Leaving them out is often the better choice. With very few satellites in view, any satellite helps.

### Code that depends on the elevation

The code observations of the BeiDou-2 satellites in IGSO and MEO orbits contain an error that depends on the elevation of the satellite. It arises in the satellite itself, probably by reflections
on the spacecraft, and is the same for all receivers. [Wanninger and Beer (2015)][wanninger-beer-2015] determined it from many stations. They used the difference of code and phase, in which the
geometry cancels, freed from the ionosphere by a second frequency ([chapter 8](08-observation-equations.md)). They give corrections every ten degrees, which are *added* to the code:

| elevation | 0° | 10° | 20° | 30° | 40° | 50° | 60° | 70° | 80° | 90° |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IGSO, B1I [m] | $-0.55$ | $-0.40$ | $-0.34$ | $-0.23$ | $-0.15$ | $-0.04$ | 0.09 | 0.19 | 0.27 | 0.35 |
| IGSO, B3I [m] | $-0.27$ | $-0.23$ | $-0.21$ | $-0.15$ | $-0.11$ | $-0.04$ | 0.05 | 0.14 | 0.19 | 0.32 |
| MEO, B1I [m] | $-0.47$ | $-0.38$ | $-0.32$ | $-0.23$ | $-0.11$ | 0.06 | 0.34 | 0.69 | 0.97 | 1.05 |
| MEO, B3I [m] | $-0.22$ | $-0.15$ | $-0.13$ | $-0.10$ | $-0.04$ | 0.05 | 0.14 | 0.27 | 0.36 | 0.47 |

Between the nodes one interpolates linearly. (B2I has its own row; it is left out here.) GEO satellites are not covered. Their elevation does not change, so the effect cannot be separated from other constant errors.

In a combination of two frequencies the error grows. The ionosphere-free combination of B1I and B3I has the coefficients $+2.944$ and $-1.944$:

```python
from pygnsslab.models.beidou import code_variation_correction as variation

f1, f3 = 1561.098e6, 1268.52e6
a = f1 ** 2 / (f1 ** 2 - f3 ** 2)
wide_lane = c / (f1 - f3)
el = np.radians([0, 10, 30, 50, 70, 90])
b1, b3 = variation("M", "2", el), variation("M", "6", el)
print("B1I               [m]", np.round(b1, 2))
print("ionosphere-free   [m]", np.round(a * b1 + (1 - a) * b3, 2))
print("wide lane    [cycles]", np.round((f1 * b1 + f3 * b3) / (f1 + f3) / wide_lane, 2))

at = lambda lo, hi: np.mean([a * variation("M", "2", e) + (1 - a) * variation("M", "6", e) for e in np.radians(np.linspace(lo, hi, 31))])
print(f"from 10-25 to 70-85 degrees: {at(70, 85) - at(10, 25):.2f} m")
```

```text
B1I               [m] [-0.47 -0.38 -0.23  0.06  0.69  1.05]
ionosphere-free   [m] [-0.96 -0.83 -0.48  0.08  1.51  2.18]
wide lane    [cycles] [-0.35 -0.27 -0.17  0.05  0.49  0.77]
from 10-25 to 70-85 degrees: 2.66 m
```

From the horizon to the zenith the ionosphere-free code of a MEO satellite changes by 3.1 m. The data confirm this: at one station the mean residual of the BeiDou-2 MEO satellites was $+1.07$ m between 10° and 25° and
$-1.86$ m between 70° and 85°, a change of 2.93 m, where the model says 2.66 m. (The signs are opposite because the residuals contain the error and the table contains its correction.) The wide lane that is derived from the code changes by more than a whole
cycle. Whoever averages it over a long arc without the correction gets a wrong integer ([Guo et al., 2016][guo-2016]).

![Code variations of BeiDou-2 against elevation](figures/ch20-beidou-code.svg)

*Corrections of the BeiDou-2 code for satellites in medium orbits after [Wanninger and Beer (2015)][wanninger-beer-2015], and what they become in the ionosphere-free combination of B1I and B3I.*

### Clocks with another zero

Satellite clocks are always given relative to some convention, the *code datum*: the clock is the one that fits a certain combination of code signals ([Schaer, 2018][schaer-2018], section 6.3.3). For one constellation a common error of the convention does no harm. It is
the same for all satellites and disappears in the receiver clock.

In the products of one analysis centre the clocks of BeiDou-2 and BeiDou-3 do not have the same datum. We found a difference of 15 m, or 50 ns. If one receiver clock is estimated for all BeiDou satellites, this
constant cannot disappear. Let $\mathbf e_2$ be the vector with a one for every BeiDou-2 observation and a zero for all others. An offset $b$ falsifies the observations by $b\mathbf e_2$ and the least-squares solution by

```math
\delta\hat{\mathbf x}=(\mathbf A^\top\mathbf W\mathbf A)^{-1}\mathbf A^\top\mathbf W\,\mathbf e_2\,b \tag{20.27}
```

This is zero only if $\mathbf e_2$ is orthogonal to all columns of $\mathbf A$, which never happens. But if we give BeiDou-2 its own unknown, an *inter-system bias*, then $\mathbf e_2$ is a column of $\mathbf A$. An
error proportional to a column of $\mathbf A$ changes the unknown of this column and no other one. For $\mathbf A\mathbf z=\mathbf e_2b$ the vector $\mathbf z=(0,\dots,0,b)^\top$ is the exact solution, with residuals of zero.

```python
rng = np.random.default_rng(3)
n = 10                                                     # 4 BeiDou-2 and 6 BeiDou-3 satellites
az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(15, 80, n))
u = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
e2 = (np.arange(n) < 4).astype(float)
error = 15.0 * e2                                          # datum offset of the BeiDou-2 clocks [m]

one_clock = np.column_stack([-u, np.ones(n)])
own_bias = np.column_stack([one_clock, e2])
for name, A in (("one clock", one_clock), ("own bias ", own_bias)):
    z = np.linalg.lstsq(A, error, rcond=None)[0]
    print(name, "east, north, up [m]:", np.round(z[:3], 2) + 0.0, " residuals [m]:", np.round(np.abs(error - A @ z).max(), 2))
```

```text
one clock east, north, up [m]: [ 4.41 -2.44 13.67]  residuals [m]: 11.39
own bias  east, north, up [m]: [0. 0. 0.]  residuals [m]: 0.0
```

The numbers of this example are for the code of a single epoch. In a real PPP solution the phase resists. Measured: on a car drive the horizontal error of the real-valued solution grew from 18 to 90 cm with one clock, and not a single
epoch could be fixed. With a separate bias the real-valued solution became slightly better than without BeiDou-2 (height RMS 8.2 instead of 8.9 cm), although somewhat fewer epochs were fixed.

The price is one more unknown: at a single epoch it uses up the information of one satellite. The rule: **satellites whose clocks do not share a datum must not share a receiver clock.** The same reasoning separates GPS, Galileo and GLONASS
from each other ([chapter 13](13-single-point-positioning.md)).

## 20.11 GPS Block IIF: a third frequency that does not stand still

The satellites of the GPS series called Block IIF transmit L5 as the third frequency. The path of L5 through the satellite is warmed differently from that of L1 and L2 when the illumination by the Sun changes. The difference
varies slowly over hours. [Montenbruck et al. (2012)][montenbruck-2012] described it for the first of these satellites as an apparent variation of the satellite clock. It is called the *inter-frequency clock bias*.

Let $\delta_1,\delta_2,\delta_5$ be small, slowly changing delays of the three phases in the satellite. The clock products are made with L1 and L2. The clock $c'$ (in metres) and the ionospheric delay $I'$ that explain the delays of
these two frequencies satisfy

```math
\delta_1=c'-I',\qquad \delta_2=c'-\mu_2I'\qquad\Rightarrow\qquad I'=\frac{\delta_1-\delta_2}{\mu_2-1},\quad c'=\delta_1+I' \tag{20.28}
```

Nothing remains on L1 and L2. On L5 the part $c'-\mu_5I'$ is explained, too, and the rest is

```math
\delta_5-c'+\mu_5I' \tag{20.29}
```

If all three delays change by the same amount, or in the way the ionosphere does, (20.29) is zero. Otherwise it appears as an L5 ambiguity that changes with time.

**How to measure it.** The effect can be seen with a single receiver. Form the ionosphere-free combination once from L1 and L2 and once from L1 and L5. The geometry, the troposphere and all clocks are the same in both, so they cancel in the difference. What remains is a constant from the ambiguities and the
bias. With $\mathrm{IF}_{12}=(\mu_2\delta_1-\delta_2)/(\mu_2-1)=c'$ and $\mathrm{IF}_{15}=(\mu_5\delta_1-\delta_5)/(\mu_5-1)$ we insert $I'=c'-\delta_1$ into (20.29) and find

```math
\delta_5-c'+\mu_5I'=(\mu_5-1)\left(\mathrm{IF}_{12}-\mathrm{IF}_{15}\right),\qquad \mu_5-1=0.793 \tag{20.30}
```

Measured with pygnsslab at three stations on one day (studies/ppp_ar_convergence/results/l5_bias.txt): for the satellites of Block IIF this difference of the two combinations changed by 2.5 to 15.6 cm during an arc of 3 to 7 hours, for the other satellites
with L5, which are newer, by at most 1.3 cm. By (20.30), 15.6 cm are 12.4 cm on L5. The wavelength of L5 is 25.5 cm, so this is half a cycle: the integer property is lost.

**What to do.** The bias belongs to the satellite and is the same for all receivers. So it can be estimated from a network and published, like any other satellite bias. It only must not be a single number for the day.

* The best remedy is a product whose L5 phase bias is a **function of time**. The product line that we use most ([Geng et al., 2022a][geng-2022a]) contains one value every 15 minutes, 96 per day, for the L5 phase of the Block IIF satellites, and one value per day for the others. The user has to do no more than take the value of the right time at every epoch. In our measurement 0.4 to 2.4 cm of
  the variation then remained, compared with 0.2 to 1.3 cm for the other satellites. The largest value is 0.07 cycles on L5, and the ambiguity can be fixed as usual.
* Other products have one value per day, or no L5 bias at all. With these one can **leave out** L5 of the Block IIF satellites.
* Or one lets the bias vary as a **random walk** ([chapter 5](05-kalman-filter.md)) and does not fix this ambiguity. With a process noise of 0.3 mm per $\sqrt{\mathrm s}$ the bias may change by $0.3\sqrt{3600}=18$ mm in an hour.

If the product already describes the variation, the last two remedies bring nothing more. In our tests with sessions of one hour they changed nothing. They only throw information away.

## 20.12 Satellites that are tracked in different ways

The last special case is made by the receiver. On one frequency there are often several signals, and a receiver may offer several observations of them. On GPS L2 there is the old encrypted signal, which all satellites
transmit, and the new civil signal, which only the newer ones have ([IS-GPS-200][is-gps-200]). If a program takes "the best one available" for each satellite, some satellites are observed with one signal and some with the other.

The phase bias of the receiver, $\beta_{r}$, cancels in the difference of two satellites only if both have passed through the same signal path. If not, the difference contains $\beta_r^{\mathrm{(1)}}-\beta_r^{\mathrm{(2)}}$, which is not an integer. Therefore

> integers may only be formed between satellites that were tracked with the same signals. These satellites form a *group*.

What does a group cost? Each group needs its own reference satellite. From $m$ satellites in $g$ groups we get $m-g$ integers per frequency. Nine GPS satellites in one group give 8 integers, in four groups only 5. In addition,
small groups fix badly. In one of our tests with a moving car the GPS satellites had fallen into four groups. One of two changes that were needed before anything could be fixed was to restrict all satellites to one signal per frequency. A slightly noisier signal that *all* satellites have
is better than the best signal for each.

There is one relief. In the RINEX 3 format the phases of the different signals on one frequency are aligned: known shifts of a quarter of a cycle have been removed by the receiver or the converter ([Romero, 2020][romero-2020]). Two *receivers* may therefore
track different signals, as long as each of them treats all satellites alike. For example, the rover tracks L1P and the base L1C. The difference of the two is the same for every satellite and disappears in $d$.

Codes are not aligned. Between two code signals of one frequency there are biases of up to some nanoseconds, which must be corrected with the products ([chapter 8](08-observation-equations.md)).

## 20.13 Common mistakes

* **Using one mean wavelength for GLONASS.** The error is $(\lambda_i-\lambda_0)N_i$. It is tolerable for a residual ambiguity of a few cycles, but not for the large initial count of the receiver.
* **Taking one satellite bias per day for granted.** The narrow-lane biases of GLONASS and the L5 biases of GPS Block IIF change within hours.
* **Changing the datum integer** during an arc, for example computing it again at every epoch. The integers of all other satellites then change, and so does the rate.
* **Reading the integers as absolute numbers.** They are relative to a datum and to a rate. Two programs can get different integers and the same position.
* **Trusting the header.** The predicted rate is right for many receivers and wrong for some.
* **Believing that more data make a false minimum go away.** Only more satellites do.
* **Expecting GLONASS integers to improve everything.** They help where few satellites are visible. They do not make a good solution better.
* **Identifying BeiDou generations by the satellite number.** Numbers are given to new satellites. The type of the satellite in the antenna file, with its dates of validity, is reliable.
* **Mixing signals satellite by satellite**, and then wondering why nothing can be fixed.

## Summary

* GLONASS separates satellites by frequency: $f(k)=f_0(1+k\delta)$ with $\delta=1/2848$. The wavelength changes by 0.066 mm (G1) and 0.085 mm (G2) per channel.
* The double difference $\lambda_iN_i-\lambda_rN_r$ is not a multiple of one wavelength. The reference integer is replaced by a datum integer from the code, which must be constant but need not be right. An error of $M$ cycles gives an error
  $M\lambda_0\delta(k_i-k_r)$, linear in the channel number.
* Of the integers of $m$ satellites only $m-2$ combinations can be estimated without knowing the clock and the bias rate, one fewer than with code division.
* Receivers of different makes have an inter-frequency bias $\gamma k$, up to some centimetres per channel. The main cause is an offset $B$ between code and phase: $\gamma=B\delta$.
* The rate is found by a search over one wavelength. It is accepted if the RMS distance from integers is small and the minimum is unique. A random RMS is 0.29 cycles.
* Fix the other constellations first, then determine the rate, then fix all together and compare the positions. The covariance of the difference is $\mathbf Q_1-\mathbf Q_2$.
* In PPP, GLONASS integers need satellite biases from a network. It works, but brought no gain, because the ambiguities can be fixed only when the position is already good.
* BeiDou-2 needs its own receiver clock bias and a correction of the code that depends on elevation (1.5 m on B1I, 3 m ionosphere-free). L5 of GPS Block IIF has a bias that varies by centimetres to more than a decimetre over hours; it needs a satellite bias that is a function of time.
* Integers exist only between satellites tracked with the same signals.

## Exercises

**20.1** A GLONASS satellite has the channel number $-4$. Compute its two frequencies, both wavelengths, the wide-lane wavelength $c/(f_1-f_2)$ and the narrow-lane wavelength $c/(f_1+f_2)$. Compare them with channel $+6$.

**20.2** Two satellites have the channels $-3$ and $+5$. The datum integer is wrong by 40 cycles. How large is the error of the double difference on G1 and on G2, in millimetres and in cycles? Is it a problem if (a) the rate $\gamma$ is estimated,
(b) both receivers are of the same make and $\gamma=0$ is assumed?

**20.3** A receiver states an offset between code and phase of $-71.94$ m, the other receiver of the baseline 0. Which rate do you predict, and how many cycles is the datum off? At which distance in channels is the double difference
wrong by half a cycle on G1 if the bias is ignored?

**20.4** (Proof) Show that the combination (20.11) is free of $d$ and that a bias $\gamma k$ is reduced to a quantity proportional to $\gamma/\Lambda$. How large is this rest for $\gamma=25$ mm per channel and the channels $-7$, $0$, $6$? What does this mean for the
search of section 20.5?

**20.5** (Proof) Derive (20.23) once more, for a single unknown that is measured first with $n_1$ and then with $n_2>n_1$ equally accurate observations, by computing the variance of the difference of the two means directly.

**20.6** The ionosphere-free ambiguity (20.25) contains $\beta_{WL} N_{WL}$. Show that $\beta_{WL}/\lambda_{NL}=f_2/(f_1-f_2)$ and that this is exactly 3.5 for GLONASS. What happens to the fractional part of the narrow lane if the wide-lane integer is wrong by one? And by two?

**20.7** (Computer) Change the simulation of section 20.5: (a) constant errors of 5 and of 12 mm; (b) nine satellites that all have even channel numbers. Look at the contrast as well. Which of the four properties of $J$ explains what you see in case (b)?

**20.8** Eleven GPS satellites are tracked on L2, four of them with the civil signal only and seven with the encrypted signal only. How many integer double differences are there on L2? How many if the civil signal is available for all eleven at one receiver, and the encrypted signal
for all eleven at the other?

## Where this is used

* `gnss.frequency`, `gnss.wavelength`: frequencies by channel; `positioning.glonass.channel_table` collects the channel numbers from observation and navigation files.
* `positioning.glonass`: `datum_offsets` is (20.22), `header_ifb_rate` is (20.16), `IFBCalibrator` the search (20.18) with the rules of section 20.5, `consistent` the test (20.24), `widelane_rate` the search for offset and rate of the wide lane.
* `positioning.relative` runs the steps of section 20.6 at every epoch (options `glonass_ar`, `glonass_ifb`, `glonass_ifb_rate`).
* `positioning.glonass_bias` estimates the satellite biases (20.26) from a network; `positioning.ppp` uses them.
* `models.beidou`: `classify` finds generation and orbit type, `code_variation_correction` holds the table of section 20.10. BeiDou-2 is used only on request (`beidou2=True`) and then has its own clock bias (`beidou2_isb`).
* `positioning.ppp_uc` applies the satellite phase biases of the product epoch by epoch, so that a bias given every 15 minutes is followed (section 20.11). The option `ifcb` (`"exclude"` or `"estimate"`) is meant for products with one value per day.
* `positioning.network.common_signals` and `restrict_signals` choose one signal per frequency for all satellites.

Simplifications of the software: the rate is constant during a session and strictly linear in the channel number; biases of the GLONASS code are not estimated, the code is only given a smaller weight; the uncombined PPP and network RTK do not
fix GLONASS.

## Further reading

* [GLONASS ICD][glonass-icd]: the frequency plan and the signals.
* [Wanninger (2012)][wanninger-2012]: measured inter-frequency biases of many receivers.
* [Sleewaegen et al. (2012)][sleewaegen-2012]: the origin of the biases, very readable.
* [Banville et al. (2013)][banville-2013]: integers between mixed receivers without external calibration, with a careful treatment of the datum.
* [Teunissen (2019)][teunissen-2019]: a model of the double differences of GLONASS with integers that can be estimated.
* [Ge et al. (2008)][ge-2008], [Geng and Bock (2016)][geng-bock-2016]: satellite biases from a network, for GPS and for GLONASS.
* [Wanninger and Beer (2015)][wanninger-beer-2015], [Guo et al. (2016)][guo-2016]: the code variations of BeiDou-2 and their correction.
* [Montenbruck et al. (2012)][montenbruck-2012]: the clock variations of the GPS Block IIF satellites.

[banville-2013]: appendix-e-bibliography.md#banville-2013
[beidou-icd]: appendix-e-bibliography.md#beidou-icd
[ge-2008]: appendix-e-bibliography.md#ge-2008
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-bock-2016]: appendix-e-bibliography.md#geng-bock-2016
[glonass-icd]: appendix-e-bibliography.md#glonass-icd
[guo-2016]: appendix-e-bibliography.md#guo-2016
[is-gps-200]: appendix-e-bibliography.md#is-gps-200
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[montenbruck-2012]: appendix-e-bibliography.md#montenbruck-2012
[romero-2020]: appendix-e-bibliography.md#romero-2020
[schaer-2018]: appendix-e-bibliography.md#schaer-2018
[sleewaegen-2012]: appendix-e-bibliography.md#sleewaegen-2012
[steigenberger-2013]: appendix-e-bibliography.md#steigenberger-2013
[teunissen-2019]: appendix-e-bibliography.md#teunissen-2019
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wanninger-2012]: appendix-e-bibliography.md#wanninger-2012
[wanninger-beer-2015]: appendix-e-bibliography.md#wanninger-beer-2015
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
