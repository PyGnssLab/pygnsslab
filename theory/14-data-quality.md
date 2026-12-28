# 14. Cycle slips, clock jumps and outliers

The phase of the carrier is accurate to millimetres, but only as long as the receiver counts the cycles without a mistake. Sometimes it loses count. How do we notice that? What do we do with a receiver clock
that jumps, and with observations that contradict the others? This chapter builds on the signals of [chapter 6](06-signals.md), the combinations of [chapter 8](08-observation-equations.md), and the tests of residuals from [chapter 4](04-least-squares.md).

## 14.1 What a cycle slip is

A receiver reproduces the carrier of every satellite in a control loop and counts how many cycles have gone by since the start of the tracking ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 14). The phase observation is this count plus the fraction of the current cycle:

```math
\phi(t)=\text{fraction}(t)+\text{count}(t)+\text{unknown start value}. \tag{14.1}
```

The unknown start value belongs to the *ambiguity*. It stays the same as long as the loop follows the signal. If the signal is blocked for a moment by a tree or a bridge, if it is weak, disturbed by reflections or by small-scale structures of the ionosphere, or if the antenna is accelerated strongly, the loop can lose the carrier and find it again a moment later. The fraction is right immediately. The count
is wrong by some whole number of cycles. This is a **cycle slip**.

Three properties matter:

* The error is an integer number of cycles, from one to millions. One cycle on L1 is 19 cm.
* It *stays*. All later observations contain the same error, until the next slip. A slip is not an outlier but a step.
* The slips on two frequencies are different numbers in general, because each frequency has its own loop.

The observations of a satellite between two slips are called an **arc**. Within an arc the ambiguity is constant. The task of slip detection is to divide the data into arcs. The remedy is always the same and simple: at the beginning of a new arc the ambiguity is set up anew as an unknown (section 5.6). One could try to determine the number of lost cycles and *repair* the phase. That is possible with
good data, but a wrong repair is worse than a new unknown.

The costs of the two possible mistakes are different. A slip that is overlooked puts a wrong value into the filter: a shift of the position by centimetres to metres that does not go away. A false alarm costs a new ambiguity, that is time until this ambiguity is known again. If many satellites get false alarms at the same time, the convergence starts from zero. So we want a sensitive test, but not an over-sensitive one.

**What the receiver tells.** Many receivers notice that they have lost the carrier and mark the epoch. In RINEX files bit 0 of the *loss-of-lock indicator* means that a slip is possible ([Romero, 2020][romero-2020]). This flag is useful, but receivers differ in how careful they are. It does not replace a test.

## 14.2 Why one cannot see a slip in the phase itself

The distance to a satellite changes by up to 800 m per second, and the receiver clock adds its own drift. Within 30 seconds the phase changes by up to a hundred thousand cycles. A step of one cycle is hidden completely. We need a quantity in which the distance does not appear. There are three ways to get it:

1. **Combine two frequencies.** Everything that is the same on both frequencies (distance, clocks, troposphere) cancels in the difference ([Blewitt, 1990][blewitt-1990]). This is the subject of sections 14.3 to 14.5.
2. **Combine code and phase.** The code does not know slips. Its noise of decimetres limits the test to large ones.
3. **Compare satellites.** The clock is common to all, and the position enters in a known way. What does not fit into this pattern is a slip (section 14.6).

## 14.3 The geometry-free combination

With the notation of chapter 8 the phases on two frequencies in metres are

```math
\begin{aligned} L_1&=\tilde\rho-I+A_1\\ L_2&=\tilde\rho-\mu_2I+A_2\end{aligned} \tag{14.2}
```

where $\tilde\rho$ contains everything that does not depend on the frequency (distance, clocks, troposphere), $I$ is the ionospheric delay on the first frequency, $\mu_2=(f_1/f_2)^2$, and $A_j$ are the ambiguities in metres. Their difference is the **geometry-free combination**

```math
L_{GF}=L_1-L_2=(\mu_2-1)\,I+(A_1-A_2) . \tag{14.3}
```

It contains only the ionosphere and a constant. For GPS L1/L2 $\mu_2-1=0.647$. If the phases slip by $n_1$ and $n_2$ cycles, $L_{GF}$ jumps by

```math
\Delta L_{GF}=\lambda_1n_1-\lambda_2n_2 . \tag{14.4}
```

One cycle on L1 alone gives 19.0 cm, one on L2 alone 24.4 cm, one on both 5.4 cm. The noise of $L_{GF}$ is only that of two phases, some millimetres. (The phase wind-up of [chapter 11](11-antennas.md), $\lambda_j\omega$, does not cancel, but a full turn between satellite and antenna changes $L_{GF}$ by only 5 cm, and for a station at rest it takes hours.) This would be easy if the ionosphere stood still.

**The ionosphere changes.** For a satellite that rises or sets, the path through the ionosphere becomes shorter or longer. The delay changes by some 0.1 to 1 mm per second, and in disturbed conditions by much more. After 30 s that is up to about 2 cm in $L_{GF}$, after 5 minutes up to 2 dm. But this change is *smooth*. We predict it with the change over the previous step. With $g_k$ for the value of $L_{GF}$ at the epoch $t_k$ the test quantity is

```math
d_k=(g_k-g_{k-1})-(g_{k-1}-g_{k-2})\,\frac{t_k-t_{k-1}}{t_{k-1}-t_{k-2}} . \tag{14.5}
```

A constant rate cancels. For equal intervals this is the second difference $g_k-2g_{k-1}+g_{k-2}$.

*Noise.* The variance of the second difference is $(1+4+1) \sigma_{GF}^2$ with $\sigma_{GF}^2=2\sigma_L^2$ for equal noise on both phases, hence $\sigma_d=\sqrt{12} \sigma_L=3.5 \sigma_L$. For $\sigma_L=3$ mm this is 1 cm.

*Threshold.* A value of 4 cm is four times this noise and still below the 5.4 cm of the slip (1, 1). Two refinements are useful. The threshold grows slightly with the interval, since the ionosphere has more time to change its rate, for example by 0.1 mm per second. And it follows the data: a running mean of $d_k^2$ of the satellite shows how restless the ionosphere is at the moment,

```math
s_k^2=s_{k-1}^2+0.1\,(d_k^2-s_{k-1}^2),\qquad \text{threshold}=\max(0.04\ \mathrm m+10^{-4}\,\tfrac{\mathrm m}{\mathrm s}\,\Delta t,\ 4\,s_{k-1}) . \tag{14.6}
```

During a scintillation, when the signal flickers in small irregularities of the ionosphere, the threshold rises, and the test does not cut the data into useless pieces.

*The first step.* Directly after the start of an arc there is no previous change. The only possibility is to compare $g_k-g_{k-1}$ itself with a wider threshold. With sparse data and an active ionosphere this step is delicate: over five minutes even a normal change can exceed any threshold that would still show a slip.

**Sparse data: look ahead.** With one epoch every few minutes the ionosphere changes its rate from step to step by more than the threshold, and the test takes this for a slip. It then starts a new arc, the next epoch is again a "first step", and with a large rate this repeats itself until the satellite is lost. There is a way out, because a slip and a change of the rate look different *afterwards*. A slip happens once: the step $g_k-g_{k-1}$ contains it, the next step does not. A new rate goes on. So we also compare with the next step,

```math
e_k=(g_k-g_{k-1})-(g_{k+1}-g_k)\,\frac{t_k-t_{k-1}}{t_{k+1}-t_k} , \tag{14.7}
```

and call the jump a slip only if $\lvert d_k\rvert$ *and* $\lvert e_k\rvert$ exceed the threshold. At the first step of an arc, where $d_k$ does not exist, the wide limit for $g_k-g_{k-1}$ takes its place. Example: the changes of $L_{GF}$ over five minutes are 0.05, 0.05, 0.25, 0.26, 0.26 m. In the third step $d=0.20$ m, but $e=-0.01$ m: the rate has changed. With 0.05, 0.05, 0.25, 0.05, 0.05 m both are 0.20 m: a slip. Everything in this test is about the past and *one* later epoch, so it cannot be used in real time.

This has a price. A slip can now hide behind a change of the rate that happens at the same time, and slips of one cycle are missed more often. The test of the residuals in the positioning filter (section 14.8) has to find them. Is it worth it? Measured at eight stations on three days, two of them with an active Sun:

| interval | observations lost, simple test | looking ahead | slips of one cycle on L1 found, simple test | looking ahead |
|---:|---:|---:|---:|---:|
| 30 s | 0.0 % | not used | 88 % | not used |
| 120 s | 4.8 % | 0.7 % | 84 % | 73 % |
| 300 s | 17.0 % | 3.4 % | 80 % | 52 % |

The positions decide. Six stations on four other days, processed as if they moved with one epoch every two minutes, came to 12, 21 and 43 mm (east, north, up) with the simple test and to 8, 8 and 25 mm with the look ahead, even though more slips were missed. A satellite that is there helps to find the slips of the others.

**The interval decides.** With one observation per second the ionosphere is no problem, and slips of one cycle stand out clearly. At 30 s the simple test works well, and looking ahead would only hide small slips. At several minutes small slips remain undetected with any test. If data have to be thinned out, detect the slips *before*. How much that helps was measured with one slip of known size at a random epoch of every unbroken arc in the 30-second data of six stations on four days (10 736 slips of each kind; study `cycle_slips`):

| cycles on L1 and L2 (L5) | found in all epochs (30 s) | after thinning to 120 s | to 300 s |
|---|---:|---:|---:|
| 1, 0 | 94 % | 78 % | 51 % |
| 0, 1 | 96 % | 83 % | 61 % |
| 1, 1 | 78 % | 26 % | 7 % |
| 2, 2 | 89 % | 66 % | 29 % |
| 5, 4 | 36 % | 20 % | 7 % |
| 9, 7 | 87 % | 79 % | 74 % |
| 4, 3 | 2 % | 2 % | 7 % |

The last row is the blind spot of section 14.5: with 4 and 3 cycles the geometry-free combination changes by 28.5 mm (GPS) or 3 mm (Galileo), and the wide lane by one cycle. No interval helps there. A slip that was found between two remaining epochs is noted at the next one. For the positions this matters where slips are missed otherwise: processed as if they moved, with one epoch every five minutes, the same stations came to 29, 100 and 110 mm (east, north, up) with slips searched in the thinned data and to 10, 10 and 26 mm with slips searched before. With one epoch every two minutes there was no difference.

## 14.4 The Melbourne-Wübbena combination

The second combination goes back to [Melbourne (1985)][melbourne-1985] and [Wübbena (1985)][wubbena-1985] and is derived in chapter 8, (8.26). We use it in cycles of the wide lane:

```math
b_{MW}=\frac{1}{\lambda_{WL}}\left(\frac{f_1L_1-f_2L_2}{f_1-f_2}-\frac{f_1P_1+f_2P_2}{f_1+f_2}\right),\qquad \lambda_{WL}=\frac{c}{f_1-f_2} . \tag{14.8}
```

Distance, clocks, troposphere *and ionosphere* cancel. What remains is the wide-lane ambiguity $N_1-N_2$ plus constant biases, in cycles of $\lambda_{WL}=86.2$ cm for GPS L1/L2. A slip changes it by

```math
\Delta b_{MW}=n_1-n_2 . \tag{14.9}
```

The price is the noise of the code. With equal code noise $\sigma_P$ on both frequencies

```math
\sigma_{MW}\approx\frac{\sqrt{f_1^2+f_2^2}}{f_1+f_2}\cdot\frac{\sigma_P}{\lambda_{WL}}=0.83\,\sigma_P\ [\text{cycles, }\sigma_P\text{ in metres}] . \tag{14.10}
```

A code with $\sigma_P=0.3$ m gives 0.25 cycles; at low elevation, with 1 m, it is 0.8 cycles. A single value is therefore compared with the *mean* of the arc so far. Because the combination is constant within an arc, there is no trend to predict. Mean and variance are carried along without storing the data (compare (5.1)):

```math
\bar b_n=\bar b_{n-1}+\frac{b_n-\bar b_{n-1}}{n},\qquad s_n^2=s_{n-1}^2+\frac{(b_n-\bar b_{n-1})^2-s_{n-1}^2}{n} . \tag{14.11}
```

A new value belongs to the arc if $\lvert b_n-\bar b_{n-1}\rvert\le\max(4 s_{n-1},\ 1.8)$. The lower limit prevents that arcs with very quiet code are cut by a slow error of the code. The idea to follow the wide lane with a running mean and to test every new value against its own scatter goes back to [Blewitt (1990)][blewitt-1990].

The two combinations complement each other. The geometry-free one sees single cycles but is disturbed by the ionosphere. Melbourne-Wübbena does not care about ionosphere and interval, but it sees only differences of two and more cycles between the frequencies.

## 14.5 Slips that nobody sees

A slip is invisible in the geometry-free combination if $\lambda_1n_1\approx\lambda_2n_2$, that is if

```math
\frac{n_1}{n_2}\approx\frac{\lambda_2}{\lambda_1}=\frac{f_1}{f_2}=\frac{154}{120}=\frac{77}{60}=1.2833 . \tag{14.12}
```

Only 77 cycles on L1 together with 60 on L2 cancel exactly. But there are good approximations with small numbers, $4/3$, $5/4$ and $9/7$. It is invisible in the Melbourne-Wübbena combination if $n_1-n_2$ is small. Let us look for the pairs that escape both.

```python
import numpy as np

C = 299_792_458.0
systems = {"GPS L1/L2": (1575.42e6, 1227.60e6), "Galileo E1/E5a": (1575.42e6, 1176.45e6), "BeiDou B1I/B3I": (1561.098e6, 1268.52e6)}


def jumps(n1, n2, f1, f2):
    """Jump of geometry-free [m], Melbourne-Wuebbena [cycles] and ionosphere-free phase [m]."""
    return C / f1 * n1 - C / f2 * n2, n1 - n2, C * (f1 * n1 - f2 * n2) / (f1**2 - f2**2)


print("GPS L1/L2     (n1, n2)   geometry-free   Melbourne-W.   ionosphere-free")
for pair in ((1, 0), (0, 1), (1, 1), (4, 3), (5, 4), (9, 7), (77, 60)):
    gf, mw, iof = jumps(*pair, *systems["GPS L1/L2"])
    print(f"              {str(pair):9s} {1e3 * gf:10.1f} mm {mw:8d} cycles {iof:12.3f} m")
print("below 43 mm and below 1.8 cycles, all pairs up to 100 cycles:")
for name, f in systems.items():
    hidden = [(a, b) for a in range(1, 101) for b in range(-100, 101)
              if abs(jumps(a, b, *f)[0]) < 0.043 and abs(jumps(a, b, *f)[1]) < 1.8]
    print(f"   {name:15s}", ", ".join(f"{p}: {1e3 * jumps(*p, *f)[0]:.0f} mm, ionosphere-free {jumps(*p, *f)[2]:.2f} m" for p in hidden))
```

```text
GPS L1/L2     (n1, n2)   geometry-free   Melbourne-W.   ionosphere-free
              (1, 0)         190.3 mm        1 cycles        0.484 m
              (0, 1)        -244.2 mm       -1 cycles       -0.377 m
              (1, 1)         -53.9 mm        0 cycles        0.107 m
              (4, 3)          28.5 mm        1 cycles        0.805 m
              (5, 4)         -25.4 mm        1 cycles        0.912 m
              (9, 7)           3.2 mm        2 cycles        1.718 m
              (77, 60)         0.0 mm       17 cycles       14.653 m
below 43 mm and below 1.8 cycles, all pairs up to 100 cycles:
   GPS L1/L2       (4, 3): 29 mm, ionosphere-free 0.81 m, (5, 4): -25 mm, ionosphere-free 0.91 m
   Galileo E1/E5a  (4, 3): -3 mm, ionosphere-free 0.76 m
   BeiDou B1I/B3I  (5, 4): 15 mm, ionosphere-free 0.99 m, (6, 5): -29 mm, ionosphere-free 1.10 m
```

![Pairs of slips on two frequencies and the combination that shows them](figures/ch14-pairs.svg)

*Figure 14.1. Every point is a pair of slips on L1 and L2 of GPS. Blue: the geometry-free combination shows it (more than 43 mm). Green: only Melbourne-Wübbena shows it (two cycles or more). Red: neither. The line is the direction (14.12) in which the geometry-free combination is blind.*

Of all pairs only two (and their negatives) are hidden from both tests for GPS L1/L2: (4, 3) and (5, 4). The pair (9, 7), only 3 mm in the geometry-free combination, changes the wide lane by two cycles. For Galileo E1/E5a the pair (4, 3) is almost perfectly invisible, with 3 mm. Does it matter? The last column answers: the ionosphere-free phase, from which the position is computed, jumps by
0.8 m. Such an error does not hide in the position. It appears in the residuals of the filter, and there it is found (section 14.8). A third frequency helps too, because a slip that escapes one pair of frequencies is seen by another.

**The tests at work.** We simulate one satellite for an hour, with three slips.

```python
f1, f2 = systems["GPS L1/L2"]
lam1, lam2, mu2 = C / f1, C / f2, (f1 / f2)**2
t = np.arange(120) * 30.0
rng = np.random.default_rng(14)
rho = 2.2e7 - 450.0 * t + 0.045 * t**2                          # distance and clocks [m]
iono = 4.0 + 1.2 * np.sin(t / 1500.0)                           # ionospheric delay on L1 [m]
L = np.column_stack([rho - iono, rho - mu2 * iono]) + 0.002 * rng.normal(size=(120, 2))
P = np.column_stack([rho + iono, rho + mu2 * iono]) + 0.2 * rng.normal(size=(120, 2))
for epoch, n1, n2 in ((40, 1, 0), (70, 9, 7), (100, 4, 3)):
    L[epoch:] += (lam1 * n1, lam2 * n2)

gf = L[:, 0] - L[:, 1]
wide = (f1 * L[:, 0] - f2 * L[:, 1]) / (f1 - f2) - (f1 * P[:, 0] + f2 * P[:, 1]) / (f1 + f2)
mw = wide / (C / (f1 - f2))
second = np.zeros(120)
second[2:] = gf[2:] - 2 * gf[1:-1] + gf[:-2]                    # equation (14.5)
print("epoch   change of L1 [m]   geometry-free, (14.5) [mm]   change of MW [cycles]")
for k in (39, 40, 70, 100, 101):
    print(f"{k:5d}   {L[k, 0] - L[k - 1, 0]:16.3f}   {1e3 * second[k]:26.1f}   {mw[k] - mw[k - 1]:21.2f}")

from pygnsslab.preprocess.cycle_slip import detect_cycle_slips

epochs = np.datetime64("2024-04-09T00:00", "ns") + (t * 1e9).astype("timedelta64[ns]")
slip, usable = detect_cycle_slips(epochs, P[:, None, :], L[:, None, :], np.zeros((120, 1, 2), int), np.array([[f1, f2]]))
print("arcs start at the epochs", np.where(slip[:, 0])[0])
```

```text
epoch   change of L1 [m]   geometry-free, (14.5) [mm]   change of MW [cycles]
   39         -10381.517                         -7.3                   -0.01
   40         -10300.326                        187.7                    1.38
   70          -7868.788                          8.1                    1.90
  100          -5439.732                         23.4                    0.96
  101          -5359.489                        -15.8                    0.09
arcs start at the epochs [ 0 40 70]
```

The change of the phase itself is 5 to 10 kilometres per step; nobody finds 19 cm in it. The first slip stands out in the geometry-free combination, the second one only in Melbourne-Wübbena. The third one, (4, 3), remains undetected, as expected.

![Phase, geometry-free and Melbourne-Wuebbena combination of a simulated satellite with three slips](figures/ch14-combinations.svg)

*Figure 14.2. The simulated satellite of the example with slips of (1, 0), (9, 7) and (4, 3) cycles. Top: nothing can be seen in the phase itself. Middle: test quantity (14.5) with its limit. Bottom: Melbourne-Wübbena combination; the dashed lines are the true values.*

In the figure the eye finds the third slip in the lower panel: the points after it lie one cycle higher on average. A test that looked at the mean of several epochs *after* a possible slip could find it too (section 14.12 does it). The test of single new values cannot, because one cycle is only a few times the noise.

**The rest of the rules.** A gap in the data of more than some minutes starts a new arc, even if the tests would pass, because the prediction (14.5) is worthless then. Arcs of only one or two epochs are not used: their ambiguity costs as much as they contribute.

## 14.6 One frequency: compare the satellites

With one frequency there is no geometry-free combination. Code minus phase, $P-L=2I-A+\text{noise}$, is free of the geometry, but it shows only jumps of many metres. For single cycles we compare all satellites between two epochs.

Let $z^s$ be the observed phase minus everything that can be computed: distance from the approximate position, satellite clock, troposphere, wind-up, and an ionospheric delay from a map. What does its *change* from one epoch to the next contain?

```math
y^s=\Delta z^s=c\,\Delta dt_r-(\mathbf u^s)^\top\mathbf d-\Delta I_{\text{rest}}^s+\Delta\varepsilon^s+\lambda\,n^s . \tag{14.13}
```

* The ambiguity cancels, as long as it is constant.
* The change of the receiver clock $c \Delta dt_r$ is the same for all satellites.
* $\mathbf d$ is the displacement of the receiver between the two epochs. Its effect is the projection on the line of sight, as in (4.29). A receiver at rest has $\mathbf d=\mathbf 0$. An error of the approximate position plays nearly no role, as long as it is the same at both epochs: it enters only through the slow turning of $\mathbf u^s$. An error of 1 m leaves some millimetres in 30 s.
* The change of the ionospheric delay beyond the map and the noise are small, millimetres to some centimetres.
* $n^s$ is the slip, and it is what we are looking for. It is zero for nearly all satellites.

**The adjustment.** For $n$ satellites this is a linear model $\mathbf y=\mathbf A\mathbf x+\mathbf e$ with the row $(\mathbf u^{s\top},\ 1)$ and four unknowns for a moving receiver, and with only a column of ones for one at rest. The sign of $\mathbf d$ does not matter, since its value does not interest us. With equal weights the residuals are

```math
\mathbf r=\mathbf M\mathbf y,\qquad \mathbf M=\mathbf I-\mathbf A(\mathbf A^\top\mathbf A)^{-1}\mathbf A^\top . \tag{14.14}
```

$\mathbf M$ is symmetric and $\mathbf M\mathbf M=\mathbf M$ (section 4.6). Its diagonal elements are the redundancy numbers. Because $\mathbf M\mathbf A=\mathbf 0$, clock and displacement have disappeared from $\mathbf r$, whatever they were.

**A trap: what is computed must not learn in between.** The computed part of $z^s$ needs a position, and a program takes it from its filter. But the filter changes its position when it learns. At the start of a static solution the first updates move the estimate by metres although the receiver stands still. If $z^s(t_{k-1})$ was computed with the old position and $z^s(t_k)$ with the new one, their difference contains
this correction $\boldsymbol\delta$, different for every satellite. It looks as if all satellites had slipped. All ambiguities are set up anew, and the filter starts from the beginning, epoch after epoch. The remedy is to refer both epochs to the *same* position. Since $\rho$ changes by $-\mathbf u^\top\boldsymbol\delta$, observed minus computed changes by $+\mathbf u^\top\boldsymbol\delta$, and the stored value is corrected by

```math
z^s(t_{k-1})\ \leftarrow\ z^s(t_{k-1})+\mathbf u^s(t_{k-1})^\top(\mathbf x_k-\mathbf x_{k-1}), \tag{14.15}
```

where $\mathbf x_{k-1}$ and $\mathbf x_k$ are the positions that were used. For the same reason the estimated corrections of the troposphere are left out of $z^s$; only the model enters. A test of the data must rest on the data and on fixed models, not on states that are still moving.

**Which satellites have slipped?** Suppose the slips concern a group $S$ of satellites. We give each of them an additional unknown $s_i=\lambda n^i$, which appears only in its own observation. In the residuals the slips appear as $\mathbf M_{:,S} \mathbf s$, where $\mathbf M_{:,S}$ are the columns of $\mathbf M$ that belong to $S$. The best $\mathbf s$ makes the remaining residuals as small as possible:

```math
\lVert\mathbf r-\mathbf M_{:,S}\,\mathbf s\rVert^2\rightarrow\min\quad\Rightarrow\quad \mathbf M_{:,S}^\top\mathbf M_{:,S}\,\hat{\mathbf s}=\mathbf M_{:,S}^\top\mathbf r .
```

Now $\mathbf M_{:,S}^\top\mathbf M_{:,S}$ is the part of $\mathbf M\mathbf M=\mathbf M$ with the rows and columns of $S$; we call it $\mathbf M_{SS}$. And $\mathbf M_{:,S}^\top\mathbf r$ is the part of $\mathbf M\mathbf r=\mathbf r$ that belongs to $S$. So

```math
\hat{\mathbf s}=\mathbf M_{SS}^{-1}\,\mathbf r_S,\qquad \mathbf r'=\mathbf r-\mathbf M_{:,S}\,\mathbf M_{SS}^{-1}\,\mathbf r_S . \tag{14.16}
```

$\hat{\mathbf s}$ is the size of the slips, and $\mathbf r'$ are the residuals of the others. For a single satellite $\hat s_i=r_i/M_{ii}$: the residual shows only the part $M_{ii}$ of the slip, and the division restores the whole. For the group itself $\mathbf r'_S=\mathbf r_S-\mathbf M_{SS}\mathbf M_{SS}^{-1}\mathbf r_S=\mathbf 0$. An observation with an unknown of its own fits perfectly and contributes nothing to the other unknowns. Hence $\mathbf r'$ is the same as if the group had been *left out* of the adjustment. This is
a useful general fact, and it is the reason why a slip can be handled by a new ambiguity.

Written with one matrix, $\mathbf r'=\mathbf M'\mathbf y$ with

```math
\mathbf M'=\mathbf M-\mathbf M_{:,S}\,\mathbf M_{SS}^{-1}\,\mathbf M_{S,:} . \tag{14.17}
```

Multiplying out with $\mathbf M\mathbf M=\mathbf M$ shows that $\mathbf M'\mathbf M'=\mathbf M'$. So $\mathbf M'$ is a projection as well, and in units of the variance of one observation it is the covariance matrix of $\mathbf r'$. As in section 4.14 the residual of a remaining satellite is divided by $\sqrt{M'_{ii}}$ before it is compared with its threshold ([Baarda, 1968][baarda-1968]). We call $r'_i/\sqrt{M'_{ii}}$ its *misfit*. With these formulas any group can be tried without a new adjustment: only a small matrix is inverted.

## 14.7 A lesson about outlier tests

Which group is the right one? The obvious way is the procedure of section 4.14: take out the satellite with the largest misfit, adjust again, and so on until all remaining ones agree ([Teunissen and Montenbruck, 2017][teunissen-montenbruck-2017], chapter 24). It works well in networks with many observations. Here it can fail badly, and the example shows two different reasons.

Nine satellites are observed, the receiver moves. Satellite 5 slips by 100 cycles (19 m). Its data have been restless before, therefore its adaptive threshold is 0.8 m, while the others have 8.5 cm.

```python
lam = C / 1575.42e6
azimuth = np.radians([15, 60, 95, 140, 180, 215, 260, 300, 340])
elevation = np.radians([55, 20, 70, 35, 25, 60, 15, 45, 30])
u = np.column_stack([np.cos(elevation) * np.sin(azimuth), np.cos(elevation) * np.cos(azimuth), np.sin(elevation)])
threshold = np.full(9, 0.085)
threshold[4] = 0.8
rng = np.random.default_rng(3)
y = 0.4 + 0.005 * rng.normal(size=9)                    # clock change 0.4 m, noise 5 mm
y[4] += 100 * lam                                       # satellite 5 slips


def misfits(y, u, left_out=()):
    """Misfit of every satellite if a group is left out; for the group the size of the slips."""
    a = np.column_stack([u, np.ones(len(u))])
    m = np.eye(len(u)) - a @ np.linalg.solve(a.T @ a, a.T)
    r, g = m @ y, list(left_out)
    if not g:
        return r / np.sqrt(np.diag(m))
    size = np.linalg.solve(m[np.ix_(g, g)], r[g])                                       # (14.16)
    red = np.diag(m) - np.sum(m[:, g].T * np.linalg.solve(m[np.ix_(g, g)], m[g]), axis=0)  # (14.17)
    out = (r - m[:, g] @ size) / np.sqrt(np.maximum(red, 1e-9))
    out[g] = size
    return out


def one_by_one(y, u, threshold):
    out = []
    while len(y) - len(out) >= 6:
        w = np.abs(misfits(y, u, out)) / threshold
        w[out] = 0
        if w.max() <= 1:
            break
        out.append(int(w.argmax()))
    return out


out = one_by_one(y, u, threshold)
left = [i for i in range(9) if i not in out]
a = np.column_stack([u, np.ones(9)])
x = np.linalg.lstsq(a[left], y[left], rcond=None)[0]
print("largest misfits / threshold at the start:", (np.abs(misfits(y, u)) / threshold).round(0))
print("taken out one by one: satellites", [i + 1 for i in out], " left:", [i + 1 for i in left])
print("largest residual of those left [m]      :", np.abs(y[left] - a[left] @ x).max().round(3))
print("apparent displacement of the receiver   :", np.linalg.norm(x[:3]).round(0), "m")
w = misfits(y, u, [4])
print("only satellite 5 left out: misfits [mm] :", (1e3 * np.delete(w, 4)).round(1), " slip", (w[4] / lam).round(2), "cycles")
```

```text
largest misfits / threshold at the start: [37. 30.  5. 97. 17. 43. 98. 14. 36.]
taken out one by one: satellites [7, 4, 2, 9]  left: [1, 3, 5, 6, 8]
largest residual of those left [m]      : 0.104
apparent displacement of the receiver   : 34.0 m
only satellite 5 left out: misfits [mm] : [ 8.6 -6.6 -3.1  5.4 -4.4  3.1 -2.1 -1. ]  slip 100.04 cycles
```

The procedure has removed four good satellites and kept the bad one. The five that are left agree with each other within their limits, on a position 34 m away.

![Misfits of nine satellites, and what two methods conclude from them](figures/ch14-masking.svg)

*Figure 14.3. The example (simulated). Left: misfit of all satellites in units of their limits; satellite 5 (orange) has slipped, but others look worse. Middle: result of taking out the worst one again and again. Four good satellites are left out and seem to have slipped by up to 21 m. Right: the smallest group that explains everything is satellite 5 alone.*

**First reason: the bad one is not the most suspicious one.** The slip pulls the solution, so that *all* satellites get large residuals. This is called *swamping*. The satellite that caused it has a large misfit too, but in relation to its wide threshold it looks better than the others. It *masks* itself.

**Second reason: few observations always agree.** When five satellites are left for four unknowns, the redundancy is one. One single number decides whether they "agree". With enough different groups of five to choose from, one of them will agree by chance. With redundancy zero every group agrees. The agreement of the remaining observations is evidence only if there are clearly more observations than unknowns.

From the mistake follow the rules of a better search:

1. *Ask for the smallest explanation.* First try every single satellite as the only one with a slip, then every pair, and larger groups only after that (these are built step by step from the best smaller one, because there would be too many). If one satellite explains the contradictions, there is no reason to accuse four. Among groups of the same size the one with the smallest sum of $(\text{misfit}/\text{threshold})^2$ is taken.
2. *Do not judge from the wreck.* Each group is judged by the agreement of the *others* after it is left out, not by residuals of a solution that the error has already spoiled.
3. *Demand real evidence.* At least two more satellites than unknowns must agree, and at least half of all.
4. *Admit defeat.* If no group fulfils this, declare all phases interrupted. All ambiguities are set up anew. This costs accuracy for a while, but it is honest.
5. *Use what you know.* For a receiver at rest the displacement is zero. With one unknown instead of four, each satellite is controlled by all others, and a wrong agreement is almost impossible.

The number of groups is small enough to try them all: 12 satellites give 12 single ones and 66 pairs, each with the inversion of a matrix of size 1 or 2. The following experiment compares both ways. In each case two satellites slip by 5 to 150 cycles, and all thresholds are equal, so that the first reason plays no role.

```python
from pygnsslab.preprocess.cycle_slip import time_difference_slips

print("satellites   one by one: right, wrong   smallest group: right, wrong, all set up anew")
for n in (7, 8, 10, 12):
    single, group = [0, 0], [0, 0, 0]
    for seed in range(300):
        rng = np.random.default_rng(seed)
        az, el = rng.uniform(0, 2 * np.pi, n), np.radians(rng.uniform(12, 80, n))
        v = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])
        bad = set(rng.choice(n, 2, replace=False).tolist())
        z = 0.4 + 0.005 * rng.normal(size=n)
        z[list(bad)] += lam * rng.integers(5, 151, 2) * rng.choice([-1, 1], 2)
        limit = np.full(n, 0.085)
        single[set(one_by_one(z, v, limit)) != bad] += 1
        found = set(np.where(time_difference_slips(z, v, limit)[0])[0].tolist())
        group[0 if found == bad else 2 if len(found) == n else 1] += 1
    print(f"{n:10d}   {single[0]:17d} {single[1]:6d}   {group[0]:21d} {group[1]:6d} {group[2]:18d}")
```

```text
satellites   one by one: right, wrong   smallest group: right, wrong, all set up anew
         7                 224     76                       0      0                300
         8                 250     50                     300      0                  0
        10                 285     15                     300      0                  0
        12                 296      4                     300      0                  0
```

With seven satellites two slips cannot be found reliably when the receiver moves: five would remain. The better method says so and starts anew. From eight satellites on it finds both, in this simulation with large slips. If the slips are only one to three cycles, a wrong pair can sometimes explain the data as well as the right one (exercise 14.8). No rule can extract information that is not in the data.

This is not an academic case. In data of low-cost receivers with patch antennas the simple procedure moved kinematic solutions by up to 165 m, measured with pygnsslab (study `single_frequency`). No geodetic receiver had shown the problem before. The same limits exist in every search for outliers, in the filter of the next section as well as in the networks of [chapter 22](22-network-adjustment.md).

The trap of section 14.6 can be shown with the same function. The receiver is at rest and no satellite has slipped, but the filter has corrected its position by about 2 m between the two epochs:

```python
rng = np.random.default_rng(8)
z = 0.4 + 0.005 * rng.normal(size=9)
delta = np.array([0.8, -1.1, 1.9])                      # correction of the position by the filter [m]
limit = np.full(9, 0.085)
for name, values in (("same position at both epochs", z), ("each epoch with its own position", z + u @ delta)):
    print(f"{name:33s}: {time_difference_slips(values, u, limit, moving=False)[0].sum()} of 9 satellites declared as slipped")
```

```text
same position at both epochs     : 0 of 9 satellites declared as slipped
each epoch with its own position : 9 of 9 satellites declared as slipped
```

**What the test cannot see.** With thresholds of 7 to 8.5 cm a slip of one cycle (19 cm) is visible if the satellite is controlled well. Half cycles, which some receivers produce for a while after the start of tracking ([Romero, 2020][romero-2020]), are at the limit. And if the ionosphere changes differently for different satellites by more than some centimetres between two epochs, the threshold has to follow, as in (14.6), and single cycles go unnoticed.

## 14.8 Outliers in the filter

After the preparation of the data the filter tests every observation once more. Its residuals are the last line of defence, against slips that escaped (such as (4, 3)), code errors by reflections, or bad satellite clocks.

**Before or after the update?** Section 5.7 has shown that a test of the innovation needs an accurate prediction, which does not exist when clock and position are new at every epoch. So the residuals *after* the update are tested. If one is too large, the state is put back to the prediction, the observation is treated as described below, and the update is repeated. Only the worst observation is treated in each pass, since it spoils the residuals of the
others.

**The limits.** A residual is suspicious if it exceeds $k$ times its standard deviation *and* an absolute floor, (4.44). Numbers for the ionosphere-free combination of GPS L1/L2 (factor 2.98), $\sigma_P=0.3$ m, $\sigma_L=3$ mm, the elevation model $\sqrt{1+1/\sin^2E}$ and $k=4$:

| elevation | $\sigma$ of the phase | limit, floor 3 cm | $\sigma$ of the code | limit, floor 3 m |
|---|---|---|---|---|
| 90° | 13 mm | 5 cm | 1.3 m | 5.1 m |
| 30° | 20 mm | 8 cm | 2.0 m | 8.0 m |
| 10° | 52 mm | 21 cm | 5.2 m | 21 m |

A slip of one cycle on L1 alone changes the ionosphere-free phase by 48 cm, on L2 alone by 38 cm, (4, 3) by 81 cm. These exceed the limits everywhere. A slip of (1, 1) changes it by 10.7 cm only and would pass at low elevations. It is a case for the geometry-free combination. Note that the residual is smaller than the slip, by the redundancy number of the observation: with few satellites a part of the slip goes into the position.

**A suspicious code observation** is left out at this epoch. The next one has a new chance.

**A suspicious phase observation** is treated as an undetected slip: the ambiguity is set up anew, and the observation stays in the update. By the argument after (14.16) the new unknown absorbs the observation completely. The effect on the other states *at this epoch* is the same as leaving it out. The advantage comes later. If it was a slip, the new ambiguity is right from now on. If we only left the observation out and
kept the old ambiguity, the next epoch would be rejected for the same reason, and the next, and so on. The price is paid if it was just a single bad observation: the old ambiguity, perhaps known to a centimetre, is lost.

**Limits of the method.** The number of rejections per epoch has to be limited. If a third of the observations is suspicious, the assumption "one is wrong, the others are right" does not hold any longer. A typical cause is then a wrong state and not wrong observations. And if the accuracy is assumed too well, good observations are thrown away, which makes the solution worse and the residuals of the others larger. The floors protect against that.

## 14.9 When the receiver clock jumps

The oscillator of an ordinary receiver drifts by some 0.1 to 1 microsecond per second. After an hour its clock would be wrong by a millisecond. Some receivers steer the clock continuously. Others let it run and correct it by exactly one millisecond whenever the error becomes too large ([Guo and Zhang, 2014][guo-zhang-2014]). In the time of one millisecond light travels

```math
c\cdot10^{-3}\ \mathrm s=299\,792.458\ \mathrm m . \tag{14.18}
```

If time tag, code and phase all follow the new clock, the jump is harmless: it is a change of the clock error, which is a new unknown at every epoch anyway. The trouble begins when a receiver corrects only the code and lets the phase run on (or the other way round). Then code minus phase jumps *for all satellites* by the same multiple of 299 792.458 m, and the
ambiguities would have to change by the same value. A program without a test sees a slip of all satellites at once and loses all ambiguities.

**Detection.** For each satellite the change of $P-L$ between two epochs is computed. It contains twice the change of the ionospheric delay and the noise, together some metres at most. The *median* over all satellites is compared with the nearest multiple of (14.18). A jump is accepted if

* the median is within a tolerance (50 m) of a multiple other than zero, and
* most satellites (70 %, at least three) agree with it.

The second condition distinguishes the clock from a cycle slip. A slip affects one satellite. A value of 1 575 420 cycles, one millisecond on L1, on all of them cannot be chance.

**Repair.** The sum of all jumps so far, times (14.18), is added to the phases. This value is known exactly, so that the repair adds no error, and the ambiguities remain constant.

```python
n_sat, n_ep = 8, 100
rng = np.random.default_rng(1)
distance = 2.2e7 + 3e6 * rng.random(n_sat) + np.outer(np.arange(n_ep) * 30.0, rng.uniform(-600, 600, n_sat))
code = distance + 0.5 * rng.normal(size=(n_ep, n_sat))
phase = distance + 7.0 * rng.normal(size=n_sat) + 0.003 * rng.normal(size=(n_ep, n_sat))
millisecond = C * 1e-3
code[30:] -= millisecond                                  # the receiver corrects the code only, twice
code[80:] -= millisecond
phase[55:, 2] += 23 * lam                                 # and one ordinary slip

difference = code - phase
correction, total = np.zeros(n_ep), 0
for k in range(1, n_ep):
    step = difference[k] - difference[k - 1]
    n = round(np.median(step) / millisecond)
    if n != 0 and np.mean(np.abs(step - n * millisecond) < 50.0) > 0.7:
        total += n
        print(f"epoch {k}: jump of {n} ms")
    correction[k] = total * millisecond
repaired = phase + correction[:, None]
rest = np.diff(code - repaired, axis=0)
print("largest step of code minus phase afterwards:", np.abs(rest).max().round(1), "m, satellite", np.unravel_index(np.abs(rest).argmax(), rest.shape)[1] + 1)
```

```text
epoch 30: jump of -1 ms
epoch 80: jump of -1 ms
largest step of code minus phase afterwards: 4.8 m, satellite 3
```

The slip of satellite 3 is not touched by this procedure and remains for the tests of the previous sections.

*Why the phase and not the code?* The clock state of the filter starts from the code at every epoch, and the time tags belong to the code. A jump of the code is just another value of the clock. So the phase is brought into agreement with the code.

## 14.10 Numbers that describe a data set

Before one processes data, it is worth to look at some numbers ([Estey and Meertens, 1999][estey-meertens-1999]).

**Completeness.** The number of epochs in the file divided by the number expected from the time span and the interval.

**Observations per slip.** The number of complete observations divided by the number of detected slips, without the unavoidable starts of arcs. A good station has hundreds to thousands, a receiver in a city street some tens.

**Signal strength.** The mean $C/N_0$ per satellite and signal, see section 4.13. A value that is low for all satellites points to the antenna or the cable, a low value in one direction to an obstacle.

**Code multipath.** Reflections disturb the code much more than the phase. Can we measure the error of the code without knowing the position? We need a combination of one code and two phases in which distance *and* ionosphere cancel. Let us determine the factors $a$ and $b$ of $P_1+aL_1+bL_2$. With $P_1=\tilde\rho+I+M_1$, where $M_1$ is the error of the code, and with (14.2):

```math
\begin{aligned}
\text{distance:}\quad&1+a+b=0\\
\text{ionosphere:}\quad&1-a-\mu_2b=0 .
\end{aligned}
```

The first equation gives $a=-1-b$. Inserting it into the second one: $2+b-\mu_2b=0$, therefore $b=2/(\mu_2-1)$. With the abbreviation $k=2/(\mu_2-1)$

```math
MP_1=P_1-(1+k)\,L_1+k\,L_2=M_1+\text{constant}. \tag{14.19}
```

For the second code, whose ionospheric delay is $\mu_2I$, the same calculation with $\mu_2-a-\mu_2b=0$ gives

```math
MP_2=P_2-\mu_2k\,L_1+(\mu_2k-1)\,L_2=M_2+\text{constant}. \tag{14.20}
```

For GPS L1/L2 $k=3.09$, so $MP_1=P_1-4.09 L_1+3.09 L_2$. The constant contains the ambiguities and biases. It changes at every slip. Therefore the mean of every arc is subtracted, and the RMS of the rest is the quality number ([Estey and Meertens, 1999][estey-meertens-1999]). The noise of the phases enters with the factor $\sqrt{4.09^2+3.09^2}=5.1$, about 1 to 2 cm, small compared with the code.

Because the mean is subtracted, a constant part of the code error is lost. $MP$ shows how much the error *varies* within an arc. Short arcs give values that are too good.

The same quantity in another form is the *code-minus-carrier* combination, (8.29). The delay from two phases, $I=(L_1-L_2)/(\mu_2-1)$ plus a constant, is inserted into the difference of code and phase, $P_b-L_1=(\mu_b+1) I+M_b+\text{constant}$:

```math
M_b+\text{constant}=P_b-L_1-(\mu_b+1)\,\frac{L_1-L_2}{\mu_2-1} . \tag{14.21}
```

It works for the code of any band $b$. For $b=1$ it is (14.19), as one sees with $\mu_1=1$. The errors observed in this way can be used to weight the codes (section 4.13).

**A real file.** Three hours of the station Zimmerwald, 2024-04-09, GPS, every 30 seconds, from the test data of the repository:

```python
from pygnsslab import io
from pygnsslab.coords import azimuth_elevation
from pygnsslab.orbits.broadcast import BroadcastEphemeris
from pygnsslab.positioning.observables import select_signals
from pygnsslab.preprocess.quality import quality_check

obs = io.read_rinex_obs("tests/data/ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
q = quality_check(obs)
g = q.systems["G"]
print(f"completeness {100 * q.completeness:.0f} %, {g.total_obs} observations, {g.total_slips} slips, MP1 {g.mp1_rms:.2f} m, MP2 {g.mp2_rms:.2f} m")

sig = select_signals(obs, "G", require_phase=True)
slip, _ = detect_cycle_slips(obs.epochs, sig.code, sig.phase, sig.lli, sig.freq)
eph, here = BroadcastEphemeris(io.read_rinex_nav("tests/data/brdc1000.24n.gz")), obs.header.approx_position
elevation = np.array([azimuth_elevation(here, eph.state(list(sig.sats), t_, -0.075)[0])[1] for t_ in obs.epochs])
high, seen = np.degrees(elevation) >= 10.0, np.isfinite(sig.phase).all(axis=2) & np.isfinite(sig.code).all(axis=2)
later = slip & (np.cumsum(slip, axis=0) > 1)                                            # without the first arc of each satellite
print(f"above 10 degrees elevation: {(seen & high).sum()} observations, {(later & high).sum()} new arcs; below: {(seen & ~high).sum()} and {(later & ~high).sum()}")
k2 = 2.0 / (mu2 - 1.0)
mp1 = sig.code[:, :, 0] - (1 + k2) * sig.phase[:, :, 0] + k2 * sig.phase[:, :, 1]       # (14.19)
arc = np.cumsum(slip, axis=0)
for s in range(mp1.shape[1]):                                                           # subtract the mean of each arc
    for a_ in np.unique(arc[:, s]):
        m = (arc[:, s] == a_) & np.isfinite(mp1[:, s])
        mp1[m, s] = mp1[m, s] - mp1[m, s].mean() if m.sum() >= 20 else np.nan
print("C/N0 [dB-Hz]   observations   RMS of the code error [m]")
for low in range(30, 55, 5):
    m = (sig.snr[:, :, 0] >= low) & (sig.snr[:, :, 0] < low + 5) & np.isfinite(mp1)
    print(f"{low:4d} to {low + 5:d}   {m.sum():11d}   {np.sqrt(np.mean(mp1[m]**2)):16.2f}")
```

```text
completeness 100 %, 3629 observations, 43 slips, MP1 0.27 m, MP2 0.33 m
above 10 degrees elevation: 3165 observations, 4 new arcs; below: 464 and 40
C/N0 [dB-Hz]   observations   RMS of the code error [m]
  30 to 35            93               0.55
  35 to 40           723               0.42
  40 to 45           701               0.27
  45 to 50          1298               0.14
  50 to 55           661               0.13
```

84 observations per slip look poor for a good station. But the slips belong almost all to the weak signals of satellites below 10°, which an elevation mask removes. (Of the 44 new arcs one follows a gap and is not counted as a slip.) Above it there is one new arc in 790 observations, and the four satellites with the strongest signals, tracked for three hours, have none.

![Error of the L1 code against the signal strength at the station Zimmerwald](figures/ch14-code-noise.svg)

*Figure 14.4. Measured with pygnsslab: error of the L1 code (14.19) of all satellites at Zimmerwald, against the signal strength. Orange: RMS in steps of 2 dB. The dashed line shows the factor of 2 per 6 dB that pure receiver noise would follow; it is fitted at 40 dB-Hz.*

The codes of the weakest signals are four times less accurate than those of the strongest. The noise law describes the general trend, but it would predict a factor of 10 for this difference of 20 dB. At the strong end reflections and slow variations remain that do not depend on the signal strength. At the weak end the subtracted mean of the short arcs makes the values too small.

## 14.11 Epochs of two receivers

Relative positioning compares observations that two receivers made *at the same time* ([chapter 18](18-baselines.md), section 18.10). Reference stations keep their clocks steered and observe at full seconds. Simple receivers do not, and their files contain times like 10:00:00.996. A program that looks for equal times finds nothing.

May we round the time? Not without a correction. The distance to a satellite changes by up to 800 m/s; a shift of 4 ms means 3 m. But time tag and observation are made with the *same* clock. The pseudorange is the difference of the reading $t_r$ of the receiver clock at reception and the time of emission $t^s$: $P=c (t_r-t^s)$. If we declare that the clock had shown $t_r-\delta$ instead of $t_r$, then the *same* event, the reception of the same signal at the same true moment, has the observations

```math
P'=P-c\,\delta,\qquad \phi'=\phi-f\,\delta\ \text{(in cycles)},\qquad t_r'=t_r-\delta . \tag{14.22}
```

The time of emission, $t_r'-P'/c=t_r-P/c$, has not changed, as it must be. Nothing is interpolated and nothing is lost. We have only moved the zero of the receiver clock, and the estimated clock error absorbs it. For the phase the same time $\delta$ corresponds to $f\delta$ cycles; in metres both corrections are equal.

What cannot be repaired in this way is a receiver that really measured at another moment. After (14.22) the *true* time of reception still differs by the clock error between the two receivers. For an error of some milliseconds this has no effect on a static receiver. A moving antenna was in another place: at 20 m/s and 50 ms this is one metre. Therefore the shift is limited to 50 ms, and for fast vehicles
the position has to be assigned to the true time of reception, $t_r-dt_r$.

## 14.12 When the ionosphere is disturbed

The geometry-free test assumes that the ionosphere changes steadily. In a geomagnetic storm, and near the equator in the evening, it does not. At Kiruna in the north of Sweden, on 11 May 2024, the test quantity (14.5) exceeded 10 cm in 15 % of all steps of 30 seconds, without any slip. The test then makes both errors at once. It takes the ionosphere for slips, and while the running scatter in (14.6) grows, it no longer sees real slips of one cycle.

![Geometry-free phase and level of the ionosphere-free phase during two events, one value per second](figures/ch14-seconds.svg)

*Figure 14.5. Two events measured with one observation per second. The vertical lines are the epochs of a file with 30 seconds. Top: geometry-free phase. Bottom: ionosphere-free phase without distance and clocks. Left: the geometry-free phase rises by 95 cm in nine seconds, but the ionosphere-free phase stays the same: this is the ionosphere and no slip. Right: the geometry-free phase shows nothing unusual, but the ionosphere-free phase falls by 40 cm: a slip of one cycle on L2, for which the receiver needs about 20 seconds.*

**The other combination.** The ionosphere-free phase knows nothing of the ionosphere (to the first order), but it contains the distance and the clocks. In PPP this is no obstacle, because precise orbits and satellite clocks are at hand. We subtract everything that can be computed:

```math
\ell^s=L_{IF}^s-\left(\rho^s-c\,dt^s+T^s+\lambda_{IF}\,w^s\right)-c\,dt_r+(\mathbf u^s)^\top\mathbf d . \tag{14.23}
```

$T$ is the delay of the troposphere from a model and $w$ the wind-up ([chapter 11](11-antennas.md)). The last two terms are the clock of the receiver and, if it moves, the displacement $\mathbf d$ against the assumed position. They are the same unknowns for all satellites, and their changes from epoch to epoch follow from the phases as in section 14.6. What is left is the ambiguity: a **level** that stays constant within one or two centimetres and jumps with every slip by

```math
\Delta\ell=\frac{c\,(f_1n_1-f_2n_2)}{f_1^2-f_2^2} , \tag{14.24}
```

the last column of the table in section 14.5: 48 cm for a cycle on L1, 38 cm for one on L2, 11 cm for one on both. For Galileo E1/E5a these are 43, 32 and 11 cm.

**How well must the position be known?** Between two epochs the direction to the satellite turns by $\Delta\mathbf u$, for GPS by about $4\times10^{-3}$ rad in 30 seconds. An error $\mathbf b$ of the assumed position changes the level by $\Delta\mathbf u^\top\mathbf b$, that is by 4 mm for one metre. So the position from the code is good enough, in particular its mean over many epochs. Between two epochs of a moving receiver the displacement comes from the phases.

**What the level does not show.** The pair (4, 5) changes the level by 5 cm only. But it changes the wide lane by one cycle, and with the *mean* of several epochs before and after the possible slip one cycle is easy to see. [Cai et al. (2013)][cai-2013] average forwards and backwards in this way to find small slips in an active ionosphere. With $n$ epochs before and $m$ after, the difference of the means has the standard deviation

```math
\sigma_\Delta=\sigma_{MW}\sqrt{\frac kn+\frac km} , \tag{14.25}
```

where $k=1$ for independent errors. Reflections change slowly, so neighbouring values are similar; the software counts only a third of them, $k=3$. A step of the mean alone is not enough, because slow errors of the code make steps as well. There must be two integers that explain the wide lane *and* the level *and*, as far as the ionosphere allows, the geometry-free phase.

```python
from pygnsslab.preprocess.cycle_slip import SlipConfig, detect_cycle_slips
from pygnsslab.preprocess.phase_levels import ionosphere_free

f1, f2 = systems["GPS L1/L2"]
lam1, lam2, mu2 = C / f1, C / f2, (f1 / f2)**2
rng = np.random.default_rng(11)
rate = np.convolve(rng.normal(0, 0.45, 162), np.ones(3) / 3, "valid")    # change of the delay on L1 in 30 s [m]
iono = 8.0 + np.cumsum(rate)
L = np.column_stack([-iono, -mu2 * iono]) + 0.003 * rng.normal(size=(160, 2))     # phases without distance and clocks
P = np.column_stack([iono, mu2 * iono]) + 0.3 * rng.normal(size=(160, 2))
for epoch, n1, n2 in ((60, 0, 1), (110, 4, 5)):
    L[epoch:] += (lam1 * n1, lam2 * n2)

freq = np.array([[f1, f2]])
gf = L[:, 0] - L[:, 1]
level = ionosphere_free(L[:, None, :], freq)                              # (14.23), distance and clocks are known
mw = ((f1 * L[:, 0] - f2 * L[:, 1]) / (f1 - f2) - (f1 * P[:, 0] + f2 * P[:, 1]) / (f1 + f2)) / (C / (f1 - f2))
print("epoch   geometry-free, (14.5) [m]   change of the level [m]   MW: mean of 15 epochs after minus before")
for k in (59, 60, 61, 109, 110, 111):
    print(f"{k:5d}   {gf[k] - 2 * gf[k - 1] + gf[k - 2]:25.3f}   {level[k, 0] - level[k - 1, 0]:23.3f}   {mw[k:k + 15].mean() - mw[k - 15:k].mean():39.2f}")

epochs = np.datetime64("2024-05-11T00:00", "ns") + np.arange(160) * np.timedelta64(30, "s")
data = epochs, P[:, None, :], L[:, None, :], np.zeros((160, 1, 2), int), freq
usual, _ = detect_cycle_slips(*data)
new, _ = detect_cycle_slips(*data, SlipConfig(detector="ionosphere-free"), level=level, piece=np.zeros(160, int))
print("arcs start, geometry-free test:  ", np.where(usual[:, 0])[0])
print("arcs start, ionosphere-free test:", np.where(new[:, 0])[0])
```

```text
epoch   geometry-free, (14.5) [m]   change of the level [m]   MW: mean of 15 epochs after minus before
   59                       0.247                     0.004                                     -1.01
   60                      -0.325                    -0.386                                     -1.06
   61                       0.270                    -0.005                                     -0.98
  109                       0.061                    -0.008                                     -0.95
  110                      -0.113                     0.044                                     -1.02
  111                       0.337                     0.001                                     -0.89
arcs start, geometry-free test:   [ 0  1  3  6  8 10 14]
arcs start, ionosphere-free test: [  0  60 110]
```

In the simulated storm the delay on L1 changes by about 25 cm in 30 seconds. The usual test starts seven arcs in the first seven minutes. After that its limit has grown, and it misses both real slips. The new test finds exactly these two: the first one in the level, the second one, (4, 5), in the wide lane. The second is near the limit of what is possible: with other random numbers of the same size it is sometimes missed.

**A satellite can be too bad.** During strong scintillation near the equator the receiver loses the phase of some satellites at almost every epoch. If the limit simply grew with the scatter, such a satellite would pass for a noisy one, and all its slips would be accepted. Therefore the limit must never exceed about 15 cm, less than half of the smallest jump by a cycle on one frequency. The arcs become so short that they are not used, which is right.

**Which satellite was it?** With seven or more satellites the search of section 14.7 finds the one that jumped. A moving receiver with six satellites has a redundancy of two. This shows that something is wrong, but not which satellite it is. Here the wide lane helps again: the satellite whose wide lane has a step is left out, and if the five others agree, it was the right one.

**What it brings.** On 26 station-days with geomagnetic storms or near the equator, none of which was used to choose the limits, there were 602 slips. The test of sections 14.3 and 14.4 found 472 of them and gave 11315 false alarms. The test with the level found 597 and gave one false alarm. For the position the difference is smaller, because the filter finds many slips by itself (section 14.8), and it depends on the number of satellites. The RMS error of the height of a receiver treated as moving fell from 23.5 to 20.7 mm with GPS and Galileo together, from 29.4 to 24.2 mm with Galileo alone, and from 53.5 to 28.6 mm with GPS alone.

## 14.13 Common mistakes

* **To thin out the data and search slips afterwards.** At 30 s a slip is visible that at 5 min disappears in the ionosphere. Moreover, a flag of the receiver at an epoch that was removed is lost.
* **To interpret a slip as an outlier.** Leaving out one epoch does not help; the step remains.
* **To trust the loss-of-lock flags alone,** or to ignore them.
* **To choose thresholds that are too narrow.** Hundreds of short arcs do more harm than one overlooked slip that the filter finds later, because no ambiguity ever becomes known.
* **To take a satellite system out because it "has many slips"** before the thresholds were checked. The wavelengths and the noise of the code are different.
* **To remove outliers until everything agrees.** In the end four satellites always agree.
* **To compare multipath numbers of arcs with very different lengths.**

## Summary

* A cycle slip is a step of an integer number of cycles in the phase. It divides the data of a satellite into arcs, and each arc gets its own ambiguity.
* The geometry-free combination $L_1-L_2$ contains only ionosphere and ambiguities. After the prediction of the ionospheric trend it shows slips of one cycle, if the interval is short. Threshold about 4 cm.
* The Melbourne-Wübbena combination jumps by $n_1-n_2$ and is independent of geometry and ionosphere, but contains the noise of the code. Threshold about 2 cycles.
* Pairs such as (4, 3) and (5, 4) on GPS L1/L2 escape both. They change the ionosphere-free phase by 0.8 to 0.9 m and are found in the residuals of the filter.
* In a disturbed ionosphere the geometry-free test fails in both directions. With known orbits and satellite clocks the ionosphere-free phase becomes a level that jumps by 30 to 50 cm at a cycle on one frequency. The few pairs that hardly change it are found in the mean wide lane before and after.
* With one frequency the changes of all phases between two epochs are compared. Residuals after leaving out a group: $\mathbf r'=\mathbf r-\mathbf M_{:,S}\mathbf M_{SS}^{-1}\mathbf r_S$; size of the slips $\hat{\mathbf s}=\mathbf M_{SS}^{-1}\mathbf r_S$.
* Removing the worst observation again and again can remove the good ones. Look for the smallest group that explains the contradiction, demand a redundancy of at least two, and otherwise start anew.
* A phase that does not fit gets a new ambiguity; a code that does not fit is left out.
* Clock jumps of $n$ ms in only one type of observation are recognised because all satellites jump by $n\cdot299\ 792.458$ m. The repair is exact.
* The code error is seen in $MP_1=P_1-(1+k)L_1+kL_2$ with $k=2/(\mu_2-1)$, up to a constant per arc.
* Time tags may be moved if code and phase are moved with them, $P'=P-c\delta$.

## Exercises

**14.1** The phase of L1 slips by $-2$ cycles and that of L2 by $-1$ cycle. By how much do the geometry-free, the Melbourne-Wübbena and the ionosphere-free combination jump (GPS)?

**14.2** Find the approximations of $f_1/f_2$ with small numbers for Galileo E1/E5b (1575.42 and 1207.14 MHz). Which pair of slips up to 10 cycles is seen worst by the geometry-free combination? Does Melbourne-Wübbena show it?

**14.3** The ionospheric delay on L1 grows steadily by 1.5 mm/s. How large is the change of $L_{GF}$ (GPS L1/L2) in 1, 30 and 300 s? How large is the test quantity (14.5)? The rate now changes by $10^{-6}\ \mathrm m/\mathrm s^2$. What is (14.5) then?

**14.4** Derive the combination that corresponds to (14.19) for a code on a third frequency $f_3$ and the phases on $f_1$ and $f_2$. Check it with (14.21).

**14.5** Prove that adding an unknown that appears only in observation $i$ has the same effect on the other unknowns as leaving out observation $i$. Use the reduced normal equations (4.32).

**14.6** Seven satellites are observed by a moving receiver. Two have slipped. Explain with the redundancy why the search has to give up. What changes if the receiver is at rest?

**14.7** A GLONASS satellite with the channel number $k$ transmits on $1602+0.5625 k$ MHz. How many cycles are one millisecond? For which $k$ is it not an integer? Is this a problem for the repair of section 14.9? And for a receiver whose jumps are not repaired?

**14.8** (computer) Simulate the change of the phases of $n=8$ satellites with a noise of 5 mm and two slips of one to three cycles, for a moving and for a static receiver. How often does the search for the smallest group (function `time_difference_slips`, or your own version) find the right pair with a threshold of 8.5 cm? What happens with $n=12$?

## Where this is used

* `preprocess/cycle_slip.py`: `detect_cycle_slips` implements sections 14.3 and 14.4 with the limits of `SlipConfig` (4 cm + 0.1 mm per second, 4 times the running scatter, Melbourne-Wübbena 4 sigma and at least 1.8 cycles). The running scatter starts with 1.5 cm, so in the first epochs of a satellite the limit is 6 cm and a slip of (1, 1) can pass. A gap of more than 180 s (at least 2.5 sampling intervals) starts a new arc, arcs of fewer than three epochs are not used. For the first step of an arc 10 cm are added to the limit of the
  geometry-free test. In data with more than 45 s between the epochs it looks ahead as in (14.7). Slips are not repaired. The engines search the epochs that they process; with `SlipConfig(full_rate=True)` they search all epochs of the file before it is thinned out (`FullRate`, `carry_slips`).
* `detect_arcs_single` and `time_difference_slips`: sections 14.6 and 14.7. The limit is 7 cm plus 0.5 mm per second of the interval, or four times the running scatter of the satellite. The misfits use equal weights for all satellites. `ppp_uc.py` calls it when it processes one frequency, with at least five common satellites (three for a static receiver), and refers both epochs to the same position (14.15). Code minus phase is used for jumps above 15 m only.
* `preprocess/phase_levels.py`: section 14.12, `PhaseLevels` for (14.23) and `ionosphere_free_detector` for the tests. The two PPP engines use it by default with two or more frequencies; `SlipConfig(detector="geometry-free")` or `--set slip.detector=geometry-free` chooses the tests of sections 14.3 and 14.4, which baselines use. A slip is a jump of the level by more than five times its usual change, but at least 7 and at most 15 cm, or a step of the mean wide lane
  (up to 450 seconds before and after) by more than 0.6 cycles and five times (14.25). One to three epochs that jump out and back again are left out. Where no level is known, for example without an orbit, or below 5° elevation, the test of sections 14.3 and 14.4 counts.
* `detect_clock_jumps`, `repair_clock_jumps`: section 14.9, in all engines and on by default.
* `positioning/ppp.py`, `ppp_uc.py`, `relative.py`: test after the update with $k=4$ and floors of 3 m (code) and 3 cm (phase, 2 cm for baselines), at most eight rejections per epoch. The residual is divided by the standard deviation of the observation. The uncombined engine sets up only the ambiguity of the affected frequency anew, the baseline engine those of both.
* `preprocess/quality.py`: the numbers of section 14.10 (`pygnsslab qc`); `positioning/weighting.py`: (14.21).
* `ObsData.align_epochs` in `io/rinex_obs.py`: section 14.11, with a limit of 50 ms. It is done on request only (`--align-epochs`).

## Further reading

* [Blewitt (1990)][blewitt-1990], an automatic editing algorithm with the two combinations.
* [Melbourne (1985)][melbourne-1985] and [Wübbena (1985)][wubbena-1985], the origin of the wide-lane combination of code and phase.
* [Cai et al. (2013)][cai-2013], slips of one cycle in an active ionosphere, with averages of the wide lane before and after.
* [Estey and Meertens (1999)][estey-meertens-1999], quality numbers of GPS data and the multipath combinations.
* [Baarda (1968)][baarda-1968], limits of the detection of errors.
* [Romero (2020)][romero-2020], the RINEX format with the loss-of-lock indicator.

[baarda-1968]: appendix-e-bibliography.md#baarda-1968
[blewitt-1990]: appendix-e-bibliography.md#blewitt-1990
[cai-2013]: appendix-e-bibliography.md#cai-2013
[estey-meertens-1999]: appendix-e-bibliography.md#estey-meertens-1999
[guo-zhang-2014]: appendix-e-bibliography.md#guo-zhang-2014
[melbourne-1985]: appendix-e-bibliography.md#melbourne-1985
[romero-2020]: appendix-e-bibliography.md#romero-2020
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wubbena-1985]: appendix-e-bibliography.md#wubbena-1985
