# 16. Uncombined processing and one frequency

The ionosphere-free combination of [chapter 15](15-precise-point-positioning.md) throws the ionosphere away before the filter sees the data. Is that wise? This chapter processes the observations of every frequency as
they are and estimates the ionospheric delay of each satellite. We will see when both ways give the same result and when they do not, what a third frequency and an ionosphere map can contribute, and how precise
positioning works with a receiver that has only one frequency. The chapter builds on [chapter 8](08-observation-equations.md) (observation equations), [chapter 10](10-ionosphere.md) (ionosphere) and
[chapter 15](15-precise-point-positioning.md) (PPP).

## 16.1 What a combination costs

The ionosphere-free combination is simple and robust. It has four disadvantages.

1. **Noise.** The noise of code and phase is 2.98 times that of the original observations (GPS L1 and L2).
2. **Knowledge about the ionosphere cannot be used.** A map, a correction from a network, or only the fact that the delay changes smoothly: all this has no place in an equation without an ionosphere.
3. **More than two frequencies** do not fit in naturally. With three frequencies there are several ionosphere-free combinations, whose errors are correlated.
4. **One frequency** is not enough for a combination.

The alternative is old in geodesy: do not eliminate an unknown, estimate it. Then every observation enters the adjustment with its own, simple noise ([Schönemann et al., 2011][schonemann-2011]).

## 16.2 The equations

For satellite $s$ and frequency $j$, with $\mu_j=(f_1/f_j)^2$ and $I^s$ the delay of the code on the first frequency,

```math
\begin{aligned}
P_j^s&=g^s+c\,dt_r+b_{r,j}+\mu_jI^s+\varepsilon_{P},\\
L_j^s&=g^s+c\,dt_r-\mu_jI^s+\lambda_j\,\omega^s+A_j^s+\varepsilon_{L}.
\end{aligned} \tag{16.1}
```

$g^s$ stands for everything that is the same on all frequencies and for which we have a model: distance, satellite clock, troposphere, relativity. The biases of the satellites are already corrected with the values of the product. Now every
satellite brings one more unknown, $I^s$, and for each frequency an ambiguity. In exchange, there are two observations per frequency instead of two in total.

```python
import numpy as np

C = 299792458.0
signals = {"GPS L1 L2": (1575.42, 1227.60), "GPS L1 L2 L5": (1575.42, 1227.60, 1176.45),
           "Galileo E1 E5a": (1575.42, 1176.45), "Galileo E1 E5a E5b": (1575.42, 1176.45, 1207.14)}
print("signals                mu                       noise of the range")
for name, f in signals.items():
    mu = (f[0] / np.array(f))**2
    A = np.column_stack([np.ones(len(f)), mu])                        # unknown: range and ionosphere, observed: one code per frequency
    print(f"{name:22s} {str(np.round(mu, 4)):26s} {np.sqrt(np.linalg.inv(A.T @ A)[0, 0]):.2f} sigma")
f1, f2, f5 = (1e6 * v for v in signals["GPS L1 L2 L5"])
print(f"1 TECU on L1: {40.308193e16 / f1**2:.3f} m;  wavelengths L1-L2: {C / (f1 - f2):.3f} m, L2-L5: {C / (f2 - f5):.2f} m, E5b-E5a: {C / 30.69e6:.2f} m")
```

```text
signals                mu                       noise of the range
GPS L1 L2              [1.     1.6469]            2.98 sigma
GPS L1 L2 L5           [1.     1.6469 1.7933]     2.55 sigma
Galileo E1 E5a         [1.     1.7933]            2.59 sigma
Galileo E1 E5a E5b     [1.     1.7933 1.7032]     2.51 sigma
1 TECU on L1: 0.162 m;  wavelengths L1-L2: 0.862 m, L2-L5: 5.86 m, E5b-E5a: 9.77 m
```

The last column is the noise of the range when the ionosphere is unknown and all codes have the same noise. For two frequencies least squares finds exactly the factor of the ionosphere-free combination. This is no accident. Two observations and two unknowns have only one solution, and it is the combination. The third
frequency improves the factor only a little, because it lies close to the second.

## 16.3 What can be estimated, and what cannot

### A rank defect

If we take (16.1) literally and set up all its unknowns, the normal matrix cannot be inverted. Take the codes of two frequencies, $m$ satellites and one epoch, with the unknowns $c dt_r$, $b_{r,1}$, $b_{r,2}$ and $I^1,\dots,I^m$.
Which changes of the unknowns leave all observations unchanged? There are two:

* $c dt_r+k$, $b_{r,1}-k$, $b_{r,2}-k$. A later clock cannot be told from longer cables on both frequencies.
* $I^s+k$ for all satellites, $b_{r,1}-k$, $b_{r,2}-\mu_2k$. More ionosphere everywhere cannot be told from biases with the same ratio.

Each such direction is a vector of the *null space* of the design matrix, and the number of them is the *rank defect*, here 2.

```python
m, mu2 = 6, (f1 / f2)**2
A = np.zeros((2 * m, 3 + m))                                          # unknowns: clock, b1, b2, I of six satellites
A[:, 0] = 1
A[:m, 1], A[m:, 2] = 1, 1
A[:m, 3:], A[m:, 3:] = np.eye(m), mu2 * np.eye(m)
print("unknowns", A.shape[1], " rank", np.linalg.matrix_rank(A))
for name, v in (("clock and biases", [1, -1, -1] + [0] * m), ("ionosphere and biases", [0, -1, -mu2] + [1] * m)):
    print(f"{name:22s} changes the observations by at most {np.abs(A @ np.array(v)).max():.1f}")
```

```text
unknowns 9  rank 7
clock and biases       changes the observations by at most 0.0
ionosphere and biases  changes the observations by at most 0.0
```

### Choosing a datum

The same happens in levelling. Height differences do not tell the height of the first point. We fix one point, call its height zero, and all others are heights *relative to it*. A rank defect is removed by fixing as many unknowns as the defect counts.
The choice is called an *S-basis* ([Odijk et al., 2016][odijk-2016]). It changes the meaning of the remaining unknowns but not the fit to the observations and not the position.

Here the usual choice is $b_{r,1}=b_{r,2}=0$. What do we then estimate instead of $c dt_r$ and $I^s$? We look for $\tilde t$ and $\tilde I^s$ such that the codes on both frequencies are the same as before:

```math
c\,dt_r+b_{r,1}+I^s=\tilde t+\tilde I^s,\qquad c\,dt_r+b_{r,2}+\mu_2I^s=\tilde t+\mu_2\tilde I^s . \tag{16.2}
```

We subtract the first equation from the second, solve for $\tilde I^s$, and insert the result:

```math
\tilde I^s=I^s+d,\quad d=\frac{b_{r,2}-b_{r,1}}{\mu_2-1};\qquad
\tilde t=c\,dt_r+b_{r,1}-d=c\,dt_r+\underbrace{\frac{\mu_2\,b_{r,1}-b_{r,2}}{\mu_2-1}}_{b_{IF}} . \tag{16.3}
```

Read the two results aloud:

* **The estimated clock is the clock plus the ionosphere-free combination of the receiver biases.** Because $\alpha=\mu_2/(\mu_2-1)$ and $\beta=-1/(\mu_2-1)$, $b_{IF}=\alpha b_{r,1}+\beta b_{r,2}$. It is the same clock as in chapter 15.
* **The estimated ionosphere is the ionosphere plus the scaled difference of the receiver biases**, the *differential code bias* (DCB). It is the same for all satellites of a constellation.

A receiver bias of 10 ns between the codes is 3.0 m, and $d=3.0/0.647=4.6$ m of ionosphere, 29 TECU. So the estimated delays can be far from the true ones and can even be negative. For the position this is irrelevant. Whoever wants the electron content must remove $d$ ([chapter 23](23-atmosphere-sounding.md)).

What happens to the phases? We replace $c dt_r=\tilde t-b_{IF}$ and $I^s=\tilde I^s-d$ in (16.1):

```math
L_j^s=g^s+\tilde t-\mu_j\tilde I^s+\lambda_j\omega^s+\tilde A_j^s,\qquad \tilde A_j^s=A_j^s-b_{IF}+\mu_jd . \tag{16.4}
```

The additional terms do not depend on the satellite. They shift all ambiguities of one frequency by the same amount. In the *difference between two satellites* they cancel, and with the phase biases of the satellites from the product this difference is $\lambda_j$ times an integer. That is why the integer methods of
[chapter 19](19-ppp-ar.md) work with differences between satellites that were tracked with the same signals.

[Odijk et al. (2016)][odijk-2016] derive such lists of lumped parameters for uncombined models. The method is always the same: find the null space, fix as many unknowns, compute what the others then contain.

## 16.4 Is the result the same as before?

### An unknown that costs one observation

We consider one epoch of one satellite. The unknown $I$ occurs in all observations with known factors, collected in the vector $\mathbf m$: $\mathbf y=\mathbf A\mathbf x+\mathbf m I+\boldsymbol\varepsilon$. Nothing is known about $I$. There are two ways:

* estimate $I$ together with $\mathbf x$;
* multiply the equations by a matrix $\mathbf B$ whose rows are all independent combinations with $\mathbf B\mathbf m=\mathbf 0$. The ionosphere is gone: $\mathbf B\mathbf y=\mathbf B\mathbf A \mathbf x+\mathbf B\boldsymbol\varepsilon$, with the covariance $\mathbf B\mathbf R\mathbf B^\top$.

*Both ways give the same $\hat{\mathbf x}$ and the same covariance.* To see it, we complete $\mathbf B$ by one more row $\mathbf a^\top$ with $\mathbf a^\top\mathbf m\neq0$, chosen such that its noise is not correlated with that of $\mathbf B\mathbf y$. An invertible transformation of the observations never changes a
least squares solution, if the covariance is transformed with it. In the transformed system the unknown $I$ occurs only in the one additional equation. There it takes up whatever is left, and the residual of this equation is zero for every $\mathbf x$. So the equation says nothing about $\mathbf x$ and can be
deleted, together with $I$. What remains is the system with $\mathbf B$. (This is the elimination of [chapter 4](04-least-squares.md), section 4.11, in other words.)

With code and phase on two frequencies there are four observations, so $\mathbf B$ has *three* rows. Two of them are the ionosphere-free code and the ionosphere-free phase. The third is, for instance,

```math
(P_2-P_1)-(L_1-L_2)=-(A_1-A_2)+\text{biases}+\text{noise} . \tag{16.5}
```

It contains neither geometry nor clock nor ionosphere, only the difference of the two ambiguities, and noise. The engine of chapter 15 leaves this equation out. Does it lose something? The equation determines $A_1-A_2$, an unknown that nobody else needs. But its noise is
correlated with that of the ionosphere-free code, because both contain $P_1$ and $P_2$, and through this correlation it could help a little.

How much? The phases tell the *changes* of range and ionosphere almost without error. The code is then needed only for two constants per satellite, $\alpha A_1+\beta A_2$ and $A_1-A_2$. Two averaged codes for two constants: there is nothing left to choose, and the first constant is determined exactly as with the ionosphere-free code. So in the limit of a perfect phase the
results are identical. With a phase that is 100 times better than the code they should be practically identical. We verify it with a simulation. The filter has the unknowns of (16.1) after (16.3). The combined version uses the *same* program and only multiplies observations, design matrix and covariance by the two rows of $\mathbf B$.

```python
def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                                np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])

lat, lon = np.radians(47.0), np.radians(8.0)
enu = np.array([[-np.sin(lon), np.cos(lon), 0], [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]])

def directions(t):
    d = satellites(t) @ enu.T - np.array([0, 0, 6371e3])
    return d / np.linalg.norm(d, axis=1)[:, None]

METRES = 40.308193e16 / f1**2                                         # delay of one TECU on L1
def mapping(sin_e):
    """Slant over vertical electron content of a thin layer at 450 km."""
    return 1 / np.sqrt(1 - (6371 / 6821)**2 * (1 - sin_e**2))

def run(start, minutes, step=30.0, combined=False, q=0.02, vtec=20.0, noise=1.0, phase_sigma=0.003, map_sigma=None, seed=1):
    """Static PPP with simulated observations; error of the position and formal sigma [m] after every epoch.
    Unknowns: E N U, clock, wet delay, map bias, then per satellite I, A1, A2."""
    rng, n = np.random.default_rng(seed), 24
    x, Q = np.zeros(6 + 3 * n), np.diag([1e4] * 4 + [0.3**2, 30.0**2] + [30.0**2] * n + [60.0**2] * 2 * n)
    N = rng.integers(-50, 50, (n, 2)) * np.array([C / f1, C / f2])
    alpha, beta = f1**2 / (f1**2 - f2**2), -f2**2 / (f1**2 - f2**2)
    err, sig = [], []
    for k in range(int(minutes * 60 / step) + 1):
        u = directions(start + k * step)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        ion, scale = METRES * vtec * mapping(se), np.sqrt(1 + 1 / se**2)
        sd = np.concatenate([0.3 * scale, 0.3 * scale, phase_sigma * scale, phase_sigma * scale])
        y = 30.0 + np.concatenate([ion, mu2 * ion, -ion + N[s, 0], -mu2 * ion + N[s, 1]]) + noise * sd * rng.standard_normal(4 * m)
        A = np.zeros((4 * m, x.size))
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (4, 1))
        for row, factor in enumerate((1, mu2, -1, -mu2)):
            A[row * m + np.arange(m), 6 + s] = factor                 # ionosphere
        A[2 * m + np.arange(m), 6 + n + s] = 1                        # ambiguities
        A[3 * m + np.arange(m), 6 + 2 * n + s] = 1
        R = np.diag(sd**2)
        if combined:                                                  # ionosphere-free code and phase
            B = np.kron(np.array([[alpha, beta, 0, 0], [0, 0, alpha, beta]]), np.eye(m))
            y, A, R = B @ y, B @ A, B @ R @ B.T
        elif map_sigma is not None:                                   # pseudo-observations: I - bias = map
            H = np.zeros((m, x.size))
            H[np.arange(m), 6 + s], H[:, 5] = 1, -1
            y, A = np.concatenate([y, ion]), np.vstack([A, H])
            R = np.diag(np.concatenate([sd**2, (METRES * map_sigma * mapping(se))**2]))
        if k:
            Q[4, 4] += 1e-4**2 * step
            Q[6 + s, 6 + s] += q**2 * step
        Q[3, :] = Q[:, 3] = x[3] = 0.0
        Q[3, 3] = 1e4
        K = np.linalg.solve(A @ Q @ A.T + R, A @ Q).T
        x, Q = x + K @ (y - A @ x), Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
        err.append(x[:3].copy())
        sig.append(np.sqrt(np.diag(Q)[:3]))
    return np.array(err), np.array(sig)

one, s1 = run(7200, 60, combined=True)
two, s2 = run(7200, 60, q=100.0)                                       # ionosphere free to change
print("minutes   error, ionosphere-free E N U [mm]    uncombined minus ionosphere-free [mm]    ratio of the formal sigmas")
for minutes in (0, 5, 15, 30, 60):
    k = 2 * minutes
    print(f"{minutes:5d}" + "{:12.1f}{:8.1f}{:8.1f}".format(*(1e3 * one[k])) + "{:20.1f}{:8.1f}{:8.1f}".format(*(1e3 * (two[k] - one[k])))
          + "{:16.3f}{:7.3f}{:7.3f}".format(*(s2[k] / s1[k])))
```

```text
minutes   error, ionosphere-free E N U [mm]    uncombined minus ionosphere-free [mm]    ratio of the formal sigmas
    0       -32.3  2995.4 -1014.3                25.8   -41.5    98.0           0.994  0.985  0.992
    5       210.2   -57.6   141.5                -5.8    -9.7   -37.5           0.998  0.997  0.997
   15        90.7    16.4   -51.0                 0.1    -1.8    -2.7           0.998  0.997  0.997
   30        -2.6    -7.2     3.5                -3.8    -2.0    -0.7           0.998  0.997  0.997
   60        -8.0     0.5   -16.8                -0.2     0.1    -1.3           0.997  0.997  0.997
```

The two solutions converge together: their difference is small compared with their uncertainty, and the formal standard deviations agree to a few parts in a thousand after some minutes. (At the first epoch they differ because the initial uncertainty of 30 m for the ionosphere is not infinite.) So the claim that "uncombined and
ionosphere-free are equivalent" is right for PPP with two frequencies if **the ionosphere is unconstrained, the ambiguities are real numbers, and the phase is much more precise than the code**. Drop any of these conditions and the uncombined solution has something to gain. An example for the last condition: with a phase as bad as 10 cm the uncombined
filter would be clearly better.

```python
for sigma in (0.003, 0.1):
    a, b = run(7200, 60, combined=True, phase_sigma=sigma)[1][-1], run(7200, 60, q=100.0, phase_sigma=sigma)[1][-1]
    print(f"phase noise {1e3 * sigma:5.0f} mm: sigma E N U after one hour, ionosphere-free {np.round(1e3 * a)} mm, uncombined {np.round(1e3 * b)} mm")
```

```text
phase noise     3 mm: sigma E N U after one hour, ionosphere-free [23.  8. 19.] mm, uncombined [23.  8. 19.] mm
phase noise   100 mm: sigma E N U after one hour, ionosphere-free [118. 128. 360.] mm, uncombined [102.  71. 180.] mm
```

The same with real data. The two engines of the software process the three hours of ZIMM from chapter 15 with two frequencies, without gradients, and with a slant delay that may change freely:

```python
from pygnsslab import io, pipeline
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc

d = "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
given = (obs, prod.ephemeris, prod.antex, prod.bias, prod.erp)
free = ppp(*given, config=PPPConfig(estimate_gradients=False), attitude=prod.attitude)
raw = ppp_uc(*given, config=UCPPPConfig(systems="G", mode="static", frequencies=2, ambiguity_resolution=False, iono_noise=1.0), attitude=prod.attitude)
for minutes in (10, 30, 60, 120, 179):
    print(f"after {minutes:3d} minutes the engines differ by {1e3 * np.linalg.norm(raw.xyz[2 * minutes] - free.xyz[2 * minutes]):5.1f} mm")
```

```text
after  10 minutes the engines differ by   4.3 mm
after  30 minutes the engines differ by   1.1 mm
after  60 minutes the engines differ by   1.7 mm
after 120 minutes the engines differ by   0.4 mm
after 179 minutes the engines differ by   0.7 mm
```

## 16.5 The ionosphere as a process

In a filter we can say more than "nothing is known". The delay of a satellite changes smoothly. The software uses a random walk: from one epoch to the next the delay may change by a random amount with the variance $q_I^2\Delta t$. This is information, and information should help. But is it true information?

Look at how a slant delay changes. In the simplest picture the vertical electron content $V$ above the station is constant, and $I=V F(E)$, with the mapping function $F$ of (10.19), changes only because the satellite moves. At 40 TECU, 6.5 m on L1, a satellite that rises from 20° to 22.5° in five minutes has a delay that shrinks from 13.6 to 12.9 m, by 70 cm.
In the next five minutes it shrinks by a similar amount, again in the *same direction*. That is not how a random walk behaves, which would go up and down. ([Chapter 5](05-kalman-filter.md) calculates the lag of a filter behind a steady change.)

With $q_I=4$ mm/√s the filter considers $0.004\sqrt{300}=7$ cm a normal change in five minutes. It sees 70 cm, ten sigma, and in every interval. It has to put the rest somewhere. The satellites that rise have shrinking delays, those that set growing ones, always as a function of elevation. This pattern
resembles the signatures of height and wet delay from [chapter 15](15-precise-point-positioning.md). So the filter moves the height.

We can measure this. We simulate observations *without any noise*, so that every error comes from the assumption about the ionosphere:

```python
print("RMS error of the position after 4 hours, noise-free data, 40 TECU, E N U [mm]")
for step in (30.0, 300.0):
    for q in (0.001, 0.004, 0.02, 0.05):
        e = np.array([run(start, 240, step=step, q=q, vtec=40.0, noise=0.0)[0][-1] for start in range(0, 86164, 21600)])
        print(f"interval {step:4.0f} s, random walk {1e3 * q:4.0f} mm/sqrt(s):" + "{:8.1f}{:7.1f}{:7.1f}".format(*(1e3 * np.sqrt(np.mean(e**2, axis=0)))))
```

```text
RMS error of the position after 4 hours, noise-free data, 40 TECU, E N U [mm]
interval   30 s, random walk    1 mm/sqrt(s):    19.2    2.4  130.8
interval   30 s, random walk    4 mm/sqrt(s):     1.5    0.2    9.7
interval   30 s, random walk   20 mm/sqrt(s):     0.1    0.0    0.4
interval   30 s, random walk   50 mm/sqrt(s):     0.0    0.0    0.0
interval  300 s, random walk    1 mm/sqrt(s):    73.7   13.0  678.6
interval  300 s, random walk    4 mm/sqrt(s):     9.2    1.5   71.1
interval  300 s, random walk   20 mm/sqrt(s):     0.4    0.1    3.0
interval  300 s, random walk   50 mm/sqrt(s):     0.1    0.0    0.5
```

![Height error caused by a random walk of the slant ionospheric delay that is too stiff, for sampling intervals of 30 and 300 seconds](figures/ch16-iono-noise.svg)

*Simulation without observation noise: the whole error is caused by the wrong assumption about the ionosphere. The error grows with the electron content and with the sampling interval.*

A model that is too stiff is worse than none, and the formal errors do not tell: they become slightly smaller, not larger. The larger interval is worse because the change grows like $\Delta t$ and the allowed change like $\sqrt{\Delta t}$.

The software learned this the hard way. Measured with pygnsslab: 24-hour static solutions of eight stations on a day with high solar activity had a height error of 11.9 mm RMS with 4 mm/√s, the earlier default, and 6.6 mm with 20 mm/√s, the present one. With one epoch every five minutes the height was wrong by 4 cm with the old value.

The lesson applies to every process noise. If it is too large, we lose a little precision. If it is too small, we get a wrong result with a good formal accuracy.

## 16.6 A third frequency

Modern satellites transmit three and more frequencies. In the uncombined model a further frequency is one more line of code and phase in (16.1), with its own $\mu_3$ and its own ambiguity. No new combination has to be invented.

**One more bias.** The clock and the ionosphere were defined with the receiver biases of the first two frequencies. For the third nothing is left to absorb $b_{r,3}$. We insert (16.3) into its code equation:

```math
P_3^s=g^s+\tilde t+\mu_3\tilde I^s+\delta_3,\qquad \delta_3=b_{r,3}-b_{IF}-\mu_3d . \tag{16.6}
```

The constant $\delta_3$ is the same for all satellites of a constellation, and it must be an additional unknown. Whoever forgets it forces metres into clock and ionosphere. In the phase it disappears in the ambiguity.

**What the third frequency gives.** For the float solution little: section 16.2 showed 2.55 instead of 2.98 for the noise. The attraction is in the integers. L2 and L5 are close together, and the difference of their phases has a wavelength of $c/(f_2-f_5)=5.86$ m, the *extra-wide lane*. The code is good to some decimetres, a small fraction of
this wavelength, so the integer $N_2-N_5$ is known after an epoch or two. With this integer the next combination, the wide lane of 0.86 m, becomes easier, and so on down to the single ambiguities ([Geng and Bock, 2013][geng-bock-2013]). [Chapter 19](19-ppp-ar.md) follows this ladder.

**When the third frequency varies.** The clocks of the products belong to the ionosphere-free combination of the first two frequencies. This assumes that the delay differences between the frequencies *inside the satellite* are constant. For the L5 signal of the GPS satellites of Block IIF they are not. The apparent clock
from L1 and L5 differs from that of L1 and L2 by 10 to 40 cm from peak to peak, and the difference varies within hours with the illumination by the Sun ([Montenbruck et al., 2012][montenbruck-2012]). It is called *inter-frequency clock bias*.
An L5 phase with such an error is not a constant plus an integer any more. Measured with pygnsslab at three stations on one day, the difference of the two apparent clocks changed by 3 to 16 cm within some hours, which is 2 to 12 cm in the L5 phase, compared with about 1 cm at most for the other GPS satellites. There are three ways to deal with it:

* The bias product contains the variation. That of Wuhan University ([Geng et al., 2022a][geng-2022a]) gives a phase bias every 15 minutes. The software applies it epoch by epoch, and at most 2 cm remain.
* The product has only one value per day: leave the L5 phase of these satellites out,
* or let their L5 ambiguity change slowly as a random walk and do not try to fix it to an integer.

**Does it help in practice?** In tests with pygnsslab, not for the time to the first fix: with 36 cold starts of two hours at one station the uncombined engine needed a median of 12.8 minutes with two and 15.3 minutes with three frequencies. More signals bring more information and more things that must be modelled correctly.

## 16.7 External information about the ionosphere

A global ionosphere map gives the vertical electron content at any place and time. With it we can predict the slant delay $I_{\text{map}}=\frac{\kappa}{f_1^2}V_{\text{map}}F(E)$. In the filter the prediction is a *pseudo-observation* ([Schaffrin and Bock, 1988][schaffrin-bock-1988]): not measured by the receiver, but with a value and a standard deviation like any other observation.

One must be careful with the datum. The map describes the true ionosphere $I^s$. The filter estimates $\tilde I^s=I^s+d$, (16.3). So the equation is

```math
I_{\text{map}}^s=\tilde I^s-d+\varepsilon_{\text{map}},\qquad \sigma_{\text{map}}=\frac{\kappa}{f_1^2}\,\sigma_V\,F(E), \tag{16.7}
```

with $d$, one per constellation, as another unknown. It would be a serious mistake to leave $d$ out. The map would then pull all delays by metres.

How good must the map be to be useful? A code observation has a noise of 0.3 m, and the ionosphere-free code of about 1 m. A piece of information about the ionosphere helps if it is better than what the filter finds out by itself within some epochs. The global maps are good to a few TECU ([chapter 10](10-ionosphere.md)); 2 to 5 TECU are 0.3 to 0.8 m in the vertical direction and more on a slant
path. The simulation shows what this gives, and what better information would give. The constraint acts at every epoch, as if its errors were independent, so the values are optimistic:

```python
print("sigma of the ionosphere information (vertical)    horizontal sigma [cm] after 2, 5, 10, 30 minutes")
for tecu in (None, 3.0, 0.5, 0.1):
    s = np.sqrt(np.mean([run(start, 30, map_sigma=tecu)[1]**2 for start in range(0, 86164, 14400)], axis=0))
    h = 100 * np.hypot(s[:, 0], s[:, 1])
    name = "none" if tecu is None else f"{tecu:.1f} TECU = {100 * METRES * tecu:4.1f} cm"
    print(f"{name:48s}" + "".join(f"{h[2 * k]:8.1f}" for k in (2, 5, 10, 30)))
```

```text
sigma of the ionosphere information (vertical)    horizontal sigma [cm] after 2, 5, 10, 30 minutes
none                                                77.2    38.9    19.8     5.0
3.0 TECU = 48.7 cm                                  46.5    26.2    14.9     4.6
0.5 TECU =  8.1 cm                                  24.4    15.1     9.4     3.6
0.1 TECU =  1.6 cm                                  22.8    14.1     8.7     3.3
```

![Horizontal standard deviation in the first 30 minutes without and with information about the ionosphere of different quality](figures/ch16-information.svg)

*Simulated convergence with information about the ionosphere at every epoch. Information of 8 cm and better removes the noise penalty of the ionosphere-free code from the beginning.*

Even under this optimistic assumption a map with 3 TECU improves the position after ten minutes only by a quarter. Information of a few centimetres, as a *network of reference stations* provides it, halves the errors, and it helps the search for the integers most. This is the idea of PPP-RTK ([Wübbena et al., 2005][wubbena-2005]) and one reason why uncombined engines exist ([chapter 21](21-network-rtk.md)). Measured with pygnsslab, the global map
did not shorten the time to the first fix at all (15.8 minutes with, 15.3 minutes without).

By default the software uses the map only when the delay of a satellite is set up, not at every epoch. The errors of a map are the same for hours. An error that is repeated a hundred times and treated as independent gets a hundred times too much weight.

## 16.8 One frequency

Simple receivers often observe only L1 and E1. Then there is no combination of two frequencies, and we have two observations per satellite:

```math
P=g+c\,dt_r+I+\varepsilon_P,\qquad L=g+c\,dt_r-I+\lambda\,\omega+A+\varepsilon_L . \tag{16.8}
```

### Code plus phase

The ionosphere has opposite signs in the two equations. Their mean does not contain it:

```math
G=\frac{P+L}2=g+c\,dt_r+\frac{A+\lambda\,\omega}2+\frac{\varepsilon_P+\varepsilon_L}2 . \tag{16.9}
```

This combination is known as GRAPHIC, for *group and phase ionospheric calibration* ([Yunck, 1993][yunck-1993]). It is ionosphere-free with one frequency. The noise is half of that of the code, since the noise of the phase is negligible: $\sigma_G=\sigma_P/2$. The price is an ambiguity, as with a phase.

By the theorem of section 16.4 this is all that the two observations can say about the position if nothing is known about the ionosphere. Two observations, one unknown $I$ per epoch, so $\mathbf B$ has one row, and (16.9) is this row. Here the equivalence is exact, without any condition:

```python
rng, step, epochs = np.random.default_rng(4), 60.0, 120                # two hours in one adjustment
seen = [np.where(directions(k * step)[:, 2] > 0.17)[0] for k in range(epochs)]
total, count, basic = sum(len(s) for s in seen), 0, 3 + epochs + 24    # E N U, clock per epoch, A per satellite; then I per observation
A_both, y_both, A_mean, y_mean = [], [], [], []
for k, s in enumerate(seen):
    u = directions(k * step)
    for i in s:
        code, phase, w = np.zeros(basic + total), np.zeros(basic + total), u[i, 2]
        code[:3] = phase[:3] = -u[i]
        code[3 + k] = phase[3 + k] = phase[3 + epochs + i] = 1
        code[basic + count], phase[basic + count] = 1, -1
        p = 3.0 / w + 0.3 / w * rng.standard_normal()                 # the true position error is zero, the ionosphere 3 m / sin E
        l = -3.0 / w + 7.0 * i + 0.003 / w * rng.standard_normal()
        A_both += [code * w / 0.3, phase * w / 0.003]
        y_both += [p * w / 0.3, l * w / 0.003]
        A_mean.append((code + phase)[:basic] / 2 * w)
        y_mean.append((p + l) / 2 * w)
        count += 1
both = np.linalg.lstsq(np.array(A_both), np.array(y_both), rcond=None)[0][:3]
mean = np.linalg.lstsq(np.array(A_mean), np.array(y_mean), rcond=None)[0][:3]
print("ionosphere estimated: error E N U [m]", np.round(both, 3), "  same result with (P + L)/2:", np.abs(both - mean).max() < 1e-6)
```

```text
ionosphere estimated: error E N U [m] [ 0.112 -0.046  0.05 ]   same result with (P + L)/2: True
```

The solution needs a long time to become good. Its noise is 15 cm times the elevation factor, compared with 9 mm for the ionosphere-free phase of two frequencies, 17 times more. By the argument of chapter 15 the convergence depends on the ratio of this noise to the change of the directions. And there is a rank defect: a constant
added to the clock and subtracted from all $A/2$ changes nothing. At the first epoch no position is possible at all. (`lstsq` returns the solution with the smallest unknowns; the position does not depend on this choice.)

### Using a map, and letting the data correct it

We know more about the ionosphere than nothing. The map gives the delay to some decimetres, and its error changes slowly. The software models the true delay as

```math
I_k=M_k+t_k\,o_k+g_k . \tag{16.10}
```

$M_k$ is the slant delay of the map at epoch $k$. $o_k$ is an offset of the vertical electron content above the station, common to all satellites, in TECU. $t_k=\frac{\kappa}{f_1^2}F(E_k)$ is the slant delay of one TECU. $g_k$ is the remaining difference of this satellite (similar to [Shi et al., 2012][shi-2012]). The offset is a random walk. The rest $g$ is a *Gauss-Markov
process* ([chapter 5](05-kalman-filter.md), section 5.5):

```math
g_k=\varphi\,g_{k-1}+w_k,\qquad \varphi=e^{-\Delta t/\tau},\qquad \mathrm{var}(w_k)=(1-\varphi^2)\,\sigma_g^2 . \tag{16.11}
```

It is a random walk on a leash. Its memory fades with the correlation time $\tau$ (one hour in the software), and its variance stays at $\sigma_g^2$, because $\varphi^2\sigma_g^2+(1-\varphi^2)\sigma_g^2=\sigma_g^2$. A random walk would forget the map after some time; this process always remembers that the map is good to $\sigma_g$, 3 TECU (or what the map itself states, if that is more) times the mapping function.

The state of the filter is $I$ itself. What is its transition? From (16.10), $g_{k-1}=I_{k-1}-M_{k-1}-t_{k-1}o$, and therefore

```math
I_k=M_k+\varphi\,(I_{k-1}-M_{k-1})+(t_k-\varphi\,t_{k-1})\,o+w_k . \tag{16.12}
```

In words: the delay follows the changes of the map, its difference to the map fades, and the offset, which does not fade, is carried on. The last term couples the state $I$ with the state $o$. In the covariance matrix the rows and columns of $I$ are combined accordingly, as the rule $\boldsymbol\Phi\mathbf Q\boldsymbol\Phi^\top$ of [chapter 5](05-kalman-filter.md) demands.

Where does the correction of the map come from? From $P-L=2I-A+\dots$ For a satellite that rises or sets, the slant delay changes strongly, and the change is $V$ times the change of the mapping function. Comparing the change in the data with the change in the map tells whether $V$ is too large or too small.

What do we gain from the short-term stability? Over 30 seconds the process (16.11) changes by $\sigma_g\sqrt{2\Delta t/\tau}$, at the zenith $0.49\sqrt{60/3600}=6$ cm. So the *phase alone* gives the change of the distance from epoch to epoch to some centimetres, better than the 15 cm of (16.9). Over an hour the memory is gone, and the combination of code and phase rules.

### The wet delay

With one frequency three things are hard to distinguish: the error of the vertical electron content, which is multiplied by the mapping function of the ionosphere, the wet delay, multiplied by $1/\sin E$, and the height. The noise of (16.9) is too large to separate them. So the zenith wet delay is kept close to the model of the
troposphere: an initial standard deviation of 2 cm instead of 30 cm and hardly any process noise. A troposphere model that uses weather data is good to 1 or 2 cm at the zenith, an empirical one to about 4 cm ([Böhm et al., 2015][bohm-2015]; [chapter 9](09-troposphere.md)). If one knows something, one should say so.

### Cycle slips

The combinations that reveal cycle slips need two frequencies ([chapter 14](14-data-quality.md)). With one frequency the software compares *all satellites with each other*. The change of a phase between two epochs, minus the computed change, must be the same for all satellites, except for the effect of the unknown motion of the receiver. A satellite that does not
agree has slipped. Which one is it? The test looks for the smallest group of satellites whose removal makes the others agree. If there is no small group, all ambiguities start again. A slip of one cycle is 19 cm, while the ionosphere and the noise change by some centimetres in 30 seconds, so it is visible.

One detail is instructive. The computed change must use *the same* position of the receiver for both epochs, and no other estimated state. In the first minutes the filter corrects its position by metres and its zenith delay by centimetres from one epoch to the next. If the computed phase of each epoch was taken with the position of that epoch,
this correction would look like a jump of all satellites, and the test would find slips that do not exist. In general: a test that compares observations of two epochs must not contain what the filter has learned in between.

### Errors that do not average out

How accurate can this be after a whole day? The noise averages out. But the code also has errors that depend on the *direction* of the satellite: reflections from the surroundings and the properties of the antenna ([Wanninger et al., 2017][wanninger-2017]). The satellites repeat their tracks, and such errors repeat with them.

Suppose the error of the code is $e(\mathbf u)$. With two frequencies the code only helps to find the ambiguities at the beginning. Later the phase dominates with a weight that is $10^4$ times larger, and code errors of decimetres shift the position by a millimetre. With one frequency the code is needed *at all times*,
because the ionosphere can only be separated by the difference of code and phase. In (16.9) the error enters with the factor $\tfrac12$. A code error of the form $e=a u_E$, 10 cm too long in the east and 10 cm too short in the west, looks like a displacement:

```math
G\ \text{contains}\ \tfrac a2\,u_E=-\mathbf u\cdot\boldsymbol\delta\quad\text{with}\quad \boldsymbol\delta=\bigl(-\tfrac a2,\,0,\,0\bigr) . \tag{16.13}
```

The position is wrong by $a/2$, and more data of the same kind do not help. The simulation uses the model of (16.10) to (16.12), with a constant offset $o$, and perfect data except for this code error:

```python
def single(hours, code_error, step=120.0, sigma_v=3.0, tau=3600.0, two_frequencies=False):
    """Response of static PPP with one frequency (or two) to a direction-dependent error of the code [m]."""
    n = 24
    x, Q = np.zeros(6 + 3 * n), np.zeros((6 + 3 * n, 6 + 3 * n))      # E N U, clock, wet delay, offset of the map; I, A1, A2
    Q[:6, :6] = np.diag([1e4] * 4 + [0.02**2, 0.0 if two_frequencies else 3.0**2])
    known, last, phi = np.zeros(n, bool), np.zeros(n), np.exp(-step / tau)
    for k in range(int(hours * 3600 / step) + 1):
        u = directions(k * step)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        for i in np.setdiff1d(np.arange(n), s):                       # a satellite that has set starts anew
            known[i] = False
            for j in (6 + i, 6 + n + i, 6 + 2 * n + i):
                Q[j, :] = Q[:, j] = x[j] = 0.0
        Q[3, :] = Q[:, 3] = x[3] = 0.0
        Q[3, 3] = 1e4
        for i, c in zip(s, METRES * mapping(se)):
            j = 6 + i
            if two_frequencies:
                Q[j, j] += 0.02**2 * step if known[i] else 900.0
            else:                                                     # (16.12) with M = 0
                f = phi if known[i] else 0.0
                couple = c - f * last[i]
                x[j] = f * x[j] + couple * x[5]
                Q[j, :] = f * Q[j, :] + couple * Q[5, :]
                Q[:, j] = f * Q[:, j] + couple * Q[:, 5]
                Q[j, j] += (1 - f**2) * (sigma_v * c)**2
            if not known[i]:
                Q[j + n, j + n] = Q[j + 2 * n, j + 2 * n] = 3600.0
            known[i], last[i] = True, c
        bands = 2 if two_frequencies else 1
        A, y, R = np.zeros((2 * bands * m, x.size)), np.zeros(2 * bands * m), np.zeros(2 * bands * m)
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (2 * bands, 1))
        for b, factor in enumerate((1.0, mu2)[:bands]):
            code, phase = np.arange(m) + 2 * b * m, np.arange(m) + (2 * b + 1) * m
            A[code, 6 + s], A[phase, 6 + s], A[phase, 6 + (b + 1) * n + s] = factor, -factor, 1.0
            y[code] = code_error(u[s])
            R[code], R[phase] = 0.3**2 * (1 + 1 / se**2), 0.003**2 * (1 + 1 / se**2)
        K = np.linalg.solve(A @ Q @ A.T + np.diag(R), A @ Q).T
        x, Q = x + K @ (y - A @ x), Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
    return 1e3 * x[:3], 1e3 * np.sqrt(np.diag(Q)[:3])

error = lambda u: 0.10 * u[:, 0]                                       # +10 cm in the east, -10 cm in the west
for name, both in (("one frequency", False), ("two frequencies", True)):
    for hours in (3, 24):
        e, s = single(hours, error, two_frequencies=both)
        print(f"{name:16s}{hours:3d} h: error in east {e[0]:6.1f} mm, formal sigma {s[0]:3.0f} mm")
```

```text
one frequency     3 h: error in east  -55.7 mm, formal sigma 109 mm
one frequency    24 h: error in east  -51.0 mm, formal sigma  22 mm
two frequencies   3 h: error in east   -0.6 mm, formal sigma   7 mm
two frequencies  24 h: error in east   -0.4 mm, formal sigma   2 mm
```

![Position error in the course of a day caused by a code error of 10 cm that depends on the direction, with one and with two frequencies](figures/ch16-code-error.svg)

*Simulation without noise: the code is 10 cm too long in the east and 10 cm too short in the west. With two frequencies the phase takes over and the error disappears. With one frequency half of it stays in the position.*

The error with one frequency is the half that (16.13) predicts, after three hours as after a whole day, while the formal standard deviation falls below it. This is seen in real data, too: in a study with pygnsslab at geodetic stations, offsets of 4 to 5 cm stayed the same on days that lie 18 months apart, with GPS and with Galileo alone, and mostly disappeared
when the code was replaced by one without these errors.

### Accuracy

Measured with pygnsslab, L1 and E1 only, RMS against known coordinates in millimetres (east / north / up):

<!-- numbers from studies/single_frequency/README.md, quoted only in this table -->

| | geodetic stations, GPS and Galileo | low-cost receivers with patch antennas, GPS |
|---|---:|---:|
| static, 24 h | 24 / 25 / 61 | 74 / 76 / 138 |
| static, 3 h | 41 / 31 / 66 | 168 / 111 / 222 |
| moving, every epoch after the first hour | 59 / 60 / 131 | 264 / 279 / 479 |
| code alone with the same map | 468 / 613 / 1501 | 519 / 728 / 1557 |

For a moving receiver the phase makes the solution about ten times better than the code alone with a geodetic antenna, and two to three times better with a cheap one. Compared with two frequencies, where a day gives millimetres, the result is ten times worse. The simulation explains why: what limits a day is not the noise but the errors of the code that depend on the direction, and these are larger with a simple antenna.

## 16.9 Which method when?

| situation | method |
|---|---|
| two frequencies, position wanted | ionosphere-free. Simple, fast, no assumptions about the ionosphere |
| electron content or its changes wanted | uncombined |
| three frequencies with a complete set of biases | uncombined, if integers are to be resolved |
| precise corrections of the ionosphere from a network | uncombined |
| one frequency | uncombined with a map |
| very active ionosphere | ionosphere-free, or uncombined with a large process noise |

The measured comparison between the engines of the software, 36 cold starts of two hours in kinematic mode:

| solution | first fix, median | converged, median / 90 % | horizontal / height RMS afterwards |
|---|---:|---:|---:|
| ionosphere-free | 8.8 min | 8.8 / 14.0 min | 0.7 / 1.7 cm |
| uncombined, two frequencies | 12.8 min | 13.5 / 17.8 min | 1.0 / 2.6 cm |
| uncombined, three frequencies | 15.3 min | 15.3 / 21.3 min | 1.0 / 2.5 cm |
| uncombined, three frequencies and map | 15.8 min | 15.3 / 21.0 min | 1.0 / 2.5 cm |

("Converged": errors below 5 cm horizontally and 10 cm in height. The uncombined solutions were computed with the earlier, too stiff random walk of 4 mm/√s for the ionosphere; with the present one, in another test with 192 one-hour kinematic sessions, the median first fix came after 13 minutes, against 10 minutes for the ionosphere-free engine.) For pure positioning with two frequencies the older method wins here. In theory the uncombined filter cannot be worse, because it uses the same observations with the correct covariance. In practice it relies on more assumptions, and
the two engines search their integers in different ways. Theory gives the upper limit, and an implementation has to earn it.

## 16.10 Common mistakes

* **Taking the estimated slant delays for the ionosphere.** They contain the receiver bias $d$ and can be negative.
* **Leaving out the satellite biases.** In the ionosphere-free combination of the reference signals they cancel with the clock. In the uncombined model the code bias of *every* frequency is needed, already for the float solution.
* **Constraining the ionosphere without a bias parameter.** The bias of the receiver then goes into the position.
* **Too little process noise.** The formal errors look better and the result is worse.
* **Mixing satellites with different signals** in one ambiguity group or under one bias. $\delta_3$ and $d$ are common only to satellites that are tracked with the same codes.
* **Believing the formal accuracy of single-frequency solutions.** Errors of the code that depend on the direction are not in it.

## Summary

* Uncombined model: code $+\mu_jI$, phase $-\mu_jI$, one slant delay per satellite and epoch, one ambiguity per satellite and frequency (16.1).
* The receiver code biases cannot be separated: the clock takes their ionosphere-free combination, the ionosphere takes $d=(b_{r,2}-b_{r,1})/(\mu_2-1)$, and the ambiguities shift by amounts common to all satellites (16.3), (16.4).
* An unconstrained unknown can be estimated or eliminated with the same result. With two frequencies, a free ionosphere and real-valued ambiguities the uncombined and the ionosphere-free solution agree.
* A third frequency needs one more receiver bias per constellation. It helps the integers more than the float solution.
* The random walk of the slant delays must allow their steady change. Otherwise the height is wrong.
* A global map is too coarse to speed up convergence. Information of some centimetres would.
* One frequency: $(P+L)/2$ is ionosphere-free with half the noise of the code. A map with a Gauss-Markov difference uses the short-term stability of the ionosphere.
* Code errors that depend on the direction enter a single-frequency position with one half of their size and do not average out.

## Exercises

**16.1** Compute $\mu$ and the delay of 1 TECU in metres for L1, L2 and L5. How large is the delay of 60 TECU at 15° elevation on L5, with the mapping function of the chapter?

**16.2** The estimated slant delay of a satellite near the zenith is $-2.3$ m. The map says 12 TECU. Estimate $d$, and from it the difference of the receiver biases of the codes in metres and in nanoseconds (L1 and L2).

**16.3** Show that the ionosphere-free combination of the codes (16.1) gives the clock $\tilde t$ of (16.3).

**16.4** Three frequencies, one satellite, codes only, equal noise. Derive the weights of the three codes in the best estimate of the range with an unknown ionosphere. Check that they sum to 1 and that $\sum w_j\mu_j=0$.

**16.5** Show that $(P+L)/2$ has the noise $\sigma_P/2$. Which combination $aP+(1-a)L$ would have the smallest noise if the ionosphere were known perfectly?

**16.6** The vertical electron content rises steadily by 4 TECU per hour in the morning. By how much does the delay on L1 of a satellite at the zenith change in 30 s and in 300 s? Compare with the random walk of 20 mm/√s.

**16.7** Derive (16.12) from (16.10) and (16.11). What does it become for $\tau\to\infty$ and for $\tau\to0$?

**16.8** (Computer) Change the function `run` so that the wide lanes are known: the initial covariance of the two ambiguities of a satellite becomes $60^2$ in all four elements plus $10^{-6}$ on the diagonal, and the start values are the true ones. By which factor does the uncombined solution (`q=100`) improve after 10 minutes? Why can the ionosphere-free observations alone not use this knowledge?

## Where this is used

* `pygnsslab.positioning.ppp_uc`: function `ppp_uc`, options `UCPPPConfig`; `UCPPPConfig.single()` sets the values for one frequency.
* `pygnsslab.preprocess.cycle_slip`: `detect_arcs_single` and `time_difference_slips` for one frequency.
* `pygnsslab.models.ionosphere`: `slm_mapping`, `pierce_point`; `pygnsslab.io.ionex` for the maps.
* `pygnsslab.pipeline.ppp_uc_auto` and `ppp_uc_files`.

Simplifications of the software: a forward filter only, without smoother. The random walk of the slant delays has the same size for all elevations unless one asks for scaling. The delay is that of a thin layer. GLONASS is not processed. A satellite that was away for ten minutes gets a new slant delay. The integers are not resolved with one frequency.

## Further reading

* [Schönemann et al. (2011)][schonemann-2011]: processing of the original observations in a multi-GNSS analysis.
* [Odijk et al. (2016)][odijk-2016]: which parameters can be estimated in uncombined models, worked out with the theory of S-systems.
* [Geng and Bock (2013)][geng-bock-2013]: PPP with three frequencies and ambiguity resolution.
* [Geng et al. (2022a)][geng-2022a], [Geng et al. (2022b)][geng-2022b]: phase biases for all frequencies, from Wuhan University.
* [Montenbruck et al. (2012)][montenbruck-2012]: the variations of the L5 signal of Block IIF.
* [Yunck (1993)][yunck-1993], [Yunck (1996)][yunck-1996]: the combination of code and phase with one frequency.
* [Shi et al. (2012)][shi-2012]: the ionosphere in single-frequency PPP as a process with constraints.
* [Hernández-Pajares et al. (2009)][hernandez-pajares-2009]: the global ionosphere maps of the IGS and their quality.

[bohm-2015]: appendix-e-bibliography.md#bohm-2015
[geng-2022a]: appendix-e-bibliography.md#geng-2022a
[geng-2022b]: appendix-e-bibliography.md#geng-2022b
[geng-bock-2013]: appendix-e-bibliography.md#geng-bock-2013
[hernandez-pajares-2009]: appendix-e-bibliography.md#hernandez-pajares-2009
[montenbruck-2012]: appendix-e-bibliography.md#montenbruck-2012
[odijk-2016]: appendix-e-bibliography.md#odijk-2016
[schaffrin-bock-1988]: appendix-e-bibliography.md#schaffrin-bock-1988
[schonemann-2011]: appendix-e-bibliography.md#schonemann-2011
[shi-2012]: appendix-e-bibliography.md#shi-2012
[wanninger-2017]: appendix-e-bibliography.md#wanninger-2017
[wubbena-2005]: appendix-e-bibliography.md#wubbena-2005
[yunck-1993]: appendix-e-bibliography.md#yunck-1993
[yunck-1996]: appendix-e-bibliography.md#yunck-1996
